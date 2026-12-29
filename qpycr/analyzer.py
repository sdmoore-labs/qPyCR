"""
qPyCR Analyzer - Main analysis module

This module provides the QPCRAnalyzer class and analyze() function for
running qPCR analysis with the recursive PCR model.

The analysis itself is the notebook pipeline: Cells 2-11 from the
repository's ``cells/`` directory are bundled into the package at build
time and executed in order in one shared namespace, exactly as they run
in the notebook.
"""

import contextlib
import io
import os
import re
from pathlib import Path
from typing import Dict, List, Optional, Union

import pandas as pd

# Notebook cells that make up the analysis pipeline (Cell 1 is interactive
# and is replaced by the arguments of QPCRAnalyzer).
PIPELINE_CELLS = (
    "cell_02_data_loading.py",
    "cell_03_baseline.py",
    "cell_04_shifting.py",
    "cell_05_global_fitting.py",
    "cell_06_log_transform.py",
    "cell_07_exponential_window.py",
    "cell_08_cq_calculation.py",
    "cell_09_seed_guesses.py",
    "cell_10_seed_optimization.py",
    "cell_11_final_outputs.py",
)

# Intermediate results copied from the cell namespace onto the analyzer.
STATE_VARIABLES = (
    "df",
    "columns_to_fit",
    "sample_targets",
    "color_by_target",
    "target_colors",
    "target_markers",
    "sample_colors",
    "sample_plot_styles",
    "df_adjusted",
    "initial_backgrounds",
    "adjustment_types",
    "background_params",
    "amplification_flags",
    "snr_details",
    "cycle_values",
    "shifted_data",
    "df_fine_tuned",
    "fitted_params",
    "model_predictions",
    "df_log_refined",
    "steepest_windows",
    "threshold_log",
    "threshold_linear",
    "cq_values",
    "seed_guesses",
    "seed_optimized_dict",
)

_PANDAS_OPTIONS = ("display.max_columns", "display.float_format")


def _cells_dir() -> Path:
    """Locate the notebook cell sources for installed and source-tree use."""
    package_dir = Path(__file__).resolve().parent
    candidates = (
        package_dir / "cells",         # installed wheel
        package_dir.parent / "cells",  # source checkout or editable install
    )
    for candidate in candidates:
        if (candidate / PIPELINE_CELLS[0]).is_file():
            return candidate
    raise RuntimeError(
        "qPyCR pipeline cells were not found. Looked in: "
        + ", ".join(str(c) for c in candidates)
    )


def detect_file_format(file_path: str, verbose: bool = True) -> str:
    """Detect the input format from the file extension, as Cell 1 does."""
    file_ext = os.path.splitext(file_path)[1].lower()
    if file_ext == '.csv':
        return 'csv'
    if file_ext == '.tsv':
        return 'rdes'  # RDES uses TSV format
    if file_ext == '.rdml':
        return 'rdml'
    if verbose:
        print(f"Warning: Unknown extension '{file_ext}'. Assuming CSV format.")
    return 'csv'


def _override_toggles(source: str, toggles: Dict[str, bool], cell_name: str) -> str:
    """Set top-level boolean toggles in a cell's source before execution."""
    for name, value in toggles.items():
        pattern = re.compile(rf"^{name}\s*=\s*(True|False)\b", re.MULTILINE)
        source, count = pattern.subn(f"{name} = {bool(value)}", source, count=1)
        if count != 1:
            raise RuntimeError(f"Could not find the {name} option in {cell_name}.")
    return source


@contextlib.contextmanager
def _cell_environment(verbose: bool):
    """Run notebook cells headlessly and restore global display settings."""
    import matplotlib.pyplot as plt

    saved_options = {opt: pd.get_option(opt) for opt in _PANDAS_OPTIONS}
    existing_figures = set(plt.get_fignums())
    original_show = plt.show

    def _close_new_figures(*args, **kwargs):
        for num in plt.get_fignums():
            if num not in existing_figures:
                plt.close(num)

    # Plots are saved to files by the cells; inline display is notebook-only.
    plt.show = _close_new_figures
    try:
        if verbose:
            yield
        else:
            with contextlib.redirect_stdout(io.StringIO()):
                yield
    finally:
        plt.show = original_show
        _close_new_figures()
        for opt, value in saved_options.items():
            pd.set_option(opt, value)


class QPCRAnalyzer:
    """
    Main class for qPCR analysis using the recursive PCR model.

    This class runs the notebook pipeline (Cells 2-11) from raw data loading
    through final Cq calculation and seed optimization. After ``analyze()``,
    intermediate results such as ``df_adjusted``, ``fitted_params``,
    ``steepest_windows``, ``cq_values`` and ``seed_optimized_dict`` are
    available as attributes, and ``results`` holds ``final_df`` and
    ``csv_path``.

    Example:
        analyzer = QPCRAnalyzer()
        results = analyzer.analyze("data.csv")
    """

    def __init__(self, eval_flag: bool = False, debug_flag: bool = False,
                 output_dir: str = "outputs", verbose: bool = True,
                 adjust_baseline: bool = True,
                 apply_baseline_tilt: bool = True,
                 use_baseline_window: bool = True):
        """
        Initialize the QPCR analyzer.

        Args:
            eval_flag: Enable evaluation outputs (limited key files + plots)
            debug_flag: Enable debug outputs (full intermediate files + plots)
            output_dir: Directory for output files
            verbose: Print progress messages
            adjust_baseline: Apply baseline correction (Cell 3 ADJUST_BASELINE,
                           default True). Set to False for pre-adjusted data.
            apply_baseline_tilt: When adjusting, remove slope+intercept (True)
                           or shift-only (False) (Cell 3 APPLY_BASELINE_TILT,
                           default True).
            use_baseline_window: Use the baseline-window Theil-Sen fallback
                           when exponential fit fails (Cell 3
                           USE_BASELINE_WINDOW, default True).
        """
        self.eval_flag = eval_flag
        self.debug_flag = debug_flag
        self.debug_display_flag = debug_flag
        self.output_dir = str(output_dir)
        self.verbose = verbose
        self.adjust_baseline = adjust_baseline
        self.apply_baseline_tilt = apply_baseline_tilt
        self.use_baseline_window = use_baseline_window

        # Create output directory
        os.makedirs(self.output_dir, exist_ok=True)

        # Analysis state
        self.file_path: Optional[str] = None
        self.file_format: Optional[str] = None
        self.df = None
        self.columns_to_fit: List[str] = []
        self.sample_targets: Dict[str, str] = {}
        self.results = {}

    def analyze(self, file_path: Union[str, Path]) -> pd.DataFrame:
        """
        Run the complete qPCR analysis pipeline.

        Args:
            file_path: Path to the qPCR data file (CSV, RDES .tsv, or RDML)

        Returns:
            DataFrame containing final analysis results
        """
        self.file_path = str(file_path)

        if not os.path.isfile(self.file_path):
            raise FileNotFoundError(f"Data file not found: {self.file_path}")

        self.file_format = detect_file_format(self.file_path, self.verbose)

        if self.verbose:
            print(f"Starting qPyCR analysis of {os.path.basename(self.file_path)}")
            print(f"File format: {self.file_format}")
            print(f"Output directory: {self.output_dir}")
            print(f"Evaluation mode: {self.eval_flag}")
            print(f"Debug mode: {self.debug_flag}")

        self._run_pipeline()

        return self.results.get('final_df')

    def _run_pipeline(self):
        """Execute the full analysis pipeline (Cells 2-11)."""
        cells_dir = _cells_dir()
        namespace = {
            "__name__": "qpycr_pipeline",
            "file_path": self.file_path,
            "file_format": self.file_format,
            "eval_flag": self.eval_flag,
            "debug_flag": self.debug_flag,
            "debug_display_flag": self.debug_display_flag,
            "output_dir": self.output_dir,
        }
        baseline_toggles = {
            "ADJUST_BASELINE": self.adjust_baseline,
            "APPLY_BASELINE_TILT": self.apply_baseline_tilt,
            "USE_BASELINE_WINDOW": self.use_baseline_window,
        }

        self.results = {}
        try:
            with _cell_environment(self.verbose):
                for cell_name in PIPELINE_CELLS:
                    cell_path = cells_dir / cell_name
                    source = cell_path.read_text(encoding="utf-8")
                    if cell_name == "cell_03_baseline.py":
                        source = _override_toggles(source, baseline_toggles, cell_name)
                    exec(compile(source, str(cell_path), "exec"), namespace)
        finally:
            for name in STATE_VARIABLES:
                if name in namespace:
                    setattr(self, name, namespace[name])

        self.results['final_df'] = namespace['final_df']
        self.results['csv_path'] = namespace['csv_path']


def analyze(file_path: Union[str, Path], eval_flag: bool = False,
            debug_flag: bool = False, output_dir: str = "outputs",
            verbose: bool = True, adjust_baseline: bool = True,
            apply_baseline_tilt: bool = True,
            use_baseline_window: bool = True) -> pd.DataFrame:
    """
    Convenience function to run qPCR analysis.

    Args:
        file_path: Path to qPCR data file (CSV, RDES .tsv, or RDML)
        eval_flag: Enable evaluation outputs
        debug_flag: Enable debug outputs
        output_dir: Directory for output files
        verbose: Print progress messages
        adjust_baseline: Apply baseline correction (default True).
                        Set to False when providing pre-adjusted data.
        apply_baseline_tilt: Remove slope+intercept (True) or shift-only (False).
        use_baseline_window: Use baseline-window fallback when exponential fails.

    Returns:
        DataFrame containing final analysis results

    Example:
        from qpycr import analyze
        results = analyze("my_qpcr_data.csv")

        # With pre-adjusted data:
        results = analyze("pre_adjusted.csv", adjust_baseline=False)
    """
    analyzer = QPCRAnalyzer(
        eval_flag=eval_flag,
        debug_flag=debug_flag,
        output_dir=output_dir,
        verbose=verbose,
        adjust_baseline=adjust_baseline,
        apply_baseline_tilt=apply_baseline_tilt,
        use_baseline_window=use_baseline_window,
    )
    return analyzer.analyze(file_path)
