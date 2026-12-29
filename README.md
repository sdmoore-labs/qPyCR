# qPyCR

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/sdmoore-labs/qPyCR/HEAD?labpath=notebooks%2FqPyCR_v_current.ipynb)

qPyCR is a notebook‑first qPCR analysis workflow that implements global data fitting using a recursive PCR model.  
It accepts raw, unadjusted CSV (.csv), RDES (.tsv), and RDML (.rdml) inputs (not platform-corrected) and reports max/KD (performance), Cq, and Seed for each sample.

### Example Outputs

<p align="center">
  <img src="https://raw.githubusercontent.com/sdmoore-labs/qPyCR/main/images/Readme_Output.png" alt="Output CSV with Sample, Target, Amplification_Status, Max_KD_Ratio, Cq, and Seed columns" width="600">
</p>

<br>

<p align="center">
  <img src="https://raw.githubusercontent.com/sdmoore-labs/qPyCR/main/images/Cq_Threshold_2.png" alt="Zoomed Cq analysis plot" width="48%" style="display:inline-block;">
  <img src="https://raw.githubusercontent.com/sdmoore-labs/qPyCR/main/images/Global_Fitting_2.png" alt="Global fitting plot colored by Target" width="48%" style="display:inline-block;">
</p>


## Recommended Use

This project is designed to run as a Jupyter notebook. Choose one:

**Option 1: Binder (no install)**  
Click the badge above to launch the notebook in your browser — no setup required.  
Use `../examples/test_data.csv` as the input path. Outputs are saved to `notebooks/outputs/` — download before closing the session.

**Option 2: Google Colab**  
Upload the notebook from `notebooks/` to [Google Colab](https://colab.research.google.com/).

**Option 3: Local Jupyter**  
Clone the repo and run `pip install -r requirements.txt`, then open the notebook in `notebooks/`.

### Running the Analysis

1. Run cells in order (Cell‑0 → Cell‑11).
2. Use `-e` for evaluation outputs or `-d` for full debug outputs.
3. In some environments, 'Run All' may hang after providing input selections; you can click 'Run' repeatedly to step through the remaining cells.



## Changelog

### v1.5.0 — Target-Aware Reports and Package Parity

- **Final report:** columns are now `Sample`, `Target`, `Amplification_Status`, `Max_KD_Ratio`, `Cq`, and `Seed`. Max and KD are no longer included; only their ratio is reported.
- **Undetermined samples:** flagged samples are labeled `Undetermined` with `N/A` values. A run in which no sample has usable amplification now finishes and reports every sample as `Undetermined`.
- **Cell 7:** for `window_tilt` and `window_shift` baselines, the exponential-window search starts at the end of the baseline window; other baseline types start at cycle 2. Candidate windows must be strictly increasing. Selection remains the highest slope of the top two windows by R². The 0.15 slope gate is removed, so low-slope samples still get Cq and Seed.
- **Cell 8:** new zoomed evaluation and full debug Cq plots with diamond Cq markers and drop lines to the cycle axis.
- **Cell 10:** the seed is fit against observed values at their actual cycle numbers, which fixes runs that start after cycle 1.
- **Plots:** multi-sample plots are colored by Target, with one legend entry per Target.
- **Package parity:** the pip/command-line package runs the same Cells 2–11 as the notebook, including RDES and RDML input and the `-e`/`-d` outputs and plots.
- **Cell 1 file:** `cells/cell_01_inputs.py` now includes input format detection.
- **Pip note:** pushing this release to GitHub does not update installs from PyPI. Pip users get v1.5.0 only after a published package release (`pip install -U qpycr`).

### v1.4.0 — Improved Baseline Adjustment

- Cell‑3 / package baseline: exponential fit first (unchanged), then a new baseline‑window Theil‑Sen tilt (`window_tilt` / `window_shift`) with `rawmed` end rule, leading trim, and mean‑centered intercept; previous dynamic‑linear fallback retained when no window is found.
- Defaults: `APPLY_BASELINE_TILT=True`, `USE_BASELINE_WINDOW=True`; plots use integer cycle ticks only.
- **Pip note:** pushing this release to GitHub does not update installs from PyPI. Pip users get v1.4.0 only after a published package release (`pip install -U qpycr`).

## Alternative: Local Install via pip

For command-line use without a notebook environment. The package runs the same Cells 2–11 as the notebook and accepts CSV, RDES (.tsv), and RDML (.rdml) files:

```bash
pip install qpycr
```

**Run analysis from the command line:**

```bash
qpycr your_data.csv              # Basic analysis
qpycr your_data.csv -e           # With evaluation outputs
qpycr your_data.csv -d           # With debug outputs
qpycr your_data.csv -o results/  # Custom output directory
qpycr your_data.rdml -e          # RDML input (or .tsv for RDES)
qpycr your_data.csv --no-baseline  # Skip baseline adjustment
```

**Or use in Python scripts:**

```python
from qpycr import analyze
results = analyze("your_data.csv")
```

Results are saved to the `outputs/` folder (or your specified directory). Run `qpycr --help` for all options.

## Inputs

The input format is detected from the file extension (in Cell 1 of the notebook, or automatically by the package):

- **CSV (.csv)**: `Cycle` column + sample columns with fluorescence data for each cycle. Target is `unknown`.
- **RDES (.tsv)**: Real-time PCR Data Essential Spreadsheet format (tab-separated). Target comes from the `Target` column.
- **RDML (.rdml)**: Real-time PCR Data Markup Language (XML/ZIP format). Target comes from each reaction's `<tar>` id.

Data may start after cycle 1. The original cycle numbers are kept.

## Outputs

Cell 11 generates the final report, `[Data_Name]--qPyCR_Analysis_Outputs--[Date/time].csv`, with these columns in order:

| Column | Meaning |
| --- | --- |
| `Sample` | Sample or well name |
| `Target` | Target name, or `unknown` |
| `Amplification_Status` | `Amplified` or `Undetermined` |
| `Max_KD_Ratio` | Reaction performance (max/KD) |
| `Cq` | Quantification cycle |
| `Seed` | Optimized starting template from the global fit |

Samples with low signal-to-noise or no usable exponential window are labeled `Undetermined`, and their Max_KD_Ratio, Cq, and Seed are `N/A`. Max and KD themselves are not part of the final report.

Review outputs are saved in `outputs/`:

- `-e` (evaluation) saves the zoomed Cell 8 Cq check plot, the Cell 10 global fitting plot, and the final adjusted data.
- `-d` (debug) also saves the full Cell 8 Cq plot and the other intermediate files and plots.

When the input includes Target names, the multi-sample plots in Cells 2, 3, 6, 7, 8, and 10 are colored by Target, with one legend entry per Target. CSV input keeps per-sample colors.

## Folder Structure

```
qPyCR/
├── notebooks/      # Jupyter notebooks (run these)
├── cells/          # Individual cell scripts (for inspection/modification)
├── qpycr/          # Python package and command-line interface (runs cells/)
├── examples/       # Example datasets
├── images/         # Images for Readme
├── pyproject.toml  # Package configuration
└── requirements.txt
```



## Scientific Background

This software implements and extends the use of the recursive PCR model described in:

> Carr AC, Moore SD (2012) Robust quantification of polymerase chain reactions using global fitting.  
> PLoS ONE 7(5): e37640. [https://doi.org/10.1371/journal.pone.0037640](https://doi.org/10.1371/journal.pone.0037640)

It also generates the max/KD ratio for reaction performance evaluation described in:

> Moore SD (2025) Thermal-bias PCR: generation of amplicon libraries without degenerate primer interference.
> Peer J. Oct 24:13:e20241. [https://doi.org/10.7717/peerj.20241](https://doi.org/10.7717/peerj.20241)



## Citation

If you use this software, please cite:

> Moore SD (2026) qPyCR: A qPCR Data Analyzer for Template Quantification and the Detection of Performance Outliers.
> bioRxiv. [https://www.biorxiv.org/content/10.64898/2026.10.08.757329v1](https://www.biorxiv.org/content/10.64898/2026.10.08.757329v1)

You may also cite this repository:

- qPyCR (repository): [https://github.com/sdmoore-labs/qpycr](https://github.com/sdmoore-labs/qpycr)

## License

MIT (see `LICENSE`).