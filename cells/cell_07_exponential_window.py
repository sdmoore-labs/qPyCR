#==================  Cq and GF Combined - Cell-7  ======================
# Cell-7: Identify steepest exponential phase with sliding window for Cq analysis
# Prototype (Colab-pasteable): type-aware baseline-end search start; v1.4 top-2 R² then
# max-slope selection; no 0.15 / MIN_REAL_AMPLIFICATION_SLOPE gate.
"""
Purpose:
- Identify the exponential phase in the log-transformed refined fluorescence data (df_log_refined) for each column:
  - Search-start rule (from Cell-3 background_params adjustment_type):
    * window_tilt / window_shift (linear baseline window): earliest start_cycle = window_end_cycle
      (INCLUDE_BASELINE_END_CYCLE: first window may include that last baseline cycle).
    * exponential / linear_tilt / linear_shift / none: unconstrained — start at DEFAULT_SEARCH_START_CYCLE
      (do NOT treat max(cycles) as a fake baseline end).
  - Fit linear regressions on log-transformed data (df_log_refined) for each sliding window from that start.
- Candidate filters (all required):
  - Strictly increasing refined fluorescence over the 4-cycle window (df_fine_tuned).
  - min_slope < slope <= max_slope (default 0.04–0.4).
- Window selection (v1.4): among remaining candidates, sort by R² descending, take top 2,
  pick the higher slope of those two. Fewer than 2 valid windows → no window / flag (same as v1.4).
- Samples already flagged in Cell 3 (SNR-based detection) are skipped.
- Samples with a selected valid window stay amplified for Cq/seed (amplification_flags[col] = True).
  Do NOT re-flag on low slope / efficiency (former MIN_REAL_AMPLIFICATION_SLOPE / 0.15 gate removed).
- For samples with no identifiable exponential phase (<2 candidates after filters),
  store "No exponential phase identified for sample N" and set amplification_flags False.
- Preview selected window details (start cycle, slope, intercept, R², efficiency = 10^slope − 1).
- Plot the log-transformed data with the selected window's regression overlaid as a dashed red line.
- Generate detailed reports and save files in Debug mode.

Inputs:
- df_fine_tuned: DataFrame with refined fluorescence data (from Cell-5).
- df_log_refined: DataFrame with log10-transformed refined fluorescence data (from Cell-6).
- columns_to_fit: List of column names to process (from Cell-2).
- color_by_target / sample_plot_styles: Optional Target plot colors (from Cell-2); falls back to per-sample colors.
- amplification_flags: Dictionary from Cell-3 (SNR-based detection), may already have flagged samples.
- background_params: Dictionary from Cell-3 with per-sample baseline info. For window_tilt/window_shift,
  window_end_cycle constrains the earliest exponential-window start; other adjustment types do not.
- file_path: String, path to the qPCR data file (from Cell-1).
- debug_flag / debug_display_flag / eval_flag / output_dir: from Cell-1.

Outputs:
- steepest_windows: Dictionary mapping each column to its selected window's details
  (start_cycle, slope, intercept, r_squared) or a string message for non-window samples.
- amplification_flags: Dictionary mapping each column to True (valid window / still process)
  or False (Cell-3 SNR flag or no exponential phase). Slope below former 0.15 no longer forces False.
- (Optional, Debug): Saved window details (CSV). Plot saved/displayed in Debug.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import linregress
import os
import datetime

# Verify inputs from previous cells
try:
    df_fine_tuned, df_log_refined, columns_to_fit
except NameError:
    raise NameError("Required variables (df_fine_tuned, df_log_refined, columns_to_fit) not defined. Please run Cell-1, Cell-2, Cell-3, Cell-5, and Cell-6 first.")

try:
    file_path, debug_flag, debug_display_flag, eval_flag, output_dir
except NameError:
    raise NameError("file_path, debug_flag, debug_display_flag, eval_flag, or output_dir not defined. Please run Cell-1 first.")

# Evaluation/debug flags (Cell-1)
try:
    eval_flag
except NameError:
    eval_flag = False

try:
    debug_flag
except NameError:
    debug_flag = False

try:
    debug_display_flag
except NameError:
    debug_display_flag = False

# Check for amplification_flags from Cell-3 (SNR-based detection)
try:
    amplification_flags
    print(f"Using amplification flags from Cell-3 (SNR-based detection)")
    pre_flagged = [col for col, flag in amplification_flags.items() if not flag]
    if pre_flagged:
        print(f"  Already flagged (no substantial amplification): {', '.join(pre_flagged)}")
except NameError:
    amplification_flags = {}
    print("Note: No amplification_flags from Cell-3. Will create fresh flags.")

# Baseline window ends from Cell-3 (preferred: window_end_cycle from window_tilt proto)
try:
    background_params
    print("Using background_params from Cell-3 for exponential-window search start.")
except NameError:
    background_params = {}
    print("Note: No background_params from Cell-3. Will fall back to DEFAULT_SEARCH_START_CYCLE.")

# Initialize outputs
steepest_windows = {}

# Parameters
window_size = 4  # Size of the sliding window (empirically optimal: 3 points too noisy, longer windows unrealistic)
min_slope = 0.04  # Minimum slope to avoid flat regions (~1.1-fold amplification per cycle)
max_slope = 0.4  # Maximum slope to allow room for higher efficiencies (~2.5-fold amplification per cycle)
# Linear baseline-window types: only these constrain the exponential-window search start.
LINEAR_BASELINE_WINDOW_TYPES = frozenset({'window_tilt', 'window_shift'})
# When True (and type is linear baseline window): earliest start_cycle = window_end_cycle
# (first window may include that last baseline cycle). When False: start at window_end_cycle + 1.
INCLUDE_BASELINE_END_CYCLE = True
# Unconstrained / non-window-baseline start (legacy stock Cell-7: cycle 2).
DEFAULT_SEARCH_START_CYCLE = 2
# Require strictly increasing refined fluorescence over each candidate 4-cycle window.
REQUIRE_STRICTLY_INCREASING = True
num_cycles = len(df_log_refined)


def _adjustment_type(col, params):
    p = params.get(col) if isinstance(params, dict) else None
    if not isinstance(p, dict):
        return None
    return p.get('adjustment_type')


def _linear_window_end_cycle(col, params):
    """
    1-based last cycle of a linear baseline window, or None if this sample is not
    window_tilt/window_shift or has no window_end_cycle.

    Does NOT fall back to max(cycles) — that incorrectly constrained expo/linear_tilt samples.
    """
    p = params.get(col) if isinstance(params, dict) else None
    if not isinstance(p, dict):
        return None
    adj = p.get('adjustment_type')
    if adj not in LINEAR_BASELINE_WINDOW_TYPES:
        return None
    if p.get('window_end_cycle') is None:
        return None
    try:
        return int(p['window_end_cycle'])
    except (TypeError, ValueError):
        return None


def _search_start_cycle(col, params):
    """
    1-based earliest start_cycle for the sliding 4-cycle search.

    Only window_tilt / window_shift constrain via window_end_cycle (+ INCLUDE_BASELINE_END_CYCLE).
    exponential / linear_tilt / linear_shift / none → DEFAULT_SEARCH_START_CYCLE (unconstrained).
    """
    adj = _adjustment_type(col, params) or 'none'
    bl_end = _linear_window_end_cycle(col, params)
    if bl_end is not None:
        start = bl_end if INCLUDE_BASELINE_END_CYCLE else bl_end + 1
        note = f"type={adj}, baseline_end={bl_end}, search_start={start} (constrained)"
    else:
        start = DEFAULT_SEARCH_START_CYCLE
        note = f"type={adj}, search_start={start} (unconstrained)"
    # Clamp: need room for window_size cycles (1-based inclusive)
    max_start = num_cycles - window_size + 1
    if max_start < 1:
        return None, note + " (run too short for window)"
    start = max(1, min(int(start), max_start))
    return start, note


print("\nIdentifying exponential phase windows for Cq analysis...")
print(
    f"Parameters: window_size={window_size}, min_slope={min_slope}, max_slope={max_slope}, "
    f"INCLUDE_BASELINE_END_CYCLE={INCLUDE_BASELINE_END_CYCLE}, "
    f"REQUIRE_STRICTLY_INCREASING={REQUIRE_STRICTLY_INCREASING}, "
    f"DEFAULT_SEARCH_START_CYCLE={DEFAULT_SEARCH_START_CYCLE}, "
    f"LINEAR_BASELINE_WINDOW_TYPES={sorted(LINEAR_BASELINE_WINDOW_TYPES)}"
)
print("Selection: v1.4 — top 2 by R², then highest slope (need ≥2 candidates).")
print("Note: No MIN_REAL_AMPLIFICATION_SLOPE gate — selected windows stay amplified for Cq/seed.")
print(
    "Search start: constrain only for window_tilt/window_shift (at window_end); "
    "exponential/linear_tilt/linear_shift/none use DEFAULT_SEARCH_START_CYCLE."
)

# Step 1: Find the best window for each sample
for col in columns_to_fit:
    # Skip samples already flagged by Cell-3 (SNR-based detection)
    if col in amplification_flags and not amplification_flags[col]:
        steepest_windows[col] = f"Skipped (flagged in Cell-3: no substantial amplification)"
        print(f"⏭️  {col}: Skipped (already flagged in Cell-3)")
        continue
    log_data = df_log_refined[col].to_numpy()
    refined_data = df_fine_tuned[col].to_numpy()
    window_fits = []

    search_start_1based, start_note = _search_start_cycle(col, background_params)
    if search_start_1based is None:
        steepest_windows[col] = f"No exponential phase identified for sample {col}"
        amplification_flags[col] = False
        print(f"Warning: {steepest_windows[col]} ({start_note})")
        continue

    # 0-based index of earliest window start (first window includes cycle search_start_1based)
    start_idx = search_start_1based - 1

    # Step 2: Slide the window from baseline-end start and fit regressions
    for start in range(start_idx, num_cycles - window_size + 1):
        window_cycles = np.arange(start + 1, start + window_size + 1)  # 1-based cycles
        window_log_data = log_data[start:start + window_size]
        window_refined = refined_data[start:start + window_size]

        # Skip if window has NaN or insufficient data
        if (len(window_log_data) != window_size or
            np.any(np.isnan(window_log_data)) or
            np.any(np.isnan(window_refined))):
            continue

        # Strictly increasing refined fluorescence over the 4-cycle window
        if REQUIRE_STRICTLY_INCREASING and not np.all(np.diff(window_refined) > 0):
            continue

        # Fit linear regression on log-transformed data
        slope, intercept, r_value, _, _ = linregress(window_cycles, window_log_data)
        r_squared = r_value ** 2

        # Store fit details if slope is within the boundaries
        if min_slope < slope <= max_slope:
            window_fits.append({
                'start_cycle': start + 1,
                'slope': slope,
                'intercept': intercept,
                'r_squared': r_squared
            })

    # Step 3: v1.4 selection — top 2 by R², then highest slope (need ≥2 candidates)
    if len(window_fits) < 2:
        print(f"Warning: Fewer than 2 valid windows for {col} ({start_note}). Skipping.")
        steepest_windows[col] = f"No exponential phase identified for sample {col}"
        amplification_flags[col] = False  # Flag for skipping in subsequent cells
        continue

    window_fits.sort(key=lambda x: x['r_squared'], reverse=True)
    top_two = window_fits[:2]
    best_fit = max(top_two, key=lambda x: x['slope'])
    efficiency = 10 ** best_fit['slope'] - 1
    print(
        f"✓  {col}: start={best_fit['start_cycle']}, slope={best_fit['slope']:.4f}, "
        f"R²={best_fit['r_squared']:.4f}, efficiency={efficiency:.4f} "
        f"[top-2 R² then max slope; {start_note}]"
    )

    # Valid window selected — keep for Cq/seed (do not gate on slope < 0.15)
    steepest_windows[col] = best_fit
    amplification_flags[col] = True

# Step 4: Preview the selected window details (only samples that passed Cell-3 / have a window)
valid_columns = [col for col in columns_to_fit if amplification_flags.get(col, True)]
if steepest_windows and valid_columns:
    print("\nSelected Window Details (v1.4 top-2 R² then max slope; type-aware search start):")
    report_data = {
        'Sample': [],
        'Adj_Type': [],
        'Baseline_End': [],
        'Start_Cycle': [],
        'Slope': [],
        'Intercept': [],
        'R_Squared': [],
        'Efficiency': []  # 10^slope - 1
    }
    for col in valid_columns:
        info = steepest_windows.get(col)
        if info is None or isinstance(info, str):  # Handle no-phase case
            continue
        efficiency = 10 ** info['slope'] - 1
        adj = _adjustment_type(col, background_params) or ''
        bl_end = _linear_window_end_cycle(col, background_params)
        report_data['Sample'].append(col)
        report_data['Adj_Type'].append(adj)
        report_data['Baseline_End'].append(bl_end if bl_end is not None else '')
        report_data['Start_Cycle'].append(info['start_cycle'])
        report_data['Slope'].append(f"{info['slope']:.4f}")
        report_data['Intercept'].append(f"{info['intercept']:.4f}")
        report_data['R_Squared'].append(f"{info['r_squared']:.4f}")
        report_data['Efficiency'].append(f"{efficiency:.4f}")

    report_df = pd.DataFrame(report_data)
    pd.set_option('display.float_format', '{:.4f}'.format)
    if not report_df.empty:
        print(report_df.to_string(index=False))
    else:
        print("No valid exponential windows for samples that passed Cell-3.")
else:
    print("No steepest windows or phase identification for any samples.")

    # Debug output: Save window details as CSV
if debug_flag and steepest_windows and valid_columns and not report_df.empty:
    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    input_base_name = os.path.basename(file_path).replace('.csv', '')
    csv_path = os.path.join(output_dir, f'steepest_windows--{input_base_name}--{timestamp}.csv')
    report_df.to_csv(csv_path, index=False)
    print(f"Saved (Debug) steepest window details to {csv_path}")

# Step 5: Plot log-transformed data with selected window regression overlaid
def plot_exponential_windows(df_log, columns, steepest_windows, window_size, debug_flag=False, debug_display_flag=False, output_dir="outputs", file_path=""):
    """Plot log-transformed data with selected exponential windows overlaid"""
    if not debug_display_flag and not debug_flag:
        print("Debug output disabled. Skipping plot generation.")
        return
        
    cycles = np.arange(1, len(df_log) + 1)
    fig, ax = plt.subplots(figsize=(12, 8))
    check = globals().get('use_target_colors')
    by_target = bool(callable(check) and check(columns))
    window_drawn = False
    colors = plt.cm.tab10(np.linspace(0, 1, len(columns)))
    
    for idx, col in enumerate(columns):
        log_data = df_log[col].values
        if by_target:
            ax.plot(cycles, log_data, linestyle='-', **target_curve_kwargs(col))
        else:
            ax.plot(cycles, log_data, label=f'{col}', marker='o', linestyle='-', color=colors[idx])

        if isinstance(steepest_windows[col], dict):
            start = steepest_windows[col]['start_cycle'] - 1  # Convert to 0-based index
            window_cycles = np.arange(start + 1, start + window_size + 1)
            window_data = log_data[start:start + window_size]
            if len(window_cycles) == window_size and not np.all(np.isnan(window_data)):
                regression_line = steepest_windows[col]['slope'] * window_cycles + steepest_windows[col]['intercept']
                ax.plot(window_cycles, regression_line, 
                        label=f'{col} Best Window (R²={steepest_windows[col]["r_squared"]:.4f})', 
                        linestyle='--', color='red', linewidth=2)
                window_drawn = True

    ax.axhline(y=0, color='gray', linestyle='--', linewidth=0.5)
    ax.set_xlabel('Cycle')
    ax.set_ylabel('Log10(Fluorescence)')
    ax.set_title(f'Log10-Transformed Refined Data with Best {window_size}-Cycle Exponential Windows')
    ax.grid(True)

    # Place legend outside without squishing the plot area
    if by_target:
        shared = [Line2D([0], [0], linestyle='--', color='red', linewidth=2, label='Best Window')] if window_drawn else []
        target_legend(ax, columns, shared=shared)
    else:
        ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left')
    fig.subplots_adjust(right=0.75)

    # Debug output: Save the plot
    if debug_flag:
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        input_base_name = os.path.basename(file_path).replace('.csv', '')
        plot_path = os.path.join(output_dir, f'log_with_best_window--{input_base_name}--{timestamp}.png')
        plt.savefig(plot_path, bbox_inches='tight')
        print(f"Saved (Debug) plot to {plot_path}")

    if debug_display_flag:
        plt.show()
        print("Plot displayed successfully.")
    else:
        plt.close()

# Plot the exponential windows (only samples that passed Cell-3 / have a window)
valid_columns = [col for col in columns_to_fit if amplification_flags.get(col, True)]
if valid_columns:
    plot_exponential_windows(df_log_refined, valid_columns, steepest_windows, window_size, debug_flag, debug_display_flag, output_dir, file_path)
else:
    print("No columns to plot (all samples flagged in Cell-3).")

# Summary of amplification flags
valid_samples = [col for col, flag in amplification_flags.items() if flag]
invalid_samples = [col for col, flag in amplification_flags.items() if not flag]
print(f"\n=== Amplification Summary (After Cell-7) ===")
print(f"Samples with selected exponential window (process for Cq/seed): {len(valid_samples)} ({', '.join(valid_samples) if valid_samples else 'None'})")
print(f"Samples flagged (Cell-3 SNR or no exponential phase): {len(invalid_samples)} ({', '.join(invalid_samples) if invalid_samples else 'None'})")
if invalid_samples:
    print(f"⚠️  Flagged samples will be excluded from threshold calculation and Cq determination in subsequent cells.")

# Outputs: steepest_windows, amplification_flags
