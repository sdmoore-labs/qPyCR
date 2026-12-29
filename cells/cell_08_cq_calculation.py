#==================  Cq and GF Combined - Cell-8  ======================
# Cell-8: Calculate threshold and compute Cq values
"""
Purpose:
- Calculate the threshold as the median of the log fluorescence values at the midpoint of each sample's steepest window's regression line.
- Compute Cq values for each sample using the regression line method:
  Cq is where the 4-point best-fit regression line from Cell-7 crosses the threshold in log space.
- Skip Cq calculation for samples with no exponential phase or no substantial amplification.
- Preview the Cq values in a table.
- Plot the log-transformed data with the threshold and steepest windows' regression lines overlaid.
- Generate detailed reports in Debug/Evaluation mode.
- Export Cq values to a separate CSV file in Debug mode only (comprehensive output is in Cell 11).

Plot prototype (local Colab drop-in):
- Cq math unchanged: threshold = median of window-line values at window midpoints (log10);
  cq = (threshold_log - intercept) / slope.
- Drawing: solid thick best-window fit + thin dashed extension to threshold + crossing marker
  (sample-colored, not all red). Integer cycle ticks only; no measured cycles excluded.
- Eval mode alone (eval_flag, no debug): save only a standalone *zoomed* figure around the
  threshold / Cq crossings (quick check that each Cq matches the fitted line × threshold).
- Debug mode (debug_flag): save *both* figures — full (all cycles) and zoomed.
- Plotting runs only when debug_flag or eval_flag (v1.4.0 gating).
  PNGs are saved in debug/eval; inline display only when debug_display_flag is on.

Inputs:
- df_fine_tuned: DataFrame with refined fluorescence data (from Cell-5).
- df_log_refined: DataFrame with log10-transformed refined fluorescence data (from Cell-6).
- columns_to_fit: List of column names to process (from Cell-2).
- color_by_target / sample_plot_styles: Optional Target plot colors (from Cell-2); falls back to per-sample colors.
- steepest_windows: Dictionary with steepest window details per column (from Cell-7).
- amplification_flags: Dictionary indicating if each sample showed substantial amplification (from Cell-3/Cell-7).
- file_path: String, path to the qPCR data file (from Cell-1).
- debug_flag: True or False, indicating Debug mode (from Cell-1).
- debug_display_flag: True or False, indicating Debug plot display (from Cell-1).
- eval_flag: True or False, indicating Evaluation mode (from Cell-1).
- output_dir: String, path to output directory (from Cell-1).

Outputs:
- threshold_log: The median log fluorescence threshold (None if no sample has a usable window).
- threshold_linear: The threshold in linear scale (for reference; None if no sample has a usable window).
- cq_values: Dictionary mapping each column to its Cq value (regression line crossing point).
- (Optional, Debug): CSV file 'cq_values_[input_base_name]_[timestamp].csv' and saved plot (PNG). Plot displays only in Debug.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import datetime
import os

# Verify inputs from Cell-5
try:
    df_fine_tuned, columns_to_fit
except NameError:
    raise NameError("Required variables (df_fine_tuned, columns_to_fit) not defined. Please run Cell-5 first.")

# Verify inputs from Cell-6
try:
    df_log_refined
except NameError:
    raise NameError("Required variable (df_log_refined) not defined. Please run Cell-6 first.")

# Verify inputs from Cell-7
try:
    steepest_windows
except NameError:
    raise NameError("Required variable (steepest_windows) not defined. Please run Cell-7 first.")

try:
    amplification_flags
except NameError:
    raise NameError("Required variable (amplification_flags) not defined. Please run Cell-7 first.")

# Verify inputs from Cell-1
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

# Initialize outputs
threshold_log = None
threshold_linear = None
cq_values = {}

# Parameters
window_size = 4  # Matches Cell-7's window_size
num_cycles = len(df_fine_tuned)

print("Calculating Cq values...")

# Step 1: Calculate threshold as the median of regression line values at midpoint of steepest windows
# IMPORTANT: Only include samples with substantial amplification (amplification_flags[col] == True)
# The threshold Y-value is calculated at the TRUE midpoint of the best-fit window.
# For a 4-cycle window starting at cycle 11 (cycles 11,12,13,14), midpoint = 12.5
midpoint_log_values = []
for col in columns_to_fit:
    if col not in steepest_windows or isinstance(steepest_windows[col], str):  # Skip samples flagged as having no exponential phase
        continue
    # Skip samples flagged as having no substantial amplification
    if not amplification_flags.get(col, True):
        print(f"Excluding {col} from threshold calculation (no substantial amplification)")
        continue
    start_cycle = steepest_windows[col]['start_cycle']  # 1-based cycle number
    slope = steepest_windows[col]['slope']
    intercept = steepest_windows[col]['intercept']
    # True midpoint: for window [11,12,13,14], midpoint = 11 + (4-1)/2 = 12.5
    midpoint_cycle = start_cycle + (window_size - 1) / 2
    midpoint_log = slope * midpoint_cycle + intercept  # Y-value at midpoint using regression line
    midpoint_log_values.append(midpoint_log)

if midpoint_log_values:
    threshold_log = np.median(midpoint_log_values)
    threshold_linear = 10 ** threshold_log
    print(f"Chosen threshold: Log10 = {threshold_log:.4f}, Linear = {threshold_linear:.4f}")
else:
    # No sample has a usable window: continue without a threshold so every
    # sample is still reported (as Undetermined) in Cell-11.
    print("No valid midpoints found for threshold calculation. Skipping Cq calculation.")

# Step 2: Calculate Cq using regression line crossing point
# Cq is where the 4-point best-fit line crosses the threshold in log space
for col in columns_to_fit:
    if col not in steepest_windows or isinstance(steepest_windows[col], str):  # Skip non-exponential-phase samples
        print(f"Skipping Cq calculation for {col}: No exponential phase identified.")
        continue
    # Skip samples flagged as having no substantial amplification
    if not amplification_flags.get(col, True):
        print(f"Skipping Cq calculation for {col}: No substantial amplification.")
        continue
    slope = steepest_windows[col]['slope']
    intercept = steepest_windows[col]['intercept']
    if slope == 0:
        print(f"Warning: Slope for {col} is zero. Skipping Cq calculation.")
        continue
    # Cq = cycle where regression line crosses threshold
    # Allow extrapolation beyond observed cycle range (may occur for late amplifying samples)
    cq = (threshold_log - intercept) / slope
    cq_values[col] = cq

# Step 3: Preview Cq values (only samples that passed Cell-3)
valid_columns = [col for col in columns_to_fit if amplification_flags.get(col, True)]
if cq_values and valid_columns:
    print("\nCq Values for Each Sample:")
    report_data = {
        'Sample': [],
        'Cq': []
    }
    for col in valid_columns:
        cq_val = cq_values.get(col, "N/A")
        report_data['Sample'].append(col)
        report_data['Cq'].append(f"{cq_val:.4f}" if isinstance(cq_val, (int, float)) else cq_val)
    report_df = pd.DataFrame(report_data)
    print(report_df.to_string(index=False))
else:
    print("No Cq values calculated for any samples.")

# Step 4: Export Cq values to CSV (Debug only)
if debug_flag and cq_values and valid_columns and not report_df.empty:
    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    input_base_name = os.path.basename(file_path).replace('.csv', '')
    csv_filename = f"cq_values--{input_base_name}--{timestamp}.csv"
    csv_path = os.path.join(output_dir, csv_filename)
    with open(csv_path, 'w') as f:
        f.write(f"# Results from input file: {file_path}\n")
        f.write(f"# Generated on: {timestamp}\n")
        f.write(f"# Threshold (Log10): {threshold_log:.4f}\n")
        f.write(f"# Threshold (Linear): {threshold_linear:.4f}\n")
        f.write(f"# Cq Method: Regression line crossing point\n")
        report_df.to_csv(f, index=False)
    print(f"Saved (Debug/Evaluation) Cq values to {csv_path}")


# ---------------------------------------------------------------------------
# Plot helpers: Cq = best-window regression × threshold (not raw-data crossing)
# ---------------------------------------------------------------------------
# Full-view (debug) Y-axis — crop only; does not remove any plotted/analysis data.
FULL_PLOT_Y_FLOOR = -1.0          # log10: bottom of full-view axis
FULL_PLOT_Y_HEADROOM = 0.5        # log10: pad above the highest plotted value
# Zoomed (eval) Y padding: ~one cycle of rise (median |window slope|) × this factor
ZOOM_Y_PAD_CYCLES = 1.1
# Cq crossing markers (distinct from experimental data points)
CQ_MARKER = 'D'                   # diamond (data uses circles)
CQ_MARKER_SIZE = 55               # scatter s= (area); larger than data markers
CQ_MARKER_EDGECOLOR = 'black'
CQ_MARKER_EDGEWIDTH = 2.25        # thick outline ring so fill ≠ “just another data point”
CQ_MARKER_ZORDER = 6
# Zoom vertical Cq drop lines (dotted, threshold → ylim bottom / X-axis)
DROP_LINE_WIDTH = 2.25            # thicker than data curves for white-bg / pastel visibility
DROP_LINE_ALPHA = 1.0
DROP_LINE_DARKEN = 0.55           # multiply RGB toward black (0=black, 1=unchanged)

def _darken_color(color, factor=DROP_LINE_DARKEN):
    """Darken an RGBA/RGB matplotlib color for stronger contrast on white."""
    rgba = to_rgba(color)
    return (rgba[0] * factor, rgba[1] * factor, rgba[2] * factor, rgba[3])

def _sample_colors(n):
    """Readable distinct colors for many samples (cycles tab20 / tab10)."""
    if n <= 10:
        cmap = plt.cm.tab10
        return [cmap(i / max(n - 1, 1)) for i in range(n)] if n > 1 else [cmap(0)]
    if n <= 20:
        cmap = plt.cm.tab20
        return [cmap(i / max(n - 1, 1)) for i in range(n)]
    cmap = plt.cm.nipy_spectral
    return [cmap(0.05 + 0.9 * i / (n - 1)) for i in range(n)]


def _integer_cycle_ticks(ax, x_min, x_max):
    """Force integer cycle ticks only (never fractional)."""
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, min_n_ticks=2))
    lo = int(np.floor(x_min))
    hi = int(np.ceil(x_max))
    if hi < lo:
        hi = lo
    span = max(hi - lo, 1)
    step = 1 if span <= 40 else (2 if span <= 80 else 5)
    ticks = list(range(lo, hi + 1, step))
    if ticks[-1] != hi:
        ticks.append(hi)
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) for t in ticks])


def _window_span(start_cycle, window_size):
    return float(start_cycle), float(start_cycle + window_size - 1)


def _draw_regression_overlays(ax, column, color, start_cycle, slope, intercept,
                              threshold_log, cq, window_size):
    """
    Solid thick window fit + thin dashed extension to the threshold crossing + marker.
    No Cq text labels (they overlap on multi-sample plates).
    Returns (cq_x, cq_y) if a crossing was drawn, else None.
    """
    win_lo, win_hi = _window_span(start_cycle, window_size)
    win_x = np.linspace(win_lo, win_hi, 50)
    win_y = slope * win_x + intercept
    ax.plot(win_x, win_y, color=color, linestyle='-', linewidth=2.8, solid_capstyle='round', zorder=4)

    if not isinstance(cq, (int, float, np.floating)) or slope == 0:
        return None

    cq_x = float(cq)
    cq_y = float(threshold_log)

    # Extrapolate only the segments outside the measured window toward the Cq crossing
    ext_segments = []
    if cq_x > win_hi:
        ext_segments.append((win_hi, cq_x))
    elif cq_x < win_lo:
        ext_segments.append((cq_x, win_lo))

    for x0, x1 in ext_segments:
        xs = np.linspace(x0, x1, 40)
        ys = slope * xs + intercept
        ax.plot(xs, ys, color=color, linestyle='--', linewidth=1.2, zorder=3)

    ax.scatter(
        [cq_x],
        [cq_y],
        s=CQ_MARKER_SIZE,
        marker=CQ_MARKER,
        color=color,
        edgecolors=CQ_MARKER_EDGECOLOR,
        linewidths=CQ_MARKER_EDGEWIDTH,
        zorder=CQ_MARKER_ZORDER,
    )
    return cq_x, cq_y


def _zoom_y_limits(columns, steepest_windows, window_size, threshold_log, cq_values_local):
    """
    Y span from window regression 4-cycle segments + threshold, plus
    ZOOM_Y_PAD_CYCLES × median(|slope|) padding above and below.
    """
    y_pts = [float(threshold_log)]
    abs_slopes = []
    for column in columns:
        info = steepest_windows.get(column)
        if not isinstance(info, dict):
            continue
        slope = float(info['slope'])
        intercept = float(info['intercept'])
        abs_slopes.append(abs(slope))
        win_lo, win_hi = _window_span(info['start_cycle'], window_size)
        y_pts.append(slope * win_lo + intercept)
        y_pts.append(slope * win_hi + intercept)
        cq = None if cq_values_local is None else cq_values_local.get(column)
        if isinstance(cq, (int, float, np.floating)):
            y_pts.append(float(threshold_log))  # crossing sits on threshold
    y_lo = float(np.min(y_pts))
    y_hi = float(np.max(y_pts))
    med_slope = float(np.median(abs_slopes)) if abs_slopes else 0.2
    pad = ZOOM_Y_PAD_CYCLES * med_slope
    return y_lo - pad, y_hi + pad


def _plot_one_panel(ax, df_fine_tuned, df_log_refined, columns, threshold_log,
                    steepest_windows, num_cycles, window_size, colors,
                    zoom=False, cq_values_local=None, by_target=False):
    cycles_full = np.arange(1, num_cycles + 1)
    y_vals = []
    cq_marks = []  # (cq_x, color)

    for idx, column in enumerate(columns):
        color = colors[idx]
        adjusted_data = df_fine_tuned[column].iloc[:num_cycles].to_numpy()
        log_data = df_log_refined[column].iloc[:num_cycles].to_numpy()
        positive_mask = adjusted_data > 0
        # Keep every measured cycle with positive fluorescence (no cycle dropping)
        cycles_positive = cycles_full[positive_mask]
        log_positive = log_data[positive_mask]

        if len(cycles_positive) > 0:
            curve_kwargs = target_curve_kwargs(column, alpha=0.9) if by_target else dict(marker='o', color=color, alpha=0.9)
            ax.plot(
                cycles_positive,
                log_positive,
                label=column,
                markersize=3.5 if len(columns) > 10 else 5,
                linestyle='-',
                linewidth=1.0,
                zorder=2,
                **curve_kwargs,
            )
            y_vals.extend(log_positive.tolist())
        else:
            print(f"Warning: No positive fluorescence values for {column}. Skipping plot.")

        if column in steepest_windows and not isinstance(steepest_windows[column], str):
            start_cycle = steepest_windows[column]['start_cycle']
            slope = steepest_windows[column]['slope']
            intercept = steepest_windows[column]['intercept']
            cq = None if cq_values_local is None else cq_values_local.get(column)
            result = _draw_regression_overlays(
                ax, column, color, start_cycle, slope, intercept,
                threshold_log, cq, window_size,
            )
            if result is not None:
                cq_marks.append((result[0], color))
                y_vals.append(result[1])

    ax.axhline(
        y=threshold_log,
        color='black',
        linestyle='--',
        linewidth=2.0,
        label=f'Threshold (Log10 = {threshold_log:.2f})',
        zorder=1,
    )

    ax.set_xlabel('Cycle')
    ax.set_ylabel('Log10(Fluorescence)')
    ax.grid(True, alpha=0.35)

    if y_vals:
        y_min, y_max = float(np.min(y_vals)), float(np.max(y_vals))
    else:
        y_min, y_max = threshold_log - 0.5, threshold_log + 0.5

    if zoom:
        # Y: window-line extents + threshold, padded by ~1.1 cycles of median |slope|
        z_lo, z_hi = _zoom_y_limits(
            columns, steepest_windows, window_size, threshold_log, cq_values_local
        )
        ax.set_ylim(z_lo, z_hi)

        # X: windows + Cq crossings
        cq_xs = [c for c, _ in cq_marks]
        if cq_xs:
            x0, x1 = min(cq_xs), max(cq_xs)
            pad_x = max(2.0, 0.25 * (x1 - x0 + 1))
            x_lo, x_hi = x0 - pad_x, x1 + pad_x
        else:
            x_lo, x_hi = 1, num_cycles
        for column in columns:
            if column in steepest_windows and not isinstance(steepest_windows[column], str):
                w0, w1 = _window_span(steepest_windows[column]['start_cycle'], window_size)
                x_lo = min(x_lo, w0 - 1)
                x_hi = max(x_hi, w1 + 1)
        ax.set_xlim(max(1, x_lo), min(num_cycles + 0.5, x_hi))
        ax.set_title('Zoom: threshold / Cq crossings (eval)')

        # Vertical drops from each Cq crossing down to the X-axis (ylim bottom)
        y_bottom = ax.get_ylim()[0]
        for cq_x, color in cq_marks:
            drop_color = _darken_color(color, DROP_LINE_DARKEN)
            ax.plot(
                [cq_x, cq_x],
                [threshold_log, y_bottom],
                color=drop_color,
                linestyle=':',
                linewidth=DROP_LINE_WIDTH,
                alpha=DROP_LINE_ALPHA,
                zorder=2,
            )
            ax.plot(
                [cq_x],
                [y_bottom],
                marker='|',
                markersize=10,
                markeredgewidth=DROP_LINE_WIDTH,
                color=drop_color,
                alpha=DROP_LINE_ALPHA,
                zorder=5,
            )
    else:
        ax.set_xlim(1, num_cycles)
        # Crop axis only (data still plotted); very-negative points may fall below the floor
        ax.set_ylim(FULL_PLOT_Y_FLOOR, y_max + FULL_PLOT_Y_HEADROOM)
        ax.set_title('Full view — Cq = regression × threshold (debug)')

    _integer_cycle_ticks(ax, *ax.get_xlim())
    return [c for c, _ in cq_marks]


def _compact_legend(ax, n_samples, zoom=False, target_columns=None):
    """Sample curves + a few style proxies; avoid one legend entry per window line."""
    handles, labels = ax.get_legend_handles_labels()
    if target_columns is not None:
        # One entry per Target, then the threshold line
        threshold = [(h, lab) for h, lab in zip(handles, labels) if lab.startswith('Threshold (Log10')]
        target_handles = target_legend_handles(target_columns)
        handles = target_handles + [h for h, _ in threshold]
        labels = [h.get_label() for h in target_handles] + [lab for _, lab in threshold]
        n_samples = len(target_handles)
    seen = set()
    compact_h, compact_l = [], []
    for h, lab in zip(handles, labels):
        if lab in seen:
            continue
        seen.add(lab)
        compact_h.append(h)
        compact_l.append(lab)

    proxies = [
        Line2D([0], [0], color='0.35', lw=2.8, linestyle='-', label='Best-window fit'),
        Line2D([0], [0], color='0.35', lw=1.2, linestyle='--', label='Fit extended to threshold'),
        Line2D(
            [0], [0],
            marker=CQ_MARKER,
            color='0.35',
            markeredgecolor=CQ_MARKER_EDGECOLOR,
            markeredgewidth=CQ_MARKER_EDGEWIDTH,
            linestyle='None',
            markersize=8,
            label='Cq (line × threshold)',
        ),
    ]
    if zoom:
        proxies.append(
            Line2D([0], [0], color='0.25', lw=DROP_LINE_WIDTH, linestyle=':', label='Cq drop to X-axis')
        )
    for p in proxies:
        if p.get_label() not in seen:
            compact_h.append(p)
            compact_l.append(p.get_label())
            seen.add(p.get_label())

    ncol = 1
    if n_samples > 12:
        ncol = 2
    if n_samples > 24:
        ncol = 3
    ax.legend(
        compact_h,
        compact_l,
        bbox_to_anchor=(1.02, 1),
        loc='upper left',
        fontsize=8 if n_samples > 10 else 9,
        frameon=True,
        ncol=ncol,
        borderaxespad=0.0,
    )


# Step 5: Plot with threshold and regression lines
def plot_log_with_threshold(
    df_fine_tuned,
    df_log_refined,
    columns,
    threshold_log,
    steepest_windows,
    num_cycles,
    window_size,
    debug_flag=False,
    debug_display_flag=False,
    output_dir="outputs",
    file_path="",
    view="full",
    save_path=None,
):
    """
    Plot log10-transformed fluorescence with threshold and best-window regression lines.

    view:
      "full" — all cycles (debug figure)
      "zoom" — threshold / Cq region only (eval figure)

    Gating (matches v1.4.0 Cell-8 intent):
      - Caller only invokes this when debug_flag or eval_flag.
      - debug_flag here means "save PNG" (caller passes True for the figure being produced).
      - debug_display_flag controls inline plt.show() only.
    """
    # Same early-out as v1.4.0: nothing to do if neither saving nor displaying
    if not debug_display_flag and not debug_flag:
        print("Plot generation disabled. Skipping threshold plot.")
        return

    view = (view or "full").strip().lower()
    if view not in {"full", "zoom"}:
        print(f"Unknown view '{view}'; falling back to 'full'.")
        view = "full"

    check = globals().get('use_target_colors')
    by_target = bool(callable(check) and check(columns))
    colors = [sample_colors[str(c)] for c in columns] if by_target else _sample_colors(len(columns))
    fig, ax = plt.subplots(figsize=(12, 7.5), constrained_layout=True)
    _plot_one_panel(
        ax,
        df_fine_tuned,
        df_log_refined,
        columns,
        threshold_log,
        steepest_windows,
        num_cycles,
        window_size,
        colors,
        zoom=(view == "zoom"),
        cq_values_local=cq_values,
        by_target=by_target,
    )
    if view == "zoom":
        fig.suptitle('Log10 refined data — Cq check (zoomed)', fontsize=12, y=1.02)
    else:
        fig.suptitle('Log10 refined data — Cq = regression × threshold', fontsize=12, y=1.02)
    _compact_legend(ax, len(columns), zoom=(view == "zoom"), target_columns=columns if by_target else None)

    # Save when requested (debug/eval caller sets debug_flag True for the figure to save)
    if debug_flag:
        if save_path is None:
            timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
            input_base_name = os.path.basename(file_path).replace('.csv', '')
            tag = "zoom" if view == "zoom" else "full"
            plot_filename = f"log_with_threshold_{tag}--{input_base_name}--{timestamp}.png"
            plot_path = os.path.join(output_dir, plot_filename)
        else:
            plot_path = save_path
            os.makedirs(os.path.dirname(plot_path) or ".", exist_ok=True)
        fig.savefig(plot_path, bbox_inches='tight', dpi=150)
        print(f"Saved (Debug/Evaluation) plot to {plot_path}")

    if debug_display_flag:
        plt.show()
        print("Plot displayed successfully.")
    else:
        plt.close(fig)


# Plot the threshold and regression lines (only samples that passed Cell-3)
# v1.4.0 gating: run plots only when debug_flag or eval_flag
# - eval alone → zoomed figure only
# - debug → both full and zoomed figures
if valid_columns and steepest_windows and (debug_flag or eval_flag):
    want_zoom = bool(eval_flag or debug_flag)
    want_full = bool(debug_flag)

    if want_zoom:
        plot_log_with_threshold(
            df_fine_tuned,
            df_log_refined,
            valid_columns,
            threshold_log,
            steepest_windows,
            num_cycles,
            window_size,
            debug_flag=True,                 # save PNG
            debug_display_flag=debug_display_flag,
            output_dir=output_dir,
            file_path=file_path,
            view="zoom",
        )
    if want_full:
        plot_log_with_threshold(
            df_fine_tuned,
            df_log_refined,
            valid_columns,
            threshold_log,
            steepest_windows,
            num_cycles,
            window_size,
            debug_flag=True,                 # save PNG
            debug_display_flag=debug_display_flag,
            output_dir=output_dir,
            file_path=file_path,
            view="full",
        )
else:
    if debug_flag or eval_flag:
        print("No columns or steepest windows to plot.")

# Outputs: threshold_log, threshold_linear, cq_values
