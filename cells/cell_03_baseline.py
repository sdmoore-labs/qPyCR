#==================  Cq and GF Combined - Cell-3  ======================
# Cell-3: Estimate and subtract an initial background signal with x^n fitting and a window-based linear fallback
"""
Purpose:
- Estimate and subtract background signal from raw qPCR data.
- Fit F(c) = A * x^c + B starting with cycles 2-7 (to avoid cycle 1 aberrations) for each column
  (unchanged from the previous version of this cell).
- If the exponential fit fails or efficiency (x) < 1.2, use the NEW baseline-window method (replaces the old
  "dynamic linear extension" from cycles 2-7):
  1. Detect where amplification starts: the first cycle at which the 3-point smoothed curve has risen by at least
     10% of the whole-curve range (and at least 5 noise sigma), keeps rising, and never returns below that level.
     The "foot" is the start of that rise.
  2. Slide a window of 8 cycles (shorter if the baseline is shorter, minimum 5) over cycles 1..foot-1 and score each
     by the MAD-sigma of its Theil-Sen residuals (floored at the noise sigma). Windows within 50% of the best
     score are ties; among them the one that expands the longest (then the latest start) wins.
  3. Expand the window forward and backward while the next cycle's residual is within 2.5 sigma of the refit line
     (stop after 2 consecutive misses). The forward limit is the foot-1 cycle, tightened by the "rawmed" end rule
     (the window ends one cycle before the sustained run of raw one-cycle rises above the median baseline step
     + 2.5 sigma). A leading trim drops early cycles that are still settling (concave / still-rising start).
  4. Final line: Theil-Sen slope with a mean-centered intercept on exactly the final window, so the adjusted
     values in the window sum to zero. Adjusted = raw - (slope * cycle + intercept) for every cycle.
  - If no amplification is detected or no window (>= 5 cycles) can be found, the previous dynamic-linear fallback
    (cycles 2-7, extended within 2 sigma) is used for that column, as before.
  - Apply shift-only or shift+tilt based on the APPLY_BASELINE_TILT toggle (shift-only subtracts the window mean).
- Report unadjusted and adjusted values for cycle 1.
- Plot 1: Original vs background-subtracted data for the first 10 cycles.
- Plot 2: Background-subtracted data only, across all cycles.
- Generate detailed reports in Debug mode (including the baseline-window table).
- Prepare data for the next cell.

User-Editable Options:
- ADJUST_BASELINE: Set to False to bypass all baseline adjustment (for pre-adjusted data).
  When False, data passes through unchanged and adjustment_types are set to 'none'.
- APPLY_BASELINE_TILT: When ADJUST_BASELINE=True, controls linear (window / fallback) behavior.
- USE_BASELINE_WINDOW: Set to False to use only the previous dynamic-linear fallback (old behavior).

Inputs:
- df: DataFrame containing the qPCR fluorescence data (from Cell-2).
- columns_to_fit: List of column names to process (from Cell-2).
- color_by_target / sample_plot_styles: Optional Target plot colors (from Cell-2); falls back to per-sample colors.
- debug_flag: True or False, indicating Debug mode (from Cell-1).
- debug_display_flag: True or False, indicating Debug plot display (from Cell-1).
- eval_flag: True or False, indicating Evaluation mode (from Cell-1).
- output_dir: String, path to the outputs directory (from Cell-1).
- file_path: String, path to the qPCR data file (from Cell-1).

Outputs:
- df_adjusted: DataFrame containing the background-subtracted fluorescence data.
- initial_backgrounds: Dictionary of estimated background values per column before adjustment
  (exponential: F(0); window/linear: the fitted line's value at cycle 0).
- adjustment_types: Dictionary mapping each column to its adjustment type
  (exponential, window_tilt, window_shift, linear_tilt, linear_shift, none).
- background_params: Dictionary of fit parameters per column (window columns include window start/end cycle,
  foot cycle, cutoff cycle, slope, intercept, sigma).
- amplification_flags: Dictionary from the SNR-based detection at the end of this cell.
- (Optional, Debug): Intermediate files (e.g., adjusted data CSV, background log, plot PNGs, cycle 1 comparison CSV).
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
from scipy.optimize import curve_fit
import os
import pandas as pd
import datetime
from scipy.stats import linregress, theilslopes

# ============ User-Editable Baseline Options ============
# ADJUST_BASELINE: Set to False if providing pre-adjusted data (bypasses all baseline processing)
# True  = apply baseline adjustment (default)
# False = skip adjustment, pass data through unchanged
ADJUST_BASELINE = True

# APPLY_BASELINE_TILT: Only applies when ADJUST_BASELINE = True
# True  = shift and tilt (level baseline by removing slope)
# False = shift only (subtract the baseline-window mean / intercept)
APPLY_BASELINE_TILT = True

# USE_BASELINE_WINDOW: True = new baseline-window method for the linear fallback (default)
# False = previous dynamic-linear fallback only
USE_BASELINE_WINDOW = True

# Verify inputs from Cell-2
try:
    df, columns_to_fit
except NameError:
    raise NameError("Required variables (df, columns_to_fit) not defined. Please run Cell-2 first.")

# Verify inputs from Cell-1
try:
    debug_flag, debug_display_flag, eval_flag, output_dir, file_path
except NameError:
    raise NameError("Required variables (debug_flag, debug_display_flag, eval_flag, output_dir, file_path) not defined. Please run Cell-1 first.")


# ============ Baseline-window method (internal parameters; defaults validated in the prototype) ============
BL_PRIMARY_FRAC = 0.10    # amplification cutoff: rise of 10% of the whole-curve range
BL_WINLEN = 8             # target window length (shortened to the available baseline, minimum BL_MIN_LEN)
BL_MIN_LEN = 5
BL_K_EXP = 2.5            # expansion: |residual| <= K * sigma
BL_MAX_VIOL = 2           # expansion stops after this many consecutive misses
BL_SLOPE_REL = 0.02
BL_PEAK_W = 6
BL_STALL_W = 3
BL_STALL_K = 2.0
BL_MIN_SUSTAINED = 3
BL_MIN_RISE_SIGMA = 5.0
BL_TIE_REL = 0.5
BL_TRIM_M = 4             # leading trim
BL_TRIM_Z = 2.0
BL_TRIM_T = 2.5
BL_TRIM_MIN_WIN = 6
BL_TRIM_KEEP = 0.5
BL_TAIL_M = 6
BL_TAIL_Z = 2.5
BL_TAIL_FRAC = 0.4
BL_TAIL_MIN = 6
BL_END_BACK = 1
BL_RAW_Z = 2.5            # rawmed end rule


def bl_mad_sigma(r):
    r = np.asarray(r, float)
    return 1.4826 * np.median(np.abs(r - np.median(r)))


def bl_ts_fit(x, y):
    """Theil-Sen slope with a mean-centered intercept: mean(y - slope*x), so the window residuals sum to zero."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    slope = theilslopes(y, x)[0]
    return slope, float(np.mean(y - slope * x))


def bl_smooth(y):
    n = len(y)
    return np.array([y[max(0, i - 1):min(n, i + 2)].mean() for i in range(n)])


def bl_noise_sigma(y, pre_end, R):
    seg = y[:pre_end + 1]
    d2 = np.diff(seg, n=2) if len(seg) >= 6 else np.diff(y, n=2)
    dev = np.abs(d2 - np.median(d2))
    sig = (np.percentile(dev, 30) / 0.3853) / np.sqrt(6)
    return max(sig, 1e-6 * R)


def bl_find_foot(s, k, sig_d):
    slope = np.diff(s, prepend=s[0])
    lo = max(1, k - BL_PEAK_W + 1)
    peak = slope[lo:k + 1].max()
    thr = max(BL_SLOPE_REL * peak, 2 * sig_d)
    j = k
    while j > 0 and slope[j] > thr:
        j -= 1
    return j


def bl_stalls(s, k, sig_n):
    n = len(s)
    smax = s[k:].max()
    half = s[k] + 0.5 * (smax - s[k])
    jh = k + int(np.where(s[k:] >= half)[0][0])
    for j in range(k, jh):
        j2 = j + BL_STALL_W
        if j2 > n - 1:
            break
        if s[j2] - s[j] <= BL_STALL_K * sig_n:
            return True
    return False


def bl_detect(s, R, p, sig_n, sig_d):
    n = len(s)
    thr = max(p * R, BL_MIN_RISE_SIGMA * sig_n)
    for k in range(BL_MIN_SUSTAINED, n):
        f = bl_find_foot(s, k, sig_d)
        if k - f < BL_MIN_SUSTAINED:
            continue
        if s[k] - s[f] < thr:
            continue
        if s[k:].min() < s[f] + thr:
            continue
        if bl_stalls(s, k, sig_n):
            continue
        return k, f, thr
    return None


def bl_expand(x, y, i0, i1, lo_bound, hi_bound, sigma):
    def refit(a, b):
        return bl_ts_fit(x[a:b + 1], y[a:b + 1])

    changed = True
    while changed:
        changed = False
        for direction in (+1, -1):
            sl, ic = refit(i0, i1)
            j = i1 if direction > 0 else i0
            bound = hi_bound if direction > 0 else lo_bound
            viol = 0
            last_ok = j
            while j != bound:
                j += direction
                if abs(y[j] - (sl * x[j] + ic)) <= BL_K_EXP * sigma:
                    viol = 0
                    last_ok = j
                    lo, hi = (i0, last_ok) if direction > 0 else (last_ok, i1)
                    sl, ic = refit(lo, hi)
                else:
                    viol += 1
                    if viol >= BL_MAX_VIOL:
                        break
            if direction > 0 and last_ok > i1:
                i1 = last_ok
                changed = True
            if direction < 0 and last_ok < i0:
                i0 = last_ok
                changed = True
    return i0, i1


def bl_concavity_t(x, y, sig_n):
    """t-statistic of the quadratic term of an OLS fit y = a + b*x + c*x^2 (negative = concave)."""
    xc = (x - x.mean()) / (x.max() - x.min())
    X = np.column_stack([np.ones_like(xc), xc, xc ** 2])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    dof = len(y) - 3
    rss = float(np.sum((y - X @ beta) ** 2))
    s = max(np.sqrt(rss / dof), sig_n)
    cov = np.linalg.inv(X.T @ X)
    return beta[2] / (s * np.sqrt(cov[2, 2]))


def bl_lead_slope_excess(x, y, j0, j1, sig_n):
    m = BL_TRIM_M
    lead, core = slice(j0, j0 + m), slice(j0 + m, j1 + 1)
    sl_lead, _ = bl_ts_fit(x[lead], y[lead])
    sl_core, _ = bl_ts_fit(x[core], y[core])
    se = sig_n / np.sqrt(m * (m * m - 1) / 12.0)
    return (sl_lead - sl_core) / se


def bl_tail_lead_excess(x, y, j0, j1, sig_n):
    n = j1 - j0 + 1
    nt = max(BL_TAIL_MIN, int(np.ceil(BL_TAIL_FRAC * n)))
    if n < BL_TAIL_M + nt - 2:
        return 0.0
    lead = slice(j0, j0 + BL_TAIL_M)
    tail = slice(j1 - nt + 1, j1 + 1)
    sl_lead, _ = bl_ts_fit(x[lead], y[lead])
    sl_tail, _ = bl_ts_fit(x[tail], y[tail])
    sxx = lambda m: m * (m * m - 1) / 12.0
    se = sig_n * np.sqrt(1.0 / sxx(BL_TAIL_M) + 1.0 / sxx(nt))
    return (sl_lead - sl_tail) / se


def bl_trim_leading(x, y, j0, j1, sig_n):
    """Drop the first cycle while the window is still settling from an early rise (rising-then-flattening lead only)."""
    floor = max(BL_TRIM_MIN_WIN, int(np.ceil(BL_TRIM_KEEP * (j1 - j0 + 1))))
    while (j1 - j0 + 1) > floor and (j1 - j0 + 1) - BL_TRIM_M >= 4:
        if (bl_lead_slope_excess(x, y, j0, j1, sig_n) > BL_TRIM_Z
                or bl_concavity_t(x[j0:j1 + 1], y[j0:j1 + 1], sig_n) < -BL_TRIM_T
                or bl_tail_lead_excess(x, y, j0, j1, sig_n) > BL_TAIL_Z):
            j0 += 1
        else:
            break
    return j0


def bl_rawmed_end(y, foot, cut, sig_n):
    """'rawmed' end rule: walk back from the cutoff while the raw one-cycle rise exceeds the median baseline step
    (cycles foot-9..foot-4) + BL_RAW_Z*sigma_noise; the window ends one cycle before that run."""
    d = np.diff(y, prepend=y[0])
    a, b = max(1, foot - 9), foot - 3
    if b - a < 3:
        return foot - 1
    thr = max(float(np.median(d[a:b])), 0.0) + BL_RAW_Z * sig_n
    j = cut
    while j > 0 and d[j] > thr:
        j -= 1
    return j


def bl_score(x, y, i, L):
    sl, ic = bl_ts_fit(x[i:i + L], y[i:i + L])
    return bl_mad_sigma(y[i:i + L] - (sl * x[i:i + L] + ic))


def bl_window_for(x, y, foot, L, sig_n, cut=None, hi_override=None):
    hi = foot - BL_END_BACK if hi_override is None else hi_override
    foot_included = False
    if hi + 1 < BL_MIN_LEN:
        hi, foot_included = foot, True
    region = hi + 1
    if region < BL_MIN_LEN:
        return {"ok": False, "reason": f"region {region} cycles < {BL_MIN_LEN}"}
    Leff = min(L, region)
    starts = np.arange(0, region - Leff + 1)
    scores = np.array([bl_score(x, y, i, Leff) for i in starts])
    eff = np.maximum(scores, sig_n)
    best = eff.min()
    ties = starts[eff <= best * (1 + BL_TIE_REL)]
    pick = None
    for i in ties:
        i = int(i)
        sg = max(scores[i], sig_n)
        a, b = bl_expand(x, y, i, i + Leff - 1, 0, hi, sg)
        key = (b - a, i)
        if pick is None or key > pick[0]:
            pick = (key, i, a, b, sg)
    _, i0, j0, j1, sigma_exp = pick
    j0 = bl_trim_leading(x, y, j0, j1, sig_n)
    sl, ic = bl_ts_fit(x[j0:j1 + 1], y[j0:j1 + 1])
    res = y[j0:j1 + 1] - (sl * x[j0:j1 + 1] + ic)
    out = {"ok": True, "win": (j0, j1), "slope": sl, "intercept": ic,
           "sigma": bl_mad_sigma(res), "sigma_exp": sigma_exp}
    if hi_override is None and cut is not None and not foot_included:
        new_hi = min(foot - 1, bl_rawmed_end(y, foot, cut, sig_n))
        if new_hi < j1 and new_hi + 1 >= BL_MIN_LEN:
            return bl_window_for(x, y, foot, L, sig_n, cut=cut, hi_override=new_hi)
    return out


def bl_analyze(x, y):
    """Baseline window for one sample (x = cycle numbers, y = raw values, finite only).
    Returns a dict (slope, intercept, window/foot/cutoff cycles, ...) or {'status': reason} if no window is found."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(y)
    if n < 2 * BL_MIN_LEN:
        return {"status": "too_few_cycles"}
    s = bl_smooth(y)
    R = float(y.max() - y.min())
    if R <= 0:
        return {"status": "flat"}
    runmin = np.minimum.accumulate(s)
    hit = np.where(s - runmin >= 0.05 * R)[0]
    pre_end = int(hit[0]) if len(hit) else n - 1
    sig_n = bl_noise_sigma(y, pre_end, R)
    sig_d = 0.47 * sig_n
    first = bl_detect(s, R, BL_PRIMARY_FRAC, sig_n, sig_d)
    if first is not None and first[1] >= 8:
        sig_n = bl_noise_sigma(y, first[1], R)
        sig_d = 0.47 * sig_n
    det = bl_detect(s, R, BL_PRIMARY_FRAC, sig_n, sig_d)
    if det is None:
        return {"status": "no_amplification"}
    k, f, thr = det
    w = bl_window_for(x, y, f, BL_WINLEN, sig_n, cut=k)
    if not w["ok"]:
        return {"status": "no_window"}
    j0, j1 = w["win"]
    return {"status": "ok", "slope": float(w["slope"]), "intercept": float(w["intercept"]),
            "window_start_cycle": int(round(x[j0])), "window_end_cycle": int(round(x[j1])),
            "window_cycles": [int(round(c)) for c in x[j0:j1 + 1]],
            "foot_cycle": int(round(x[f])), "cutoff_cycle": int(round(x[k])),
            "sigma": float(max(w["sigma"], sig_n)), "noise_sigma": float(sig_n), "window_mean_raw": float(y[j0:j1 + 1].mean())}


# Cycle numbers for each row (Cell-2 sets the index to the Cycle column); fall back to 1..N
_idx = pd.to_numeric(pd.Index(df.index), errors='coerce')
if np.isnan(np.asarray(_idx, float)).any() or not np.all(np.diff(np.asarray(_idx, float)) > 0):
    cycle_values = np.arange(1, len(df) + 1, dtype=float)
else:
    cycle_values = np.asarray(_idx, float)


def general_exponential_func(c, A, x, B):
    """General exponential function for fitting: F(c) = A * x^c + B"""
    return A * (x ** c) + B

def estimate_background(data):
    """
    Estimate background signal starting with cycles 2-6, using exponential fit or dynamic linear fallback.
    - Exponential: Fit cycles 2-6, use if x > 1.2.
    - Linear: Start with cycles 2-6, extend dynamically if new cycle's deviation is within 2-sigma of residuals' variance,
              revert if next point trends further outward.
    Returns background (F(0)), adjustment type, and fit parameters.
    (When the exponential fit is not used, estimate_background_window() below can replace the linear result.)
    """
    total_cycles = len(data)
    initial_cycles = 6  # Start with 6 cycles (2-7)
    cycles = np.arange(2, min(8, total_cycles + 1))  # Initial window: cycles 2-7
    early_data = data[1:7]  # Indices 1-6 correspond to cycles 2-7

    try:
        initial_A = early_data[0] / 2  # Rough estimate assuming x = 2
        popt, _ = curve_fit(general_exponential_func, cycles, early_data, p0=[initial_A, 2.0, 0.0], maxfev=10000, bounds=(0, [np.inf, 2.5, np.inf]))
        A, x, B = popt
        background = A + B  # F(0) = A * x^0 + B
        if x < 1.2:
            print(f"Notice: Exponential fit x ({x:.4f}) < 1.2, falling back to linear regression.")
            raise RuntimeError("x < 1.2 detected")
        
        # Check if the exponential fit is meaningful (R² threshold)
        fitted_values = general_exponential_func(cycles, A, x, B)
        ss_res = np.sum((early_data - fitted_values)**2)
        ss_tot = np.sum((early_data - np.mean(early_data))**2)
        r_squared = 1 - (ss_res / ss_tot)
        print(f"Debug: SS_res = {ss_res:.4f}, SS_tot = {ss_tot:.4f}, R² = {r_squared:.4f}")
        print(f"Debug: early_data = {early_data}")
        print(f"Debug: fitted_values = {fitted_values}")
        if r_squared < 0.7:  # Low R² indicates poor fit
            print(f"Notice: Exponential fit R² ({r_squared:.4f}) too low, falling back to linear regression.")
            raise RuntimeError("Poor exponential fit detected")
        
        return background, 'exponential', {'A': A, 'x': x, 'B': B, 'cycles': cycles.tolist(), 'r_squared': r_squared}
    except (RuntimeError, ValueError) as e:
        print(f"Notice: Exponential fit failed ({e}). Falling back to linear regression.")

    # Dynamic linear extension
    current_cycles = cycles.copy()
    current_data = early_data.copy()
    residuals = np.array([])
    while len(current_cycles) < total_cycles:
        result = linregress(current_cycles, current_data)
        slope, intercept = result.slope, result.intercept
        fitted_values = slope * current_cycles + intercept
        residuals = current_data - fitted_values
        variance = np.var(residuals) if len(residuals) > 1 else 0.0
        sigma = np.sqrt(variance) * 2 if variance > 0 else 0.0  # 2-sigma threshold

        next_cycle = len(current_cycles) + 2  # Next cycle to consider (e.g., 8 after 2-7)
        if next_cycle > total_cycles:
            break
        next_value = data[next_cycle - 1]  # Index 6 for cycle 7, etc.
        predicted_value = slope * next_cycle + intercept
        deviation = abs(next_value - predicted_value)

        if len(residuals) > 0 and deviation <= sigma:  # Within 2-sigma
            last_deviation = residuals[-1] if len(residuals) > 0 else 0
            if len(current_data) > 1 and next_value > current_data[-1] and last_deviation > 0:  # Trending upward
                break  # Stop if next value trends further from mean
            elif len(current_data) > 1 and next_value < current_data[-1] and last_deviation < 0:  # Trending downward
                break  # Stop if next value trends further from mean
            current_cycles = np.append(current_cycles, next_cycle)
            current_data = np.append(current_data, next_value)
        else:
            break  # Stop if outside 2-sigma

    # Final linear fit
    result = linregress(current_cycles, current_data)
    slope, intercept = result.slope, result.intercept
    background = intercept  # Intercept at cycle 0
    if APPLY_BASELINE_TILT:
        adjustment_type = 'linear_tilt'
    else:
        adjustment_type = 'linear_shift'
    return background, adjustment_type, {'slope': slope, 'intercept': intercept, 'early_cycles': len(current_cycles), 'cycles': current_cycles.tolist()}


def estimate_background_window(cycle_arr, data):
    """New baseline-window linear fit for one column. Returns (background, adjustment_type, params) or None
    (no amplification / no window / error), in which case the previous linear fallback result is kept."""
    data = np.asarray(data, float)
    ok = np.isfinite(data)
    try:
        w = bl_analyze(cycle_arr[ok], data[ok])
    except Exception as e:  # defensive: never let one column stop the cell
        print(f"Notice: baseline-window method failed ({e}); keeping the previous linear fallback.")
        return None
    if w["status"] != "ok":
        print(f"Notice: baseline-window method found no window ({w['status']}); keeping the previous linear fallback.")
        return None
    if APPLY_BASELINE_TILT:
        adjustment_type = 'window_tilt'
        background = w['intercept']  # fitted line's value at cycle 0
    else:
        adjustment_type = 'window_shift'
        background = w['window_mean_raw']
    params = {'slope': w['slope'], 'intercept': w['intercept'], 'cycles': w['window_cycles'],
              'window_start_cycle': w['window_start_cycle'], 'window_end_cycle': w['window_end_cycle'],
              'foot_cycle': w['foot_cycle'], 'cutoff_cycle': w['cutoff_cycle'],
              'sigma': w['sigma'], 'window_mean_raw': w['window_mean_raw']}
    return background, adjustment_type, params


# Create a copy of the DataFrame for adjusted data
df_adjusted = df.copy()
initial_backgrounds = {}
adjustment_types = {}
background_params = {}

# Check if baseline adjustment should be applied
if not ADJUST_BASELINE:
    # Bypass mode: pass data through unchanged
    print("=" * 60)
    print("BASELINE ADJUSTMENT BYPASSED (ADJUST_BASELINE = False)")
    print("Data passed through unchanged. Use this when providing pre-adjusted data.")
    print("=" * 60)
    for col in columns_to_fit:
        initial_backgrounds[col] = 0.0  # No background estimated
        adjustment_types[col] = 'none'  # Mark as no adjustment applied
        background_params[col] = {'background': 0.0, 'adjustment_type': 'none'}
    print(f"Processed {len(columns_to_fit)} columns with no baseline adjustment.")

else:
    # Normal mode: Apply background subtraction
    for col in columns_to_fit:
        print(f"\nProcessing {col}...")
        data = df[col].to_numpy()
        background, adjustment_type, params = estimate_background(data)
        if adjustment_type != 'exponential' and USE_BASELINE_WINDOW:
            window_result = estimate_background_window(cycle_values, data)
            if window_result is not None:
                background, adjustment_type, params = window_result
        initial_backgrounds[col] = background
        adjustment_types[col] = adjustment_type
        background_params[col] = {'background': background, 'adjustment_type': adjustment_type, **params}
        if adjustment_type == 'exponential':
            # Subtract the background (F(0)) to set cycle 0 to 0.0
            df_adjusted[col] = df[col] - background
        elif adjustment_type == 'window_tilt':
            # Subtract the baseline-window line (Theil-Sen slope, mean-centered intercept) from every cycle
            df_adjusted[col] = df[col] - (params['slope'] * cycle_values + params['intercept'])
        elif adjustment_type == 'window_shift':
            # Subtract the baseline-window mean level (no tilt)
            df_adjusted[col] = df[col] - params['window_mean_raw']
        else:  # linear_shift or linear_tilt (previous dynamic-linear fallback)
            all_cycles = np.arange(1, len(data) + 1)
            if adjustment_type == 'linear_shift':
                # Subtract the intercept to shift to 0.0 at cycle 0
                df_adjusted[col] = df[col] - params['intercept']
            else:  # linear_tilt
                # Apply tilt correction and adjust to 0.0 at cycle 0
                tilt_correction = params['slope'] * all_cycles + params['intercept']
                df_adjusted[col] = df[col] - tilt_correction
                early_adjusted = df_adjusted[col].iloc[1:1 + params['early_cycles']]  # Start at cycle 2
                avg_early = np.mean(early_adjusted)
                df_adjusted[col] -= avg_early  # Normalize early region to minimize offset

    print("Background correction method: General exponential fit F(c) = A * x^c + B, extrapolated to cycle 0; "
          "linear fallback = baseline-window Theil-Sen line (previous dynamic-linear fallback if no window is found)")
    print(f"Linear fallback mode: {'shift+tilt (level baseline)' if APPLY_BASELINE_TILT else 'shift only'}")
    print("Estimated background values and parameters:")
    for col in columns_to_fit:
        background = background_params[col]['background']
        adj_type = background_params[col]['adjustment_type']
        if adj_type == 'exponential':
            A = background_params[col]['A']
            x = background_params[col]['x']
            B = background_params[col]['B']
            cycles_used = background_params[col]['cycles']
            param_str = f"A = {A:.6f}, Efficiency (x) = {x:.4f}, B = {B:.4f}, Cycles = {cycles_used}"
        elif adj_type in ('window_tilt', 'window_shift'):
            p = background_params[col]
            param_str = (f"Window = c{p['window_start_cycle']}-c{p['window_end_cycle']} (n={len(p['cycles'])}), "
                         f"foot c{p['foot_cycle']}, Slope = {p['slope']:.4f}, Intercept = {p['intercept']:.4f}")
        else:
            slope = background_params[col]['slope']
            intercept = background_params[col]['intercept']
            cycles_used = background_params[col]['cycles']
            param_str = f"Slope = {slope:.4f}, Intercept = {intercept:.4f}, Cycles = {cycles_used}"
        print(f"{col}: Background = {background:.4f}, Type = {adj_type}, {param_str}")

if debug_flag and ADJUST_BASELINE:
    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    input_base_name = os.path.basename(file_path).replace('.csv', '')
    log_path = os.path.join(output_dir, f'background_parameters--{input_base_name}--{timestamp}.txt')
    with open(log_path, 'w') as f:
        f.write("Background correction method: General exponential fit F(c) = A * x^c + B, extrapolated to cycle 0; "
                "linear fallback = baseline-window Theil-Sen line (previous dynamic-linear fallback if no window is found)\n")
        f.write("Estimated background values and parameters:\n")
        for col in columns_to_fit:
            background = background_params[col]['background']
            adj_type = background_params[col]['adjustment_type']
            if adj_type == 'exponential':
                A = background_params[col]['A']
                x = background_params[col]['x']
                B = background_params[col]['B']
                cycles_used = background_params[col]['cycles']
                param_str = f"A = {A:.6f}, Efficiency (x) = {x:.4f}, B = {B:.4f}, Cycles = {cycles_used}"
            elif adj_type in ('window_tilt', 'window_shift'):
                p = background_params[col]
                param_str = (f"Window = c{p['window_start_cycle']}-c{p['window_end_cycle']} (n={len(p['cycles'])}), "
                             f"foot c{p['foot_cycle']}, cutoff c{p['cutoff_cycle']}, Slope = {p['slope']:.4f}, Intercept = {p['intercept']:.4f}")
            else:
                slope = background_params[col]['slope']
                intercept = background_params[col]['intercept']
                cycles_used = background_params[col]['cycles']
                param_str = f"Slope = {slope:.4f}, Intercept = {intercept:.4f}, Cycles = {cycles_used}"
            f.write(f"{col}: Background = {background:.4f}, Type = {adj_type}, {param_str}\n")
    print(f"Saved (Debug) background parameters to {log_path}")

    window_rows = []
    for col in columns_to_fit:
        p = background_params[col]
        if p['adjustment_type'] in ('window_tilt', 'window_shift'):
            window_rows.append({'Sample': col, 'Window_start_cycle': p['window_start_cycle'], 'Window_end_cycle': p['window_end_cycle'],
                                'Window_n': len(p['cycles']), 'Foot_cycle': p['foot_cycle'], 'Cutoff_cycle': p['cutoff_cycle'],
                                'Slope': p['slope'], 'Intercept': p['intercept'], 'Sigma': p['sigma']})
    if window_rows:
        window_path = os.path.join(output_dir, f'baseline_windows--{input_base_name}--{timestamp}.csv')
        pd.DataFrame(window_rows).to_csv(window_path, index=False)
        print(f"Saved (Debug) baseline windows to {window_path}")

print("\nUnadjusted and Adjusted Fluorescence Values for Cycle 1:")
report_data = {
    'Sample': [],
    'Unadjusted_Cycle1': [],
    'Adjusted_Cycle1': []
}
for col in columns_to_fit:
    unadjusted = df[col].iloc[0]
    adjusted = df_adjusted[col].iloc[0]
    report_data['Sample'].append(col)
    report_data['Unadjusted_Cycle1'].append(unadjusted)
    report_data['Adjusted_Cycle1'].append(adjusted)
report_df = pd.DataFrame(report_data)
pd.set_option('display.float_format', '{:.4f}'.format)
print(report_df.to_string(index=False))

if debug_flag:
    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    input_base_name = os.path.basename(file_path).replace('.csv', '')
    report_path = os.path.join(output_dir, f'cycle_1_comparison--{input_base_name}--{timestamp}.csv')
    report_df.to_csv(report_path, index=False)
    print(f"Saved (Debug) cycle 1 comparison to {report_path}")

    output_path = os.path.join(output_dir, f'adjusted_qpcr_data--{input_base_name}--{timestamp}.csv')
    df_adjusted.to_csv(output_path, index=False)
    print(f"Saved (Debug) adjusted data to {output_path}")

def _use_target_plot_colors(columns):
    """Use Cell-2 Target colors when available; otherwise keep per-sample colors."""
    check = globals().get('use_target_colors')
    return bool(callable(check) and check(columns))

def plot_original_vs_adjusted(df_original, df_adjusted, columns, num_cycles=10, debug_flag=False, debug_display_flag=False, output_dir="outputs", file_path=""):
    if not columns:
        print("No columns to plot.")
        return
    
    if not debug_display_flag and not debug_flag:
        print("Debug output disabled. Skipping plot generation.")
        return
    
    plt.figure(figsize=(12, 8), constrained_layout=True)
    n_show = min(num_cycles, len(df_original))
    cycles = cycle_values[:n_show]
    by_target = _use_target_plot_colors(columns)
    colors = plt.cm.tab10(np.linspace(0, 1, len(columns)))
    for idx, column in enumerate(columns):
        raw_data = df_original[column].iloc[:num_cycles].to_numpy()
        adjusted_data = df_adjusted[column].iloc[:num_cycles].to_numpy()
        if by_target:
            # Both curves keep the Target marker; line style separates Original from Adjusted
            curve_kwargs = target_curve_kwargs(column)
            plt.plot(cycles, raw_data, linestyle='-', **curve_kwargs)
            plt.plot(cycles, adjusted_data, linestyle='--', **curve_kwargs)
        else:
            plt.plot(cycles, raw_data, label=f'{column} Original', marker='o', linestyle='-', color=colors[idx])
            plt.plot(cycles, adjusted_data, label=f'{column} Adjusted', marker='x', linestyle='--', color=colors[idx])
    plt.axhline(y=0, color='gray', linestyle='--', linewidth=0.5)
    plt.gca().xaxis.set_major_locator(MaxNLocator(integer=True))
    plt.xlabel('Cycle')
    plt.ylabel('Fluorescence Value')
    plt.title(f'Original vs Background-Subtracted Fluorescence: First {num_cycles} Cycles (Raw)')
    if by_target:
        shared = [
            Line2D([0], [0], color='0.35', linestyle='-', label='Original'),
            Line2D([0], [0], color='0.35', linestyle='--', label='Adjusted'),
        ]
        target_legend(plt.gca(), columns, shared=shared)
    else:
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', ncol=2 if len(columns) > 10 else 1)
    plt.grid(True)
    
    if debug_flag:
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        input_base_name = os.path.basename(file_path).replace('.csv', '')
        plot_path = os.path.join(output_dir, f'background_adjusted_plot_first_10--{input_base_name}--{timestamp}.png')
        plt.savefig(plot_path, bbox_inches='tight')
        print(f"Saved (Debug) first 10 cycles plot to {plot_path}")
    
    if debug_display_flag:
        plt.show()
        print("Plot displayed successfully.")
    else:
        plt.close()

def plot_adjusted_all_cycles(df_adjusted, columns, debug_flag=False, debug_display_flag=False, output_dir="outputs", file_path=""):
    if not columns:
        print("No columns to plot.")
        return
    
    if not debug_display_flag and not debug_flag:
        print("Debug output disabled. Skipping plot generation.")
        return
    
    plt.figure(figsize=(12, 8), constrained_layout=True)
    cycles = cycle_values
    by_target = _use_target_plot_colors(columns)
    colors = plt.cm.tab10(np.linspace(0, 1, len(columns)))
    for idx, column in enumerate(columns):
        adjusted_data = df_adjusted[column].to_numpy()
        if by_target:
            plt.plot(cycles, adjusted_data, linestyle='-', **target_curve_kwargs(column))
        else:
            plt.plot(cycles, adjusted_data, label=f'{column}', marker='o', linestyle='-', color=colors[idx])
    plt.axhline(y=0, color='gray', linestyle='--', linewidth=0.5)
    plt.gca().xaxis.set_major_locator(MaxNLocator(integer=True))
    plt.xlabel('Cycle')
    plt.ylabel('Fluorescence Value')
    plt.title(f'Background-Subtracted Fluorescence: All Cycles (Raw)')
    if by_target:
        target_legend(plt.gca(), columns)
    else:
        plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', ncol=2 if len(columns) > 10 else 1)
    plt.grid(True)
    
    if debug_flag:
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        input_base_name = os.path.basename(file_path).replace('.csv', '')
        plot_path = os.path.join(output_dir, f'background_adjusted_plot_all_cycles--{input_base_name}--{timestamp}.png')
        plt.savefig(plot_path, bbox_inches='tight')
        print(f"Saved (Debug) all cycles plot to {plot_path}")
    
    if debug_display_flag:
        plt.show()
        print("Plot displayed successfully.")
    else:
        plt.close()

if columns_to_fit and ADJUST_BASELINE:
    plot_original_vs_adjusted(
        df,
        df_adjusted,
        columns_to_fit,
        debug_flag=debug_flag,
        debug_display_flag=debug_display_flag,
        output_dir=output_dir,
        file_path=file_path
    )
    plot_adjusted_all_cycles(
        df_adjusted,
        columns_to_fit,
        debug_flag=debug_flag,
        debug_display_flag=debug_display_flag,
        output_dir=output_dir,
        file_path=file_path
    )
elif not columns_to_fit:
    print("No columns to plot.")
elif not ADJUST_BASELINE:
    print("Baseline adjustment bypassed - skipping adjustment plots.")

# ============================================================================
# SNR-Based Amplification Detection
# ============================================================================
# After baseline subtraction, check if each sample has substantial signal increase.
# Samples with low signal-to-noise ratio are flagged early to save computation.
# ============================================================================

MIN_SIGNAL_TO_NOISE_RATIO = 25  # Configurable threshold; increase to reduce false positives on drifting baselines
NOISE_WINDOW_CYCLES = 5  # Number of early cycles to estimate baseline noise

print("\n" + "="*60)
print("Signal-to-Noise Ratio Analysis (SNR)")
print("="*60)
print(f"Threshold: SNR >= {MIN_SIGNAL_TO_NOISE_RATIO} required for substantial amplification")
print(f"Noise estimated from first {NOISE_WINDOW_CYCLES} cycles of baseline-subtracted data\n")

amplification_flags = {}
snr_details = {}

for col in columns_to_fit:
    adjusted_data = df_adjusted[col].to_numpy()
    
    # Calculate noise from early cycles (should be near 0 after baseline subtraction)
    noise_cycles = min(NOISE_WINDOW_CYCLES, len(adjusted_data))
    early_data = adjusted_data[:noise_cycles]
    noise = np.std(early_data)
    
    # Calculate max signal
    max_signal = np.max(adjusted_data)
    
    # Calculate SNR (protect against division by zero)
    if noise > 0:
        snr = max_signal / noise
    else:
        # If noise is 0 and max_signal > 0, that's infinite SNR (good)
        # If both are 0, no signal at all
        snr = np.inf if max_signal > 0 else 0
    
    # Store details
    snr_details[col] = {'noise': noise, 'max_signal': max_signal, 'snr': snr}
    
    # Flag samples with low SNR
    if snr < MIN_SIGNAL_TO_NOISE_RATIO:
        amplification_flags[col] = False
        print(f"⚠️  {col}: No substantial amplification (SNR={snr:.1f}, max={max_signal:.1f}, noise={noise:.1f})")
    else:
        amplification_flags[col] = True
        print(f"✓  {col}: Substantial amplification detected (SNR={snr:.1f})")

# Summary
amplified_count = sum(1 for v in amplification_flags.values() if v)
flagged_count = len(amplification_flags) - amplified_count
print(f"\n=== SNR Amplification Summary ===")
print(f"Samples with substantial amplification: {amplified_count}")
print(f"Samples flagged (no substantial amplification): {flagged_count}")
if flagged_count > 0:
    flagged_samples = [col for col, flag in amplification_flags.items() if not flag]
    print(f"Flagged samples: {', '.join(flagged_samples)}")
print("="*60)

# Outputs: df_adjusted, initial_backgrounds, adjustment_types, background_params, amplification_flags
