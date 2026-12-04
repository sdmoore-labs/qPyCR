"""
qPyCR baseline correction (Cell-3 equivalent).

Order of methods for each sample:
1. Exponential fit F(c) = A * x^c + B on cycles 2-7 (unchanged).
2. Else baseline-window Theil-Sen line (window_tilt / window_shift).
3. Else previous dynamic-linear fallback (linear_tilt / linear_shift).

Ported from the finalized Cell-3 source (v1.4 Improved Baseline Adjustment).
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import linregress, theilslopes

# ============ Baseline-window method (defaults validated in the prototype) ============
BL_PRIMARY_FRAC = 0.10
BL_WINLEN = 8
BL_MIN_LEN = 5
BL_K_EXP = 2.5
BL_MAX_VIOL = 2
BL_SLOPE_REL = 0.02
BL_PEAK_W = 6
BL_STALL_W = 3
BL_STALL_K = 2.0
BL_MIN_SUSTAINED = 3
BL_MIN_RISE_SIGMA = 5.0
BL_TIE_REL = 0.5
BL_TRIM_M = 4
BL_TRIM_Z = 2.0
BL_TRIM_T = 2.5
BL_TRIM_MIN_WIN = 6
BL_TRIM_KEEP = 0.5
BL_TAIL_M = 6
BL_TAIL_Z = 2.5
BL_TAIL_FRAC = 0.4
BL_TAIL_MIN = 6
BL_END_BACK = 1
BL_RAW_Z = 2.5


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
    """Drop the first cycle while the window is still settling from an early rise."""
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
    """'rawmed' end rule: window ends one cycle before the sustained raw one-cycle rise run."""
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
    """Baseline window for one sample. Returns status dict with fit fields or a failure reason."""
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
            "sigma": float(max(w["sigma"], sig_n)), "noise_sigma": float(sig_n),
            "window_mean_raw": float(y[j0:j1 + 1].mean())}


def general_exponential_func(c, A, x, B):
    """General exponential function for fitting: F(c) = A * x^c + B"""
    return A * (x ** c) + B


def estimate_background(data, apply_baseline_tilt: bool = True, verbose: bool = False):
    """
    Exponential fit on cycles 2-7, else previous dynamic-linear fallback.
    Returns (background, adjustment_type, params).
    """
    data = np.asarray(data, float)
    total_cycles = len(data)
    cycles = np.arange(2, min(8, total_cycles + 1))
    early_data = data[1:7]

    try:
        initial_A = early_data[0] / 2
        popt, _ = curve_fit(
            general_exponential_func, cycles, early_data,
            p0=[initial_A, 2.0, 0.0], maxfev=10000,
            bounds=(0, [np.inf, 2.5, np.inf]),
        )
        A, x, B = popt
        background = A + B
        if x < 1.2:
            if verbose:
                print(f"Notice: Exponential fit x ({x:.4f}) < 1.2, falling back to linear regression.")
            raise RuntimeError("x < 1.2 detected")

        fitted_values = general_exponential_func(cycles, A, x, B)
        ss_res = np.sum((early_data - fitted_values) ** 2)
        ss_tot = np.sum((early_data - np.mean(early_data)) ** 2)
        r_squared = 1 - (ss_res / ss_tot)
        if verbose:
            print(f"Debug: SS_res = {ss_res:.4f}, SS_tot = {ss_tot:.4f}, R² = {r_squared:.4f}")
            print(f"Debug: early_data = {early_data}")
            print(f"Debug: fitted_values = {fitted_values}")
        if r_squared < 0.7:
            if verbose:
                print(f"Notice: Exponential fit R² ({r_squared:.4f}) too low, falling back to linear regression.")
            raise RuntimeError("Poor exponential fit detected")

        return background, 'exponential', {
            'A': A, 'x': x, 'B': B, 'cycles': cycles.tolist(), 'r_squared': r_squared,
        }
    except (RuntimeError, ValueError) as e:
        if verbose:
            print(f"Notice: Exponential fit failed ({e}). Falling back to linear regression.")

    current_cycles = cycles.copy()
    current_data = early_data.copy()
    residuals = np.array([])
    while len(current_cycles) < total_cycles:
        result = linregress(current_cycles, current_data)
        slope, intercept = result.slope, result.intercept
        fitted_values = slope * current_cycles + intercept
        residuals = current_data - fitted_values
        variance = np.var(residuals) if len(residuals) > 1 else 0.0
        sigma = np.sqrt(variance) * 2 if variance > 0 else 0.0

        next_cycle = len(current_cycles) + 2
        if next_cycle > total_cycles:
            break
        next_value = data[next_cycle - 1]
        predicted_value = slope * next_cycle + intercept
        deviation = abs(next_value - predicted_value)

        if len(residuals) > 0 and deviation <= sigma:
            last_deviation = residuals[-1] if len(residuals) > 0 else 0
            if len(current_data) > 1 and next_value > current_data[-1] and last_deviation > 0:
                break
            elif len(current_data) > 1 and next_value < current_data[-1] and last_deviation < 0:
                break
            current_cycles = np.append(current_cycles, next_cycle)
            current_data = np.append(current_data, next_value)
        else:
            break

    result = linregress(current_cycles, current_data)
    slope, intercept = result.slope, result.intercept
    background = intercept
    adjustment_type = 'linear_tilt' if apply_baseline_tilt else 'linear_shift'
    return background, adjustment_type, {
        'slope': slope, 'intercept': intercept,
        'early_cycles': len(current_cycles), 'cycles': current_cycles.tolist(),
    }


def estimate_background_window(
    cycle_arr,
    data,
    apply_baseline_tilt: bool = True,
    verbose: bool = False,
):
    """
    New baseline-window linear fit. Returns (background, adjustment_type, params) or None.
    """
    data = np.asarray(data, float)
    ok = np.isfinite(data)
    try:
        w = bl_analyze(cycle_arr[ok], data[ok])
    except Exception as e:
        if verbose:
            print(f"Notice: baseline-window method failed ({e}); keeping the previous linear fallback.")
        return None
    if w["status"] != "ok":
        if verbose:
            print(f"Notice: baseline-window method found no window ({w['status']}); keeping the previous linear fallback.")
        return None
    if apply_baseline_tilt:
        adjustment_type = 'window_tilt'
        background = w['intercept']
    else:
        adjustment_type = 'window_shift'
        background = w['window_mean_raw']
    params = {
        'slope': w['slope'], 'intercept': w['intercept'], 'cycles': w['window_cycles'],
        'window_start_cycle': w['window_start_cycle'], 'window_end_cycle': w['window_end_cycle'],
        'foot_cycle': w['foot_cycle'], 'cutoff_cycle': w['cutoff_cycle'],
        'sigma': w['sigma'], 'window_mean_raw': w['window_mean_raw'],
    }
    return background, adjustment_type, params


def cycle_values_from_index(index) -> np.ndarray:
    """Prefer a numeric, strictly increasing Cycle index; else 1..N."""
    _idx = pd.to_numeric(pd.Index(index), errors='coerce')
    arr = np.asarray(_idx, float)
    if np.isnan(arr).any() or not np.all(np.diff(arr) > 0):
        return np.arange(1, len(index) + 1, dtype=float)
    return arr


def apply_baseline_correction(
    df: pd.DataFrame,
    columns_to_fit: List[str],
    adjust_baseline: bool = True,
    apply_baseline_tilt: bool = True,
    use_baseline_window: bool = True,
    verbose: bool = True,
    min_snr: float = 25.0,
    noise_window_cycles: int = 5,
) -> Dict[str, Any]:
    """
    Apply Cell-3 baseline correction to a fluorescence DataFrame.

    Returns dict with:
      df_adjusted, initial_backgrounds, adjustment_types, background_params,
      amplification_flags, snr_details, cycle_values
    """
    cycle_values = cycle_values_from_index(df.index)
    df_adjusted = df.copy()
    initial_backgrounds: Dict[str, float] = {}
    adjustment_types: Dict[str, str] = {}
    background_params: Dict[str, Dict[str, Any]] = {}

    if not adjust_baseline:
        if verbose:
            print("=" * 60)
            print("BASELINE ADJUSTMENT BYPASSED (adjust_baseline=False)")
            print("Data passed through unchanged. Use this when providing pre-adjusted data.")
            print("=" * 60)
        for col in columns_to_fit:
            initial_backgrounds[col] = 0.0
            adjustment_types[col] = 'none'
            background_params[col] = {'background': 0.0, 'adjustment_type': 'none'}
    else:
        for col in columns_to_fit:
            if verbose:
                print(f"\nProcessing {col}...")
            data = df[col].to_numpy()
            background, adjustment_type, params = estimate_background(
                data, apply_baseline_tilt=apply_baseline_tilt, verbose=verbose,
            )
            if adjustment_type != 'exponential' and use_baseline_window:
                window_result = estimate_background_window(
                    cycle_values, data,
                    apply_baseline_tilt=apply_baseline_tilt, verbose=verbose,
                )
                if window_result is not None:
                    background, adjustment_type, params = window_result
            initial_backgrounds[col] = background
            adjustment_types[col] = adjustment_type
            background_params[col] = {
                'background': background, 'adjustment_type': adjustment_type, **params,
            }
            if adjustment_type == 'exponential':
                df_adjusted[col] = df[col] - background
            elif adjustment_type == 'window_tilt':
                df_adjusted[col] = df[col] - (params['slope'] * cycle_values + params['intercept'])
            elif adjustment_type == 'window_shift':
                df_adjusted[col] = df[col] - params['window_mean_raw']
            else:
                all_cycles = np.arange(1, len(data) + 1)
                if adjustment_type == 'linear_shift':
                    df_adjusted[col] = df[col] - params['intercept']
                else:
                    tilt_correction = params['slope'] * all_cycles + params['intercept']
                    df_adjusted[col] = df[col] - tilt_correction
                    early_adjusted = df_adjusted[col].iloc[1:1 + params['early_cycles']]
                    avg_early = np.mean(early_adjusted)
                    df_adjusted[col] -= avg_early

        if verbose:
            print(
                "Background correction method: General exponential fit F(c) = A * x^c + B, "
                "extrapolated to cycle 0; linear fallback = baseline-window Theil-Sen line "
                "(previous dynamic-linear fallback if no window is found)"
            )
            print(
                f"Linear fallback mode: "
                f"{'shift+tilt (level baseline)' if apply_baseline_tilt else 'shift only'}"
            )

    amplification_flags: Dict[str, bool] = {}
    snr_details: Dict[str, Dict[str, float]] = {}
    for col in columns_to_fit:
        adjusted_data = df_adjusted[col].to_numpy()
        noise_cycles = min(noise_window_cycles, len(adjusted_data))
        early_data = adjusted_data[:noise_cycles]
        noise = float(np.std(early_data))
        max_signal = float(np.max(adjusted_data))
        if noise > 0:
            snr = max_signal / noise
        else:
            snr = np.inf if max_signal > 0 else 0.0
        snr_details[col] = {'noise': noise, 'max_signal': max_signal, 'snr': snr}
        amplification_flags[col] = snr >= min_snr
        if verbose:
            if not amplification_flags[col]:
                print(
                    f"⚠️  {col}: No substantial amplification "
                    f"(SNR={snr:.1f}, max={max_signal:.1f}, noise={noise:.1f})"
                )
            else:
                print(f"✓  {col}: Substantial amplification detected (SNR={snr:.1f})")

    return {
        'df_adjusted': df_adjusted,
        'initial_backgrounds': initial_backgrounds,
        'adjustment_types': adjustment_types,
        'background_params': background_params,
        'amplification_flags': amplification_flags,
        'snr_details': snr_details,
        'cycle_values': cycle_values,
    }
