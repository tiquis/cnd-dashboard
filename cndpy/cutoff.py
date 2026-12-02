import numpy as np
import pandas as pd

from .variance import cumulative_series, get_cumulative_variance, sort_by_yield

CubicFit = tuple[np.ndarray, float, np.ndarray, np.ndarray]  # (coeffs, r2, x_vals, y_vals)


def fit_cubic_inflections(
    var_df: pd.DataFrame, nutrient_cols: list[str]
) -> dict[str, CubicFit]:
    """For each nutrient column (+ 'R'), aggregate via cumulative_series(),
    fit a cubic FiC(Y) = aY^3+bY^2+cY+d (Eq. [10], np.polyfit degree 3), and
    compute R^2 of the fit. Skips columns whose total f_i <= 0 (never
    discriminates), with < 4 aggregated points, or with |a| < 1e-12
    (no meaningful inflection point).

    Returns {nutrient_col: (coeffs, r2_fit, x_vals, y_vals)}.
    """
    cubic_fits: dict[str, CubicFit] = {}

    for col in nutrient_cols + ['R']:
        vcol = f'V_{col}'
        sub = cumulative_series(var_df, vcol)
        total = sub['f_i'].sum()
        if total <= 0:
            continue

        x_vals = sub['yield_cut'].values
        y_vals = sub['FiC'].values

        if len(x_vals) < 4:          # need ≥4 points for meaningful cubic
            continue

        coeffs = np.polyfit(x_vals, y_vals, 3)   # [a, b, c, d]
        a = coeffs[0]

        if abs(a) < 1e-12:
            continue

        poly_y = np.polyval(coeffs, x_vals)
        ss_res = np.sum((y_vals - poly_y) ** 2)
        ss_tot = np.sum((y_vals - np.mean(y_vals)) ** 2)
        r2_fit = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0

        cubic_fits[col] = (coeffs, r2_fit, x_vals, y_vals)

    return cubic_fits


RULES = ("mean_all", "mean_noR", "max")
RULE_LABELS = {
    "mean_all": "Mean of all admissible inflection points (default)",
    "mean_noR": "Mean of admissible inflection points, excluding the filling value",
    "max": "Maximum admissible inflection point (Khiari et al., 2001)",
}


def admissible_inflections(cubic_fits: dict[str, CubicFit]) -> dict[str, float]:
    """Inflection points Y* = -b/(3a) that are admissible ("in context").

    A nutrient expression is admissible when its Y* lies inside the range of
    yield values attached to the iterations of its own cumulative function,
    [min(x_vals), max(x_vals)]; all other expressions are extrapolations and
    are excluded from every cutoff rule.
    """
    out: dict[str, float] = {}
    for col, (coeffs, _r2_fit, x_vals, _y_vals) in cubic_fits.items():
        a, b = coeffs[0], coeffs[1]
        y_star = -b / (3 * a)
        if x_vals.min() <= y_star <= x_vals.max():
            out[col] = float(y_star)
    return out


def select_yield_cutoff(
    df: pd.DataFrame, cubic_fits: dict[str, CubicFit], rule: str = "mean_all"
) -> dict:
    """Map the cubic-fit inflection points (Eq. [12]: Y* = -b/(3a)) to a
    discrete Cate-Nelson yield cutoff.

    Admissible candidates are defined in ``admissible_inflections``. The
    continuous reference ``y_star_ref`` depends on ``rule``:

    * ``mean_all`` (default): mean of all admissible Y* (the working method of
      Magallanes-Quintanar et al., 2004);
    * ``mean_noR``: the same mean without the filling-value expression;
    * ``max``: the largest admissible Y* (literal rule of Khiari et al., 2001).

    ``y_star_ref`` is mapped to the discrete cutoff: the highest observed yield
    that does not exceed it. The high-yield subpopulation contains EVERY
    observation with yield >= cutoff, so observations that share the cutoff
    yield are never split between the two groups (v1.2.0; earlier versions
    could split tied observations at the cutoff).

    Returns a dict: {
        'cutoff', 'best_n1', 'high_df', 'y_star_ref', 'used_fallback',
        'warning', 'small_n1', 'rule', 'candidates', 'n2'
    }
    """
    if rule not in RULES:
        raise ValueError(f"rule must be one of {RULES}, got {rule!r}")

    candidates = admissible_inflections(cubic_fits)
    if rule == "mean_noR":
        used = {k: v for k, v in candidates.items() if k != "R"}
    elif rule == "max":
        used = {max(candidates, key=candidates.get): max(candidates.values())} if candidates else {}
    else:
        used = dict(candidates)

    warning = None
    used_fallback = False
    if used:
        y_star_ref = float(np.mean(list(used.values())))
    else:
        y_star_ref = float(df['yield'].quantile(0.75))
        used_fallback = True
        warning = "No valid cubic inflection point found; using 75th percentile as fallback."

    df_sorted_yields = sort_by_yield(df)
    n_obs = len(df_sorted_yields)
    yields_desc_arr = df_sorted_yields['yield'].values

    boundary_idx = n_obs - 3   # fallback: lowest cutoff that leaves >= 2 low-yield rows
    for n1 in range(2, n_obs - 1):
        if yields_desc_arr[n1 - 1] <= y_star_ref:
            boundary_idx = n1 - 1   # first match = highest boundary <= Y*
            break

    cutoff = float(yields_desc_arr[boundary_idx])
    # All observations with yield >= cutoff form the high-yield group
    # (tied observations are kept together).
    best_n1 = int((yields_desc_arr >= cutoff).sum())
    high_df = df_sorted_yields.iloc[:best_n1].copy()
    n2 = n_obs - best_n1
    if n2 < 2:
        msg = (f"Only {n2} observation(s) fall below the cutoff because of tied yields; "
               "the low-yield group is too small for a reliable critical value.")
        warning = msg if warning is None else f"{warning} {msg}"

    # Minimum high-yield sample size 3(d+1) (manuscript, Step 5): warn, do not block.
    d_plus_1 = len([c for c in df.columns if str(c).startswith('V_')])
    small_n1 = d_plus_1 > 0 and best_n1 < 3 * d_plus_1
    if small_n1:
        msg = (f"High-yield subpopulation has n1 = {best_n1} < 3(d+1) = {3 * d_plus_1}; "
               "the norms and the critical chi-square are provisional.")
        warning = msg if warning is None else f"{warning} {msg}"

    return {
        'cutoff': cutoff,
        'best_n1': best_n1,
        'high_df': high_df,
        'y_star_ref': y_star_ref,
        'used_fallback': used_fallback,
        'warning': warning,
        'small_n1': small_n1,
        'rule': rule,
        'candidates': candidates,
        'n2': n2,
    }


def compare_cutoff_rules(df: pd.DataFrame, cubic_fits: dict[str, CubicFit]) -> pd.DataFrame:
    """Cutoff, n1 and critical chi-square under each of the three rules, computed
    from the same cubic fits (Report Table 4 and the sensitivity panel)."""
    from .norms import critical_chi_square

    n = len(df)
    d_plus_1 = len([c for c in df.columns if str(c).startswith('V_')])
    rows = []
    for rule in RULES:
        res = select_yield_cutoff(df, cubic_fits, rule=rule)
        crit = float(critical_chi_square(1 - res['best_n1'] / n, d_plus_1)) if d_plus_1 else float('nan')
        rows.append({
            'Rule': rule,
            'Description': RULE_LABELS[rule],
            'Y*_ref': round(res['y_star_ref'], 3),
            'Cutoff': res['cutoff'],
            'n1': res['best_n1'],
            'n1/n (%)': round(100 * res['best_n1'] / n, 1),
            'Critical chi2': round(crit, 4),
            'Provisional (n1 < 3(d+1))': bool(res['small_n1']),
        })
    return pd.DataFrame(rows)


def tie_sensitivity(
    df: pd.DataFrame, nutrient_cols: list[str], rule: str = "mean_all"
) -> pd.DataFrame:
    """Re-run the cutoff selection under three conventions for tied yields:
    the recorded file order (the default), the reversed file order, and
    partitions that keep tied yields together (permutation invariant).

    ``df`` is the output of ``compute_vx`` (with the ``_src_order`` column
    written by ``validate_input`` when available). Returns one row per
    scenario; if no yield value is repeated all rows are identical.
    """
    from .norms import critical_chi_square

    n = len(df)
    d_plus_1 = len([c for c in df.columns if str(c).startswith('V_')])
    has_ties = bool(df['yield'].duplicated().any())
    scenarios = {
        'recorded file order': (df, 'file_order'),
        'reversed file order': (_reverse_order(df), 'file_order'),
        'tied yields kept together': (df, 'together'),
    }
    rows = []
    for name, (d_in, policy) in scenarios.items():
        var_df = get_cumulative_variance(d_in, nutrient_cols, tie_policy=policy)
        fits = fit_cubic_inflections(var_df, nutrient_cols)
        res = select_yield_cutoff(d_in, fits, rule=rule)
        crit = float(critical_chi_square(1 - res['best_n1'] / n, d_plus_1))
        rows.append({
            'Convention': name,
            'Tied yields in data': has_ties,
            'Cutoff': res['cutoff'],
            'n1': res['best_n1'],
            'Critical chi2': round(crit, 4),
        })
    return pd.DataFrame(rows)


def _reverse_order(df: pd.DataFrame) -> pd.DataFrame:
    from .validation import SRC_COL

    out = df.copy()
    if SRC_COL in out.columns:
        out[SRC_COL] = out[SRC_COL].max() - out[SRC_COL]
    else:
        out = out.iloc[::-1].reset_index(drop=True)
    return out


def select_representative_column(cubic_fits: dict[str, CubicFit], y_star_ref: float) -> str | None:
    """Pick the nutrient expression to display as the representative cubic
    fit overlay: the valid (in-range) candidate whose Y* is closest to the
    mean reference cutoff y_star_ref (since y_star_ref is itself a mean
    across candidates, no single nutrient matches it exactly).

    Falls back to the highest-R² fit among all cubic_fits if none are
    in-range (should rarely trigger).
    """
    best_col = None
    best_dist = None
    for col, (coeffs, _r2_fit, x_vals, _y_vals) in cubic_fits.items():
        a, b = coeffs[0], coeffs[1]
        if abs(a) <= 1e-12:
            continue
        y_star = -b / (3 * a)
        if not (x_vals.min() <= y_star <= x_vals.max()):
            continue
        dist = abs(y_star - y_star_ref)
        if best_dist is None or dist < best_dist:
            best_dist = dist
            best_col = col

    if best_col is None and cubic_fits:
        best_col = max(cubic_fits, key=lambda c: cubic_fits[c][1])

    return best_col
