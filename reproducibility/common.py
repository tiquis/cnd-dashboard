"""Shared helpers for the reproducibility scripts (cndpy v1.2.0)."""
import os, sys, warnings
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import numpy as np, pandas as pd
from scipy import stats
import cndpy
from cndpy.cutoff import select_yield_cutoff, fit_cubic_inflections, RULES
from cndpy.norms import compute_norms, critical_chi_square, low_yield_proportion
from cndpy.diagnosis import compute_indices

NUT = ['N', 'P', 'K', 'Ca', 'Mg']
COMPS = NUT + ['R']
SEED = 20261029
CRIT_DF_OFFSET = 1   # chi-square df = d + 1 (default convention)


def load(name):
    return pd.read_csv(os.path.join(HERE, f'{name}.csv'))


def pipeline(df, rules=('mean_all',), tie_policy='file_order', nut=NUT):
    """Full pipeline on a (valid) data frame. Returns {rule: dict} plus 'vx'."""
    d, dp1 = cndpy.compute_vx(df.copy(), nut)
    var_df = cndpy.get_cumulative_variance(d, nut, tie_policy=tie_policy)
    fits = fit_cubic_inflections(var_df, nut)
    n = len(d)
    out = {'_vx': d, '_dp1': dp1, '_fits': fits}
    for rule in rules:
        r = select_yield_cutoff(d, fits, rule=rule)
        norms = compute_norms(r['high_df'], nut)
        crit = float(critical_chi_square(low_yield_proportion(n, r['best_n1']), dp1))
        out[rule] = dict(cutoff=r['cutoff'], n1=r['best_n1'], crit=crit, norms=norms,
                         yref=r['y_star_ref'], fallback=r['used_fallback'],
                         ncand=len(r['candidates']) if rule == 'mean_all' else None,
                         n_used=r['candidates'])
    return out


def r2_and_I(vx, norms, nut=NUT):
    """Indices I_X and r^2 of the rows of ``vx`` under the given norms (no rounding of SDs)."""
    comps = nut + ['R']
    I = np.column_stack([(vx[f'V_{c}'].to_numpy() - norms[f'V_{c}']) / norms[f'SD_{c}'] for c in comps])
    return I, (I ** 2).sum(axis=1)


def newcombe(a, b, c, d, z=1.959964):
    """Newcombe hybrid-score 95% CI for p1-p2 (a/b vs c/d)."""
    def wil(x, nn):
        ph = x / nn; den = 1 + z * z / nn; ctr = (ph + z * z / (2 * nn)) / den
        hw = z * np.sqrt(ph * (1 - ph) / nn + z * z / (4 * nn * nn)) / den
        return ctr - hw, ctr + hw
    l1, u1 = wil(a, b); l2, u2 = wil(c, d); p1, p2 = a / b, c / d
    return (p1 - p2, (p1 - p2) - np.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2),
            (p1 - p2) + np.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2))
