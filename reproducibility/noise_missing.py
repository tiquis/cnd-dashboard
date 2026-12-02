"""Noise, missing-data and sample-size convergence simulations with cndpy v1.2.0 (seed 20261029).
Usage: python noise_missing.py nopal|maiz"""
import sys
from common import *
name = sys.argv[1]; df = load(name); n = len(df); B = 500; rng = np.random.default_rng(SEED)
full = pipeline(df)['mean_all']
def q(s): return np.percentile(s, [2.5, 50, 97.5])
def report(label, rows):
    R = pd.DataFrame(rows)
    if R.empty: print(f'   {label}: no valid runs'); return
    print(f'   {label}: runs={len(R)} cutoff(discrete) median [2.5,97.5] = {q(R.cutoff)[1]:.3g} [{q(R.cutoff)[0]:.3g}, {q(R.cutoff)[2]:.3g}] ; '
          f'continuous reference median [{q(R.yref)[0]:.3g}, {q(R.yref)[2]:.3g}] ; n1 median {q(R.n1)[1]:.0f} [{q(R.n1)[0]:.0f}, {q(R.n1)[2]:.0f}] ; '
          f'chi2 median {q(R.crit)[1]:.3f} [{q(R.crit)[0]:.3f}, {q(R.crit)[2]:.3f}] ; distinct discrete cutoffs {R.cutoff.nunique()}')
    return R
print(f'##### {name}: n={n}; full-data cutoff {full["cutoff"]} (continuous {full["yref"]:.3f}), n1={full["n1"]}, chi2={full["crit"]:.4f}')
print('-- multiplicative noise on the nutrient concentrations (yield unperturbed): X* = X (1 + s e), e ~ N(0,1)')
for kind in ('independent per cell', 'systematic per nutrient (one e per nutrient and run)'):
    for s_ in (0.02, 0.05):
        rows = []
        for _ in range(B):
            d2 = df.copy()
            if kind.startswith('independent'): fac = 1 + s_ * rng.standard_normal((n, len(NUT)))
            else: fac = np.tile(1 + s_ * rng.standard_normal(len(NUT)), (n, 1))
            d2[NUT] = d2[NUT].to_numpy() * fac
            d2, rep = cndpy.validate_input(d2, NUT)
            if len(d2) < 6: continue
            m = pipeline(d2)['mean_all']; rows.append(dict(cutoff=m['cutoff'], yref=m['yref'], n1=m['n1'], crit=m['crit']))
        report(f'{kind}, s={s_:.0%}', rows)
print('-- missing completely at random in the nutrient cells; incomplete rows deleted (validate_input)')
for rate in (0.02, 0.05, 0.10):
    rows = []; kept = []
    for _ in range(B):
        d2 = df.copy(); mask = rng.random((n, len(NUT))) < rate
        vals = d2[NUT].to_numpy(dtype=float).copy(); vals[mask] = np.nan; d2[NUT] = vals
        d2, rep = cndpy.validate_input(d2, NUT); kept.append(len(d2))
        if len(d2) < 6: continue
        m = pipeline(d2)['mean_all']; rows.append(dict(cutoff=m['cutoff'], yref=m['yref'], n1=m['n1'], crit=m['crit']))
    print(f'   rate {rate:.0%}: rows kept median {np.median(kept):.0f} [{np.percentile(kept,2.5):.0f}, {np.percentile(kept,97.5):.0f}] of {n} (expected {n*(1-rate)**len(NUT):.1f} under independent missingness)')
    report(f'rate {rate:.0%}', rows)
print('-- convergence: random subsamples without replacement (B = 300 per size)')
sizes = (15, 20, 25, 30, 34) if name == 'nopal' else (20, 30, 40, 50, 60, 70)
for k in sizes:
    rows = []
    for _ in range(300):
        s = df.iloc[rng.choice(n, k, replace=False)].reset_index(drop=True)
        m = pipeline(s)['mean_all']; rows.append(dict(cutoff=m['cutoff'], yref=m['yref'], n1=m['n1'], crit=m['crit']))
    R = pd.DataFrame(rows)
    print(f'   n={k:3d}: cutoff median {R.cutoff.median():.3g} IQR {R.cutoff.quantile(.75)-R.cutoff.quantile(.25):.3g} 95% width {q(R.cutoff)[2]-q(R.cutoff)[0]:.3g}; '
          f'n1 median {R.n1.median():.0f} [{q(R.n1)[0]:.0f}, {q(R.n1)[2]:.0f}]; chi2 95% [{q(R.crit)[0]:.2f}, {q(R.crit)[2]:.2f}] width {q(R.crit)[2]-q(R.crit)[0]:.2f}')
