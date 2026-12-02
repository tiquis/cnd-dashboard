"""Descriptive statistics, norm agreement per component, group summaries of r^2, cubic fits,
and goodness-of-fit tests (nopal and maize, adopted rule)."""
from common import *
PUB = {  # published norms (Magallanes-Quintanar et al. 2004, nopal; Magallanes-Quintanar et al. 2006, maize)
 'nopal': dict(V=dict(N=-1.13336, P=-2.26110, K=0.36715, Ca=0.37021, Mg=-0.72570, R=3.38281),
               SD=dict(N=0.0766, P=0.1093, K=0.2329, Ca=0.1047, Mg=0.1413, R=0.0833)),
 'maiz': dict(V=dict(N=0.462, P=-1.690, K=-0.259, Ca=-0.866, Mg=-1.686, R=4.040),
              SD=dict(N=0.117, P=0.119, K=0.097, Ca=0.087, Mg=0.176, R=0.091))}
def ccc(x, y):
    x, y = np.asarray(x), np.asarray(y)
    return 2 * np.cov(x, y, ddof=0)[0, 1] / (x.var() + y.var() + (x.mean() - y.mean()) ** 2)
for name in ('nopal', 'maiz'):
    df = load(name); n = len(df); o = pipeline(df, rules=RULES); m = o['mean_all']; vx = o['_vx']
    print(f'############ {name}  n={n}  d+1={o["_dp1"]}')
    print('-- descriptive statistics (raw data; nutrients in % of dry matter)')
    for c in ['yield'] + NUT:
        s = df[c]; print(f'   {c:5s} mean {s.mean():.4f}  SD {s.std():.4f}  min {s.min():.4f}  max {s.max():.4f}  CV {100*s.std()/s.mean():.1f}%')
    print(f'   yields tied: {int(df["yield"].duplicated(keep=False).sum())} observations ({sorted(df["yield"][df["yield"].duplicated(keep=False)].unique())})')
    print('-- cubic fits (full precision) and admissible inflection points; iteration yield range %.1f-%.1f; observed range %.1f-%.1f' % (
        min(v[2].min() for v in o['_fits'].values()), max(v[2].max() for v in o['_fits'].values()), df['yield'].min(), df['yield'].max()))
    for c, (co, r2, x, y) in o['_fits'].items():
        ys = -co[1] / (3 * co[0]); ok = x.min() <= ys <= x.max()
        print(f'   V_{c:<2s} a={co[0]:+.4e} b={co[1]:+.5f} c={co[2]:+.4f} d={co[3]:+.3f}  R2={r2:.3f}  Y*={ys:.3f}  {"admissible" if ok else "EXCLUDED (extrapolated)"}  ({len(x)} regression points)')
    print(f'   continuous reference Y*_ref={m["yref"]:.4f}  discrete cutoff={m["cutoff"]}  n1={m["n1"]}  crit={m["crit"]:.4f}')
    print('-- agreement with published norms (dashboard minus published)')
    vd = np.array([m['norms'][f'V_{c}'] for c in COMPS]); vp = np.array([PUB[name]['V'][c] for c in COMPS])
    sd = np.array([m['norms'][f'SD_{c}'] for c in COMPS]); sp = np.array([PUB[name]['SD'][c] for c in COMPS])
    for c, a, b, e, f in zip(COMPS, vd, vp, sd, sp):
        print(f'   {c:2s} V* {a:+.5f} vs {b:+.5f} |d|={abs(a-b):.4f} ; SD* {e:.5f} vs {f:.4f} |d|={abs(e-f):.4f}')
    print(f'   V*: RMSE={np.sqrt(((vd-vp)**2).mean()):.4f} MAE={np.abs(vd-vp).mean():.4f} Lin CCC={ccc(vd,vp):.5f}  (range of published V*: {vp.min():+.3f} to {vp.max():+.3f}; mean abs {np.abs(vp).mean():.3f})')
    print(f'   SD*: RMSE={np.sqrt(((sd-sp)**2).mean()):.4f} MAE={np.abs(sd-sp).mean():.4f} Lin CCC={ccc(sd,sp):.4f}')
    I, r2 = r2_and_I(vx, m['norms']); bal = r2 < m['crit']; high = df['yield'].to_numpy() >= m['cutoff']
    dp1 = o['_dp1']
    print(f'-- full-data classification: balanced {bal.sum()}/{n}; high-yield group n1={high.sum()}')
    print(f'   2x2 (rows high/low yield; columns balanced/imbalanced): high [{int((bal&high).sum())},{int((~bal&high).sum())}]  low [{int((bal&~high).sum())},{int((~bal&~high).sum())}]')
    print(f'   r2 high-yield group: median {np.median(r2[high]):.2f} IQR {np.percentile(r2[high],25):.2f}-{np.percentile(r2[high],75):.2f}; mean {r2[high].mean():.4f} (theory (d+1)(n1-1)/n1 = {dp1*(high.sum()-1)/high.sum():.4f})')
    print(f'   r2 low-yield group:  median {np.median(r2[~high]):.2f} IQR {np.percentile(r2[~high],25):.2f}-{np.percentile(r2[~high],75):.2f}; mean {r2[~high].mean():.2f}')
    print(f'   high-yield observations with r2 >= critical (classified imbalanced): {int((~bal & high).sum())} of {high.sum()}')
    print(f'   weighted zero-sum check: max |sum SD*_X I_X| = {np.abs((I*sd).sum(1)).max():.2e} ; mean |sum I_X| = {np.abs(I.sum(1)).mean():.3f}')
    imb = ~bal
    top = np.abs(I).argmax(axis=1)
    print(f'   among {imb.sum()} imbalanced observations, component with largest |I| (positive/negative sign):')
    for k, c in enumerate(COMPS):
        sel = imb & (top == k)
        print(f'     {c:2s}: {int(sel.sum())}  (+ {int((sel & (I[:,k]>0)).sum())}, - {int((sel & (I[:,k]<0)).sum())})')
    for lab, col in (('Kolmogorov-Smirnov', 'ks'), ('Anderson-Darling', 'ad')):
        kp = {'df': dp1, 'loc': 0, 'scale': 1}
        g = stats.goodness_of_fit(stats.chi2, r2, known_params=kp, statistic=col, n_mc_samples=19999, random_state=SEED)
        print(f'   {lab}: statistic {g.statistic:.4f}, Monte Carlo p = {g.pvalue:.4f} (19999 samples); exact KS p = {stats.kstest(r2, stats.chi2(dp1).cdf).pvalue:.4f}' if col == 'ks' else f'   {lab}: statistic {g.statistic:.4f}, Monte Carlo p = {g.pvalue:.4f} (19999 samples)')
    print(f'   ECDF-vs-CDF R2 = {cndpy.chisquare_goodness_of_fit(pd.DataFrame({"CND_r2": r2}), dp1):.4f}')
