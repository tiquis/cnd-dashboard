"""Full-pipeline bootstrap (B = 2000, seed 20261029) of the three cutoff rules, with
component-specific norm intervals, propagation to classification and to the nutrient
ranking of the ORIGINAL observations, and the tied-yields-together variant.
Usage: python boot.py nopal | python boot.py maiz"""
import sys
from common import *
name = sys.argv[1]; B = 2000
df = load(name); n = len(df); rng = np.random.default_rng(SEED)
dp1 = len(NUT) + 1; minn1 = 3 * dp1
full = pipeline(df, rules=RULES)
vx_full = full['_vx']
I_f, r2_f = r2_and_I(vx_full, full['mean_all']['norms'])
bal_full = r2_f < full['mean_all']['crit']
top_full = np.abs(I_f).argmax(axis=1)
rows = []; stab_bal = np.zeros(n); stab_top = np.zeros(n); agree = []; sign_flip = np.zeros(n)
rows_tog = []
for b in range(B):
    idx = rng.integers(0, n, n)
    s = df.iloc[idx].reset_index(drop=True)
    o = pipeline(s, rules=RULES)
    for rule in RULES:
        m = o[rule]
        rows.append(dict(b=b, rule=rule, cutoff=m['cutoff'], n1=m['n1'], crit=m['crit'], yref=m['yref'],
                         fallback=m['fallback'], ncand=len(m['n_used']),
                         **{k: v for k, v in m['norms'].items()}))
    m = o['mean_all']
    I, r2 = r2_and_I(vx_full, m['norms'])
    bal = r2 < m['crit']
    stab_bal += bal; agree.append((bal == bal_full).mean())
    stab_top += (np.abs(I).argmax(axis=1) == top_full)
    t = pipeline(s, rules=('mean_all',), tie_policy='together')['mean_all']
    rows_tog.append(dict(b=b, cutoff=t['cutoff'], n1=t['n1'], crit=t['crit']))
R = pd.DataFrame(rows); R.to_csv(f'boot_{name}.csv', index=False)
T = pd.DataFrame(rows_tog); T.to_csv(f'boot_together_{name}.csv', index=False)
pd.DataFrame(dict(obs=np.arange(1, n + 1), yield_=df['yield'], balanced_full=bal_full,
                  p_balanced=stab_bal / B, top_component_full=[COMPS[k] for k in top_full],
                  p_same_top=stab_top / B)).to_csv(f'boot_stability_{name}.csv', index=False)
# single-observation (leave-one-out) sensitivity of the three rules
loo = []
for i in range(n):
    o = pipeline(df.drop(index=i).reset_index(drop=True), rules=RULES)
    for rule in RULES:
        loo.append(dict(i=i + 1, rule=rule, cutoff=o[rule]['cutoff'], n1=o[rule]['n1']))
L = pd.DataFrame(loo); L.to_csv(f'loo_rules_{name}.csv', index=False)
q = lambda s_: np.percentile(s_, [2.5, 50, 97.5])
print(f'##### {name}  B={B} seed={SEED}  valid resamples={R.b.nunique()}')
for rule in RULES:
    g = R[R.rule == rule]; f = full[rule]; l = L[L.rule == rule]
    print(f'-- {rule}: full-data cutoff={f["cutoff"]} n1={f["n1"]} chi2={f["crit"]:.4f} (continuous reference {f["yref"]:.3f})')
    print('   cutoff  median[2.5,97.5]=%.2f [%.2f, %.2f]  SD=%.3f' % (q(g.cutoff)[1], q(g.cutoff)[0], q(g.cutoff)[2], g.cutoff.std()))
    print('   n1      median[2.5,97.5]=%.0f [%.0f, %.0f]  SD=%.2f  P(n1<%d)=%.3f' % (q(g.n1)[1], q(g.n1)[0], q(g.n1)[2], g.n1.std(), minn1, (g.n1 < minn1).mean()))
    print('   chi2    median[2.5,97.5]=%.3f [%.3f, %.3f]  SD=%.3f' % (q(g.crit)[1], q(g.crit)[0], q(g.crit)[2], g.crit.std()))
    print('   fallback(75th pct) used in %.1f%% ; mean #admissible expressions=%.2f' % (100 * g.fallback.mean(), g.ncand.mean()))
    print('   single-obs LOO: cutoff range %.1f-%.1f (SD %.3f), n1 range %d-%d, distinct cutoffs=%d' % (l.cutoff.min(), l.cutoff.max(), l.cutoff.std(), l.n1.min(), l.n1.max(), l.cutoff.nunique()))
g = R[R.rule == 'mean_all']; fn = full['mean_all']['norms']
print('-- adopted rule: component-specific bootstrap 95% percentile intervals of the norms (full-data value in brackets)')
for c in COMPS:
    for k, lab in ((f'V_{c}', 'V*'), (f'SD_{c}', 'SD*')):
        lo, md, hi = q(g[k]); print(f'   {lab}_{c:<2s} [{fn[k]:+.5f}]  median {md:+.5f}  95% [{lo:+.5f}, {hi:+.5f}]  half-width {(hi-lo)/2:.4f}')
print('-- propagation to the original observations (adopted rule, B resamples):')
print('   mean agreement of balanced/imbalanced class with the full-data class = %.3f (2.5-97.5%%: %s)' % (np.mean(agree), np.round(np.percentile(agree, [2.5, 97.5]), 3)))
pb = stab_bal / B; unstable = ((pb > .2) & (pb < .8)).sum()
print('   observations classified the same way in < 80%% of resamples: %d of %d' % (((np.where(bal_full, pb, 1 - pb)) < .8).sum(), n))
print('   share of observations whose component with the largest |I| equals the full-data one in >= 80%% of resamples: %.2f' % ((stab_top / B >= .8).mean()))
print('-- tied yields kept together (adopted rule): cutoff median[2.5,97.5]=%.2f [%.2f, %.2f]  n1 median[2.5,97.5]=%.0f [%.0f, %.0f]  chi2 median=%.3f ; share of resamples with a different cutoff than file-order variant = %.3f' % (
    q(T.cutoff)[1], q(T.cutoff)[0], q(T.cutoff)[2], q(T.n1)[1], q(T.n1)[0], q(T.n1)[2], T.crit.median(),
    (T.cutoff.values != g.cutoff.values).mean()))
