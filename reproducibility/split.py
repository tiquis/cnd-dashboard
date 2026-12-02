"""Split-sample checks (systematic alternate-rank halves and 2000 random stratified splits;
adjacent yield-rank pairs assigned at random to the two halves). Usage: python split.py nopal|maiz"""
import sys
from common import *
name = sys.argv[1]; df = load(name); n = len(df); rng = np.random.default_rng(SEED)
srt = df.sort_values('yield', ascending=False, kind='mergesort').reset_index(drop=True)
def nv(m): return np.array([m['norms'][f'V_{c}'] for c in COMPS])
def run(ia, ib):
    a = pipeline(srt.iloc[ia].reset_index(drop=True))['mean_all']; b = pipeline(srt.iloc[ib].reset_index(drop=True))['mean_all']
    return a, b
half = n // 2
pub = None
for phase in (0, 1):
    ia = list(range(phase, n, 2)); ib = list(range(1 - phase, n, 2))
    a, b = run(ia, ib); d = np.abs(nv(a) - nv(b))
    print(f'SYSTEMATIC alternate-rank split (phase {phase}): cutoffs {a["cutoff"]} vs {b["cutoff"]}; n1 {a["n1"]} vs {b["n1"]} (of {half}); chi2 {a["crit"]:.3f} vs {b["crit"]:.3f}; |dV*| min {d.min():.3f} max {d.max():.3f}; RMS {np.sqrt((d**2).mean()):.3f}')
R = []
for r in range(2000):
    ia = []; ib = []
    for p in range(0, n - n % 2, 2):
        if rng.random() < .5: ia.append(p); ib.append(p + 1)
        else: ia.append(p + 1); ib.append(p)
    a, b = run(ia, ib); d = np.abs(nv(a) - nv(b))
    R.append(dict(cA=a['cutoff'], cB=b['cutoff'], n1A=a['n1'], n1B=b['n1'], xA=a['crit'], xB=b['crit'], dmax=d.max(), drms=np.sqrt((d ** 2).mean())))
R = pd.DataFrame(R); R.to_csv(f'split_random_{name}.csv', index=False)
dc = (R.cA - R.cB).abs(); allc = pd.concat([R.cA, R.cB]); alln = pd.concat([R.n1A, R.n1B]); allx = pd.concat([R.xA, R.xB])
print(f'RANDOM stratified splits: 2000 repetitions, seed {SEED}, halves of n={half}')
print(' |cutoff A - cutoff B|: median %.2f [2.5,97.5] %s ; share > 3 units: %.1f%%' % (dc.median(), np.round(np.percentile(dc, [2.5, 97.5]), 2), 100 * (dc > 3).mean()))
print(' cutoff (all halves): median %.3g [%.3g, %.3g]' % (allc.median(), *np.percentile(allc, [2.5, 97.5])))
print(' n1 of a half: median %.0f [%.0f, %.0f]; share of halves with n1 < 3(d+1)=18: %.1f%%' % (alln.median(), *np.percentile(alln, [2.5, 97.5]), 100 * (alln < 18).mean()))
print(' crit chi2: median %.3f [%.3f, %.3f]' % (allx.median(), *np.percentile(allx, [2.5, 97.5])))
print(' RMS |dV*| between halves: median %.3f [%.3f, %.3f]; max |dV*|: median %.3f' % (R.drms.median(), *np.percentile(R.drms, [2.5, 97.5]), R.dmax.median()))
sys_split = np.abs(R.cA - R.cB)
