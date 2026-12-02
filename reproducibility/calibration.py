"""Whole-procedure simulation of the null (composition independent of yield) to calibrate the
chi-square(d+1) reference: distribution of KS D, Anderson-Darling A^2 and ECDF R^2 when norms are
estimated from the same data. Usage: python calibration.py nopal|maiz   (B = 1000)"""
import sys
from common import *
name = sys.argv[1]; B = 1000
df = load(name); n = len(df); rng = np.random.default_rng(SEED)
o = pipeline(df); m = o['mean_all']; vx = o['_vx']; dp1 = o['_dp1']
_, r2o = r2_and_I(vx, m['norms'])
def stat_ks(r2): return stats.kstest(r2, stats.chi2(dp1).cdf).statistic
def stat_ad(r2):
    x = np.sort(r2); F = stats.chi2.cdf(x, dp1); k = np.arange(1, len(x) + 1)
    return -len(x) - np.sum((2 * k - 1) / len(x) * (np.log(F) + np.log(1 - F[::-1])))
def stat_r2(r2): return cndpy.chisquare_goodness_of_fit(pd.DataFrame({'CND_r2': r2}), dp1)
obs = dict(D=stat_ks(r2o), A2=stat_ad(r2o), R2=stat_r2(r2o), bal=float((r2o < m['crit']).mean()), n1=m['n1'])
V = vx[[f'V_{c}' for c in COMPS]].to_numpy(); mu = V.mean(0); S = np.cov(V.T)
w, E = np.linalg.eigh(S); idx = np.argsort(w)[::-1][:dp1 - 1]; L = E[:, idx] * np.sqrt(np.clip(w[idx], 0, None))
rows = []
for b in range(B):
    z = mu + rng.standard_normal((n, dp1 - 1)) @ L.T          # clr vectors, sum zero
    comp = 100 * np.exp(z) / np.exp(z).sum(1, keepdims=True)
    sim = pd.DataFrame(comp[:, :dp1 - 1], columns=NUT); sim.insert(0, 'yield', rng.permutation(df['yield'].to_numpy()))
    try:
        s = pipeline(sim)['mean_all']; vs = cndpy.compute_vx(sim.copy(), NUT)[0]
        _, r2 = r2_and_I(vs, s['norms'])
        rows.append(dict(D=stat_ks(r2), A2=stat_ad(r2), R2=stat_r2(r2), bal=float((r2 < s['crit']).mean()), n1=s['n1'], cutoff=s['cutoff']))
    except Exception:
        pass
R = pd.DataFrame(rows); R.to_csv(f'calibration_{name}.csv', index=False)
print(f'##### {name}: whole-procedure null simulation, B={len(R)} valid of {B}, seed {SEED}')
print('   (compositions ~ multivariate normal in clr space with the sample mean and covariance; yields randomly permuted among observations)')
for k, lab, tail in (('D', 'KS D', 'upper'), ('A2', 'AD A2', 'upper'), ('R2', 'ECDF R2', 'lower')):
    p = ((R[k] >= obs[k]).mean() if tail == 'upper' else (R[k] <= obs[k]).mean())
    print(f'   {lab}: observed {obs[k]:.4f}; null median {R[k].median():.4f} [2.5%, 97.5%] = [{R[k].quantile(.025):.4f}, {R[k].quantile(.975):.4f}]; simulated {tail}-tail p = {(p*len(R)+1)/(len(R)+1):.4f}')
print(f'   share classified balanced: observed {obs["bal"]:.3f}; null median {R.bal.median():.3f} [{R.bal.quantile(.025):.3f}, {R.bal.quantile(.975):.3f}] (nominal n1/n at each simulated n1: mean {np.mean(R.n1)/n:.3f})')
