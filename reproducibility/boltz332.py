import os
"""Cubic-fit R2 of the cumulative variance ratio, 332-record historical dataset, with bootstrap CIs."""
import sys; sys.path.insert(0,'.')
from common import *
d=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'boltz332.csv')) if len(sys.argv)<2 else pd.read_csv(sys.argv[1])
def fit(df):
    dd,_=cndpy.compute_vx(df.copy(),NUT)
    return fit_cubic_inflections(cndpy.get_cumulative_variance(dd,NUT),NUT)
f0=fit(d)
print('n =',len(d)); 
for k in NUT: print(k,'R2 = %.5f'%f0[k][1],'inflection Y* = %.2f'%(-f0[k][0][1]/(3*f0[k][0][0])))
rng=np.random.default_rng(SEED); B=2000; R=[]
for b in range(B):
    s=d.iloc[rng.integers(0,len(d),len(d))].reset_index(drop=True)
    try: f=fit(s); R.append([f[k][1] for k in NUT])
    except Exception: pass
R=np.array(R); print('valid',len(R),'of',B)
for i,k in enumerate(NUT): print(k,'bootstrap 95%% percentile CI R2: [%.4f, %.4f]'%tuple(np.percentile(R[:,i],[2.5,97.5])))
