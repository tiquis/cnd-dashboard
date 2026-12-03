import sys, numpy as np, pandas as pd
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import cndpy
def run(path, tag):
    df=pd.read_csv(path); nut=[c for c in df.select_dtypes(include=np.number).columns if c!='yield']
    df,_=cndpy.validate_input(df,nut); df,d1=cndpy.compute_vx(df,nut)
    var=cndpy.get_cumulative_variance(df,nut); fits=cndpy.fit_cubic_inflections(var,nut)
    print(f'== {tag}')
    for col,(c,r2,xv,yv) in fits.items():
        xv=np.asarray(xv,float); yv=np.asarray(yv,float)
        res=yv-np.polyval(c,xv)
        o=np.argsort(xv); r=res[o]
        sg=np.sign(r); runs=1+np.sum(sg[1:]!=sg[:-1]); n=len(r)
        npos=(sg>0).sum(); nneg=(sg<0).sum()
        mu=2*npos*nneg/n+1; sd=np.sqrt((mu-1)*(mu-2)/(n-1)) if n>1 else np.nan
        z=(runs-mu)/sd if sd>0 else np.nan
        ac=np.corrcoef(r[:-1],r[1:])[0,1]
        xs=np.linspace(xv.min(),xv.max(),400); fy=np.polyval(c,xs); dy=np.diff(fy)
        mono = 'increasing' if (dy>=0).all() else ('decreasing' if (dy<=0).all() else 'non-monotone')
        print(f'{col:3s} n={n:2d} R2={r2:.3f} maxabsres={np.abs(res).max():.2f} runs={runs} (exp {mu:.1f}, z={z:.2f}) lag1={ac:.2f} fit_range=[{fy.min():.1f},{fy.max():.1f}] {mono}')
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'); run(os.path.join(D,'nopal.csv'),'nopal'); run(os.path.join(D,'maiz.csv'),'maize')
