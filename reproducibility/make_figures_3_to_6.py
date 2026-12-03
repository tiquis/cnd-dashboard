import os, sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H,'..'))
import numpy as np, pandas as pd, cndpy
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import chi2
plt.rcParams.update({'font.family':'serif','font.size':13,'axes.labelsize':14,'mathtext.fontset':'dejavuserif'})
nut=["N","P","K","Ca","Mg"]
d=pd.read_csv(os.path.join(H,'..','nopal.csv')); clean,_=cndpy.validate_input(d,nut)
vx,dp1=cndpy.compute_vx(clean,nut); cv=cndpy.get_cumulative_variance(vx,nut)
fits=cndpy.fit_cubic_inflections(cv,nut); res=cndpy.select_yield_cutoff(vx,fits,rule="mean_all")
cut,yref=res['cutoff'],res['y_star_ref']
names={'N':'N','P':'P','K':'K','Ca':'Ca','Mg':'Mg','R':'R_d'}
lo,hi=19.4,52.0
def curve(co): y=np.linspace(12,54,300); return y,np.polyval(co,y)
# Fig A: Mg
co,r2,ys,fs=fits['Mg']; ystar=-co[1]/(3*co[0])
fig,ax=plt.subplots(figsize=(9,6))
ax.axvspan(lo,hi,color='0.93',zorder=0,label=f'Admissible yield range ({lo}-{hi} kg plant$^{{-1}}$)')
y,f=curve(co); ax.plot(y,f,'k-',lw=1.6,label='Cubic fit')
ax.plot(ys,fs,'k+',ms=9,mew=1.5,label='Cumulative variance ratio (observed)')
ax.axvline(cut,color='red',ls='--',lw=1.5,label=f'Discretized cutoff = {cut} kg plant$^{{-1}}$')
ax.axvline(ystar,color='blue',ls=':',lw=1.8,label=f'Inflection point of $V_{{Mg}}$ = {ystar:.2f}')
ax.text(0.98,0.04,f'$F_i^C(V_{{Mg}}) = {co[0]:.5f}\\,Y^3 {co[1]:+.5f}\\,Y^2 {co[2]:+.3f}\\,Y {co[3]:+.2f}$\n$R^2$ = {r2:.4f}; reference $Y^*_{{ref}}$ = {yref:.2f} (mean of 4 in-range inflection points)',transform=ax.transAxes,fontsize=10.5,va='bottom',ha='right',bbox=dict(fc='white',ec='0.7'))
ax.set_xlim(54,12); ax.set_ylim(0,106)
ax.set_xlabel('Fresh cladode yield, $Y$ (kg plant$^{-1}$)'); ax.set_ylabel('$F_i^C(V_{Mg})$ (%)')
ax.legend(loc='upper left',fontsize=10.5,frameon=True,framealpha=1,edgecolor='0.7').set_zorder(10)
plt.tight_layout(); plt.savefig('Cumulative_Variance_Ratio_Khiari_style_R3.png',dpi=300); plt.close()
# Fig B: all components
fig,axs=plt.subplots(2,3,figsize=(15,9),sharex=True)
order=['N','Ca','Mg','P','K','R']; mk={'N':'D','Ca':'x','Mg':'+','P':'s','K':'^','R':'o'}
for ax,k in zip(axs.ravel(),order):
    co,r2,ys,fs=fits[k]; yst=-co[1]/(3*co[0]); ok=lo<=yst<=hi
    ax.axvspan(lo,hi,color='0.93',zorder=0)
    y,f=curve(co); ax.plot(y,f,'k-',lw=1.3)
    ax.plot(ys,fs,mk[k],color='k',mfc='none' if k in('K','R') else 'k',ms=6.5,mew=1.2)
    ax.axvline(cut,color='red',ls='--',lw=1.3)
    sym={'N':'V_N','Ca':'V_{Ca}','Mg':'V_{Mg}','P':'V_P','K':'V_K','R':'V_R\\ (\\mathrm{filling\\ value})'}[k]
    if ok:
        ax.axvline(yst,color='blue',ls=':',lw=1.6); st='in range, used in mean'
        ax.set_title(f'${sym}$   $R^2$ = {r2:.3f}\n$Y^*$ = {yst:.1f}: {st}',fontsize=12)
    else:
        ax.set_title(f'${sym}$   $R^2$ = {r2:.3f}\n$Y^*$ = {yst:.1f}: extrapolated, outside range, excluded',fontsize=11.5)
    ax.set_xlim(54,12); ax.set_ylim(0,106)
for ax in axs[1]: ax.set_xlabel('Yield (kg plant$^{-1}$)')
for ax in axs[:,0]: ax.set_ylabel('$F_i^C(V_X)$ (%)')
fig.text(0.5,0.005,f'Grey band: admissible yield range ({lo}-{hi} kg plant$^{{-1}}$). Red dashed: discretized cutoff {cut}. Blue dotted: inflection point inside the range.',ha='center',fontsize=11)
plt.tight_layout(rect=(0,0.03,1,1)); plt.savefig('Cumulative_Variance_Ratio_AllComponents_R3.png',dpi=300); plt.close()
# Fig C: chi-square
hi_df=vx[vx['yield']>=cut]; norms=cndpy.compute_norms(hi_df,nut)
n=len(vx); n1=res['best_n1']; crit=cndpy.critical_chi_square(cndpy.low_yield_proportion(n,n1),dp1)
ind=cndpy.compute_indices(vx,nut,norms,crit)
r2=ind['CND_r2'].values; isref=(ind['yield']>=cut).values
order_=np.argsort(r2); r2s=r2[order_]; ref=isref[order_]; emp=np.arange(1,n+1)/n
gof=cndpy.chisquare_goodness_of_fit(ind,dp1)
bal=(r2<crit).sum(); bal_ref=((r2<crit)&isref).sum()
print('crit',crit,'gof',gof,'balanced all',bal,'balanced ref',bal_ref,'n1',n1)
fig,ax=plt.subplots(figsize=(9.5,6.3))
x=np.linspace(0,r2.max()*1.1,500); ax.plot(x,chi2.cdf(x,dp1),'k-',lw=1.8,label=f'Theoretical $\\chi^2$({dp1}) CDF (approximate reference)')
ax.plot(r2s[ref],emp[ref],'ko',ms=7,label=f'Empirical CDF, reference (high-yield) observations (n$_1$ = {n1})')
ax.plot(r2s[~ref],emp[~ref],'o',mfc='white',mec='k',ms=7,label=f'Empirical CDF, other observations (n = {n-n1})')
ax.axvline(crit,color='red',ls='--',lw=1.4); ax.axhline(n1/n,color='red',ls='--',lw=1.4)
ax.annotate(f'critical $r^2$ = {crit:.4f}\n(cutoff probability $n_1/n$ = {n1/n:.3f})',xy=(crit,n1/n),xytext=(8.5,0.18),fontsize=11,arrowprops=dict(arrowstyle='->',color='red'))
ax.text(0.97,0.64,f'Observed proportion with $r^2$ < critical: {bal}/{n} = {bal/n:.3f}\n(of which {bal_ref}/{n1} reference observations)\nGoodness of fit $R^2$ = {gof:.4f} (descriptive only)\nFully specified $\\chi^2$: KS $p$ = 0.121, AD $p$ = 0.006\nWhole-procedure simulation: KS $p$ = 0.37, AD $p$ = 0.21\nReference observations also define the norms',transform=ax.transAxes,fontsize=10.5,ha='right',va='top',bbox=dict(fc='white',ec='0.7'))
ax.set_xlabel('$\\chi^2$ or CND $r^2$'); ax.set_ylabel('Cumulative distribution function')
ax.legend(loc='lower right',fontsize=10,frameon=False); ax.set_ylim(-0.02,1.04)
plt.tight_layout(); plt.savefig('CND_ChiSquare_CDF_df6_R3.png',dpi=300); plt.close()
