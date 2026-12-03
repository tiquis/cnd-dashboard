import sys, pandas as pd, numpy as np
import os; HERE=os.path.dirname(os.path.abspath(__file__))
ROOT=HERE
while not os.path.isdir(os.path.join(ROOT,'cndpy')) and os.path.dirname(ROOT)!=ROOT: ROOT=os.path.dirname(ROOT)
sys.path.insert(0, ROOT)  # finds cndpy in the repository root or the supplementary folder
import cndpy
# usage: python gen_reports.py [csv] [tag] [unit]; defaults: nopal.csv in the root, tag nopal, unit kg plant-1
src = sys.argv[1] if len(sys.argv)>1 else os.path.join(ROOT,'nopal.csv')
tag = sys.argv[2] if len(sys.argv)>2 else 'nopal'
unit = sys.argv[3] if len(sys.argv)>3 else 'kg plant⁻¹'
rule='mean_all'
df_raw=pd.read_csv(src)
nut=[c for c in df_raw.select_dtypes(include=np.number).columns if c!='yield']
n_input=len(df_raw)
df_raw,_=cndpy.validate_input(df_raw,nut)
df,d1=cndpy.compute_vx(df_raw,nut)
var_df=cndpy.get_cumulative_variance(df,nut)
fits=cndpy.fit_cubic_inflections(var_df,nut)
cr=cndpy.select_yield_cutoff(df,fits,rule=rule)
rt=cndpy.compare_cutoff_rules(df,fits)
tt=cndpy.tie_sensitivity(df,nut,rule=rule)
w=[]
if cr['warning']: w.append(cr['warning'])
if tt['Tied yields in data'].iloc[0] and tt[['Cutoff','n1']].drop_duplicates().shape[0]>1:
    w.append("The result depends on how tied yields are ordered (see Table 4b): cutoff/n1 differ between conventions.")
n=len(df); hi=cr['high_df']; norms=cndpy.compute_norms(hi,nut)
pl=cndpy.low_yield_proportion(n,len(hi)); crit=cndpy.critical_chi_square(pl,d1)
idx=cndpy.compute_indices(df,nut,norms,crit)
idx['Most_Limiting']=cndpy.largest_deviation_nutrient(idx,nut)
idx['Rank_Limiting']=idx.apply(lambda r: cndpy.rank_limiting_nutrients(r,nut),axis=1)
rows=[]
for col in nut+['R']:
    if col not in fits: continue
    c,r2,xv,_=fits[col]; ys=-c[1]/(3*c[0]) if abs(c[0])>1e-12 else None
    ok=(xv.min()<=ys<=xv.max()) if ys is not None else False
    rows.append({'Nutrient':f'Fᶜᵢ(Vₓ) = V{col}','a':round(c[0],6),'b':round(c[1],5),'c':round(c[2],4),'d':round(c[3],3),'R²':round(r2,3),'Y* = −b/3a':round(ys,3) if ys is not None else 'N/A','Valid':'Yes' if ok else 'No'})
cdf=pd.DataFrame(rows)
kw=dict(n_total=n,high_df=hi,nutrient_cols=nut,cutoff=cr['cutoff'],yield_unit=unit,d_plus_1=d1,critical_r2=crit,norms=norms,indices_df=idx,y_star_ref=cr['y_star_ref'],rule_label=cndpy.RULE_LABELS[rule],rule_table=rt,tie_table=tt,warnings=w,n_input=n_input)
open(os.path.join(HERE,f'CND_Report_{tag}.pdf'),'wb').write(cndpy.build_pdf_report(cubic_fits=fits,prop_low=pl,**kw))
open(os.path.join(HERE,f'CND_Results_{tag}.xlsx'),'wb').write(cndpy.build_excel_report(cubic_df=cdf,**kw))
print(tag,n,len(hi),cr['cutoff'],round(crit,4),w)
