"""Compare the 222 printed values of Table 1 of Khiari et al. (2001, Agron. J. 93:802-808)
(37 iterations x f_i and F_i^C for V_N, V_P, V_R2; khiari_printed_table1.csv) with the values
recalculated by cndpy from khiari.csv (khiari_recalc.csv, made by khiari_recalc.py).
Tolerance: half a unit of the last printed decimal (0.005)."""
import os, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__))
p = pd.read_csv(os.path.join(H, 'khiari_printed_table1.csv')); r = pd.read_csv(os.path.join(H, 'khiari_recalc.csv'))
m = {'f_VN': 'f_V_N', 'f_VP': 'f_V_P', 'f_VR2': 'f_V_R', 'FC_VN': 'FC_V_N', 'FC_VP': 'FC_V_P', 'FC_VR2': 'FC_V_R'}
rows = []
for a, b in m.items():
    for i in range(len(p)):
        rows.append(dict(iteration=int(p.iteration[i]), quantity=a, printed=p[a][i], recalculated=round(r[b][i], 4), abs_diff=abs(r[b][i] - p[a][i])))
t = pd.DataFrame(rows); t['within_0.005'] = t.abs_diff <= 0.005 + 1e-9
t.to_csv(os.path.join(H, 'khiari_comparison_222.csv'), index=False, float_format='%.4f')
ok = t[t['within_0.005']]
print('values:', len(t), '| within 0.005:', len(ok), '| max abs diff among these:', round(ok.abs_diff.max(), 5))
print(t[~t['within_0.005']].to_string(index=False))
