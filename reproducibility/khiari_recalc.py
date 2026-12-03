"""Recalculated half of the 222-value comparison with Table 1 of Khiari et al. (2001):
f_i and F_i^C for V_N, V_P and V_R2 over the 37 iterations of the sweet-corn data
(khiari.csv, n = 40). The printed values must be added from the paper (columns *_printed)."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import pandas as pd, numpy as np, cndpy
HERE = os.path.dirname(os.path.abspath(__file__))
df = pd.read_csv(os.path.join(HERE, 'khiari.csv')); nut = ['N', 'P']
df, _ = cndpy.validate_input(df, nut); d, _ = cndpy.compute_vx(df, nut)
v = cndpy.get_cumulative_variance(d, nut)
out = None
for col in ['V_N', 'V_P', 'V_R']:
    s = cndpy.cumulative_series(v, col)[['yield_cut', 'f_i', 'FiC']]
    s.columns = ['yield_cut', f'f_{col}', f'FC_{col}']
    out = s if out is None else out.merge(s[[f'f_{col}', f'FC_{col}']], left_index=True, right_index=True)
out.insert(0, 'iteration', range(1, len(out) + 1))
out.to_csv(os.path.join(HERE, 'khiari_recalc.csv'), index=False, float_format='%.6f')
print(out.shape, 'values:', out.shape[0] * 6)
print(out.iloc[[23, 24, 25, 26]].to_string())
