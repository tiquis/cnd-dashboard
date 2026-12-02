"""Leave-one-out classification, with (a) full-data yield labels (as in the manuscript) and
(b) training-only yield thresholds; permutation tests; chi-square df sensitivity."""
from common import *
rng = np.random.default_rng(SEED)
for name in ('nopal', 'maiz'):
    df = load(name); n = len(df)
    full = pipeline(df)['mean_all']
    vx_full = cndpy.compute_vx(df.copy(), NUT)[0]
    high_full = (df['yield'].to_numpy() >= full['cutoff'])
    rows = []
    for i in range(n):
        tr = df.drop(index=i).reset_index(drop=True)
        o = pipeline(tr)['mean_all']
        I, r2 = r2_and_I(vx_full.iloc[[i]], o['norms'])
        crit6 = o['crit']
        crit5 = float(critical_chi_square(low_yield_proportion(n - 1, o['n1']), 5))
        rows.append(dict(i=i + 1, yield_=df['yield'][i], high_full=bool(high_full[i]),
                         high_train=bool(df['yield'][i] >= o['cutoff']), r2=float(r2[0]),
                         crit=crit6, bal=bool(r2[0] < crit6), crit_df5=crit5, bal_df5=bool(r2[0] < crit5),
                         train_cutoff=o['cutoff'], train_n1=o['n1']))
    R = pd.DataFrame(rows); R.to_csv(f'loo_{name}.csv', index=False)
    print(f'===== {name}: n={n}, full-data cutoff {full["cutoff"]}, n1={full["n1"]}')
    for label, col, bal in (('full-data yield labels (manuscript)', 'high_full', 'bal'),
                            ('training-only yield thresholds', 'high_train', 'bal'),
                            ('full-data labels, df = d (5)', 'high_full', 'bal_df5')):
        H = R[R[col]]; L = R[~R[col]]
        a, b, c, d_ = int(H[bal].sum()), len(H), int(L[bal].sum()), len(L)
        diff, lo, hi = newcombe(a, b, c, d_)
        orr, p = stats.fisher_exact([[a, b - a], [c, d_ - c]])
        u = stats.mannwhitneyu(H.r2, L.r2, alternative='two-sided')
        rb = 2 * u.statistic / (len(H) * len(L)) - 1     # P(r2_high > r2_low) - P(r2_high < r2_low)
        # permutation test of the difference in proportions (labels permuted among held-out results)
        obs = a / b - c / d_; labs = R[col].to_numpy(); balv = R[bal].to_numpy()
        cnt = 0; P = 10000
        for _ in range(P):
            pl = rng.permutation(labs)
            cnt += abs(balv[pl].mean() - balv[~pl].mean()) >= abs(obs) - 1e-12
        print(f'-- {label}: high {a}/{b}={a/b:.1%}  low {c}/{d_}={c/d_:.1%}  diff={diff*100:+.1f} pp '
              f'[{lo*100:+.1f}, {hi*100:+.1f}]  Fisher p={p:.3f}  permutation p={(cnt+1)/(P+1):.3f}')
        print(f'   LOO r2 median(IQR) high {H.r2.median():.2f} ({H.r2.quantile(.25):.2f}-{H.r2.quantile(.75):.2f}) '
              f'low {L.r2.median():.2f} ({L.r2.quantile(.25):.2f}-{L.r2.quantile(.75):.2f}); '
              f'Mann-Whitney U={u.statistic:.1f}, p={u.pvalue:.3f}; rank-biserial={rb:+.3f} '
              f'(negative = high-yield group tends to have the SMALLER r2)')
        print(f'   2x2 table [[bal, not bal]]: high [{a},{b-a}], low [{c},{d_-c}]')
    print(f'   training cutoffs range {R.train_cutoff.min():.2f}-{R.train_cutoff.max():.2f}; n1 range {R.train_n1.min()}-{R.train_n1.max()}; '
          f'labels differ between full-data and training-only for {int((R.high_full!=R.high_train).sum())} of {n} observations')
    # chi-square df sensitivity on the full data
    v = pipeline(df)
    Ifull, r2f = r2_and_I(vx_full, full['norms'])
    c6 = full['crit']; c5 = float(critical_chi_square(low_yield_proportion(n, full['n1']), 5))
    print(f'   full-data classification: df=6 crit {c6:.4f} -> balanced {(r2f<c6).sum()}/{n}; df=5 crit {c5:.4f} -> balanced {(r2f<c5).sum()}/{n}; '
          f'observations whose class changes: {int(((r2f<c6)!=(r2f<c5)).sum())}')
