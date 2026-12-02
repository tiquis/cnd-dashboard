import numpy as np
import pandas as pd

from .validation import SRC_COL


def sort_by_yield(df: pd.DataFrame) -> pd.DataFrame:
    """Sort by decreasing yield with a deterministic tie-break.

    Ties in yield are broken by the position of the observation in the
    source file (column ``_src_order``, written by ``validate_input``),
    earliest first. If that column is absent the sort is stable, i.e. ties
    keep the order of ``df``. The result is therefore independent of the
    sorting algorithm, but, by design, it does depend on the order of rows
    in the input file (see the manuscript, Sec. 2.2 and 4.3).
    """
    if SRC_COL in df.columns:
        out = df.sort_values(['yield', SRC_COL], ascending=[False, True], kind='mergesort')
    else:
        out = df.sort_values('yield', ascending=False, kind='mergesort')
    return out.reset_index(drop=True)


def get_cumulative_variance(
    df: pd.DataFrame, nutrient_cols: list[str], tie_policy: str = 'file_order'
) -> pd.DataFrame:
    """
    Eq. [8] Khiari et al. (2001):
      fi(VX) = Var(VX of n1 obs)  /  Var(VX of n2 obs)
    where data are sorted descending by yield;
    at iteration i (= n1-1), n1 = i+1 observations are in the HIGH group
    and n2 = n - n1 are in the LOW group.
    The yield_cut assigned to iteration i is the yield of the LAST (lowest)
    observation in the HIGH group (df_sorted.iloc[i], 0-indexed), matching
    Table 1 of Khiari (where the 5th iteration is labelled with 8.21 Mg ha-1).

    ``tie_policy`` controls how observations with the same yield are treated:

    * ``'file_order'`` (default): every observation is a partition boundary and
      ties are ordered by their position in the source file (reproduces all
      numbers of the manuscript; result depends on file order when yields tie);
    * ``'together'``: partitions are only placed between DISTINCT yield values,
      so tied observations always stay in the same group and the result does
      not depend on file order. Without tied yields both policies coincide.
    """
    if tie_policy not in ('file_order', 'together'):
        raise ValueError("tie_policy must be 'file_order' or 'together'")
    df_sorted = sort_by_yield(df)
    n = len(df_sorted)
    yields_arr = df_sorted['yield'].values
    results = []
    # i is the size of the HIGH group: starts at 2 (need ≥2 for variance),
    # stops at n-2 (need ≥2 in LOW group)
    for i in range(2, n - 1):
        if tie_policy == 'together' and yields_arr[i - 1] == yields_arr[i]:
            continue   # boundary would split tied observations
        if tie_policy == 'together':
            # label = yield of the observation just above the lowest tied block
            # of the high group (identical to iloc[i-2] when there are no ties)
            j = i - 1
            while j > 0 and yields_arr[j - 1] == yields_arr[i - 1]:
                j -= 1
            label_yield = yields_arr[max(j - 1, 0)]
        else:
            label_yield = yields_arr[i - 2]
        high = df_sorted.iloc[:i]       # n1 = i obs (highest yields)
        low  = df_sorted.iloc[i:]       # n2 = n-i obs
        for vcol in [f'V_{col}' for col in nutrient_cols] + ['V_R']:
            var_n1 = high[vcol].var(ddof=1) if len(high) > 1 else np.nan
            var_n2 = low[vcol].var(ddof=1)  if len(low)  > 1 else np.nan
            # Eq. [8] verified against Table 1: fi = Var(n2=low) / Var(n1=high)
            # (The text says Var(n1)/Var(n2) but n1 is the REMAINDER in Cate-Nelson
            #  stepping — confirmed by reproducing paper's fi(VP)=129.47 at i=1)
            if pd.isna(var_n1) or pd.isna(var_n2) or var_n1 == 0:
                ratio = 0.0
            else:
                ratio = var_n2 / var_n1
            # BUG FIX (validated against the original 2004 Excel worksheet,
            # TODO-nopal.xls): the fi/fic value computed when the HIGH group has
            # just grown to size i must be plotted against the yield of the
            # *previous* boundary observation (df_sorted.iloc[i-2]), not the
            # newly-added one (iloc[i-1]). The original spreadsheet puts the
            # first ratio (i=2, top two yields) on the row of the single
            # highest yield, confirmed by reproducing fic(VN)=5.466433 etc.
            # to 6 significant figures. Using iloc[i-1] shifts every cubic fit
            # by one observation and silently corrupts the inflection points.
            results.append({
                'yield_cut': label_yield,
                'nut': vcol,
                'f_i': ratio
            })
    return pd.DataFrame(results)


def cumulative_series(var_df: pd.DataFrame, vcol: str) -> pd.DataFrame:
    """Aggregate get_cumulative_variance() output for one V_x column into the
    cumulative variance ratio function FiC (Eq. [9]).

    Selects this nutrient's rows in their natural iteration order (i = 2..n-2)
    WITHOUT groupby('yield_cut') — tied yields must stay as separate rows, or
    one of the n-3 iterations is silently dropped (BUG FIX, validated against
    TODO-nopal.xls). When total f_i is <= 0 (a nutrient that never discriminates
    between groups), returns a flat 0.0 series instead of dividing by zero
    (BUG FIX 1) rather than raising or producing NaN.

    Returns a DataFrame with columns ['yield_cut', 'f_i', 'FiC'].
    """
    sub = var_df[var_df['nut'] == vcol].reset_index(drop=True).copy()
    total = sub['f_i'].sum()
    if total > 0:
        sub['FiC'] = sub['f_i'].cumsum() / total * 100
    else:
        sub['FiC'] = 0.0
    return sub
