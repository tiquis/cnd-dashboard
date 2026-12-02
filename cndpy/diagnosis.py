import numpy as np
import pandas as pd


def compute_indices(
    df_vx: pd.DataFrame,
    nutrient_cols: list[str],
    norms: dict[str, float],
    critical_r2: float,
) -> pd.DataFrame:
    """Given a dataframe that already has V_{col} columns (output of
    compute_vx), add I_{col} = (V_{col} - V*_{col}) / SD_{col} for
    col in nutrient_cols + ['R'], plus 'CND_r2' = sum(I_col^2) and
    'Balanced' = CND_r2 < critical_r2.

    Works identically for a full dataset (many rows) or a single sample
    (1-row dataframe) — this unifies what used to be two separate,
    duplicated code paths (full-report indices and real-time diagnosis).
    """
    indices_df = df_vx.copy()
    missing = [k for col in nutrient_cols + ['R'] for k in (f'V_{col}', f'SD_{col}') if k not in norms]
    if missing:
        raise KeyError(f"Norms are missing for: {', '.join(missing)}")
    bad_sd = [col for col in nutrient_cols + ['R']
              if not np.isfinite(norms[f'SD_{col}']) or norms[f'SD_{col}'] <= 0]
    if bad_sd:
        raise ValueError(
            "Zero, negative or undefined standard deviation in the norms for: "
            + ", ".join(bad_sd) + ". Indices cannot be computed."
        )
    for col in nutrient_cols + ['R']:
        vcol = f'V_{col}'
        indices_df[f'I_{col}'] = (indices_df[vcol] - norms[f'V_{col}']) / norms[f'SD_{col}']

    i_cols = [f'I_{col}' for col in nutrient_cols + ['R']]
    indices_df['CND_r2'] = (indices_df[i_cols] ** 2).sum(axis=1)
    indices_df['Balanced'] = indices_df['CND_r2'] < critical_r2
    return indices_df


def compositional_center(norms: dict[str, float], nutrient_cols: list[str]) -> dict[str, float]:
    """Composition (% of dry matter) whose clr coordinates equal the norms V*_X.

    This is the inverse clr (closure of exp(V*_X), scaled to 100 %) and is the
    compositional centre of the reference subpopulation. Its imbalance index is
    zero up to the rounding of the stored norms. It is NOT the arithmetic mean
    of the raw concentrations, because the clr transformation is nonlinear.
    Returns {nutrient: percent, ..., 'R': percent}.
    """
    comps = nutrient_cols + ['R']
    expv = np.exp([norms[f'V_{c}'] for c in comps])
    pct = 100 * expv / expv.sum()
    return dict(zip(comps, (float(x) for x in pct)))


def rank_limiting_nutrients(indices_row: pd.Series, nutrient_cols: list[str]) -> str:
    """' > '.join of nutrient names ordered by descending |I_x|.

    Mirrors the limiting_rank() closure in the original app: the filling
    value is labelled 'Rd' here (not 'R'), matching the original display
    convention.
    """
    names = nutrient_cols + ['Rd']
    i_cols = [f'I_{col}' for col in nutrient_cols + ['R']]
    order = np.argsort([abs(indices_row[ic]) for ic in i_cols])[::-1]
    return ' > '.join(names[k] for k in order)


def largest_deviation_nutrient(indices_df: pd.DataFrame, nutrient_cols: list[str]) -> pd.Series:
    """Component with the largest standardized deviation |I_X| (per row).

    This is a statistical statement about distance from the norms, not an
    established deficiency and not a prediction of fertilizer response.
    """
    return most_limiting_nutrient(indices_df, nutrient_cols)


def most_limiting_nutrient(indices_df: pd.DataFrame, nutrient_cols: list[str]) -> pd.Series:
    """idxmax over abs(I_ columns), with the 'I_' prefix stripped."""
    i_cols = [f'I_{col}' for col in nutrient_cols + ['R']]
    return indices_df[i_cols].abs().idxmax(axis=1).str.replace('I_', '')
