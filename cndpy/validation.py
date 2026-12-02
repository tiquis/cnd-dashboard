"""Input validation for CND data (data-validity rule of the manuscript).

A row is excluded before the clr transformation when it has

* a missing, non-numeric or infinite value in the yield column or in any
  nutrient column,
* a zero or negative yield or nutrient concentration, or
* nutrient concentrations that sum to 100 % of dry matter or more (the
  filling value R_d = 100 - sum(nutrients) would then be <= 0 and the clr
  transformation undefined).

Nothing is dropped silently: ``validate_input`` returns a report with the
number of excluded rows, their share of the data set, their (0-based and
1-based) positions in the source file and the reason for each exclusion.
The position of every retained row in the source file is stored in the
column ``_src_order`` and is used as the explicit secondary sort key that
breaks ties in yield (see ``cndpy.variance.sort_by_yield``).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

SRC_COL = "_src_order"
MIN_NUTRIENTS = 2   # d >= 2 nutrients (d + 1 >= 3 components incl. the filling value)
MIN_VALID_ROWS = 6  # smallest n for which the cumulative variance ratio is defined


def validate_input(
    df: pd.DataFrame, nutrient_cols: list[str], yield_col: str = "yield"
) -> tuple[pd.DataFrame, dict]:
    """Return ``(clean_df, report)``.

    ``clean_df`` contains only valid rows (index reset) plus the column
    ``_src_order`` (0-based position of the row in the source ``df``).
    ``report`` has keys ``n_input``, ``n_valid``, ``n_excluded``,
    ``fraction_excluded`` and ``excluded`` (a DataFrame with columns
    ``row`` (1-based position in the file data rows) and ``reason``).
    """
    if len(nutrient_cols) < MIN_NUTRIENTS:
        raise ValueError(
            f"At least {MIN_NUTRIENTS} nutrient columns are required (got {len(nutrient_cols)})."
        )
    required = [yield_col] + list(nutrient_cols)
    missing_cols = [c for c in required if c not in df.columns]
    if missing_cols:
        raise KeyError(f"Required column(s) not found: {missing_cols}")

    work = df.reset_index(drop=True).copy()
    values = work[required].apply(pd.to_numeric, errors="coerce")

    reasons: dict[int, list[str]] = {}

    def flag(mask: pd.Series, text: str) -> None:
        for i in np.flatnonzero(mask.to_numpy()):
            reasons.setdefault(int(i), []).append(text)

    flag(values.isna().any(axis=1), "missing or non-numeric value")
    flag(~np.isfinite(values.to_numpy(dtype=float, na_value=np.nan)).all(axis=1)
         & ~values.isna().any(axis=1), "infinite value")
    flag((values.fillna(1) <= 0).any(axis=1), "zero or negative value")
    flag(values[list(nutrient_cols)].sum(axis=1, skipna=False) >= 100,
         "nutrient concentrations sum to >= 100 %")

    bad = sorted(reasons)
    excluded = pd.DataFrame(
        {"row": [i + 1 for i in bad], "reason": ["; ".join(reasons[i]) for i in bad]}
    )
    keep = ~work.index.isin(bad)
    clean = work.loc[keep].copy()
    clean[SRC_COL] = clean.index.astype(int)
    clean = clean.reset_index(drop=True)
    for c in required:
        clean[c] = pd.to_numeric(clean[c])

    n_in = len(work)
    report = {
        "n_input": n_in,
        "n_valid": len(clean),
        "n_excluded": len(bad),
        "fraction_excluded": (len(bad) / n_in) if n_in else 0.0,
        "excluded": excluded,
    }
    return clean, report


def describe_exclusions(report: dict) -> str | None:
    """Human-readable one-paragraph summary, or None if nothing was excluded."""
    if not report["n_excluded"]:
        return None
    rows = ", ".join(str(r) for r in report["excluded"]["row"].tolist())
    return (
        f"{report['n_excluded']} of {report['n_input']} rows "
        f"({100 * report['fraction_excluded']:.1f} %) were excluded before the "
        f"analysis (data rows: {rows}). See the exclusion table for the reason."
    )
