import numpy as np
import pandas as pd
import pytest

import cndpy
from cndpy.validation import SRC_COL, validate_input, describe_exclusions
from cndpy.variance import sort_by_yield

NUT = ["N", "P", "K", "Ca", "Mg"]


def _good(n=8):
    rng = np.random.default_rng(0)
    d = pd.DataFrame(rng.uniform(0.5, 3.0, size=(n, 5)), columns=NUT)
    d.insert(0, "yield", np.linspace(10, 3, n))
    return d


def test_valid_data_passes_untouched_and_records_source_order():
    d = _good()
    clean, rep = validate_input(d, NUT)
    assert rep["n_excluded"] == 0 and rep["n_valid"] == len(d)
    assert list(clean[SRC_COL]) == list(range(len(d)))
    assert describe_exclusions(rep) is None


def test_missing_nonpositive_and_sum_ge_100_rows_are_excluded_and_reported():
    d = _good()
    d.loc[1, "K"] = np.nan                  # missing
    d.loc[3, "P"] = 0.0                     # zero
    d.loc[5, "N"] = -1.0                    # negative
    d.loc[6, NUT] = [40, 20, 20, 15, 5]     # sum = 100
    clean, rep = validate_input(d, NUT)
    assert rep["n_excluded"] == 4 and rep["n_valid"] == 4
    assert rep["excluded"]["row"].tolist() == [2, 4, 6, 7]   # 1-based rows
    assert rep["fraction_excluded"] == pytest.approx(0.5)
    assert SRC_COL in clean.columns and list(clean[SRC_COL]) == [0, 2, 4, 7]
    assert "4 of 8 rows" in describe_exclusions(rep)


def test_missing_required_column_raises():
    with pytest.raises(KeyError):
        validate_input(_good().drop(columns=["Mg"]), NUT)


def test_tie_break_follows_source_order_not_storage_order():
    d = pd.DataFrame({"yield": [5.0, 7.0, 5.0, 3.0], SRC_COL: [0, 1, 2, 3], "tag": list("abcd")})
    assert list(sort_by_yield(d)["tag"]) == ["b", "a", "c", "d"]
    shuffled = d.iloc[[2, 3, 0, 1]].reset_index(drop=True)      # same data, other storage order
    assert list(sort_by_yield(shuffled)["tag"]) == ["b", "a", "c", "d"]


def test_nan_row_no_longer_changes_the_cutoff_silently(nopal_df, nopal_nutrient_cols):
    """A row with nutrients summing to >= 100 % used to give a NaN clr row that was
    skipped by variance calculations and silently moved the cutoff."""
    bad = nopal_df.copy()
    bad.loc[len(bad)] = [60.0, 40.0, 30.0, 20.0, 10.0, 5.0]
    clean, rep = validate_input(bad, nopal_nutrient_cols)
    assert rep["n_excluded"] == 1
    df, _ = cndpy.compute_vx(clean, nopal_nutrient_cols)
    res = cndpy.select_yield_cutoff(df, cndpy.fit_cubic_inflections(
        cndpy.get_cumulative_variance(df, nopal_nutrient_cols), nopal_nutrient_cols))
    assert res["cutoff"] == pytest.approx(34.2, abs=0.05) and res["best_n1"] == 14


def test_nopal_tie_break_numbers_in_manuscript(nopal_df, nopal_nutrient_cols):
    """Recorded order -> 34.2 kg/plant, n1 = 14; reversed file order -> 31.7, n1 = 15."""
    def run(frame):
        clean, _ = validate_input(frame, nopal_nutrient_cols)
        df, dp1 = cndpy.compute_vx(clean, nopal_nutrient_cols)
        r = cndpy.select_yield_cutoff(df, cndpy.fit_cubic_inflections(
            cndpy.get_cumulative_variance(df, nopal_nutrient_cols), nopal_nutrient_cols))
        chi = cndpy.critical_chi_square(cndpy.low_yield_proportion(len(df), r["best_n1"]), dp1)
        return r, chi
    r, chi = run(nopal_df)
    assert (round(r["cutoff"], 1), r["best_n1"], round(chi, 4)) == (34.2, 14, 4.4867)
    assert r["small_n1"] is True and "provisional" in r["warning"]
    r2, chi2_ = run(nopal_df.iloc[::-1].reset_index(drop=True))
    assert (round(r2["cutoff"], 1), r2["best_n1"], round(chi2_, 4)) == (31.7, 15, 4.6961)
