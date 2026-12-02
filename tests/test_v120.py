"""Tests added in v1.2.0 (response to the third review round)."""
import io

import numpy as np
import pandas as pd
import pytest
from openpyxl import load_workbook

import cndpy
from cndpy.cutoff import (RULES, compare_cutoff_rules, fit_cubic_inflections,
                          select_yield_cutoff, tie_sensitivity)
from cndpy.diagnosis import compositional_center, compute_indices
from cndpy.norms import compute_norms, critical_chi_square, low_yield_proportion
from cndpy.transform import compute_vx
from cndpy.validation import SRC_COL, validate_input
from cndpy.variance import get_cumulative_variance

NUT = ["N", "P", "K", "Ca", "Mg"]


def _pipeline(df, rule="mean_all", tie_policy="file_order"):
    df, _ = validate_input(df, NUT)
    d, dp1 = compute_vx(df, NUT)
    var_df = get_cumulative_variance(d, NUT, tie_policy=tie_policy)
    fits = fit_cubic_inflections(var_df, NUT)
    return d, dp1, fits, select_yield_cutoff(d, fits, rule=rule)


def test_three_rules_reproduce_manuscript_values(nopal_df):
    d, dp1, fits, _ = _pipeline(nopal_df)
    tab = compare_cutoff_rules(d, fits).set_index("Rule")
    assert tab.loc["mean_all", ["Cutoff", "n1"]].tolist() == [34.2, 14]
    assert tab.loc["mean_noR", ["Cutoff", "n1"]].tolist() == [37.8, 8]
    assert tab.loc["max", ["Cutoff", "n1"]].tolist() == [39.4, 4]
    assert tab.loc["mean_all", "Critical chi2"] == pytest.approx(4.4867, abs=1e-4)
    assert tab.loc["mean_noR", "Critical chi2"] == pytest.approx(3.2431, abs=1e-4)
    assert tab.loc["max", "Critical chi2"] == pytest.approx(2.3120, abs=1e-4)
    assert bool(tab.loc["mean_all", "Provisional (n1 < 3(d+1))"])


def test_unknown_rule_is_rejected(nopal_df):
    d, _, fits, _ = _pipeline(nopal_df)
    with pytest.raises(ValueError):
        select_yield_cutoff(d, fits, rule="median")


def test_tie_sensitivity_reports_file_order_dependence_for_nopal(nopal_df):
    d, *_ = _pipeline(nopal_df)
    tab = tie_sensitivity(d, NUT)
    rec, rev, tog = tab.iloc[0], tab.iloc[1], tab.iloc[2]
    assert rec["Tied yields in data"]
    assert (rec["Cutoff"], rec["n1"]) == (34.2, 14)
    assert (rev["Cutoff"], rev["n1"]) == (31.7, 15)
    assert rev["Critical chi2"] == pytest.approx(4.6961, abs=1e-4)
    assert tog["n1"] >= 2


def test_together_policy_is_invariant_to_row_order(nopal_df):
    res = []
    for df in (nopal_df, nopal_df.iloc[::-1].reset_index(drop=True),
               nopal_df.sample(frac=1, random_state=3).reset_index(drop=True)):
        d, dp1, fits, r = _pipeline(df, tie_policy="together")
        res.append((r["cutoff"], r["best_n1"]))
    assert len(set(res)) == 1


def test_policies_coincide_without_ties():
    rng = np.random.default_rng(1)
    n = 20
    d = pd.DataFrame(rng.uniform(0.5, 3.0, size=(n, 5)), columns=NUT)
    d.insert(0, "yield", np.linspace(30, 10, n))
    a = _pipeline(d, tie_policy="file_order")[3]
    b = _pipeline(d, tie_policy="together")[3]
    assert (a["cutoff"], a["best_n1"]) == (b["cutoff"], b["best_n1"])


def test_tied_yields_at_the_cutoff_are_never_split():
    # Candidate Y* = 5 maps to the tied yield 5.0 (three observations).
    coeffs = np.array([1.0, -15.0, 0.0, 0.0])
    x_vals = np.array([0.0, 10.0])
    fits = {"X": (coeffs, 0.99, x_vals, np.polyval(coeffs, x_vals))}
    df = pd.DataFrame({"yield": [10, 8, 6, 5, 5, 5, 3, 2, 1]})
    r = select_yield_cutoff(df, fits)
    assert r["cutoff"] == 5.0
    assert r["best_n1"] == 6                      # all three tied observations included
    assert (r["high_df"]["yield"] >= 5.0).all() and len(r["high_df"]) == 6


def test_compositional_center_has_zero_imbalance(nopal_df):
    d, dp1, fits, r = _pipeline(nopal_df)
    norms = compute_norms(r["high_df"], NUT)
    center = compositional_center(norms, NUT)
    assert sum(center.values()) == pytest.approx(100.0)
    sample = pd.DataFrame([{k: v for k, v in center.items() if k != "R"}])
    vx, _ = compute_vx(sample, NUT)
    crit = critical_chi_square(low_yield_proportion(len(d), r["best_n1"]), dp1)
    out = compute_indices(vx, NUT, norms, crit)
    assert out["CND_r2"].iloc[0] < 1e-3 and bool(out["Balanced"].iloc[0])


def test_weighted_zero_sum_and_mean_reference_imbalance(nopal_df):
    d, dp1, fits, r = _pipeline(nopal_df)
    norms = compute_norms(r["high_df"], NUT)
    crit = critical_chi_square(low_yield_proportion(len(d), r["best_n1"]), dp1)
    idx = compute_indices(d, NUT, norms, crit)
    comps = NUT + ["R"]
    I = idx[[f"I_{c}" for c in comps]].to_numpy()
    sd = np.array([norms[f"SD_{c}"] for c in comps])
    assert np.abs((I * sd).sum(axis=1)).max() < 1e-3        # sum SD*_X I_X = 0
    assert np.abs(I.sum(axis=1)).max() > 0.1                # sum I_X is NOT 0
    ref = idx[idx["yield"] >= r["cutoff"]]
    n1 = len(ref)
    assert ref["CND_r2"].mean() == pytest.approx(dp1 * (n1 - 1) / n1, abs=2e-3)


def test_missing_or_zero_sd_norms_are_rejected():
    vx = pd.DataFrame({"V_A": [0.1], "V_R": [-0.1]})
    with pytest.raises(KeyError):
        compute_indices(vx, ["A"], {"V_A": 0, "SD_A": 1.0, "V_R": 0}, 5.0)
    with pytest.raises(ValueError):
        compute_indices(vx, ["A"], {"V_A": 0, "SD_A": 0.0, "V_R": 0, "SD_R": 1.0}, 5.0)


def test_infinite_values_and_too_few_nutrients_are_rejected():
    d = pd.DataFrame({"yield": [5.0, 4.0, 3.0, 2.0, 1.0, 6.0, 7.0],
                      "N": [1.0, np.inf, 1.0, 1.0, 1.0, 1.0, 1.0],
                      "P": [0.3] * 7})
    clean, rep = validate_input(d, ["N", "P"])
    assert rep["n_excluded"] == 1 and "infinite" in rep["excluded"]["reason"].iloc[0]
    with pytest.raises(ValueError):
        validate_input(d[["yield", "N"]], ["N"])


def test_reports_contain_table_4(nopal_df):
    df, _ = validate_input(nopal_df, NUT)
    d, dp1 = compute_vx(df, NUT)
    var_df = get_cumulative_variance(d, NUT)
    fits = fit_cubic_inflections(var_df, NUT)
    r = select_yield_cutoff(d, fits)
    norms = compute_norms(r["high_df"], NUT)
    prop_low = low_yield_proportion(len(d), r["best_n1"])
    crit = critical_chi_square(prop_low, dp1)
    idx = compute_indices(d, NUT, norms, crit)
    idx["Most_Limiting"] = cndpy.largest_deviation_nutrient(idx, NUT)
    rt, tt = compare_cutoff_rules(d, fits), tie_sensitivity(d, NUT)
    pdf = cndpy.build_pdf_report(
        n_total=len(d), high_df=r["high_df"], nutrient_cols=NUT, cutoff=r["cutoff"],
        yield_unit="kg plant-1", d_plus_1=dp1, critical_r2=crit, cubic_fits=fits,
        norms=norms, indices_df=idx, prop_low=prop_low, y_star_ref=r["y_star_ref"],
        rule_label="mean", rule_table=rt, tie_table=tt, warnings=[r["warning"]], n_input=36)
    assert pdf[:4] == b"%PDF"
    cubic_df = pd.DataFrame({"Nutrient": ["x"], "a": [1.0]})
    xl = cndpy.build_excel_report(
        n_total=len(d), high_df=r["high_df"], nutrient_cols=NUT, cutoff=r["cutoff"],
        yield_unit="kg plant-1", d_plus_1=dp1, critical_r2=crit, cubic_df=cubic_df,
        norms=norms, indices_df=idx, y_star_ref=r["y_star_ref"], rule_label="mean",
        rule_table=rt, tie_table=tt, warnings=[r["warning"]], n_input=36)
    wb = load_workbook(io.BytesIO(xl))
    assert "Table4_Sensitivity" in wb.sheetnames
    summary = {row[0].value: row[1].value for row in wb["Summary"].iter_rows(min_row=2)}
    assert summary["Provisional norms (n1 < 3(d+1))"] == "Yes"
