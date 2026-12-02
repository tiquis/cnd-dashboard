import streamlit as st
import pandas as pd
import numpy as np
import datetime

import cndpy

st.set_page_config(page_title="CND Dashboard - Academic", layout="wide")
st.title("🧪 Compositional Nutrient Diagnosis (CND) – Dashboard")
st.markdown("**English Academic Version • Based on Rafael Magallanes Quintanar PhD Thesis**")

# ===================== NORMAS DE TU TESIS =====================
norms_tesis = {
    "Maize (Zea mays L.)": {"V_N":0.462, "V_P":-1.690, "V_K":-0.259, "V_Ca":-0.866, "V_Mg":-1.686, "V_R":4.040,
                            "SD_N":0.117, "SD_P":0.119, "SD_K":0.097, "SD_Ca":0.087, "SD_Mg":0.176, "SD_R":0.091},
    "Nopal (Opuntia ficus-indica)": {
        "V_N":-1.13336, "V_P":-2.26110, "V_K":0.36715, "V_Ca":0.37021, "V_Mg":-0.72570, "V_R":3.38281,
        "SD_N":0.07660, "SD_P":0.10930, "SD_K":0.23290, "SD_Ca":0.10470, "SD_Mg":0.14130, "SD_R":0.08330},
}

# ===================== CARGA =====================
st.sidebar.header("📤 Upload Dataset")
uploaded = st.sidebar.file_uploader("CSV file with columns: yield + nutrient columns", type=["csv"])

yield_unit = st.sidebar.text_input("Yield unit (e.g., t ha⁻¹, kg plant⁻¹, Mg ha⁻¹)", value="t ha⁻¹")

rule = st.sidebar.selectbox(
    "Cutoff rule",
    options=list(cndpy.RULES),
    index=0,
    format_func=lambda r: cndpy.RULE_LABELS[r],
    help="The default is the mean-based rule used in the manuscript. All three rules are "
         "compared side by side in Tab 1 and in the report (Table 4a).",
)

if uploaded:
    df_raw = pd.read_csv(uploaded)

    numeric_cols = df_raw.select_dtypes(include=np.number).columns.tolist()
    if 'yield' not in numeric_cols:
        st.error("The CSV must contain a column named 'yield'")
        st.stop()

    nutrient_cols = [col for col in numeric_cols if col != 'yield']
    if len(nutrient_cols) < cndpy.MIN_NUTRIENTS:
        st.error(f"The CSV must contain at least {cndpy.MIN_NUTRIENTS} numeric nutrient columns "
                 "(concentrations in % of dry matter). Any number d >= 2 is accepted; the manuscript "
                 "tests d = 2 and d = 5.")
        st.stop()
    n_input = len(df_raw)

    # Data-validity rule (manuscript, Sec. 2.2): rows with missing values,
    # zero/negative values or nutrient sum >= 100 % are excluded, and the
    # user is told how many and which rows.
    df_raw, validation_report = cndpy.validate_input(df_raw, nutrient_cols)
    exclusion_msg = cndpy.describe_exclusions(validation_report)
    if exclusion_msg:
        st.warning(f"⚠️ {exclusion_msg}")
        st.dataframe(validation_report['excluded'], use_container_width=True, hide_index=True)
    if len(df_raw) < cndpy.MIN_VALID_ROWS:
        st.error(f"At least {cndpy.MIN_VALID_ROWS} valid observations are required for the "
                 "cumulative variance ratio analysis.")
        st.stop()

    st.success(
        f"✅ {n_input} rows read, {len(df_raw)} valid, {n_input - len(df_raw)} excluded | "
        f"Nutrients detected (d = {len(nutrient_cols)}): {', '.join(nutrient_cols)}"
    )

    df, d_plus_1 = cndpy.compute_vx(df_raw, nutrient_cols)
    var_df = cndpy.get_cumulative_variance(df, nutrient_cols)
    cubic_fits = cndpy.fit_cubic_inflections(var_df, nutrient_cols)
    cutoff_result = cndpy.select_yield_cutoff(df, cubic_fits, rule=rule)
    rule_table = cndpy.compare_cutoff_rules(df, cubic_fits)
    tie_table = cndpy.tie_sensitivity(df, nutrient_cols, rule=rule)
    report_warnings = []
    if cutoff_result['warning']:
        report_warnings.append(cutoff_result['warning'])
    if tie_table['Tied yields in data'].iloc[0] and tie_table[['Cutoff', 'n1']].drop_duplicates().shape[0] > 1:
        report_warnings.append(
            "The result depends on how tied yields are ordered (see Table 4b): "
            "cutoff/n1 differ between conventions."
        )

    cutoff = cutoff_result['cutoff']
    high_df = cutoff_result['high_df']
    y_star_max = cutoff_result['y_star_ref']
    for _w in report_warnings:
        st.warning(f"⚠️ {_w}")

    n_total = len(df)
    norms = cndpy.compute_norms(high_df, nutrient_cols)
    prop_low = cndpy.low_yield_proportion(n_total, len(high_df))
    critical_r2 = cndpy.critical_chi_square(prop_low, d_plus_1)

    tab1, tab2, tab3, tab4 = st.tabs(["Generate CND Norms", "Single-Sample Diagnosis", "Graphs", "Reference Norms"])

    # ===================== TAB 1 =====================
    with tab1:
        st.subheader("Automatic CND Norms Generation")

        col_a, col_b, col_c = st.columns(3)
        col_a.metric("Discrete yield cutoff (observed yield)", f"{cutoff:.3f} {yield_unit}")
        col_b.metric("High-yield subgroup n₁ (provisional if n₁ < 3(d+1))",
                     f"{len(high_df)} / {n_total}  ({(1-prop_low)*100:.1f}%)")
        col_c.metric(f"Critical CND r²  (χ² approximation, df={d_plus_1})", f"{critical_r2:.4f}")
        st.caption(
            f"Rule: {cndpy.RULE_LABELS[rule]} | d + 1 = {d_plus_1} components | "
            f"minimum recommended n₁ = 3(d+1) = {3*d_plus_1} | "
            f"critical value from the high-yield proportion n₁/n."
        )

        # Per-nutrient inflection points (display formatting only)
        inf_rows = []
        for col, (coeffs, r2f, xv, _) in cubic_fits.items():
            a, b = coeffs[0], coeffs[1]
            y_star = -b / (3 * a)
            in_range = xv.min() <= y_star <= xv.max()
            inf_rows.append({
                'Nutrient': f'F_i^C(V_{col})',
                'a (cubic)': round(a, 5),
                'b (cubic)': round(b, 5),
                'Y* = -b/(3a)': round(y_star, 3),
                'In range (valid)': 'Yes' if in_range else 'No',
                'Used in mean': 'Yes' if in_range else 'No',
                'R² cubic': round(r2f, 3)
            })
        if inf_rows:
            st.markdown("**Cubic fit inflection points per nutrient expression (Eq. [10]–[12]):**")
            st.dataframe(pd.DataFrame(inf_rows), use_container_width=True, hide_index=True)
        st.info(
            f"Reference Y\\* (mean of valid/in-context inflection points) = "
            f"**{y_star_max:.3f}** {yield_unit}  →  "
            f"Discrete yield cutoff = **{cutoff:.3f}** {yield_unit} "
            f"(highest observed yield ≤ Y\\*); all observations with yield ≥ cutoff form the high-yield subgroup."
        )

        st.markdown("**Table 4a. The three cutoff rules on these data:**")
        st.dataframe(rule_table.drop(columns=['Description']), use_container_width=True, hide_index=True)
        st.markdown("**Table 4b. Sensitivity to the handling of tied yields:**")
        st.dataframe(tie_table, use_container_width=True, hide_index=True)

        st.markdown("**CND Norms (High-Yield Subpopulation):**")
        st.dataframe(pd.DataFrame([norms]).T.rename(columns={0:'Value'}), use_container_width=True)

        if st.button("📄 Generate Full Report (PDF + Excel)", type="primary"):
            indices_df = cndpy.compute_indices(df, nutrient_cols, norms, critical_r2)
            indices_df['Most_Limiting'] = cndpy.largest_deviation_nutrient(indices_df, nutrient_cols)  # largest |I|
            indices_df['Rank_Limiting'] = indices_df.apply(
                lambda row: cndpy.rank_limiting_nutrients(row, nutrient_cols), axis=1
            )

            # ── Cubic fit summary table (Table 1 style, Unicode, for display/Excel)
            cubic_rows = []
            for col in nutrient_cols + ['R']:
                if col not in cubic_fits:
                    continue
                coeffs_t, r2t, xv, _ = cubic_fits[col]
                at, bt = coeffs_t[0], coeffs_t[1]
                ys = -bt / (3 * at) if abs(at) > 1e-12 else None
                in_r = (xv.min() <= ys <= xv.max()) if ys is not None else False
                cubic_rows.append({
                    'Nutrient':  f'Fᶜᵢ(Vₓ) = V{col}',
                    'a':         round(at, 6),
                    'b':         round(bt, 5),
                    'c':         round(coeffs_t[2], 4),
                    'd':         round(coeffs_t[3], 3),
                    'R²':   round(r2t, 3),
                    'Y* = −b/3a': round(ys, 3) if ys is not None else 'N/A',
                    'Valid':     'Yes' if in_r else 'No',
                })
            cubic_df = pd.DataFrame(cubic_rows)

            pdf_bytes = cndpy.build_pdf_report(
                n_total=n_total, high_df=high_df, nutrient_cols=nutrient_cols,
                cutoff=cutoff, yield_unit=yield_unit, d_plus_1=d_plus_1,
                critical_r2=critical_r2, cubic_fits=cubic_fits, norms=norms,
                indices_df=indices_df, prop_low=prop_low,
                y_star_ref=y_star_max, rule_label=cndpy.RULE_LABELS[rule],
                rule_table=rule_table, tie_table=tie_table,
                warnings=report_warnings, n_input=n_input,
            )
            st.download_button(
                label="📥 Download PDF Report",
                data=pdf_bytes,
                file_name=f"CND_Report_{datetime.date.today()}.pdf",
                mime="application/pdf"
            )

            xlsx_bytes = cndpy.build_excel_report(
                n_total=n_total, high_df=high_df, nutrient_cols=nutrient_cols,
                cutoff=cutoff, yield_unit=yield_unit, d_plus_1=d_plus_1,
                critical_r2=critical_r2, cubic_df=cubic_df, norms=norms,
                indices_df=indices_df,
                y_star_ref=y_star_max, rule_label=cndpy.RULE_LABELS[rule],
                rule_table=rule_table, tie_table=tie_table,
                warnings=report_warnings, n_input=n_input,
            )
            st.download_button(
                label="📥 Download Excel File",
                data=xlsx_bytes,
                file_name="CND_Results.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
            )

            st.success("✅ PDF and Excel reports generated (Report Tables 1–4)!")

    # ===================== TAB 2 =====================
    with tab2:
        st.subheader("🔬 Single-Sample Diagnosis (statistical imbalance relative to the norms above)")
        st.markdown(
            "Enter foliar nutrient concentrations (% dry matter) for one sample. Default values are the "
            "**compositional centre of the high-yield subgroup** (the inverse clr of the norms V\\*, "
            "not the arithmetic means), which gives r² ≈ 0 up to rounding. The result describes "
            "distance from these norms; it is not a validated agronomic diagnosis or a fertilizer recommendation."
        )

        dataset_means = {col: round(v, 3) for col, v in cndpy.compositional_center(norms, nutrient_cols).items()
                         if col != 'R'}

        cols_input = st.columns(len(nutrient_cols))
        sample_data = {}
        for i, nut in enumerate(nutrient_cols):
            with cols_input[i]:
                sample_data[nut] = st.number_input(
                    f"{nut} (%)",
                    value=dataset_means[nut],
                    min_value=0.001,
                    step=0.001,
                    format="%.3f"
                )

        sample_sum = sum(sample_data.values())
        if sample_sum >= 100:
            st.error(f"The nutrient concentrations sum to {sample_sum:.3f} % (>= 100 %): the filling value "
                     "would not be positive. Please correct the inputs.")
            st.stop()
        sample_df = pd.DataFrame([sample_data])
        sample_vx, _ = cndpy.compute_vx(sample_df, nutrient_cols)
        sample_indices_df = cndpy.compute_indices(sample_vx, nutrient_cols, norms, critical_r2)

        r2_val = float(sample_indices_df['CND_r2'].iloc[0])
        balanced = bool(sample_indices_df['Balanced'].iloc[0])
        indices = {
            f'I_{col}': round(float(sample_indices_df[f'I_{col}'].iloc[0]), 4)
            for col in nutrient_cols + ['R']
        }

        m1, m2, m3 = st.columns(3)
        m1.metric("CND r²", f"{r2_val:.3f}")
        m2.metric("Critical r² (χ², df={})".format(d_plus_1), f"{critical_r2:.4f}")
        m3.metric("Classification", "✅ Within norms" if balanced else "⚠️ Outside norms")

        if balanced:
            st.success(f"Within the norms (r² = {r2_val:.3f} < {critical_r2:.4f}); "
                       "relative to these norms only.")
        else:
            st.error(f"Outside the norms (r² = {r2_val:.3f} ≥ {critical_r2:.4f}); "
                     "relative to these norms only.")
        if cutoff_result['small_n1']:
            st.warning("These norms are provisional (n₁ < 3(d+1)); interpret the classification with caution.")

        st.divider()

        fig_bar = cndpy.diagnosis_bar_figure(indices, nutrient_cols, r2_val, critical_r2, d_plus_1)
        st.plotly_chart(fig_bar, use_container_width=True)

        rank_data = sorted(
            [(f"I({col})", indices[f'I_{col}']) for col in nutrient_cols + ['R']],
            key=lambda x: abs(x[1]), reverse=True
        )
        rank_df = pd.DataFrame(rank_data, columns=['Index', 'Value'])
        rank_df.insert(0, 'Rank', range(1, len(rank_df)+1))
        rank_df['|Value|'] = rank_df['Value'].abs().round(4)
        rank_df['Value'] = rank_df['Value'].round(4)
        rank_df['Status'] = rank_df['Value'].apply(
            lambda v: 'Above norm' if v > 0 else 'Below norm'
        )

        st.markdown("**Ranking by standardized deviation** (largest |I_X| first; this is distance from the "
                    "norms, not an established deficiency or a predicted fertilizer response; every index "
                    "depends on all the other components):")
        st.dataframe(rank_df, use_container_width=True, hide_index=True)

        with st.expander("Raw index values (JSON)"):
            st.json(indices)

    # ===================== TAB 3: DOS SUBPESTAÑAS ========================
    with tab3:
        st.subheader("Graphs")
        subtab_cumvar, subtab_chisq = st.tabs([
            "Cumulative Variance Ratio Function",
            "Chi-Square Distribution of CND r²"
        ])

    # ── Sub-tab A: Cumulative Variance Ratio ──────────────────────────────
    with subtab_cumvar:
        st.markdown("**Multi-nutrient plot – style of Khiari et al. (2001)**")

        cum_series_by_col = {
            col: cndpy.cumulative_series(var_df, f'V_{col}') for col in nutrient_cols + ['R']
        }
        best_col = cndpy.select_representative_column(cubic_fits, y_star_max)

        fig = cndpy.cumulative_variance_figure(
            cum_series_by_col, best_col, cubic_fits, cutoff, yield_unit, nutrient_cols
        )
        st.plotly_chart(fig, use_container_width=True)

        try:
            png_bytes = fig.to_image(format="png", scale=5)
            st.download_button(
                label="📥 Download Cumulative Graph (HIGH-RESOLUTION PNG)",
                data=png_bytes,
                file_name="Cumulative_Variance_Ratio_Khiari_style.png",
                mime="image/png"
            )
        except Exception:
            st.info("Install `kaleido` (`pip install kaleido`) to enable PNG export.")

    # ── Sub-tab B: Chi-Square CDF of CND r² ──────────────────────────────
    with subtab_chisq:
        st.markdown(
            "**Empirical vs. theoretical χ² cumulative distribution "
            "function – style of Magallanes-Quintanar et al. (2004)**"
        )

        df_r2 = cndpy.compute_indices(df, nutrient_cols, norms, critical_r2)

        fig_chi = cndpy.chisquare_cdf_figure(df_r2, critical_r2, prop_low, d_plus_1)
        st.plotly_chart(fig_chi, use_container_width=True)

        r2_fit = cndpy.chisquare_goodness_of_fit(df_r2, d_plus_1)

        st.info(
            f"**R² (empirical vs. theoretical χ²) = {r2_fit:.4f}**"
            f"  —  Critical r² = {critical_r2:.4f}"
            f"  (df = {d_plus_1}, low-yield proportion = {prop_low*100:.1f}%)."
        )

        try:
            png_chi = fig_chi.to_image(format="png", scale=5)
            st.download_button(
                label="📥 Download Chi-Square Graph (HIGH-RESOLUTION PNG)",
                data=png_chi,
                file_name=f"CND_ChiSquare_CDF_df{d_plus_1}.png",
                mime="image/png"
            )
        except Exception:
            st.info("Install `kaleido` to enable PNG export.")

    # ===================== TAB 4 =====================
    with tab4:
        st.subheader("Reference Norms (published; for consultation)")
        st.caption(
            "Consultation only: these are published norms for the crops, tissues, stages and conditions of the "
            "cited studies (Magallanes-Quintanar et al., 2004, nopal cladodes; Magallanes-Quintanar et al., 2006, "
            "maize). They are not used by Tabs 1 to 3 and should not be applied to other crops or conditions."
        )
        st.json(norms_tesis)

else:
    st.info("Please upload your CSV file")

st.caption("CND Dashboard 2022 Rafael Magallanes Quintanar 2022 April 2026")
