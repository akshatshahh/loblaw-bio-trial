#!/usr/bin/env python3
"""Interactive Streamlit dashboard for Bob's clinical-trial analysis."""
from pathlib import Path
import sys
import sqlite3
import pandas as pd
import plotly.express as px
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))
from load_data import DB_FILE, load_data
from analysis import POPULATIONS, compute_responder_statistics

CONTROL_LABEL = "control"
RESPONSE_ORDER = ["yes", "no", CONTROL_LABEL]

st.set_page_config(page_title="Loblaw Bio | Immune Cell Analysis", page_icon="🧬", layout="wide")

@st.cache_resource
def ensure_database() -> str:
    if not DB_FILE.exists():
        load_data()
    return str(DB_FILE)


@st.cache_data
def load_summary() -> pd.DataFrame:
    sql = """
    WITH sample_totals AS (
        SELECT sample_id, SUM(count) AS total_count
        FROM cell_count GROUP BY sample_id
    )
    SELECT s.sample_code AS sample, st.total_count,
           p.population_name AS population, cc.count,
           100.0 * cc.count / NULLIF(st.total_count, 0) AS percentage,
           pr.project_code AS project, su.subject_code AS subject,
           su.condition, su.treatment, su.response, su.sex,
           s.sample_type, s.time_from_treatment_start
    FROM sample s
    JOIN sample_totals st ON st.sample_id = s.sample_id
    JOIN cell_count cc ON cc.sample_id = s.sample_id
    JOIN population p ON p.population_id = cc.population_id
    JOIN subject su ON su.subject_id = s.subject_id
    JOIN project pr ON pr.project_id = su.project_id
    """
    with sqlite3.connect(DB_FILE) as conn:
        return pd.read_sql_query(sql, conn)


def _subset_label(conditions, treatments, sample_types) -> str:
    parts = [
        ", ".join(conditions) or "all conditions",
        ", ".join(treatments) or "all treatments",
        ", ".join(sample_types) or "all sample types",
    ]
    return " · ".join(parts)


def _fmt_stat(value) -> str:
    return f"{value:.4g}" if pd.notna(value) else "—"


def _response_label(series: pd.Series) -> pd.Series:
    labeled = series.fillna("").astype(str).str.strip()
    return labeled.where(labeled.isin(["yes", "no"]), CONTROL_LABEL)


def _valid_values(frame: pd.DataFrame, column: str, **filters) -> list:
    subset = frame
    for col, values in filters.items():
        if values:
            subset = subset[subset[col].isin(values)]
    return sorted(subset[column].dropna().unique())


def _drop_invalid(selected: list, valid: list, preferred: str | None = None) -> list:
    """Keep current choices that still exist; if none remain, pick a fallback.

    Streamlit clears a multiselect when its values leave the option list, so an
    empty `selected` after a condition change must be treated as invalid, not as
    an intentional clear.
    """
    valid_set = set(valid)
    kept = [value for value in selected if value in valid_set]
    if kept:
        return kept
    if preferred in valid_set:
        return [preferred]
    return list(valid)


def main():
    st.title("Loblaw Bio — Immune Cell Trial Dashboard")
    st.caption("Interactive analysis of cell-count.csv. Relative frequencies are calculated within sample.")

    try:
        with st.spinner("Loading cell-count.csv into the database..."):
            ensure_database()
    except Exception as exc:
        st.error(f"Could not prepare the database from cell-count.csv: {exc}")
        st.stop()

    df = load_summary()
    combos = df[["condition", "treatment", "sample_type"]].drop_duplicates()
    all_conditions = sorted(combos.condition.unique())

    if "filter_condition" not in st.session_state:
        st.session_state.filter_condition = ["melanoma"] if "melanoma" in all_conditions else all_conditions
    if "filter_treatment" not in st.session_state:
        st.session_state.filter_treatment = ["miraclib"]
    if "filter_sample_type" not in st.session_state:
        st.session_state.filter_sample_type = ["PBMC"]

    st.sidebar.header("Filters")
    conditions = st.sidebar.multiselect("Condition", all_conditions, key="filter_condition")

    valid_treatments = _valid_values(combos, "treatment", condition=conditions)
    st.session_state.filter_treatment = _drop_invalid(
        st.session_state.filter_treatment, valid_treatments, preferred="miraclib"
    )
    treatments = st.sidebar.multiselect("Treatment", valid_treatments, key="filter_treatment")

    valid_sample_types = _valid_values(combos, "sample_type", condition=conditions, treatment=treatments)
    st.session_state.filter_sample_type = _drop_invalid(
        st.session_state.filter_sample_type, valid_sample_types, preferred="PBMC"
    )
    sample_types = st.sidebar.multiselect("Sample type", valid_sample_types, key="filter_sample_type")
    st.sidebar.caption("Each filter only offers values that exist with the other selections. Healthy subjects are untreated (`none`).")

    with st.sidebar.expander("Available combinations"):
        combo_counts = (
            df.groupby(["condition", "treatment", "sample_type"], as_index=False)["sample"]
            .nunique()
            .rename(columns={"sample": "samples"})
        )
        st.dataframe(combo_counts, hide_index=True, use_container_width=True)

    mask = pd.Series(True, index=df.index)
    if conditions:
        mask &= df.condition.isin(conditions)
    if treatments:
        mask &= df.treatment.isin(treatments)
    if sample_types:
        mask &= df.sample_type.isin(sample_types)
    filtered = df[mask].copy()
    filtered["response_label"] = _response_label(filtered["response"])
    samples = filtered[["sample", "subject", "response"]].drop_duplicates()

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Samples", f"{samples['sample'].nunique():,}")
    c2.metric("Subjects", f"{samples.subject.nunique():,}")
    c3.metric("Responders", f"{(samples.response == 'yes').sum():,}")
    c4.metric("Non-responders", f"{(samples.response == 'no').sum():,}")

    subset_label = _subset_label(conditions, treatments, sample_types)

    tab1, tab2, tab3 = st.tabs(["Relative frequencies", "Response analysis", "Baseline subset"])

    with tab1:
        chosen_pop = st.multiselect("Population", POPULATIONS, default=POPULATIONS)
        overview = filtered[filtered.population.isin(chosen_pop)].copy()
        if overview.empty:
            st.warning("No samples match the current filters.")
        else:
            fig = px.box(
                overview,
                x="population",
                y="percentage",
                points=False,
                color="response_label",
                category_orders={"population": POPULATIONS, "response_label": RESPONSE_ORDER},
                labels={"percentage": "Relative frequency (%)", "response_label": "Response"},
                title=f"Cell-population relative frequencies — {subset_label}",
            )
            st.plotly_chart(fig, use_container_width=True)
            st.dataframe(
                overview[["sample", "total_count", "population", "count", "percentage", "project", "subject", "response_label", "sex", "sample_type", "time_from_treatment_start"]].sort_values(["sample", "population"]),
                use_container_width=True,
                hide_index=True,
            )

    with tab2:
        if filtered.empty:
            st.warning("No samples match the current filters.")
        else:
            analysis = filtered[filtered.response.isin(["yes", "no"])].copy()
            fig = px.box(
                filtered,
                x="population",
                y="percentage",
                color="response_label",
                points=False,
                category_orders={"population": POPULATIONS, "response_label": RESPONSE_ORDER},
                labels={"percentage": "Relative frequency (%)", "response_label": "Response"},
                title=f"Response comparison — {subset_label}",
            )
            st.plotly_chart(fig, use_container_width=True)

            has_both = not analysis.empty and {"yes", "no"}.issubset(set(analysis.response.unique()))
            has_controls = CONTROL_LABEL in set(filtered.response_label)
            if analysis.empty:
                st.info("This subset has no responder/non-responder labels, so Mann–Whitney tests are not run. The boxplots show cell-population frequencies for untreated/control samples.")
                summary = (
                    filtered.groupby("population", as_index=False)["percentage"]
                    .agg(n_samples="count", mean_pct="mean", median_pct="median")
                )
                summary["population"] = pd.Categorical(summary["population"], POPULATIONS, ordered=True)
                st.subheader("Population summary")
                st.dataframe(summary.sort_values("population"), use_container_width=True, hide_index=True)
            elif not has_both:
                st.info("Statistical tests need both responder and non-responder samples in the current filter.")
            else:
                stats = compute_responder_statistics(analysis)
                display = stats.copy()
                display["p_value"] = display["p_value"].map(_fmt_stat)
                display["q_value_fdr_bh"] = display["q_value_fdr_bh"].map(_fmt_stat)
                st.subheader("Statistical evidence")
                st.dataframe(display, use_container_width=True, hide_index=True)
                significant = stats[stats.significant_fdr_0_05]
                if significant.empty:
                    st.info("No cell population remains statistically significant after Benjamini–Hochberg FDR correction at 0.05.")
                else:
                    st.success("Significant populations after FDR correction: " + ", ".join(significant.population))
                caption = "Test: two-sided Mann–Whitney U on sample-level relative frequencies; q-values use Benjamini–Hochberg FDR correction across the five populations."
                if has_controls:
                    caption += " Control/unlabeled samples are shown in the plot but excluded from the tests."
                st.caption(caption)

    with tab3:
        baseline = filtered[filtered.time_from_treatment_start == 0][["project", "sample", "subject", "response_label", "sex"]].drop_duplicates()
        if baseline.empty:
            st.warning("No baseline samples (time from treatment start = 0) match the current filters.")
        else:
            st.metric("Baseline samples", f"{baseline['sample'].nunique():,}")
            left, right = st.columns(2)
            with left:
                st.subheader("Samples by project")
                st.dataframe(baseline.groupby("project").size().reset_index(name="sample_count"), hide_index=True, use_container_width=True)
            with right:
                st.subheader("Subjects by response")
                st.dataframe(
                    baseline[["subject", "response_label"]].drop_duplicates().groupby("response_label").size().reset_index(name="subject_count"),
                    hide_index=True,
                    use_container_width=True,
                )
            st.subheader("Subjects by sex")
            st.dataframe(baseline[["subject", "sex"]].drop_duplicates().groupby("sex").size().reset_index(name="subject_count"), hide_index=True, use_container_width=True)
        
if __name__ == "__main__":
    main()
