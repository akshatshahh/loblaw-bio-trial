#!/usr/bin/env python3
"""Reusable analysis functions for the Loblaw Bio trial."""
from pathlib import Path
import sqlite3
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
DB_FILE = ROOT / "loblaw_bio.db"
OUTPUT_DIR = ROOT / "outputs"
PLOT_DIR = ROOT / "plots"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

SUMMARY_SQL = """
WITH sample_totals AS (
    SELECT s.sample_id, SUM(cc.count) AS total_count
    FROM sample s
    JOIN cell_count cc ON cc.sample_id = s.sample_id
    GROUP BY s.sample_id
)
SELECT
    s.sample_code AS sample,
    st.total_count,
    p.population_name AS population,
    cc.count,
    ROUND(100.0 * cc.count / NULLIF(st.total_count, 0), 6) AS percentage,
    pr.project_code AS project,
    su.subject_code AS subject,
    su.condition,
    su.treatment,
    su.response,
    su.sex,
    s.sample_type,
    s.time_from_treatment_start
FROM sample s
JOIN subject su ON su.subject_id = s.subject_id
JOIN project pr ON pr.project_id = su.project_id
JOIN sample_totals st ON st.sample_id = s.sample_id
JOIN cell_count cc ON cc.sample_id = s.sample_id
JOIN population p ON p.population_id = cc.population_id
ORDER BY s.sample_code, p.population_id;
"""


def read_summary(conn: sqlite3.Connection) -> pd.DataFrame:
    return pd.read_sql_query(SUMMARY_SQL, conn)


def compute_responder_statistics(analysis: pd.DataFrame) -> pd.DataFrame:
    """Mann–Whitney U + BH FDR on sample-level relative frequencies by population."""
    stats_rows = []
    p_values: list[float | None] = []
    for population in POPULATIONS:
        current = analysis[analysis["population"] == population]
        resp = current.loc[current["response"] == "yes", "percentage"].dropna()
        nonresp = current.loc[current["response"] == "no", "percentage"].dropna()
        row = {
            "population": population,
            "n_responder_samples": int(resp.size),
            "n_nonresponder_samples": int(nonresp.size),
            "responder_mean_pct": float(resp.mean()) if resp.size else float("nan"),
            "nonresponder_mean_pct": float(nonresp.mean()) if nonresp.size else float("nan"),
            "responder_median_pct": float(resp.median()) if resp.size else float("nan"),
            "nonresponder_median_pct": float(nonresp.median()) if nonresp.size else float("nan"),
            "u_statistic": float("nan"),
            "p_value": float("nan"),
        }
        if resp.size > 0 and nonresp.size > 0:
            u_stat, p_value = mannwhitneyu(resp, nonresp, alternative="two-sided")
            row["u_statistic"] = float(u_stat)
            row["p_value"] = float(p_value)
            p_values.append(float(p_value))
        else:
            p_values.append(None)
        stats_rows.append(row)

    stats = pd.DataFrame(stats_rows)
    q_values = [float("nan")] * len(stats_rows)
    valid_idx = [i for i, p in enumerate(p_values) if p is not None]
    if valid_idx:
        corrected = multipletests([p_values[i] for i in valid_idx], method="fdr_bh")[1]
        for i, q in zip(valid_idx, corrected):
            q_values[i] = float(q)
    stats["q_value_fdr_bh"] = q_values
    stats["significant_fdr_0_05"] = stats["q_value_fdr_bh"] < 0.05
    return stats


def run_analysis() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    OUTPUT_DIR.mkdir(exist_ok=True)
    PLOT_DIR.mkdir(exist_ok=True)
    with sqlite3.connect(DB_FILE) as conn:
        summary = read_summary(conn)

    summary.to_csv(OUTPUT_DIR / "relative_frequency_summary.csv", index=False)

    analysis = summary[
        (summary["condition"] == "melanoma")
        & (summary["treatment"] == "miraclib")
        & (summary["sample_type"] == "PBMC")
    ].copy()

    # Analyze each sample as an observation, matching the requested sample-level boxplots.
    stats = compute_responder_statistics(analysis)
    stats.to_csv(OUTPUT_DIR / "responder_statistics.csv", index=False)

    baseline = summary[
        (summary["condition"] == "melanoma")
        & (summary["treatment"] == "miraclib")
        & (summary["sample_type"] == "PBMC")
        & (summary["time_from_treatment_start"] == 0)
    ].copy()
    baseline_samples = baseline[["project", "sample", "subject", "response", "sex"]].drop_duplicates()
    project_counts = (
        baseline_samples.groupby("project", as_index=False).size().rename(columns={"size": "sample_count"})
    )
    response_counts = (
        baseline_samples[["subject", "response"]].drop_duplicates().groupby("response", as_index=False).size()
        .rename(columns={"size": "subject_count"})
    )
    sex_counts = (
        baseline_samples[["subject", "sex"]].drop_duplicates().groupby("sex", as_index=False).size()
        .rename(columns={"size": "subject_count"})
    )
    project_counts.to_csv(OUTPUT_DIR / "baseline_samples_by_project.csv", index=False)
    response_counts.to_csv(OUTPUT_DIR / "baseline_subjects_by_response.csv", index=False)
    sex_counts.to_csv(OUTPUT_DIR / "baseline_subjects_by_sex.csv", index=False)

    # A combined, machine-readable summary for grading/reproducibility.
    baseline_overview = pd.DataFrame(
        [{
            "baseline_samples": baseline_samples["sample"].nunique(),
            "baseline_subjects": baseline_samples["subject"].nunique(),
            "responder_subjects": int((baseline_samples[["subject", "response"]].drop_duplicates()["response"] == "yes").sum()),
            "nonresponder_subjects": int((baseline_samples[["subject", "response"]].drop_duplicates()["response"] == "no").sum()),
            "male_subjects": int((baseline_samples[["subject", "sex"]].drop_duplicates()["sex"] == "M").sum()),
            "female_subjects": int((baseline_samples[["subject", "sex"]].drop_duplicates()["sex"] == "F").sum()),
        }]
    )
    baseline_overview.to_csv(OUTPUT_DIR / "baseline_overview.csv", index=False)

    return summary, stats, baseline_overview


if __name__ == "__main__":
    run_analysis()
    print("Analysis outputs written to outputs/")
