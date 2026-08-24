#!/usr/bin/env python3
"""Generate static figures for the reproducible pipeline."""
from pathlib import Path
import sqlite3
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DB_FILE = ROOT / "loblaw_bio.db"
OUTPUT_DIR = ROOT / "outputs"
PLOT_DIR = ROOT / "plots"

SUMMARY_SQL = """
WITH sample_totals AS (
    SELECT sample_id, SUM(count) AS total_count FROM cell_count GROUP BY sample_id
)
SELECT s.sample_code AS sample, st.total_count, p.population_name AS population,
       cc.count, 100.0 * cc.count / NULLIF(st.total_count, 0) AS percentage,
       su.condition, su.treatment, su.response, s.sample_type
FROM sample s
JOIN sample_totals st ON st.sample_id = s.sample_id
JOIN cell_count cc ON cc.sample_id = s.sample_id
JOIN population p ON p.population_id = cc.population_id
JOIN subject su ON su.subject_id = s.subject_id;
"""


def make_boxplot() -> None:
    with sqlite3.connect(DB_FILE) as conn:
        df = pd.read_sql_query(SUMMARY_SQL, conn)
    df = df[
        (df.condition == "melanoma")
        & (df.treatment == "miraclib")
        & (df.sample_type == "PBMC")
        & (df.response.isin(["yes", "no"]))
    ].copy()

    fig, ax = plt.subplots(figsize=(10, 6.5))
    data = []
    labels = []
    for population in ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]:
        data.extend([
            df.loc[(df.population == population) & (df.response == "yes"), "percentage"].tolist(),
            df.loc[(df.population == population) & (df.response == "no"), "percentage"].tolist(),
        ])
        labels.extend([f"{population}\nResponder", f"{population}\nNon-responder"])
    positions = list(range(1, len(data) + 1))
    ax.boxplot(data, positions=positions, widths=0.65, showfliers=False)
    ax.set_xticks(positions, labels, rotation=45, ha="right")
    ax.set_ylabel("Relative frequency (%)")
    ax.set_title("Melanoma PBMC: cell-population frequency by response\nMiraclib treatment")
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "response_boxplot.png", dpi=180)
    plt.close(fig)


def make_baseline_project_plot() -> None:
    path = OUTPUT_DIR / "baseline_samples_by_project.csv"
    df = pd.read_csv(path)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.bar(df["project"], df["sample_count"])
    ax.set_title("Baseline melanoma PBMC samples by project\nMiraclib")
    ax.set_xlabel("Project")
    ax.set_ylabel("Samples")
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "baseline_samples_by_project.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    make_boxplot()
    make_baseline_project_plot()
    print("Plots written to plots/")
