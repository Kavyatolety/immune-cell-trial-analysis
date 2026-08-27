"""Reproducible analyses for Parts 2–4."""
from __future__ import annotations

import json
import sqlite3
from contextlib import contextmanager
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parent
DB_PATH = ROOT / "immune_trial.db"
OUTPUT_DIR = ROOT / "outputs"


@contextmanager
def connect(db_path: Path = DB_PATH):
    con = sqlite3.connect(db_path)
    try:
        yield con
    finally:
        con.close()


def frequencies(con) -> pd.DataFrame:
    return pd.read_sql_query("""
      SELECT s.sample_id AS sample,
             SUM(c.count) OVER (PARTITION BY s.sample_id) AS total_count,
             p.name AS population, c.count,
             100.0 * c.count / NULLIF(SUM(c.count) OVER (PARTITION BY s.sample_id), 0) AS percentage
      FROM samples s JOIN cell_counts c USING(sample_id)
      JOIN cell_populations p USING(population_id)
      ORDER BY s.sample_id, p.population_id
    """, con)


def responder_data(con) -> pd.DataFrame:
    return pd.read_sql_query("""
      WITH f AS (
        SELECT s.sample_id, p.name population, c.count,
               100.0*c.count/NULLIF(SUM(c.count) OVER(PARTITION BY s.sample_id),0) percentage
        FROM samples s JOIN cell_counts c USING(sample_id)
        JOIN cell_populations p USING(population_id)
      )
      SELECT f.*, u.response
      FROM f JOIN samples s USING(sample_id)
      JOIN subjects u ON u.project_id=s.project_id AND u.subject_id=s.subject_id
      WHERE lower(u.indication)='melanoma' AND lower(u.treatment)='miraclib'
        AND upper(s.sample_type)='PBMC' AND u.response IN ('yes','no')
    """, con)


def statistics(data: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for population, frame in data.groupby("population", sort=False):
        yes = frame.loc[frame.response == "yes", "percentage"]
        no = frame.loc[frame.response == "no", "percentage"]
        test = mannwhitneyu(yes, no, alternative="two-sided")
        rows.append({"population": population, "responders_n": len(yes), "nonresponders_n": len(no),
                     "responders_median_pct": yes.median(), "nonresponders_median_pct": no.median(),
                     "median_difference_pp": yes.median() - no.median(), "u_statistic": test.statistic, "p_value": test.pvalue})
    result = pd.DataFrame(rows)
    result["significant_unadjusted_0_05"] = result.p_value < 0.05
    result["p_value_fdr_bh"] = multipletests(result.p_value, method="fdr_bh")[1]
    result["significant_fdr_0_05"] = result.p_value_fdr_bh < 0.05
    return result


def subset(con) -> tuple[pd.DataFrame, dict]:
    samples = pd.read_sql_query("""
      SELECT s.sample_id, s.project_id AS project, s.subject_id, u.response, u.gender
      FROM samples s JOIN subjects u ON u.project_id=s.project_id AND u.subject_id=s.subject_id
      WHERE lower(u.indication)='melanoma' AND lower(u.treatment)='miraclib'
        AND upper(s.sample_type)='PBMC' AND s.time_from_treatment_start=0
      ORDER BY s.project_id, s.sample_id
    """, con)
    by_project = samples.groupby("project").size().astype(int).to_dict()
    unique_subjects = samples.drop_duplicates(["project", "subject_id"])
    avg_b = pd.read_sql_query("""
      SELECT AVG(c.count) average_b_cells
      FROM cell_counts c JOIN cell_populations p USING(population_id)
      JOIN samples s USING(sample_id)
      JOIN subjects u ON u.project_id=s.project_id AND u.subject_id=s.subject_id
      WHERE p.name='b_cell' AND lower(u.indication)='melanoma'
        AND upper(u.gender) IN ('M','MALE') AND u.response='yes'
        AND s.time_from_treatment_start=0
    """, con).iloc[0, 0]
    summary = {"filters": {"indication": "melanoma", "sample_type": "PBMC", "time": 0, "treatment": "miraclib"},
               "sample_count_by_project": by_project,
               "unique_subjects_by_response": unique_subjects.response.value_counts(dropna=False).astype(int).to_dict(),
               "unique_subjects_by_gender": unique_subjects.gender.value_counts(dropna=False).astype(int).to_dict(),
               "melanoma_male_responder_average_b_cells_at_time_0": None if pd.isna(avg_b) else round(float(avg_b), 2),
               "average_scope_note": "All sample and treatment types; melanoma males, responders, time=0."}
    return samples, summary


def run() -> None:
    OUTPUT_DIR.mkdir(exist_ok=True)
    with connect() as con:
        freq = frequencies(con)
        response = responder_data(con)
        stats = statistics(response)
        baseline, summary = subset(con)
    freq.to_csv(OUTPUT_DIR / "part2_frequency_table.csv", index=False)
    response.to_csv(OUTPUT_DIR / "part3_responder_data.csv", index=False)
    stats.to_csv(OUTPUT_DIR / "part3_statistics.csv", index=False)
    baseline.to_csv(OUTPUT_DIR / "part4_baseline_samples.csv", index=False)
    (OUTPUT_DIR / "part4_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    sns.set_theme(style="whitegrid")
    fig, ax = plt.subplots(figsize=(11, 6))
    sns.boxplot(data=response, x="population", y="percentage", hue="response", hue_order=["yes", "no"], ax=ax)
    ax.set(title="Melanoma PBMC: miraclib responders vs non-responders", xlabel="Cell population", ylabel="Relative frequency (%)")
    ax.legend(title="Response")
    fig.tight_layout(); fig.savefig(OUTPUT_DIR / "part3_boxplot.png", dpi=180); plt.close(fig)
    print(f"Generated {len(freq):,} frequency rows; {stats.significant_fdr_0_05.sum()} FDR-significant populations.")


if __name__ == "__main__":
    run()
