# Immune Cell Trial Analysis

A reproducible SQLite/Python analysis and interactive Streamlit dashboard for Loblaw Bio's immune-cell clinical-trial data.

## Run in GitHub Codespaces

```bash
make setup
make pipeline
make dashboard
```

Open forwarded port **8501** after the dashboard starts. The repository contains the supplied `cell-count.csv`; `make pipeline` recreates `immune_trial.db` and every file in `outputs/`. Run tests with `make test`.

## Results

The pipeline loaded 3 projects, 3,500 subjects, and 10,500 samples. It produces 52,500 per-sample frequency rows, responder analysis data, Mann–Whitney U statistics with Benjamini–Hochberg false-discovery-rate correction, a publication-ready boxplot, the requested baseline sample list, and a JSON subset summary.

In the melanoma/miraclib/PBMC comparison, **no cell population is significant at 5% FDR**. CD4 T cells have the smallest raw p-value (0.0133; responder median 0.56 percentage points higher), but this does not survive correction across five populations (FDR-adjusted p=0.0667). The baseline subset contains 656 samples: 384 in prj1 and 272 in prj3; 331 unique responders and 325 non-responders; 344 males and 312 females. Across melanoma male responders at time 0, including all sample and treatment types as requested, the average B-cell count is **10,206.15**.

The responder comparison includes only melanoma, miraclib, PBMC samples with a yes/no response. Mann–Whitney U is used because percentages are bounded and need not be normally distributed. The output reports both nominal p-values and Benjamini–Hochberg FDR-adjusted p-values across the fixed family of five populations. These are exploratory associations, not a validated predictive model: repeated samples from one subject are correlated, and a confirmatory analysis should use a subject-aware mixed-effects model or one prespecified time point. Quintazide is retained only as future comparator context and is not mixed into the required miraclib analysis.

## Relational schema

- `projects(project_id)` stores the project dimension.
- `subjects(project_id, subject_id, indication, age, gender, treatment, response)` uses a composite key because subject identifiers may repeat between projects.
- `samples(sample_id, project_id, subject_id, sample_type, time_from_treatment_start)` models longitudinal specimens.
- `cell_populations(population_id, name)` is an extensible vocabulary.
- `cell_counts(sample_id, population_id, count)` stores measurements in tidy/long form with a composite primary key.

This normalization avoids repeating patient metadata for every specimen and avoids a schema migration whenever a new population is measured. Foreign keys and checks preserve integrity; indexes cover the common cohort filters and joins. It scales comfortably to hundreds of projects and thousands of samples. At much larger scale, the same logical model ports to PostgreSQL, while analytical extracts can be materialized to Parquet or a warehouse.

## Code structure

`load_data.py` is the required argument-free, root-level loader. It validates rows, loads in a transaction, and leaves no partial database on failure. `analysis.py` contains composable SQL/data functions and the headless output pipeline. `dashboard.py` reads the same functions, preventing dashboard and batch logic from drifting. `tests/` provides a small end-to-end fixture test.

## Dashboard link

[Open the live Streamlit dashboard](https://immune-cell-trial-analysis.streamlit.app/)

For local or Codespaces use, run `make dashboard` and open port **8501** (`http://localhost:8501` locally or the forwarded-port URL in Codespaces).
