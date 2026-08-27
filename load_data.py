"""Create immune_trial.db and load cell-count.csv (no arguments required)."""
from __future__ import annotations

import csv
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "immune_trial.db"
POPULATIONS = ("b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte")

SCHEMA = """
PRAGMA foreign_keys = ON;
CREATE TABLE projects (
  project_id TEXT PRIMARY KEY
);
CREATE TABLE subjects (
  project_id TEXT NOT NULL REFERENCES projects(project_id),
  subject_id TEXT NOT NULL,
  indication TEXT NOT NULL,
  age INTEGER,
  gender TEXT,
  treatment TEXT,
  response TEXT CHECK(response IN ('yes','no') OR response IS NULL),
  PRIMARY KEY (project_id, subject_id)
);
CREATE TABLE samples (
  sample_id TEXT PRIMARY KEY,
  project_id TEXT NOT NULL,
  subject_id TEXT NOT NULL,
  sample_type TEXT NOT NULL,
  time_from_treatment_start REAL NOT NULL,
  FOREIGN KEY (project_id, subject_id) REFERENCES subjects(project_id, subject_id)
);
CREATE TABLE cell_populations (
  population_id INTEGER PRIMARY KEY,
  name TEXT NOT NULL UNIQUE
);
CREATE TABLE cell_counts (
  sample_id TEXT NOT NULL REFERENCES samples(sample_id) ON DELETE CASCADE,
  population_id INTEGER NOT NULL REFERENCES cell_populations(population_id),
  count INTEGER NOT NULL CHECK(count >= 0),
  PRIMARY KEY (sample_id, population_id)
);
CREATE INDEX idx_subject_filter ON subjects(indication, treatment, response, gender);
CREATE INDEX idx_sample_filter ON samples(sample_type, time_from_treatment_start);
CREATE INDEX idx_sample_subject ON samples(project_id, subject_id);
"""


def _value(row: dict[str, str], *names: str, required: bool = True) -> str | None:
    for name in names:
        if name in row and row[name] is not None and row[name].strip() != "":
            return row[name].strip()
    if required:
        raise ValueError(f"Missing required column/value (accepted: {', '.join(names)})")
    return None


def load(csv_path: Path = CSV_PATH, db_path: Path = DB_PATH) -> dict[str, int]:
    if not csv_path.exists():
        raise FileNotFoundError(f"Input not found: {csv_path}. Place cell-count.csv in the repository root.")
    if db_path.exists():
        db_path.unlink()
    con = sqlite3.connect(db_path)
    try:
        con.executescript(SCHEMA)
        con.executemany("INSERT INTO cell_populations(name) VALUES (?)", [(p,) for p in POPULATIONS])
        population_ids = dict(con.execute("SELECT name, population_id FROM cell_populations"))
        projects: set[str] = set()
        subjects: dict[tuple[str, str], tuple] = {}
        samples, counts = [], []
        with csv_path.open(newline="", encoding="utf-8-sig") as handle:
            for line, row in enumerate(csv.DictReader(handle), start=2):
                try:
                    project = _value(row, "project")
                    subject = _value(row, "subject", "subject_id")
                    sample = _value(row, "sample", "sample_id")
                    indication = _value(row, "condition", "indication").lower()
                    gender = _value(row, "sex", "gender", required=False)
                    treatment = _value(row, "treatment").lower()
                    response = _value(row, "response", required=False)
                    response = response.lower() if response else None
                    if response not in {"yes", "no", None}:
                        raise ValueError(f"invalid response {response!r}")
                    projects.add(project)
                    subject_row = (project, subject, indication, int(_value(row, "age")), gender.upper() if gender else None, treatment, response)
                    key = (project, subject)
                    if key in subjects and subjects[key] != subject_row:
                        raise ValueError(f"conflicting metadata for subject {key}")
                    subjects[key] = subject_row
                    sample_type = _value(row, "sample_type").upper()
                    time = float(_value(row, "time_from_treatment_start"))
                    samples.append((sample, project, subject, sample_type, time))
                    for population in POPULATIONS:
                        count = int(_value(row, population))
                        if count < 0:
                            raise ValueError(f"negative {population} count")
                        counts.append((sample, population_ids[population], count))
                except Exception as exc:
                    raise ValueError(f"Invalid CSV row {line}: {exc}") from exc
        with con:
            con.executemany("INSERT INTO projects VALUES (?)", [(p,) for p in sorted(projects)])
            con.executemany("INSERT INTO subjects VALUES (?,?,?,?,?,?,?)", subjects.values())
            con.executemany("INSERT INTO samples VALUES (?,?,?,?,?)", samples)
            con.executemany("INSERT INTO cell_counts VALUES (?,?,?)", counts)
        return {"projects": len(projects), "subjects": len(subjects), "samples": len(samples), "cell_counts": len(counts)}
    except Exception:
        con.close()
        db_path.unlink(missing_ok=True)
        raise
    finally:
        try:
            con.close()
        except Exception:
            pass


if __name__ == "__main__":
    result = load()
    print("Loaded " + ", ".join(f"{v:,} {k}" for k, v in result.items()) + f" into {DB_PATH.name}")
