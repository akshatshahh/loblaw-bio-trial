#!/usr/bin/env python3
"""Initialize the SQLite database and load cell-count.csv."""
from pathlib import Path
import csv
import sqlite3

ROOT = Path(__file__).resolve().parent
DATA_FILE = ROOT / "cell-count.csv" if (ROOT / "cell-count.csv").exists() else ROOT / "data" / "cell-count.csv"
DB_FILE = ROOT / "loblaw_bio.db"

POPULATIONS = ("b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte")

SCHEMA = """
PRAGMA foreign_keys = ON;

CREATE TABLE IF NOT EXISTS project (
    project_id INTEGER PRIMARY KEY,
    project_code TEXT NOT NULL UNIQUE
);

CREATE TABLE IF NOT EXISTS subject (
    subject_id INTEGER PRIMARY KEY,
    project_id INTEGER NOT NULL REFERENCES project(project_id),
    subject_code TEXT NOT NULL,
    condition TEXT,
    age INTEGER,
    sex TEXT,
    treatment TEXT,
    response TEXT,
    UNIQUE(project_id, subject_code)
);

CREATE TABLE IF NOT EXISTS sample (
    sample_id INTEGER PRIMARY KEY,
    subject_id INTEGER NOT NULL REFERENCES subject(subject_id),
    sample_code TEXT NOT NULL UNIQUE,
    sample_type TEXT NOT NULL,
    time_from_treatment_start REAL NOT NULL
);

CREATE TABLE IF NOT EXISTS population (
    population_id INTEGER PRIMARY KEY,
    population_name TEXT NOT NULL UNIQUE
);

CREATE TABLE IF NOT EXISTS cell_count (
    sample_id INTEGER NOT NULL REFERENCES sample(sample_id) ON DELETE CASCADE,
    population_id INTEGER NOT NULL REFERENCES population(population_id),
    count INTEGER NOT NULL CHECK(count >= 0),
    PRIMARY KEY(sample_id, population_id)
);

CREATE INDEX IF NOT EXISTS idx_subject_project ON subject(project_id);
CREATE INDEX IF NOT EXISTS idx_sample_subject ON sample(subject_id);
CREATE INDEX IF NOT EXISTS idx_sample_type_time ON sample(sample_type, time_from_treatment_start);
CREATE INDEX IF NOT EXISTS idx_cell_count_population ON cell_count(population_id);
"""


def reset_database(conn: sqlite3.Connection) -> None:
    conn.executescript(
        """
        DROP TABLE IF EXISTS cell_count;
        DROP TABLE IF EXISTS population;
        DROP TABLE IF EXISTS sample;
        DROP TABLE IF EXISTS subject;
        DROP TABLE IF EXISTS project;
        """
    )
    conn.executescript(SCHEMA)


def load_data() -> None:
    if not DATA_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {DATA_FILE}")

    conn = sqlite3.connect(DB_FILE)
    try:
        reset_database(conn)
        conn.executemany(
            "INSERT INTO population(population_name) VALUES (?)",
            [(p,) for p in POPULATIONS],
        )
        pop_ids = {
            row[1]: row[0]
            for row in conn.execute("SELECT population_id, population_name FROM population")
        }

        projects = {}
        subjects = {}
        samples = []
        cell_counts = []

        with DATA_FILE.open(newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            required = {
                "project", "subject", "condition", "age", "sex", "treatment", "response",
                "sample", "sample_type", "time_from_treatment_start", *POPULATIONS
            }
            missing = required - set(reader.fieldnames or [])
            if missing:
                raise ValueError(f"Missing required columns: {sorted(missing)}")

            for row in reader:
                project_code = row["project"]
                subject_code = row["subject"]
                sample_code = row["sample"]

                if project_code not in projects:
                    cur = conn.execute(
                        "INSERT INTO project(project_code) VALUES (?)",
                        (project_code,),
                    )
                    projects[project_code] = cur.lastrowid

                project_id = projects[project_code]
                key = (project_id, subject_code)
                if key not in subjects:
                    cur = conn.execute(
                        """
                        INSERT INTO subject(project_id, subject_code, condition, age, sex, treatment, response)
                        VALUES (?, ?, ?, ?, ?, ?, ?)
                        """,
                        (
                            project_id, subject_code, row["condition"], int(row["age"]), row["sex"],
                            row["treatment"], row["response"],
                        ),
                    )
                    subjects[key] = cur.lastrowid

                subject_id = subjects[key]
                cur = conn.execute(
                    """
                    INSERT INTO sample(subject_id, sample_code, sample_type, time_from_treatment_start)
                    VALUES (?, ?, ?, ?)
                    """,
                    (
                        subject_id,
                        sample_code,
                        row["sample_type"],
                        float(row["time_from_treatment_start"]),
                    ),
                )
                sample_id = cur.lastrowid
                samples.append(sample_id)
                cell_counts.extend(
                    (sample_id, pop_ids[p], int(row[p])) for p in POPULATIONS
                )

        conn.executemany(
            "INSERT INTO cell_count(sample_id, population_id, count) VALUES (?, ?, ?)",
            cell_counts,
        )
        conn.commit()
        print(f"Loaded {len(samples):,} samples and {len(cell_counts):,} cell-count records into {DB_FILE.name}")
    finally:
        conn.close()


if __name__ == "__main__":
    load_data()
