"""Validate table-specific sample membership and select raw or existing counts."""
import csv
import re
from pathlib import Path

NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
DESIGN = {
    "HEK_2016": {"WT": 3, "K42R": 3, "Kaiso_KO": 3},
    "HEK_2025": {"WT": 3, "Trim_KO": 3},
    "Caki_WT_DKO": {"WT": 3, "DKO": 3},
}

def read_design(path, counts_dir, reuse=True):
    cohorts = {c: [] for c in DESIGN}
    samples, used_paths = {}, set()
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"cohort", "condition", "sample", "display", "fastq", "reuse_count_id"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError("Required cohort manifest columns: " + ", ".join(sorted(required)))
        for row in reader:
            row = {k: (row[k] or "").strip() for k in required}
            c, cond, sample = (row[k] for k in ("cohort", "condition", "sample"))
            if c not in DESIGN or cond not in DESIGN[c]:
                raise ValueError(f"Unexpected cohort/condition: {c}/{cond}")
            if not all(NAME.fullmatch(row[k]) for k in ("sample", "display", "condition")):
                raise ValueError(f"Invalid sample metadata: {row}")
            if sample in samples:
                raise ValueError(f"Duplicate sample: {sample}")
            fastq = row["fastq"]
            if not fastq.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
                raise ValueError(f"Expected FASTQ: {fastq}")
            reuse_id = row["reuse_count_id"]
            if reuse_id and not NAME.fullmatch(reuse_id):
                raise ValueError(f"Invalid reuse_count_id: {reuse_id}")
            count = Path(counts_dir) / (reuse_id + ".counts")
            row["existing_count"] = str(count) if reuse and reuse_id and count.is_file() else None
            source = Path(row["existing_count"] or fastq).resolve()
            if source in used_paths:
                raise ValueError(f"Repeated input: {source}")
            used_paths.add(source)
            samples[sample] = row
            cohorts[c].append(row)
    for cohort, rows in cohorts.items():
        actual = {cond: sum(r["condition"] == cond for r in rows) for cond in DESIGN[cohort]}
        if actual != DESIGN[cohort]:
            raise ValueError(f"{cohort}: expected {DESIGN[cohort]}, got {actual}")
        if len({r["display"] for r in rows}) != len(rows):
            raise ValueError(f"Duplicate display names in {cohort}")
    return cohorts, samples
