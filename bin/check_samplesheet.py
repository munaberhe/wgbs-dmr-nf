#!/usr/bin/env python3
"""Check the samplesheet and contrasts before any expensive step runs."""

import argparse
import csv
import re
import sys
from pathlib import Path

SAMPLE_COLUMNS = ["sample", "condition", "replicate", "fastq_1", "fastq_2"]
REPORT_COLUMNS = ["sample", "condition", "replicate", "cpg_report"]
CONTRAST_COLUMNS = ["contrast", "target", "reference"]
SAFE_NAME = re.compile(r"^[A-Za-z0-9_.-]+$")


def read_csv(path, required):
    """Read a CSV into a list of dicts and check its columns."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in required if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"{path}: missing columns {missing}")
        rows = [{c: (row[c] or "").strip() for c in required} for row in reader]
    if not rows:
        raise ValueError(f"{path}: file has no data rows")
    return rows


def make_absolute(path, base_dir):
    """Turn a relative path into an absolute one. Leave s3:// and https:// alone."""
    if "://" in path or path.startswith("/"):
        return path
    return str(Path(base_dir) / path)


def check_names(rows, columns):
    """Checks that both kinds of sample sheet share."""
    seen_samples = set()
    seen_replicates = set()
    for number, row in enumerate(rows, start=2):
        for column in columns:
            if not row[column]:
                raise ValueError(f"samplesheet line {number}: '{column}' is empty")
        for column in ("sample", "condition"):
            if not SAFE_NAME.match(row[column]):
                raise ValueError(f"samplesheet line {number}: '{row[column]}' has unsafe characters")
        if row["sample"] in seen_samples:
            raise ValueError(f"samplesheet line {number}: duplicate sample '{row['sample']}'")
        replicate = (row["condition"], row["replicate"])
        if replicate in seen_replicates:
            raise ValueError(f"samplesheet line {number}: duplicate replicate {replicate}")
        seen_samples.add(row["sample"])
        seen_replicates.add(replicate)


def check_samples(rows, base_dir):
    """Check a sheet that lists two FASTQ files per sample."""
    check_names(rows, SAMPLE_COLUMNS)
    for number, row in enumerate(rows, start=2):
        for column in ("fastq_1", "fastq_2"):
            if not row[column].endswith((".fq.gz", ".fastq.gz")):
                raise ValueError(f"samplesheet line {number}: {column} must be a gzipped FASTQ")
            row[column] = make_absolute(row[column], base_dir)
        if row["fastq_1"] == row["fastq_2"]:
            raise ValueError(f"samplesheet line {number}: fastq_1 and fastq_2 are the same file")
    return rows


def check_reports(rows, base_dir):
    """Check a sheet that lists one Bismark CpG report per sample."""
    check_names(rows, REPORT_COLUMNS)
    seen_reports = set()
    for number, row in enumerate(rows, start=2):
        # 1. Refuse any other file type
        if not row["cpg_report"].endswith(".CpG_report.txt.gz"):
            raise ValueError(f"samplesheet line {number}: cpg_report must end in .CpG_report.txt.gz")

        # 2. Turn a relative path into a full path
        row["cpg_report"] = make_absolute(row["cpg_report"], base_dir)

        # 3. Refuse a report that was already listed, then remember this one
        if row["cpg_report"] in seen_reports:
            raise ValueError(f"samplesheet line {number}: duplicate report '{row['cpg_report']}'")
        seen_reports.add(row["cpg_report"])
    return rows


def check_contrasts(rows, conditions):
    names = set()
    for row in rows:
        if not SAFE_NAME.match(row["contrast"]):
            raise ValueError(f"contrast name '{row['contrast']}' has unsafe characters")
        if row["contrast"] in names:
            raise ValueError(f"duplicate contrast '{row['contrast']}'")
        for column in ("target", "reference"):
            if row[column] not in conditions:
                raise ValueError(f"contrast '{row['contrast']}': unknown condition '{row[column]}'")
        if row["target"] == row["reference"]:
            raise ValueError(f"contrast '{row['contrast']}': target and reference are identical")
        names.add(row["contrast"])
    return rows


def write_csv(path, rows, columns):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--contrasts", required=True)
    parser.add_argument("--base-dir", required=True, help="Folder that relative paths start from")
    parser.add_argument("--from-reports", action="store_true", help="Sheet lists CpG reports")
    args = parser.parse_args()

    columns = REPORT_COLUMNS if args.from_reports else SAMPLE_COLUMNS
    check = check_reports if args.from_reports else check_samples

    try:
        samples = check(read_csv(args.samples, columns), args.base_dir)
        conditions = {row["condition"] for row in samples}
        contrasts = check_contrasts(read_csv(args.contrasts, CONTRAST_COLUMNS), conditions)
    except ValueError as error:
        sys.exit(f"ERROR: {error}")

    write_csv("samplesheet.valid.csv", samples, columns)
    write_csv("contrasts.valid.csv", contrasts, CONTRAST_COLUMNS)
    print(f"OK: {len(samples)} samples, {len(contrasts)} contrasts")


if __name__ == "__main__":
    main()
