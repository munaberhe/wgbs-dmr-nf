"""Tests for the sample sheet that lists CpG reports."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "bin"))

import check_samplesheet  # noqa: E402


def report(**changes):
    row = {"sample": "A_1", "condition": "A", "replicate": "1"}
    row["cpg_report"] = "A_1.CpG_report.txt.gz"
    return {**row, **changes}


class ReportSheetTests(unittest.TestCase):
    def test_wrong_file_type_is_refused(self):
        rows = [report(cpg_report="A_1.bismark.cov.gz")]
        with self.assertRaisesRegex(ValueError, "must end in"):
            check_samplesheet.check_reports(rows, "/data")

    def test_relative_path_becomes_absolute(self):
        row = check_samplesheet.check_reports([report()], "/data")[0]
        self.assertEqual(row["cpg_report"], "/data/A_1.CpG_report.txt.gz")

    def test_same_report_twice_is_refused(self):
        rows = [report(), report(sample="A_2", replicate="2")]
        with self.assertRaisesRegex(ValueError, "duplicate report"):
            check_samplesheet.check_reports(rows, "/data")


if __name__ == "__main__":
    unittest.main()
