"""Fast tests for the Python scripts in bin/. Run with: python3 -m unittest discover tests"""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "bin"))

import annotate_dmrs  # noqa: E402
import check_samplesheet  # noqa: E402

FORWARD = {"name": "FWD", "start": 10_000, "end": 20_000, "tss": 10_000}


def sample(**changes):
    row = {"sample": "A_1", "condition": "A", "replicate": "1"}
    row.update(fastq_1="a_R1.fq.gz", fastq_2="a_R2.fq.gz")
    return {**row, **changes}


class AnnotateTests(unittest.TestCase):
    def test_region_near_the_start_is_a_promoter(self):
        self.assertEqual(
            annotate_dmrs.annotate(8_500, 9_000, [FORWARD], 2_000), ("FWD", "promoter", 1_000)
        )

    def test_region_inside_the_gene(self):
        self.assertEqual(annotate_dmrs.annotate(15_000, 15_100, [FORWARD], 2_000)[1], "gene_body")

    def test_far_region_is_intergenic(self):
        self.assertEqual(annotate_dmrs.annotate(50_000, 50_100, [FORWARD], 2_000)[1], "intergenic")

    def test_reverse_strand_gene_starts_at_its_end(self):
        with tempfile.NamedTemporaryFile("w", suffix=".bed") as bed:
            bed.write("chr1\t999\t2000\tREV\t0\t-\n")
            bed.flush()
            gene = annotate_dmrs.load_genes(bed.name)["chr1"][0]
        self.assertEqual((gene["start"], gene["tss"]), (1_000, 2_000))


class SamplesheetTests(unittest.TestCase):
    def test_relative_paths_become_absolute(self):
        row = check_samplesheet.check_samples([sample()], "/data")[0]
        self.assertEqual(row["fastq_1"], "/data/a_R1.fq.gz")

    def test_s3_paths_are_not_changed(self):
        rows = [sample(fastq_1="s3://b/a_R1.fq.gz")]
        self.assertEqual(
            check_samplesheet.check_samples(rows, "/data")[0]["fastq_1"], "s3://b/a_R1.fq.gz"
        )

    def test_duplicate_sample_is_refused(self):
        with self.assertRaisesRegex(ValueError, "duplicate sample"):
            check_samplesheet.check_samples([sample(), sample(replicate="2")], "/data")

    def test_unknown_condition_is_refused(self):
        contrast = {"contrast": "x", "target": "A", "reference": "typo"}
        with self.assertRaisesRegex(ValueError, "unknown condition"):
            check_samplesheet.check_contrasts([contrast], {"A", "B"})


class GtfTests(unittest.TestCase):
    def test_gtf_start_becomes_zero_based(self):
        attributes = 'gene_id "E1"; gene_type "protein_coding"; gene_name "AAA";'
        with tempfile.TemporaryDirectory() as folder:
            gtf, bed = Path(folder, "genes.gtf"), Path(folder, "genes.bed")
            gtf.write_text(f"chr1\tX\tgene\t101\t200\t.\t+\t.\t{attributes}\n")
            script = Path(__file__).parents[1] / "bin" / "gtf_to_genes_bed.py"
            command = [sys.executable, script, "--gtf", gtf, "--output", bed]
            subprocess.run(command, check=True, capture_output=True)
            self.assertEqual(bed.read_text(), "chr1\t100\t200\tAAA\t0\t+\n")


if __name__ == "__main__":
    unittest.main()
