# wgbs-dmr-nf

A Nextflow pipeline that takes paired-end whole-genome bisulfite sequencing (WGBS) reads and finds differentially methylated regions (DMRs) between conditions.

**Status: in progress.** The input checks, DMR calling, annotation scripts and unit tests are written. The Nextflow workflow that connects them is being built.

## Planned workflow

FastQC > Trim Galore > Bismark (align, deduplicate, extract) > DMRcaller > gene annotation > MultiQC

## Try it

Needs Python 3 only.

```bash
python3 bin/make_test_data.py
python3 -m unittest discover tests
```

The first command simulates 8 small samples with two known DMRs. The second runs 9 tests on the Python scripts.

## Scripts

| File | What it does |
|---|---|
| `bin/make_test_data.py` | Simulates reads with known methylation changes |
| `bin/check_samplesheet.py` | Checks the sample sheet and contrasts for mistakes |
| `bin/call_dmrs.R` | Calls DMRs for one contrast with DMRcaller |
| `bin/annotate_dmrs.py` | Labels each DMR as promoter, gene body or intergenic |
| `bin/gtf_to_genes_bed.py` | Converts a GTF file into a gene list |

## Design decisions

- Inputs are checked first, so mistakes are caught before the slow alignment step.
- The simulated data has a known answer, so the finished pipeline can be tested on its results.
- A positive difference means the target is more methylated than the reference.

## Limits

- Paired-end, directional libraries and CpG sites only.
- Replicates are pooled for DMR calling, so p-values do not reflect variation between replicates.
- Important regions should be confirmed with an independent method.

## Data

This repository contains no sequencing data. All test data is simulated. The example sample names follow the four-condition design of my MSc thesis.

## Author

Muna Berhe, MSc Bioinformatics
