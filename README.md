# wgbs-dmr-nf

![CI](https://github.com/munaberhe/wgbs-dmr-nf/actions/workflows/ci.yml/badge.svg)

A Nextflow pipeline that takes paired-end whole-genome bisulfite sequencing (WGBS) reads and finds annotated differentially methylated regions (DMRs) between conditions.

FastQC > Trim Galore > Bismark (align, deduplicate, extract) > DMRcaller > gene annotation > MultiQC

## Quickstart

The full pipeline needs Linux, Nextflow and conda, because some of the packages have no Mac version. It is tested on Linux with GitHub Actions on every push. The Python scripts and their tests also run on a Mac.

```bash
python3 bin/make_test_data.py
nextflow run . -profile test,conda
column -t results/annotated/VPA_alone.annotated.tsv
```

This simulates 8 samples with two known DMRs. The automated test checks that the pipeline finds them and nothing else:

| Region | Change | Contrasts |
|---|---|---|
| chrTest:20,001-23,000 | Lower in VPA | `VPA_alone`, `VPA_in_ASO` |
| chrTest:40,001-42,000 | Lower in ASO | `ASO_alone`, `ASO_in_VPA` |

## Run your own data

Start from `assets/samplesheet_example.csv` and `assets/contrasts.csv`. The genome must be an uncompressed FASTA with the same chromosome names as the GTF.

```bash
python3 bin/gtf_to_genes_bed.py --gtf genes.gtf.gz --output genes.bed
nextflow run . -profile conda -resume \
  --input samplesheet.csv --contrasts contrasts.csv \
  --genome_fasta genome.fa --genes_bed genes.bed --outdir results
```

| Results folder | Contents |
|---|---|
| `annotated/` | DMRs with gene and feature. Start here |
| `dmrs/` | DMRs from DMRcaller |
| `methylation/` | CpG reports and coverage |
| `multiqc/` | Quality report for all samples |

## Design decisions

- Inputs are checked first, so mistakes are caught before alignment.
- The test checks the result, not only that the run finished.
- A positive difference means the target is more methylated than the reference.

## Limits

- Tested on simulated data only, not yet on a real human dataset.
- SLURM, AWS and container settings are included but untested.
- Paired-end, directional libraries and CpG sites only.
- Replicates are pooled for DMR calling, so p-values do not reflect variation between replicates.

## Data

All test data is simulated. Sample names follow the four-condition design of my MSc thesis.

## Author

Muna Berhe, MSc Bioinformatics
