#!/bin/bash
#SBATCH --job-name=wgbs-dmr-nf
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=24:0:0
#SBATCH --output=%x_%j.log

# This small job only runs Nextflow. Nextflow submits every pipeline step as its own job.
# Usage: sbatch run_apocrita.sh -profile test,slurm,apptainer
set -euo pipefail
module load nextflow

nextflow run . -with-apptainer "$PWD/wgbs-dmr-nf.sif" -resume "$@"