#!/bin/bash
# LEGACY (not yet part of the Nextflow pipeline): differential enrichment of
# peptides vs the reference treatment (the "Phage & beads" mock IP; see
# scripts/differential_enrichment.py and reference/de_params.json), per IP.
#
# Runs on a finished Nextflow output folder (its --outdir), which must hold
# results/count_matrix.csv and reference/combined_metadata.csv:
#
#   export PHIPSEQ_REPO_DIR=/path/to/PhIPseq   # once per shell session
#   sbatch --output=<run_dir>/logs/%x-%j.out \
#     $PHIPSEQ_REPO_DIR/scripts/differential.sbatch <run_dir> <samples.tsv> <samples_meta.csv>
#
# <samples.tsv> and <samples_meta.csv> are the sample sheets the pipeline ran
# with. Output goes to <run_dir>/results/<output_dir>/ (output_dir is set in
# reference/de_params.json; currently differential_vs_beads/).
#
# PHIPSEQ_REPO_DIR is required because SLURM runs a spooled copy of this
# script, so its own location can't be used to find the repo. The Python env
# defaults to the shared phipseq conda env; set PHIPSEQ_CONDA_ENV to use
# another. PyDESeq2 fits ~100k peptide-wise GLMs per IP and parallelises over
# SLURM_CPUS_PER_TASK.

#SBATCH --job-name=phipseq_differential
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00

set -euo pipefail

PROJECT_DIR="${PHIPSEQ_REPO_DIR:?Set PHIPSEQ_REPO_DIR to the repo checkout path before submitting}"
CONDA_ENV="${PHIPSEQ_CONDA_ENV:-/nemo/stp/babs/working/bootj/.conda/envs/phipseq}"

if [ $# -ne 3 ]; then
  echo "Usage: sbatch differential.sbatch <run_dir> <samples.tsv> <samples_meta.csv>" >&2
  exit 1
fi
export PHIPSEQ_RUN_DIR="$1"
SAMPLES_TSV="$2"
SAMPLES_META="$3"

# Make `conda activate` work in this non-interactive job, then activate the
# env that provides pydeseq2/pandas/matplotlib.
eval "$(conda shell.bash hook)"
conda activate "$CONDA_ENV"

python "$PROJECT_DIR/scripts/differential_enrichment.py" "$SAMPLES_TSV" "$SAMPLES_META"
