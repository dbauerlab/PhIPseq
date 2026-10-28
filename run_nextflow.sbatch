#!/bin/bash
# Run the Nextflow pipeline's head job on SLURM. The head job only schedules
# work -- each process is submitted as its own SLURM job to the ncpu
# partition (conf/crick.config) -- so it needs one CPU but must outlive the
# longest task, hence the long wall-time.
#
# Submit from the directory that should hold Nextflow's work/ folder and
# .nextflow.log (e.g. a run folder on scratch), passing the profiles and any
# extra options:
#   sbatch /path/to/PhIPseq/run_nextflow.sbatch -profile crick,phipseq1 --outdir /path/to/outdir
#   sbatch /path/to/PhIPseq/run_nextflow.sbatch -profile crick,phipseq1 --outdir /path/to/outdir -resume
#
# SLURM runs a copy of this script from its spool directory, so the script
# cannot find the pipeline from its own path. Export the checkout location
# before submitting (sbatch passes the environment on):
#   export PHIPSEQ_REPO_DIR=/path/to/PhIPseq

#SBATCH --job-name=phipseq_nextflow
#SBATCH --partition=ncpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00
#SBATCH --output=phipseq_nextflow-%j.out

set -euo pipefail

PIPELINE_DIR="${PHIPSEQ_REPO_DIR:?Set PHIPSEQ_REPO_DIR to the PhIPseq checkout before submitting}"

module load Nextflow/25.10.2

# Keep the JVM of the head job within the memory requested above.
export NXF_OPTS='-Xms1g -Xmx6g'

nextflow run "$PIPELINE_DIR/main.nf" -ansi-log false "$@"
