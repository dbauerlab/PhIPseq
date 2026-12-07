# PhIP-seq Phage Library QC Pipeline

A Nextflow pipeline for T7 phage-display (PhIP-seq) sequencing data, run on
the Crick HPC (NEMO). Starting from raw paired-end FASTQ, it:

1. builds a combined peptide reference from two in-house phage libraries
   ("T7CoV" and "T7 Vir3.2/VirScan3") and a bowtie2 index;
2. per sample, merges lanes, trims, aligns and counts reads per designed
   peptide;
3. aggregates counts into a peptide × sample matrix and produces **library
   QC**: coverage, dropouts, evenness, cross-library mapping, replicate
   correlation, PCA and top peptides.

**Differential enrichment** (DESeq2-style, via PyDESeq2) of each
immunoprecipitation (IP) treatment against the mock IP is not yet part of
the Nextflow pipeline. It runs as a separate legacy step on the pipeline's
output; see [docs/differential_enrichment.md](docs/differential_enrichment.md).

## Quick start

```bash
export PHIPSEQ_REPO_DIR=/path/to/PhIPseq
cp $PHIPSEQ_REPO_DIR/assets/params_template.yaml /path/to/project/params.yaml
# fill in params.yaml (incl. colour_by); write samples.tsv and samples_meta.csv
cd /path/to/project
sbatch $PHIPSEQ_REPO_DIR/run_nextflow.sbatch -profile crick -params-file params.yaml
```

- `-profile crick` sets how the pipeline runs on NEMO. It is the same for
  every run.
- The params file holds the run's data: sample sheets, FASTQ folder and
  output folder. Keep it with the project, not in this repo.
- The sample metadata can have any columns. The params file says which
  ones the figures use: `colour_by` (required, one or more columns),
  `split_by` (separate figure sets per value) and `group_by` (sample
  order).
- Add `-resume` to re-run after a failure or a change.

[docs/usage.md](docs/usage.md) is the step-by-step guide, including the
sample sheet format, the figure roles and FASTQ naming.

## Documentation

| | |
|---|---|
| [docs/usage.md](docs/usage.md) | running the pipeline on new data: sample sheets, params file, outputs |
| [docs/methods.md](docs/methods.md) | what each step does: filters, figures, reference build, compute |
| [docs/differential_enrichment.md](docs/differential_enrichment.md) | the legacy differential enrichment step |
| [assets/phipseq1/](assets/phipseq1/README.md) | the PhIP_Seq1 run: inputs, notes and results |
| [tests/README.md](tests/README.md) | equivalence tests against the old pipeline |
| [nextflow_plan.md](nextflow_plan.md) | how the old scripts were converted to Nextflow, and how that was validated |
| [metadata_plan.md](metadata_plan.md) | generic sample metadata and configurable figure roles: design and validation |

## Validation

The pipeline replaces an earlier set of SLURM scripts. On the PhIP_Seq1
run, its output is byte-identical to that pipeline's: all 146 files match,
and the legacy differential step gives the same 48 files on the Nextflow
output. The old scripts are kept in git under the tag
`scripts-pipeline-final`.

The CoV library path was checked on the pilot run, which has 4 CoV and 2
Vir3 samples. The reference, every sample's counts and the count matrix are
byte-identical to the old pipeline's, and so are the QC summary columns
both versions share. See [nextflow_plan.md](nextflow_plan.md), item 13.

| Test | Result |
|---|---|
| PhIP_Seq1 full run (31 samples, Vir3) | 146/146 files identical |
| Legacy differential enrichment on the Nextflow output | 48/48 files identical |
| Small test (`-profile test`, 7 samples) | 74/74 files identical |
| Pilot full run (4 CoV + 2 Vir3) | reference, counts, count matrix and shared QC columns identical |

[tests/README.md](tests/README.md) says how to rerun each test. The
comparison reports are in [tests/results/](tests/results/). The old
pipeline versions that made the baselines are tagged `run-phipseq1` and
`run-pilot`.

## Repository structure

```
PhIPseq/
├── main.nf                       # entry workflow: input checks, sample/lane discovery
├── nextflow.config               # params (all analysis settings), profiles, reports
├── conf/
│   ├── base.config               # CPU/memory/time per process
│   ├── crick.config              # NEMO: SLURM ncpu, HPC modules, conda env, library files
│   └── test.config               # small test dataset
├── modules/local/                # one process per step
├── subworkflows/local/           # PREPARE_REFERENCE, PROCESS_SAMPLES, LIBRARY_QC
├── bin/                          # Python tools run by the processes
├── assets/
│   ├── params_template.yaml      # starting point for a run's params file
│   └── phipseq1/                 # PhIP_Seq1: sample sheets, params file, notes
├── docs/                         # usage, methods, differential enrichment
├── envs/                         # exact export of the phipseq conda env
├── tests/                        # compare_outputs.py, test notes, pilot inputs, results
├── run_nextflow.sbatch           # SLURM head job
├── environment.yml               # conda env spec (used to build the phipseq env)
├── nextflow_plan.md              # conversion plan + implementation log
├── scripts/                      # LEGACY differential enrichment only
└── reference/                    # LEGACY settings for differential enrichment only
```

## Software

- **Nextflow:** module `Nextflow/25.10.2` (loaded by `run_nextflow.sbatch`).
- **Command-line tools:** HPC modules, set in `conf/crick.config`:

  | Tool | Module | Used by |
  |---|---|---|
  | `cutadapt` | `cutadapt/4.2-GCCcore-11.3.0` | `CUTADAPT` |
  | `bowtie2`, `bowtie2-build` | `Bowtie2/2.5.4-GCC-14.2.0` | `BUILD_INDEX`, `BOWTIE2_ALIGN` |
  | `samtools` | `SAMtools/1.22.1-GCC-14.2.0` | `BOWTIE2_ALIGN`, `COUNT_PEPTIDES` |

- **Python:** the `phipseq` conda env (path in `phipseq_conda_env`, set in
  `conf/crick.config`), built from `environment.yml` with
  `bash scripts/setup_env.sh`.
  - **Versions:** `environment.yml` is unpinned, so a rebuild may resolve
    newer packages and change floats or figure rendering.
    `envs/phipseq.lock.yml` (versions) and `envs/phipseq.explicit.txt`
    (exact builds) record the env that produced the validated results:
    Python 3.14.6, pandas 3.0.5, numpy 2.5.2, matplotlib 3.11.1, scipy
    1.18.0, pydeseq2 0.5.4.
  - **Rebuilding exactly:** use
    `conda create -p <path> --file envs/phipseq.explicit.txt`.

### Reading the code

The Python tools in `bin/` are commented line by line for an intermediate
Python programmer. Each function opens with a short block saying what
goes in, what comes out and who calls it. Comments next to the code cover
the pandas/numpy/matplotlib idioms and the statistics: CPM, Gini, Lorenz,
Shannon entropy, Hurlbert rarefaction and PCA. Each Nextflow module has a
header saying what the step does.

## Next steps

1. **Port differential enrichment into the pipeline.** Today it is a
   separate legacy step (`scripts/`, `reference/*.json`). Porting it would
   remove the duplicated filter and figure settings. The 48 files in
   `phipseq1/results/differential_vs_beads/` are the baseline to match.
2. **Add containers.** Build a Singularity/Docker image from
   `envs/phipseq.explicit.txt` plus the three tools, and add a
   `singularity` profile. That would end the dependence on NEMO's modules
   and a personal conda env, and would let the pipeline run outside the
   Crick.
3. **Continuous colour.** `colour_by` treats every column as categories.
   A numeric column (e.g. a concentration) could instead get a gradient
   (viridis) with a colour bar and grey for `NA`; see
   [metadata_plan.md](metadata_plan.md).

Rerun the small test (and the pilot, for changes that affect CoV or mixed
runs) after either change. See [tests/README.md](tests/README.md).

## Known limitations

- **One FASTQ folder per run.** Top-up sequencing in another folder must
  be combined by hand.
- **Differential enrichment is a separate legacy step**, with its own copy
  of the filter and figure settings in `reference/*.json`. Keep them in
  sync with `nextflow.config` by hand.
- **Crick-only.** Software comes from NEMO's HPC modules and a shared
  conda env; there are no containers yet.
