# Running the Nextflow pipeline

The pipeline takes raw paired-end FASTQ and produces per-peptide counts, a
count matrix, a QC summary, QC figures and top-peptide tables. It runs from
the repo root (`main.nf`), with each step submitted as a SLURM job on the
`ncpu` partition.

## Quick start (Crick HPC)

```bash
export PHIPSEQ_REPO_DIR=/path/to/PhIPseq
mkdir -p /path/to/run && cd /path/to/run        # holds work/ and .nextflow.log
sbatch $PHIPSEQ_REPO_DIR/run_nextflow.sbatch -profile crick,phipseq1 --outdir /path/to/outdir
```

- **Resume** after a failure or a change by adding `-resume`. Finished
  steps are reused.
- **Small end-to-end test** (7 subsampled samples, a few minutes plus
  queue time): `-profile crick,test`. `tests/README.md` describes the
  test.
- **Head job.** `run_nextflow.sbatch` runs the Nextflow head job (1 CPU,
  up to 7 days). It only schedules the other jobs.
- **Interactive session.** For short runs you can instead run
  `module load Nextflow/25.10.2; nextflow run $PHIPSEQ_REPO_DIR/main.nf …`
  from an interactive session.

## Profiles

| Profile | What it sets |
|---|---|
| `crick` | SLURM `ncpu`; cutadapt/Bowtie2/SAMtools from HPC modules; Python from the `phipseq` conda env |
| `phipseq1` | inputs for the PhIP_Seq1 run (sample sheets, FASTQ folder, library files) |
| `test` | the small test dataset |

A new run gets its own config, `conf/<run>.config`, modelled on
`conf/phipseq1.config`, plus a matching entry in `nextflow.config`'s
`profiles` block.

## Inputs

| Param | Meaning |
|---|---|
| `--samples` | sample sheet, TSV: `tc_id`, `library` (`CoV`/`Vir3`), `sample_prefix` (FASTQ name stem) |
| `--samples_meta` | sample metadata, CSV: `sample` (= `tc_id`), `ip`, `treatment` |
| `--fastq_dir` | folder with `<sample_prefix>_<lane>_R{1,2}_001.fastq.gz` |
| `--lanes` | lanes to merge, e.g. `['L001','L002']`. Unset (the default): every lane found for each sample, sorted. Samples may differ: in PhIP_Seq1, 29 samples are on L001–L003 and two on L006 |
| `--cov_xlsx`, `--vir3_csv` | library design files the reference is built from |
| `--outdir` | **required**; where results go |
| `--bowtie2_index`, `--reference_metadata` | optional; reuse an existing `bowtie2_index/` folder and `combined_metadata.csv` instead of building them |

All analysis settings are params with defaults in `nextflow.config`:
adapters, reference anchors, filter thresholds and figure settings. Their
names match the old `reference/*.json` keys. Override one with
`--<name> <value>` or in a run config.

Every input is checked before any job is submitted:

- required params are set;
- the sample sheet's columns are present and its `tc_id`s are unique;
- every library has adapters;
- every sample has an `ip` and `treatment`;
- every sample has FASTQ for both mates, on the same lanes.

## Outputs

Outputs follow the old `run_dir` layout:

```
<outdir>/
├── reference/{combined_peptides.fasta, combined_metadata.csv, bowtie2_index/combined.*}
├── results/
│   ├── <tc_id>/{counts.tsv, cutadapt.log, bowtie2.log}   (+ <tc_id>.bam with --save_bam)
│   ├── count_matrix.csv, count_matrix_filtered.csv, filter_report.csv, qc_summary.csv
│   ├── top_abundant_peptides.csv, top_abundant_peptides_wide.csv
│   └── figures/{*.png, pca_scores.csv}, figures/<ip>/{same}
├── logs/<step>/*.log      # each Python step's messages (filter report, QC table, PCA notes)
└── pipeline_info/         # Nextflow execution report, timeline, trace, DAG
```

Any folder in `protect_dirs` is refused as `--outdir`. The `phipseq1` and
`test` profiles protect their comparison baselines this way.

## Steps

| Step | Process | Runs |
|---|---|---|
| Reference FASTA + metadata | `BUILD_REFERENCE` (`bin/build_reference.py`) | once |
| bowtie2 index | `BUILD_INDEX` | once |
| Merge lanes | `MERGE_LANES` | per sample with more than one lane |
| Adapter trimming | `CUTADAPT` | per sample |
| Alignment | `BOWTIE2_ALIGN` | per sample |
| Counting | `COUNT_PEPTIDES` | per sample |
| Count matrix + filter | `COUNT_MATRIX` (`bin/summarize.py count-matrix`) | once |
| QC summary | `QC_SUMMARY` (`bin/summarize.py qc-summary`) | once |
| Rank-abundance, Lorenz, correlation, Shannon, PCA | `CORE_QC_FIGURES` | per figure group |
| Coverage, rarefaction, detection histograms | `COMPLETENESS_FIGURES` | per figure group |
| Evenness | `EVENNESS_FIGURE` | per figure group |
| Coverage + evenness overview | `OVERVIEW_FIGURE` | per figure group |
| Top-variable heatmap | `TOP_VARIABLE_HEATMAP` | per figure group |
| Top-abundant tables | `TOP_ABUNDANT_TABLES` | once |

Figure groups are `all` (every sample) and one per `ip`.
