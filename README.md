# PhIP-seq Phage Library QC Pipeline

## Overview

This repository processes T7 phage-display (PhIP-seq) sequencing data on a
SLURM-scheduled HPC cluster with a Nextflow pipeline. Starting from raw
paired-end FASTQ, it:

1. builds a combined peptide reference from two in-house phage libraries
   ("T7CoV" and "T7 Vir3.2/VirScan3") and a bowtie2 index;
2. per sample, merges lanes, trims, aligns and counts reads per designed
   peptide;
3. aggregates counts into a peptide × sample matrix and produces **library
   QC**: coverage, dropouts, evenness, cross-library mapping, replicate
   correlation, PCA and top peptides.

**Differential enrichment** (DESeq2-style, via PyDESeq2) of each
immunoprecipitation (IP) treatment against the mock IP is not yet part of
the Nextflow pipeline. It runs as a separate legacy step on the
pipeline's output; see
[Legacy: differential enrichment](#legacy-differential-enrichment).

The pipeline replaces an earlier set of SLURM scripts. On the PhIP_Seq1
run, its output is byte-identical to that pipeline's output: all 146
files match. The old scripts are kept in git under the tag
`scripts-pipeline-final`. [nextflow_plan.md](nextflow_plan.md) records
the conversion and its validation.

It is configured for the **PhIP_Seq1 run**:

- **31 samples** (`PhIP_Seq1_5` … `PhIP_Seq1_36`), all on the **Vir3**
  library.
- **Lanes differ between samples.** 29 samples were sequenced on lanes
  L001–L003. `PhIP_Seq1_35`/`_36` are on L006 only. The pipeline finds and
  merges each sample's lanes itself.
- **Two IP experiments:** **IP4** (13 samples, 7 treatments) and **IP5**
  (18 samples, 9 treatments), each with 2 replicates per treatment.
- **Controls:** each IP includes a `Vir3 only` input-library sample and a
  `Phage & beads` mock IP. The mock IP is the reference for differential
  enrichment.
- **One missing sample:** `PhIP_Seq1_18` (IP4, `Serum 2%`) has a row in
  `samples_meta.csv` but no FASTQ, so it is left out of `samples.tsv`.
  IP4 `Serum 2%` therefore has only one replicate.

### Reading the code

The Python tools in `bin/` are commented line by line for an intermediate
Python programmer. Each function opens with a short block saying what
goes in, what comes out and who calls it. Comments next to the code cover
the pandas/numpy/matplotlib idioms and the statistics: CPM, Gini, Lorenz,
Shannon entropy, Hurlbert rarefaction and PCA. Each Nextflow module has a
header saying what the step does.

## Quick start

```bash
export PHIPSEQ_REPO_DIR=/path/to/PhIPseq
mkdir -p /path/to/run && cd /path/to/run       # holds .nextflow.log and the head job's log
sbatch $PHIPSEQ_REPO_DIR/run_nextflow.sbatch -profile crick,phipseq1 --outdir /path/to/outdir
```

- **Resume.** Add `-resume` to re-run after a failure or a change.
  Finished steps are reused.
- **Test.** `-profile crick,test` runs a 7-sample subsampled test, which
  takes a few minutes plus queue time. `tests/README.md` describes it.
- **Head job.** `run_nextflow.sbatch` runs the Nextflow head job on
  `ncpu` (1 CPU, up to 7 days). Every step is submitted as its own SLURM
  job.
- **Full guide.** [docs/usage.md](docs/usage.md) covers parameters,
  outputs and adding a new run.

## Repository structure

```
PhIPseq/
├── main.nf                       # entry workflow: input checks, sample/lane discovery
├── nextflow.config               # params (all analysis settings), profiles, reports
├── conf/
│   ├── base.config               # CPU/memory/time per process
│   ├── crick.config              # SLURM ncpu, HPC modules, phipseq conda env
│   ├── phipseq1.config           # PhIP_Seq1 inputs
│   └── test.config               # small test dataset
├── modules/local/                # one process per step (see "Pipeline steps")
├── subworkflows/local/           # PREPARE_REFERENCE, PROCESS_SAMPLES, LIBRARY_QC
├── bin/                          # Python tools run by the processes
│   ├── build_reference.py        # library design files -> combined FASTA + metadata
│   ├── summarize.py              # count-matrix / qc-summary / core-figures
│   ├── completeness_figures.py   # coverage bars, rarefaction curves, detection histograms
│   ├── evenness_figure.py        # per-sample evenness (P10-P90 range, near-dropouts)
│   ├── overview_figure.py        # coverage + evenness stacked overview
│   ├── top_peptides.py           # heatmap / tables
│   ├── phipseq_samples.py        # shared: sample sheets, colours, figure groups
│   └── phipseq_filters.py        # shared: coverage threshold + count-matrix row filter
├── assets/phipseq1/              # PhIP_Seq1 sample sheets
│   ├── samples.tsv               # tc_id, library, sample_prefix
│   └── samples_meta.csv          # sample, ip, treatment
├── envs/                         # exact export of the phipseq conda env
├── tests/                        # compare_outputs.py + test dataset notes
├── docs/usage.md                 # how to run
├── run_nextflow.sbatch           # SLURM head job
├── environment.yml               # conda env spec (used to build the phipseq env)
├── nextflow_plan.md              # conversion plan + implementation log
├── scripts/                      # LEGACY differential enrichment only (see below)
└── reference/                    # LEGACY config for differential enrichment only
```

## Environment & dependencies

- **Nextflow:** module `Nextflow/25.10.2` (loaded by `run_nextflow.sbatch`).
- **Command-line tools:** HPC modules, set in `conf/crick.config`:

  | Tool | Module | Used by |
  |---|---|---|
  | `cutadapt` | `cutadapt/4.2-GCCcore-11.3.0` | `CUTADAPT` |
  | `bowtie2`, `bowtie2-build` | `Bowtie2/2.5.4-GCC-14.2.0` | `BUILD_INDEX`, `BOWTIE2_ALIGN` |
  | `samtools` | `SAMtools/1.22.1-GCC-14.2.0` | `BOWTIE2_ALIGN`, `COUNT_PEPTIDES` |

- **Python:** the `phipseq` conda env (path in `params.phipseq_conda_env`),
  built from `environment.yml` with `bash scripts/setup_env.sh`.
  - **Versions:** `environment.yml` is unpinned, so a rebuild may resolve
    newer packages and change floats or figure rendering.
    `envs/phipseq.lock.yml` (versions) and `envs/phipseq.explicit.txt`
    (exact builds) record the env that produced the validated results:
    Python 3.14.6, pandas 3.0.5, numpy 2.5.2, matplotlib 3.11.1, scipy
    1.18.0, pydeseq2 0.5.4.
  - **Rebuilding exactly:** use
    `conda create -p <path> --file envs/phipseq.explicit.txt`.

## Configuration

Every analysis setting is a Nextflow param with its default in
`nextflow.config`: adapters, reference anchors, filter thresholds, figure
settings and thread counts. Run-specific inputs go in a per-run config
(`conf/phipseq1.config`). [docs/usage.md](docs/usage.md) lists them
all. The param names match the keys of the old `reference/*.json` files.

**Sample sheets.**
- `samples.tsv` lists the samples to run: `tc_id`, `library` (`CoV`/`Vir3`)
  and `sample_prefix` (the FASTQ name stem).
- `samples_meta.csv` gives each sample's `ip` and `treatment`.
- Every sample needs an `ip` and a `treatment`. Metadata rows for samples
  not in `samples.tsv` are ignored for plotting, but their treatments
  still take a colour. A blank `treatment` in any row is an error.
- `main.nf` checks all of this, and that every sample's FASTQ exists for
  both mates on the same lanes, before any job is submitted.

### Low-count filtering

`bin/phipseq_filters.py` applies two deliberately separate filters:

- **Coverage threshold (`coverage_min_count`, 10).** For completeness
  metrics, a peptide counts as detected only with ≥ 10 reads.
  - This is always reported *alongside* the ≥ 1-read metrics, never
    instead of them:
    - the `n_peptides_detected_min10`/`pct_library_covered_min10` columns
      in `qc_summary.csv`;
    - solid (≥ 10) over pale (≥ 1) bars in `coverage_bar.png` and
      `overview_all_samples.png`;
    - `rarefaction_curves_min10.png`, using a binomial-thinning
      approximation;
    - a shaded 1–9-read band in `detection_histogram.png`.
  - The count matrix is unchanged, and the denominator is always the full
    designed library.
- **Matrix filter (≥ `matrix_filter_min_count` reads in ≥
  `matrix_filter_min_samples` samples, i.e. 10 in 2).** Whole peptides
  (rows) that fail it are dropped, so no NAs are introduced.
  `min_samples = 2` matches the replicate count, so a peptide seen
  consistently in one treatment's replicates is kept without needing group
  labels.
  - **Across all samples**, `COUNT_MATRIX` writes the result as
    `count_matrix_filtered.csv`, with per-sample reads removed in
    `filter_report.csv`. `TOP_ABUNDANT_TABLES` uses it for the top-abundant
    tables; their CPM still divides by each sample's raw own-library total.
  - **Within each figure group**, the between-sample figures (PCA, batch
    correlation, top-variable heatmap) re-apply the same thresholds to only
    that group's samples (`passes_filter`). For example, the IP4 figures
    use only peptides with ≥ 10 reads in ≥ 2 IP4 samples (~74,900), not
    peptides kept because of IP5.
  - **Within each contrast**, the legacy `differential_enrichment.py`
    applies the same thresholds to only the treatment and reference samples.
  - It is **never** used for coverage: the dropped rows are by definition
    the undetected ones, so coverage over the kept rows would be inflated.
- Rank-abundance, Lorenz, Shannon entropy and evenness use the raw matrix.
  Evenness already calls out ≤ `outlier_threshold`-read peptides
  explicitly.
- Both `outlier_threshold` (≤ 10) and `coverage_min_count` (≥ 10) include
  exactly 10 reads. Such a peptide is a "near-dropout" in the evenness
  figures and also "detected at ≥ 10" in the coverage figures.

### Figure groups and colouring

`bin/phipseq_samples.py` holds the sample-sheet, colour and figure-group
logic shared by every figure tool. Nextflow runs each figure tool once
per group.

- **Groups.** Each QC figure is drawn once for all samples
  (`results/figures/`) and once per IP (`results/figures/<ip>/`), with the
  same file names and the group in the title.
- **Colour = treatment**, fixed across every figure and group so IP4 and
  IP5 are directly comparable. Colours come from `tab20` in order of first
  appearance in `samples_meta.csv`, with optional overrides from the
  `treatment_colors` param. More than 20 treatments would
  wrap and reuse colours.
- **Line style / marker** applies to the line and scatter figures
  (rank-abundance, Lorenz, rarefaction, PCA). It encodes **ip** in
  the all-samples figures and **replicate** in the per-IP figures.
  Replicates are numbered 1, 2, … within ip + treatment, in `samples.tsv`
  order. In the all-samples figures, tick labels are prefixed with the ip.
- **Sample order** is by ip, then treatment (`samples_meta.csv` order),
  then `samples.tsv` order, so replicates sit side by side. This is also
  the column order of `count_matrix.csv` and the row order of
  `qc_summary.csv`. Sorting is by plain string, so `IP10` would sort before
  `IP4`.
- Near-dropout markers are black and the "never detected" histogram bin is
  dim grey, to stay distinct from the treatment palette.
- **PCA** is computed separately for each group: log10(CPM + 1) of the
  group's samples, where CPM divides by each sample's raw own-library read
  total.
  - It uses peptides passing the matrix filter within that group, then the
    top `pca_n_top_variable_peptides` (5,000) by variance.
  - Each plot has its own axes, so positions are not comparable between
    groups. Scores (PC1–PC5) go to `pca_scores.csv` in each figures folder.
  - PCA is skipped, with a stderr message, if samples span several
    libraries, or if a group has fewer than 3 samples or fewer than 2
    passing peptides.

## Pipeline steps

| Step | Process | Tool | Runs |
|---|---|---|---|
| 1 | `BUILD_REFERENCE` | `bin/build_reference.py` | once |
| 2 | `BUILD_INDEX` | `bowtie2-build` | once |
| 3 | `MERGE_LANES` | `cat` lane files per mate | per sample with >1 lane |
| 4 | `CUTADAPT` | `cutadapt -g/-G --discard-untrimmed` | per sample |
| 5 | `BOWTIE2_ALIGN` | `bowtie2 --no-unal` → BAM | per sample |
| 6 | `COUNT_PEPTIDES` | `samtools view -F 4 -f 64 \| cut -f3 \| sort \| uniq -c` | per sample |
| 7 | `COUNT_MATRIX` | `summarize.py count-matrix` | once |
| 8 | `QC_SUMMARY` | `summarize.py qc-summary` | once |
| 9 | `CORE_QC_FIGURES`, `COMPLETENESS_FIGURES`, `EVENNESS_FIGURE`, `OVERVIEW_FIGURE`, `TOP_VARIABLE_HEATMAP` | `bin/` figure tools | per figure group |
| 10 | `TOP_ABUNDANT_TABLES` | `top_peptides.py tables` | once |

```mermaid
flowchart TD
    XLSX[CoV .xlsx] --> BR[BUILD_REFERENCE]
    CSV[Vir3 .csv] --> BR
    BR -->|combined_peptides.fasta| BI[BUILD_INDEX]
    SS[samples.tsv] --> CH[(samples + lane files)]
    FQ[raw FASTQ] --> CH
    CH --> ML[MERGE_LANES]
    ML --> CA[CUTADAPT]
    CH -->|single lane| CA
    CA --> BA[BOWTIE2_ALIGN]
    BI --> BA
    BA --> CP[COUNT_PEPTIDES]
    CP --> CM[COUNT_MATRIX]
    BR -->|combined_metadata.csv| CM
    CM --> QS[QC_SUMMARY]
    CA -->|cutadapt.log| QS
    BA -->|bowtie2.log| QS
    CM --> FIG[figure processes, per group]
    QS --> FIG
    CM --> TAB[TOP_ABUNDANT_TABLES]
```

### Outputs

```
<outdir>/
├── reference/{combined_peptides.fasta, combined_metadata.csv, bowtie2_index/combined.*}
├── results/
│   ├── <tc_id>/{counts.tsv, cutadapt.log, bowtie2.log}
│   ├── count_matrix.csv, count_matrix_filtered.csv, filter_report.csv, qc_summary.csv
│   ├── top_abundant_peptides.csv, top_abundant_peptides_wide.csv
│   └── figures/{*.png, pca_scores.csv}, figures/<ip>/{same}
├── logs/<step>/*.log       # messages from each Python step
└── pipeline_info/          # Nextflow report, timeline, trace, DAG
```

## Reference data

There is no public genome or annotation. The "reference" is the combined
set of designed phage-display peptide inserts (nucleotide sequences) from
two source libraries:

- **T7CoV** (`library = CoV`, 6,932 peptides): SARS-CoV-2 and related
  coronavirus 56-mer tiles, from `CoV_Library_Reference.xlsx`.
  - `source_id` is the per-clone barcode ID.
  - `parent_peptide_id` groups synonymous barcode replicates
    (`BC1`/`BC2`/…).
  - The insert is the sequence between fixed 5'/3' vector anchors.
- **T7 Vir3.2 / VirScan3** (`library = Vir3`, 115,753 peptides): pan-viral
  tiles, from `virscan3.peptide.metadata.csv`.
  - This file combines three provenances sharing one oligo pool: `Vir2`,
    `Vir3` and `IEDB`.
  - `Vir2` oligos mark the insert in lowercase, so the insert is taken as
    the longest lowercase `[acgt]` run.
  - `Vir3`/`IEDB` oligos are uppercased, then the insert is taken between
    the fixed anchors.
  - Inserts shorter than `min_vir3_insert_len` (15 nt) are dropped. Exact
    duplicate rows are collapsed; other `id` collisions get a `.dupN`
    suffix.
- IDs are namespaced as `CoV|<id>` / `Vir3|<id>`. The combined reference
  has 122,685 peptides.
- `combined_metadata.csv` columns: `ref_id`, `library`, `source_id`,
  `parent_peptide_id`, `organism`, `protein_name`, `peptide_aa`, `start`,
  `end`, `insert_len`. `organism` and `protein_name` are carried through
  from the source files as-is.

Both libraries are aligned against together. `pct_mapped_to_other_library`
in `qc_summary.csv` is therefore a cross-library contamination or
mislabelling check.

## Compute requirements

These are from the PhIP_Seq1 run (31 samples, 23–130 M read pairs each).
Requests in `conf/base.config` include ample headroom.

| Process | CPUs | Peak time | Peak memory |
|---|---|---|---|
| `BOWTIE2_ALIGN` | 4 | 59 min | 231 MB |
| `CUTADAPT` | 2 | 10 min | 172 MB |
| `COUNT_PEPTIDES` | 1 | 9 min | 55 MB |
| `MERGE_LANES` | 1 | 45 s | 13 MB |
| reference, matrix, QC and figure steps | 1–4 | < 30 s each | < 650 MB |

A full run took about 2.5 hours of wall time when SLURM was not busy.
Nextflow keeps intermediate files (merged/trimmed FASTQ, BAMs) in its work
directory. Remove them with `nextflow clean` once a run's results have been
checked.

## Step details

### build_reference.py (`BUILD_REFERENCE`)
- **Purpose:** parse the two source library files into one FASTA and one
  metadata CSV with namespaced IDs.
- **Inputs:**
  - `--cov_xlsx`, `--vir3_csv`, and the anchor/`min_vir3_insert_len`
    params.
  - CoV `.xlsx` columns `Nucleotide sequence`, `Barcode ID`, `Peptide ID`,
    `Organsim` [sic], `Protein name`, `Peptide sequence`,
    `Start position`, `End position`.
  - Vir3 `.csv` columns `oligo`, `source`, `id`, `Organism`,
    `Protein.names`, `peptide`, `start`, `end`. This file is read as UTF-8
    with `errors="replace"`.
- **Outputs:** `<outdir>/reference/combined_peptides.fasta` (nucleotide
  inserts) and `combined_metadata.csv`.
- **Steps:**
  1. CoV inserts: the sequence between the 5' anchor and the *last*
     occurrence of the 3' anchor (`rfind`), uppercased. Rows missing an
     anchor or with an empty insert are skipped and counted. The anchor
     search is case-sensitive.
  2. Vir3 inserts: the lowercase-run rule for `Vir2`, the anchor rule for
     `Vir3`/`IEDB`.
  3. The minimum length applies to all Vir3-file rows.
  4. Exact duplicates are collapsed. Other `id` collisions get `.dupN`,
     where N is a file-wide counter.
  5. CoV and Vir3 records are concatenated, and any `ref_id` duplicates are
     de-duplicated, keeping the first with a warning.
  6. Skip and duplicate counts are logged to stderr.
- **CLI:** none.


### summarize.py (`COUNT_MATRIX`, `QC_SUMMARY`, `CORE_QC_FIGURES`)
- **Purpose:** build the count matrix and the core QC report. Steps 1–2
  are the `count-matrix` subcommand, 3–4 `qc-summary`, and 5
  `core-figures` (once per figure group).
- **Inputs:** the two sample sheets, `combined_metadata.csv`, each
  sample's `counts.tsv`/`cutadapt.log`/`bowtie2.log`, and the filter and
  figure params.
- **Steps:**
  1. **Count matrix.** Rows are every designed `ref_id`, columns are
     samples in figure order, and missing counts are 0. Write
     `count_matrix.csv`.
  2. **Matrix filter** across all samples. Write
     `count_matrix_filtered.csv` and `filter_report.csv`, and print
     per-library peptides kept/removed to stderr.
  3. **Read statistics.** Parse the paired-mode cutadapt and bowtie2 logs:
     `raw_read_pairs`, `trim_rate`, `concordant_map_rate`,
     `concordant_multimap_rate`, `overall_map_rate`.
  4. **Per-sample QC**, written to `qc_summary.csv`. Columns ending in
     `_rate`, `pct_mapped_to_other_library` and `pct_library_covered*` are
     fractions (0–1), not percentages.
     - `pct_mapped_to_other_library`;
     - `n_designed_peptides`;
     - `n_peptides_detected`/`pct_library_covered` (≥ 1 read) and the
       `_min10` versions;
     - `n_dropouts`;
     - `median_count_detected`;
     - `gini_own_library`;
     - `shannon_entropy` and `normalized_shannon_entropy` (H / log2 of the
       designed library size).
  5. **Figures per group** (all samples and each IP):
     - `rank_abundance.png`;
     - `lorenz_curves.png`;
     - `batch_correlation_<library>.png`: Pearson r of log1p counts over
       group-filtered peptides, with treatment colour strips. The colour
       scale is clipped at 0, so negative r shows as 0;
     - `shannon_entropy.png`;
     - `pca_samples.png` and `pca_scores.csv` (see
       [Figure groups](#figure-groups-and-colouring)).
- **Failure modes:**
  - **A missing or empty `counts.tsv` is an error.** Before building the
    matrix, the script checks every sample and exits listing all missing
    or empty files, and the run stops before the figure steps.
  - A missing `cutadapt.log`/`bowtie2.log` prints a warning and leaves
    that sample's read statistics blank.
  - A truncated log raises `AttributeError`.

### completeness_figures.py (`COMPLETENESS_FIGURES`)
- **Inputs:** sample sheets, `combined_metadata.csv`, `count_matrix.csv`,
  `coverage_min_count`, `xtick_rotation`, `detection_histogram_ncols`.
- **Outputs (per group):**
  - `coverage_bar.png`: % of own library detected, solid ≥ 10 reads over
    pale ≥ 1 read.
  - `rarefaction_curves.png`: expected peptides detected at subsampled
    depths. This uses Hurlbert's (1971) exact formula, computed in log
    space with `gammaln` to avoid overflow. A dashed line marks the full
    library size.
  - `rarefaction_curves_min10.png`: the same for ≥ 10 reads, using a
    binomial-thinning approximation (`scipy.stats.binom`).
  - `detection_histogram.png`: one panel per sample. A "never detected"
    bar plus a symlog histogram of per-peptide counts, with the 1–9-read
    band shaded. The panel title gives the missing/below-threshold counts.

### evenness_figure.py (`EVENNESS_FIGURE`)
- **Inputs:** sample sheets, `combined_metadata.csv`, `count_matrix.csv`,
  `outlier_threshold`, `xtick_rotation`.
- **Output:** `evenness_summary.png` per group.
  - Each sample's detected own-library peptides are drawn as a P10–P90
    bar plus a median marker, on a log y axis.
  - Peptides with ≤ `outlier_threshold` reads are drawn individually as
    black "near-dropout" markers.
  - Tick labels carry near-dropout and missing (0-read) counts, or
    "(clean)" when both are zero.

### overview_figure.py (`OVERVIEW_FIGURE`)
- **Inputs:** as for the evenness figure, plus `coverage_min_count`.
- **Output:** `overview_all_samples.png` per group, with two stacked
  panels.
  - The top panel shows coverage as solid ≥ 10 over pale ≥ 1 bars,
    labelled with the ≥ 10 count. Its title gives the designed library
    size from the reference metadata (e.g. "115,753 designed (Vir3)"), one
    entry per library in the group.
  - The bottom panel is the evenness plot, with near-dropout and missing
    counts on its tick labels.
- The file name is the same in the per-IP folders, where it covers only
  that IP's samples.

### top_peptides.py (`TOP_VARIABLE_HEATMAP`, `TOP_ABUNDANT_TABLES`)
- **Inputs:**
  - sample sheets and `combined_metadata.csv`;
  - `count_matrix.csv` for the heatmap and `count_matrix_filtered.csv`
    for the tables;
  - the filter params, `heatmap_n_top_variable_peptides`,
    `top_abundant_n_peptides` and `heatmap_tick_fontsize`.
- **Normalisation:** CPM per sample, over its own library's raw total,
  because depth differs several-fold between samples. All samples must
  share one library.
- **Outputs:**
  - `top_variable_heatmap.png` per group: the top N (100) peptides by
    variance of log10(CPM + 1) within the group, among peptides passing
    the group's filter.
    - Rows are clustered (average linkage) and columns are in treatment
      order under a colour strip.
    - Rows are labelled `source_id | organism | protein start-end`, with
      names shortened.
  - `results/top_abundant_peptides.csv`: long format, one row per
    sample × rank (top 20). Columns: `tc_id`, `ip`, `treatment`, `rank`,
    `ref_id`, `peptide_label`, `read_pairs`, `cpm`,
    `fraction_of_sample_reads`, `organism`, `protein_name`, `start`/`end`,
    `peptide_aa`.
  - `results/top_abundant_peptides_wide.csv`: a rank × sample grid of
    labels, with column headers `<ip> <treatment> <tc_id>`.

## Legacy: differential enrichment

Differential enrichment has not been ported to Nextflow yet. It runs as a
separate step, `scripts/differential_enrichment.py`, on a finished
pipeline output. It uses the old layout, kept for this purpose only:

- `scripts/differential_enrichment.py` and `scripts/differential.sbatch`;
- the three modules it imports: `scripts/sample_groups.py`,
  `count_filters.py` and `top_peptides.py`;
- `scripts/setup_env.sh`;
- `reference/paths.json`, `filter_params.json`, `figure_params.json` and
  `de_params.json`.

**To run it:**
1. Set `run_dir` in `reference/paths.json` to the pipeline's `--outdir`.
   The pipeline's output layout is the old `run_dir` layout.
2. Run:
   ```bash
   export PHIPSEQ_REPO_DIR=/path/to/PhIPseq
   sbatch --output=<run_dir>/logs/%x-%j.out scripts/differential.sbatch
   ```
3. Results go to `<run_dir>/results/differential_vs_beads/`.

On the Nextflow PhIP_Seq1 output it reproduces the earlier results; see
`nextflow_plan.md`.

> **Keep settings in sync by hand.** The low-count filter thresholds and
> figure settings used by the legacy step come from
> `reference/filter_params.json` and `figure_params.json`. The Nextflow
> pipeline's copies of the same settings are params in `nextflow.config`.
> If you change one, change the other, until differential enrichment is
> ported.

### Method

`scripts/differential_enrichment.py` (run by `scripts/differential.sbatch`) tests
which peptides are enriched over the **`Phage & beads` mock IP**,
**separately within each IP**. Settings live in `reference/de_params.json`.
Results go to `results/differential_vs_beads/`.

- **Why the mock IP is the comparator.** The mock IP goes through every
  step except the antibody, so comparing against it removes phage that bind
  the beads or plastic. This is the standard PhIP-seq design.
  - An earlier run compared against the `Vir3 only` input library. Its
    results are kept in `results/differential/` for comparison.
  - To rerun that way, set `reference_treatment: "Vir3 only"`,
    `mock_treatment: "Phage & beads"` and a different `output_dir`.
- **What changed versus the input-library comparison:**
  - **Bead binders drop out.** IP5 monoclonal-antibody hits fall from
    36–53 per contrast to 12–16.
  - **The recurring herpes signal was mostly bead binding.**
    - Before the switch, 17 peptides were enriched in 5 or more contrasts,
      9 of them herpes. Now 3 are, 1 of them herpes.
    - Herpes peptides now make up 18–21% of hits, the same as their share
      of the library (18%).
  - **The positive control holds.** 13 of the top 15 IP4 `12CA5 2ug` hits
    are influenza A hemagglutinin (175 HA peptides enriched in total).
- **Model.** There is one PyDESeq2 negative-binomial GLM fit per contrast:
  each non-reference treatment against `reference_treatment`
  (`Phage & beads`) within that IP.
  - This includes `Vir3 only` (input vs mock), kept as a QC contrast. In
    IP5 it gives 0 enriched and 25 depleted peptides, so the IP5 mock is
    almost identical to the input library. In IP4 it gives 1,265 enriched
    and 6,451 depleted, which is sampling noise from IP4's sparse samples.
  - The input is raw integer counts of own-library peptides; DESeq2 models
    counts, not CPM.
  - The test is a two-sided Wald test of LFC = 0, with Benjamini–Hochberg
    `padj` and DESeq2 independent filtering.
  - Peptides failing the per-contrast filter are kept in the output with
    `filtered=True` and NA statistics.
- **Calls.** **Enriched** means `padj < alpha` (0.05) and
  `log2FoldChange > lfc_threshold` (1). **Depleted** means `padj < alpha`
  and `log2FoldChange < -lfc_threshold`. The LFC cutoff is applied *after*
  testing against 0, so FDR is controlled for "LFC ≠ 0", not for
  "|LFC| > 1".
- **Why per contrast, not per IP.** Fitting all of an IP's samples in one
  model shares dispersion across more samples.
  - It also admits peptides absent from both reference samples, which pass
    the per-IP filter on other treatments.
  - Some of those hit PyDESeq2's optimiser bound, ±30/ln 2 = ±43.28 log2.
    This broke apeGLM shrinkage and pushed noise at 2–8 CPM to
    `padj ~1e-17`.
  - Fitting per contrast removes the bound-hitting estimates.
- **Peptides absent from the reference are tested, then flagged.**
  - A peptide with zero reads in both reference replicates is still tested
    whenever the treatment replicates pass the filter. Its true fold change
    is infinite, so the reported LFC (often 6–21) is only a lower bound.
  - These peptides are deliberately **not** pre-filtered out:
    - The strongest real hits are often absent from the background. For
      example, the 12CA5 HA peptide `Vir3|81117` has 0 reads in both input
      samples and 0 in one beads sample, against ~130,000 in each 12CA5
      sample.
    - A filter requiring presence in *both* groups uses the group labels,
      which breaks the independence that keeps DESeq2's p-values valid
      (Bourgon et al. 2010). The current filter is label-blind.
  - In IP4, most enriched calls are of this kind: 2,870 of 4,189 in
    `12CA5 2ug`, and 58–69% across the IP4 contrasts (except n = 1
    `Serum 2%`, which has none).
    - The root cause is sparse sampling of IP4's background. The beads
      samples detect only 36–44% of the library, against 85–99% in IP5.
    - In IP5, at most 7 hits per contrast are reference-absent.
- **Flags on enriched peptides.** These are added after testing; they never
  change the calls. Each is a column in the results and a count in
  `enrichment_summary.csv`:
  - `reference_absent`: 0 reads in every reference replicate. These are
    drawn as hollow circles and tagged `[ref 0]` in plot labels.
  - `low_count_hit`: mean DESeq2-normalised count in the treatment below
    `low_count_max` (50), so both sides are low (e.g. 1 → 5) and the call
    is probably sampling noise. Tagged `[low]`. The ≥ 10-reads pre-filter
    already removes most such peptides.
  - `mock_enriched` (**off now**): when the reference is *not* the mock
    IP, this marks hits also enriched in the same IP's `mock_treatment`
    contrast. It is switched off (`mock_treatment: null`, column absent)
    because the mock IP is the comparator.
  - `n_enriched_unflagged` in `enrichment_summary.csv` counts the enriched
    peptides with none of the active flags, i.e. the most trustworthy hits.
- **Size factors** use `poscounts`. The default median-of-ratios needs
  peptides counted in every sample, and only 47 peptides are non-zero in
  all 13 IP4 samples. Within a single 4-sample contrast, 1,198–3,925 are,
  so this rationale is weaker than it first appears, but `poscounts`
  remains a safe choice.
- **LFC shrinkage is off** (`shrink_lfc: false`). PyDESeq2's apeGLM was
  unstable here: for some peptides the shrunken value collapsed to ~0.3
  while the raw LFC was 13–14. Raw `log2FoldChange` is reported and
  plotted.
- **Cook's-distance outlier filtering** cannot run with 2 replicates (it
  needs ≥ 3).
- **Calibration check.** Under the null, `frac_p_below_alpha` (the
  fraction of raw p < alpha) should be near `alpha`.
  - Contrasts above `CALIBRATION_WARN_FRAC` (0.10) get
    `calibration_flag = True` in `enrichment_summary.csv`, a red volcano
    title, and a warning in the job log.
  - **All six IP4 contrasts are flagged (0.21–0.43)**, which is worse than
    against the input library (0.22–0.28). Their p-values are
    anti-conservative and their hit counts are upper bounds. This matches
    IP4's poor replicate correlation. Treat IP4 as exploratory.
  - IP5 contrasts sit at 0.012–0.033, i.e. well calibrated.
  - **IP4 `Serum 2%` has one replicate** (n = 1, flagged in the volcano).
    Against beads it gives 187 enriched peptides at 0.43 calibration, so
    treat them as unreliable.
- **Positive control.** IP4 `12CA5 2ug` is an antibody against the
  influenza HA tag (the 12CA5 epitope is HA residues 98–106). Its top hits
  are influenza A H3N2 hemagglutinin peptides: 13 of the top 15. This is
  the expected result, and checks that normalisation and the contrast
  setup are right.
- IPs with no reference-treatment samples are skipped. A run whose samples
  span more than one library exits with an error.

### Script details
- **Method:** see [Differential enrichment](#differential-enrichment).
- **Inputs:** sample sheets, `combined_metadata.csv`, `count_matrix.csv`
  (raw counts), `de_params.json`, `filter_params.json`.
- **Outputs (under `<run_dir>/results/<output_dir>/`, currently `differential_vs_beads/`):**
  - `differential_results.csv`: every peptide × contrast. Columns: `ip`,
    `treatment`, `reference`, `n_treatment`/`n_reference`, `baseMean`,
    `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`,
    `mean_cpm_treatment`/`_reference`, `mean_norm_treatment`/`_reference`
    (DESeq2-normalised), `filtered`, `enriched`, `depleted`, the flags
    `reference_absent`, `low_count_hit` (and `mock_enriched` when enabled), `ref_id`,
    `peptide_label`, plus annotation. The `*_shrunk` columns appear when
    `shrink_lfc` is on.
  - `<ip>/<treatment>_vs_<reference>.csv`: one contrast, sorted by `padj`.
    Treatment names are made filename-safe:
    - `%` → `pct`, `&` → `and`, `+` → `plus`, other symbols → `_`, so
      `Phage & beads` becomes `Phage_and_beads` and `Serum 2%` becomes
      `Serum_2pct`.
    - If two treatments would still get the same file name, the script
      stops at startup and names them.
  - `enrichment_summary.csv`: per contrast:
    - `n_tested`, `frac_p_below_alpha`, `calibration_flag`, `n_with_padj`,
      `n_enriched`, `n_depleted`;
    - the flag counts `n_enriched_reference_absent`,
      `n_enriched_low_count`, `n_enriched_mock` (when enabled), and
      `n_enriched_unflagged`;
    - the top hit with its LFC/padj.
  - `organism_summary.csv`: enriched-peptide counts per
    ip × treatment × organism.
  - `<ip>/size_factors.csv`.
  - `<ip>/` figures:
    - `volcano.png` and `ma_plots.png`:
      - the top `n_label_top` (10) enriched peptides by padj are labelled
        in a ranked column beside each panel, with flag tags;
      - `reference_absent` hits are hollow circles.
    - `pvalue_histograms.png`;
    - `dispersions.png`: gene-wise, trend and final;
    - `normalisation_boxplot.png`: per-sample distributions of raw and
      DESeq2-normalised log10(count + 1), with each sample's size factor.
      It uses peptides passing the filter within the IP, with size factors
      fitted over all the IP's samples (`poscounts`).
    - `top_hits/<treatment>_vs_<reference>_top10.png`: one panel per top-10
      hit. Each shows the DESeq2-normalised count of every reference and
      treatment replicate (the values the test compared), with the group
      means, LFC and padj.
    - `enriched_heatmap.png`: top enriched peptides across all of the IP's
      samples;
    - `enrichment_counts.png`;
    - `organism_enrichment.png`.
- **Threads:** `SLURM_CPUS_PER_TASK`.

#### differential.sbatch
- Activates `phipseq` and runs `differential_enrichment.py` with the
  sample sheets in `assets/phipseq1/`.
- Requests 8 CPUs, 32G and 4 h.

## Known issues

**Differential enrichment (legacy)**
- **An IP whose only treatment is the reference crashes the script**
  (`pd.concat([])`).
- **Stale figures can remain after a rerun.** If an IP has no enriched
  peptides, its heatmap and organism plots are skipped, so files from an
  earlier run stay in place.
