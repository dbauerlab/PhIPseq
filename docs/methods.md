# Methods: what each step does

How the pipeline turns raw FASTQ into counts, QC metrics and figures. For
running it, see [usage.md](usage.md); for the legacy differential
enrichment step, see [differential_enrichment.md](differential_enrichment.md).
Paths such as `bin/…` are relative to the repo root.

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
| 11 | `TOP_DETECTED_HEATMAPS` (only with `top_detected_control`) | `top_peptides.py detected` | per figure group |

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
    CM -.->|top_detected_control set| TD[TOP_DETECTED_HEATMAPS, per group]
```

## Low-count filtering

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

## Figure groups and colouring

At start-up, the pipeline merges `samples.tsv` with the sample metadata,
cleans it (trimmed values; blank, `NA`, `N/A` and `NaN` become the level
`NA`) and applies the figure roles set by params
(`subworkflows/local/sample_metadata.nf`). It writes two files that every
figure tool reads: the merged sample table, in plotting order with
replicate numbers (published as `results/sample_metadata.csv`), and a plot
config with the roles, each role column's value order, the colour
overrides and the figure groups. `bin/phipseq_samples.py` turns these into
colours, groups, labels and legends. [usage.md](usage.md#1-sample-sheets)
describes the params.

- **Groups.** Each QC figure is drawn once for all samples
  (`results/figures/`) and, with `split_by` set, once per value of that
  column (`results/figures/<value>/`), with the same file names and the
  group in the title. Nextflow runs each figure tool once per group.
- **Colour = each `colour_by` column**, fixed across every figure and group
  so the per-split figures are directly comparable. Colours come from
  `tab20` in the column's value order (first appearance in the metadata
  file, or `level_order`), with `NA` in light grey and optional overrides
  from the `colours` param. Later `colour_by` columns use a different
  qualitative palette (`Dark2`, `Set1`, `Accent`, `Set2` in turn, or
  `tab20b` when the column has more values than that palette holds), so
  their colours don't repeat the first column's. More than 20 values wrap
  and reuse colours.
  With several `colour_by` columns, each per-sample figure is drawn once
  per column (Nextflow runs one task per group and column), with a
  `_by_<column>` file-name suffix; the two heatmaps are drawn once with
  one colour strip per column.
- **Line style / marker** applies to the line and scatter figures
  (rank-abundance, Lorenz, rarefaction, PCA). By default it encodes the
  **`split_by` value** in the all-samples figures (replicate, without a
  split) and **replicate** in the per-split figures; `style_by` sets one
  column for all of them. Replicates are numbered 1, 2, … among samples
  sharing every `split_by` and `group_by` value, in `samples.tsv` order.
  In the all-samples figures, tick labels are prefixed with the `split_by`
  value.
- **Sample order** follows the `group_by` columns (default: `split_by`,
  then the first `colour_by` column), each in its value order, then
  `samples.tsv` order, so replicates sit side by side. This is also the
  column order of `count_matrix.csv` and the row order of
  `qc_summary.csv`. The `split_by` column's values are sorted as plain
  strings unless `level_order` gives them, so `IP10` would sort before
  `IP4`.
- Near-dropout markers are black and the "never detected" histogram bin is
  dim grey, to stay distinct from the colour palette.
- **PCA** is computed separately for each group: log10(CPM + 1) of the
  group's samples, where CPM divides by each sample's raw own-library read
  total.
  - It uses peptides passing the matrix filter within that group, then the
    top `pca_n_top_variable_peptides` (5,000) by variance.
  - Each plot has its own axes, so positions are not comparable between
    groups. Scores (PC1–PC5) go to `pca_scores.csv` in each figures folder.
  - PCA is skipped, with a stderr message, if the group's samples span
    several libraries, or if a group has fewer than 3 samples or fewer
    than 2 passing peptides. In a mixed-library run, a group with one
    library's samples (e.g. `split_by: library`) still gets a PCA.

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


### summarize.py (`COUNT_MATRIX`, `QC_SUMMARY`, `CORE_QC_FIGURES`, `BATCH_CORRELATION`)
- **Purpose:** build the count matrix and the core QC report. Steps 1–2
  are the `count-matrix` subcommand, 3–4 `qc-summary`, 5 `core-figures`
  (once per figure group and colour column) and 6 `batch-correlation`
  (once per figure group).
- **Inputs:** the sample table and plot config, `combined_metadata.csv`, each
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
  5. **Figures per group** (all samples and each `split_by` value) and
     colour column:
     - `rank_abundance.png`;
     - `lorenz_curves.png`;
     - `shannon_entropy.png`;
     - `pca_samples.png` and `pca_scores.csv` (see
       [Figure groups](#figure-groups-and-colouring)). The scores are
       written once per group (by the first colour column's task), with
       `tc_id`, the `split_by` and `colour_by` columns and `replicate`.
  6. **`batch-correlation`** (`BATCH_CORRELATION`, once per group):
     `batch_correlation_<library>.png`, the Pearson r of log1p counts over
     group-filtered peptides, with one colour strip per `colour_by` column
     on the top and left edges. The colour scale is clipped at 0, so
     negative r shows as 0.
- **Failure modes:**
  - **A missing or empty `counts.tsv` is an error.** Before building the
    matrix, the script checks every sample and exits listing all missing
    or empty files, and the run stops before the figure steps.
  - A missing `cutadapt.log`/`bowtie2.log` prints a warning and leaves
    that sample's read statistics blank.
  - A truncated log raises `AttributeError`.

### completeness_figures.py (`COMPLETENESS_FIGURES`)
- **Inputs:** sample table and plot config, `combined_metadata.csv`, `count_matrix.csv`,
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
- **Inputs:** sample table and plot config, `combined_metadata.csv`, `count_matrix.csv`,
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
- The file name is the same in the per-split folders, where it covers only
  that value's samples.

### top_peptides.py (`TOP_VARIABLE_HEATMAP`, `TOP_ABUNDANT_TABLES`, `TOP_DETECTED_HEATMAPS`)
- **Inputs:**
  - sample table, plot config and `combined_metadata.csv`;
  - `count_matrix.csv` for the heatmap and `count_matrix_filtered.csv`
    for the tables;
  - the filter params, `heatmap_n_top_variable_peptides`,
    `top_abundant_n_peptides` and `heatmap_tick_fontsize`.
- **Normalisation:** CPM per sample, over its own library's raw total,
  because depth differs several-fold between samples.
- **Mixed-library runs:** the heatmap is skipped, with a stderr message,
  for a group whose samples span several libraries (as for PCA). The
  tables take each sample's top peptides from its own library.
- **Outputs:**
  - `top_variable_heatmap.png` per group: the top N (100) peptides by
    variance of log10(CPM + 1) within the group, among peptides passing
    the group's filter.
    - Rows are clustered (average linkage) and columns are in sample order
      under one colour strip per `colour_by` column.
    - Rows are labelled `source_id | organism | protein start-end`, with
      names shortened.
  - `results/top_abundant_peptides.csv`: long format, one row per
    sample × rank (top 20). Columns: `tc_id`, the `split_by` and
    `colour_by` columns, `rank`,
    `ref_id`, `peptide_label`, `read_pairs`, `cpm`,
    `fraction_of_sample_reads`, `organism`, `protein_name`, `start`/`end`,
    `peptide_aa`.
  - `results/top_abundant_peptides_wide.csv`: a rank × sample grid of
    labels. Column headers are the sample's `split_by` and `colour_by`
    values, then its `tc_id` (e.g. `IP4 Vir3 only PhIP_Seq1_5`).

**Top-detected heatmaps** (`top_peptides.py detected`). Off unless
`top_detected_control` is set.
- **Roles:**
  - The treatment column is `top_detected_by`. It must be a `colour_by`
    column; the default is the first one.
  - The control is the level(s) named in `top_detected_control`, e.g.
    `Phage & beads` or `Vir3+Beads`.
  - Every other level with samples is a treatment, except `NA`.
  - Samples matching `top_detected_exclude_samples` (e.g. `{include: [N]}`)
    take no part, whether treatment or control.
  - The pipeline checks all of this at start-up.
- **Per figure group:** all samples, then each `split_by` value.
  - Each treatment is drawn next to the control samples of the same
    group and the same library.
  - A group with no control samples draws nothing and logs why; so does a
    treatment with no samples in the group.
- **Ranking:**
  - Peptides of the library are ranked by median CPM over the treatment's
    samples, then by `ref_id` for ties.
  - The median, not the mean, so that one replicate with a very high
    count cannot put a peptide at the top on its own.
  - The top N (`top_detected_n_peptides`, 25) with a non-zero median are
    kept.
  - CPM is computed as above, against the sample's raw own-library total.
  - No low-count filter is applied.
- **`top_detected/top_detected_<treatment>.png`:**
  - Cells are log10(CPM + 1).
  - Rows are in rank order, not clustered.
  - Columns are the treatment's samples, then a white line, then the
    control's, each in sample order, under the usual colour strips.
  - `<treatment>` is the level with characters other than letters, digits
    and `._+-` replaced by `_`.
  - A treatment spanning two libraries gets one heatmap per library
    (`_<library>` suffix).
- **`top_detected/top_detected_peptides.csv`:** the values behind the
  group's heatmaps, one row per treatment × rank × sample. Columns:
  `treatment`, `library`, `rank`, `ref_id`, `peptide_label`,
  `median_cpm_treatment`, `median_cpm_control`, `tc_id`, `role`
  (`treatment`/`control`), `read_pairs`, `cpm`, and then the annotation.
