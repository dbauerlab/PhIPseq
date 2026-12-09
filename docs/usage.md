# Running the pipeline on new data

The pipeline takes raw paired-end FASTQ and produces per-peptide counts, a
count matrix, a QC summary, QC figures and top-peptide tables. It runs on
the Crick HPC (NEMO), with each step submitted as its own SLURM job.

A run needs three things, all kept in your project folder rather than in
this repo:

1. a **sample sheet** and a **sample metadata** file;
2. a **params file** saying where the inputs are and where results go;
3. a **run folder** to launch from.

`-profile crick` sets how the pipeline runs on NEMO (SLURM, software, the
shared library design files). It is the same for every run; the data for a
run always comes from the params file.

## Quick start

```bash
export PHIPSEQ_REPO_DIR=/path/to/PhIPseq
cp $PHIPSEQ_REPO_DIR/assets/params_template.yaml /path/to/project/params.yaml
# edit params.yaml, write samples.tsv and samples_meta.csv (below)
cd /path/to/project
sbatch $PHIPSEQ_REPO_DIR/run_nextflow.sbatch -profile crick -params-file params.yaml
```

[assets/phipseq1/](../assets/phipseq1/) is a complete worked example (the
PhIP_Seq1 run).

## 1. Sample sheets

**`samples.tsv`** (tab-separated) lists the samples to run:

```
tc_id	library	sample_prefix
PhIP_Seq1_5	Vir3	CAY9116A13_S4
PhIP_Seq1_6	Vir3	CAY9116A14_S5
```

| Column | Meaning |
|---|---|
| `tc_id` | sample name used in every output; must be unique |
| `library` | phage library: `CoV` (T7CoV) or `Vir3` (T7 Vir3.2 / VirScan3). Picks the adapters to trim |
| `sample_prefix` | start of the sample's FASTQ file names, up to the lane (see below) |

**`samples_meta.csv`** (comma-separated) describes each sample. It needs a
`sample` column holding the `tc_id`s; every other column is yours, with any
name:

```
sample,ip,plate,stock,treatment
PhIP_Seq2_5,Y,1,Vir3 18.02,Vir3 only
PhIP_Seq2_13,Y,1,Vir3 18.02,Vir3+Beads
PhIP_Seq2_1,N,NA,Vir3 18.02,Vir3 18.02
```

Which columns the figures use is set in the params file (section 3), not
by the column names:

| Param | Role |
|---|---|
| `colour_by` | **required.** The column that colours every figure. Give a list (`[treatment, stock]`) to draw every figure once per column |
| `split_by` | optional, one column. Figures are drawn for all samples and once per value, in `figures/<value>/`. Without it, only all-samples figures |
| `group_by` | sample order (x-axis, heatmap columns, table rows). Default: `split_by`, then the first `colour_by` column |
| `style_by` | line style / marker shape in the line and PCA figures. Default: `split_by` in the all-samples figures, replicate within each split |

For example, the PhIP_Seq1 layout (one figure set per IP, coloured by
treatment) is:

```yaml
colour_by: treatment
split_by:  ip
```

Rules:

- Every sample in `samples.tsv` needs a row. Extra rows (samples not in
  `samples.tsv`) are ignored, but their values still take a colour, so
  colours stay the same across runs that share a metadata file.
- Headers and values are trimmed of spaces. **Blank, `NA`, `N/A` and `NaN`
  values become the level `NA`**: grey in the figures, listed last, and
  their own `figures/NA/` folder when they are in the `split_by` column.
- `library` (from `samples.tsv`) can be used in any role. A metadata
  column may not be called `tc_id`, `sample_prefix` or `replicate`.
- **Order of a column's values** (colours, legend, sorting): order of first
  appearance in the metadata file, except for the `split_by` column, which
  is sorted as plain text (`IP10` before `IP4`). Fix any column's order
  with `level_order`, e.g. `level_order: {treatment: [Vir3 only, Phage & beads]}`;
  values you leave out follow, in the default order.
- **Colours** come from the 20-colour `tab20` palette in that order. With
  several `colour_by` columns, the later ones get a different palette
  (`Dark2`, then `Set1`, `Accent`, `Set2`; `tab20b` when a column has more
  values than that palette holds), so a colour means one thing even in
  strips side by side. More than 20 values reuse colours (the pipeline
  warns). Override any of them with `colours`, e.g.
  `colours: {treatment: {Vir3 only: black}}`.
- **Replicates** are numbered 1, 2, … among samples sharing every
  `split_by` and `group_by` value, in `samples.tsv` order.
- **Folder names.** `split_by` values are made safe for folder names
  (`B17 s/n 0.56` → `figures/B17_s_n_0.56/`). A value named `all`, or two
  values that give the same folder name, are errors.
- **Several colour columns.** Each figure is drawn once per `colour_by`
  column, with `_by_<column>` added to the file name
  (`coverage_bar_by_treatment.png`, `coverage_bar_by_stock.png`). With one
  colour column the names have no suffix. The two heatmaps are drawn once,
  with one colour strip per column.
- **A run can mix libraries** (`CoV` and `Vir3` samples). Figures that
  compare samples across peptides (PCA, top-variable heatmap) are drawn
  only for groups whose samples share one library, so split by a column
  that separates the libraries (e.g. `split_by: library`) if you want them.
- The cleaned, merged metadata is written to
  `results/sample_metadata.csv`, in plotting order with the `replicate`
  numbers.
- **Differential enrichment** (the legacy step) still needs a sheet with
  `sample`, `ip` and `treatment` columns, and mock-IP samples with
  treatment `Phage & beads` (see
  [differential_enrichment.md](differential_enrichment.md)).

## 2. FASTQ files

All FASTQ files must be in one folder (`fastq_dir`), named the standard
Illumina way:

```
<sample_prefix>_<lane>_R1_001.fastq.gz
<sample_prefix>_<lane>_R2_001.fastq.gz
e.g. CAY9116A13_S4_L001_R1_001.fastq.gz
```

- Each sample's lanes (`L001`, `L002`, …) are found automatically and
  merged. Samples may be on different lanes. To use only some lanes, set
  `lanes`.
- R1 and R2 must exist for the same lanes.
- Files from a second sequencing run (a top-up) in another folder are not
  picked up. Combine them by hand first.

## 3. Params file

Copy [assets/params_template.yaml](../assets/params_template.yaml) into the
project folder and fill it in. **Use absolute paths**: Nextflow resolves
relative paths against the folder you launch from, not the params file.

| Param | Meaning |
|---|---|
| `samples` | **required**; `samples.tsv` |
| `samples_meta` | **required**; `samples_meta.csv` |
| `colour_by` | **required**; column(s) of `samples_meta.csv` to colour figures by (section 1) |
| `split_by`, `group_by`, `style_by` | optional figure roles (section 1) |
| `colours`, `level_order` | optional per-column colour overrides and value order (section 1) |
| `top_detected_control` | optional; value(s) of the treatment column that are the control, e.g. `Phage & beads`. Turns on the top-detected heatmaps (below) |
| `top_detected_by` | the treatment column for those heatmaps; a `colour_by` column. Default: the first `colour_by` |
| `top_detected_exclude_samples` | samples left out of those heatmaps, as `{column: [values]}`, e.g. `{include: [N]}` |
| `top_detected_n_peptides` | peptides per top-detected heatmap. Default 25 |
| `meta_id_col` | the `samples_meta.csv` column holding the `tc_id`s. Default `sample` |
| `fastq_dir` | **required**; the FASTQ folder |
| `outdir` | **required**; where results go (can instead be given as `--outdir` on the command line) |
| `lanes` | lanes to merge, e.g. `[L001, L002]`. Default: every lane found for each sample |
| `save_bam` | `true` to also publish each sample's aligned-reads BAM |
| `protect_dirs` | folders the pipeline must refuse to write into, e.g. an earlier run kept for comparison |
| `cov_xlsx`, `vir3_csv` | library design files. Default (`-profile crick`): the project's shared `reference/` folder |
| `bowtie2_index`, `reference_metadata` | optional; reuse an existing `bowtie2_index/` folder and `combined_metadata.csv` instead of building them (both needed) |

Every analysis setting is also a param, with its default in
`nextflow.config`: adapters, reference anchors, filter thresholds, figure
settings and thread counts. Set any of them in the params file, or on the
command line as `--<name> <value>`. [methods.md](methods.md) explains what
they do. Leave them at their defaults unless you mean to change the method.

**Top-detected heatmaps.** Set `top_detected_control` to draw, for every
treatment, its 25 peptides with the highest median CPM across its replicates
next to the control samples. They are drawn for all samples and for each
`split_by` value, using the controls of the same group. For example:

```yaml
top_detected_control: Vir3+Beads
top_detected_exclude_samples: {include: [N]}   # leave out samples with include = N
```

## 4. Running

Launch from a run folder, e.g. the project folder. It gets `.nextflow.log`
and the head job's log (`phipseq_nextflow-<jobid>.out`).

```bash
export PHIPSEQ_REPO_DIR=/path/to/PhIPseq
cd /path/to/project
sbatch $PHIPSEQ_REPO_DIR/run_nextflow.sbatch -profile crick -params-file params.yaml
```

- `run_nextflow.sbatch` runs the Nextflow head job (1 CPU, up to 7 days).
  It only schedules the other jobs; watch them with `squeue -u $USER`.
- **Before anything is submitted**, the pipeline checks that the required
  params are set, the sample sheets have the right columns and unique
  `tc_id`s, every library has adapters, every sample has a metadata row,
  the figure roles name existing columns, and every sample has FASTQ for
  both mates on the same lanes.
  It also refuses an `outdir` inside a `protect_dirs` folder. Problems are
  listed in the head job's log.
- **Work folder.** Intermediate files (merged and trimmed FASTQ, BAMs:
  several times the size of the raw FASTQ) go in Nextflow's work folder: `work/` in the launch
  folder, unless `NXF_WORK` is set or you pass `-work-dir`. Put it on
  scratch.
- **Resume** after a failure or a change by adding `-resume` to the same
  command, from the same folder. Finished steps are reused. Resume does
  not notice edits to the pipeline's own `bin/` scripts: after changing
  pipeline code, run without `-resume`.
- **Interactive runs.** For short runs you can instead run
  `module load Nextflow/25.10.2; nextflow run $PHIPSEQ_REPO_DIR/main.nf -profile crick -params-file params.yaml`
  from an interactive session.
- A 31-sample run took about 2.5 hours when SLURM was not busy.
  [methods.md](methods.md#compute-requirements) lists each step's
  resources.

## 5. Outputs

```
<outdir>/
├── reference/{combined_peptides.fasta, combined_metadata.csv, bowtie2_index/combined.*}
├── results/
│   ├── <tc_id>/{counts.tsv, cutadapt.log, bowtie2.log}   (+ <tc_id>.bam with save_bam)
│   ├── count_matrix.csv, count_matrix_filtered.csv, filter_report.csv, qc_summary.csv
│   ├── sample_metadata.csv          # the cleaned metadata, in plotting order
│   ├── top_abundant_peptides.csv, top_abundant_peptides_wide.csv
│   └── figures/{*.png, pca_scores.csv}, figures/<split_by value>/{same}
│       └── top_detected/{top_detected_<treatment>.png, top_detected_peptides.csv}   (with top_detected_control)
├── logs/<step>/*.log      # each Python step's messages (filter report, QC table, PCA notes)
└── pipeline_info/         # Nextflow execution report, timeline, trace, DAG
```

- Start with `results/qc_summary.csv` and
  `results/figures/overview_all_samples.png`. Columns ending in `_rate`
  and `pct_*` are fractions (0–1).
- `qc_summary.csv`, `pca_scores.csv` and the top-abundant tables carry the
  `split_by` and `colour_by` columns after `tc_id` and `library`.
- [methods.md](methods.md) explains every file and figure.

Once the results are checked, remove the run's intermediate files with
`nextflow clean -f` from the launch folder (or delete its work folder).

## 6. Differential enrichment (optional)

Not yet part of the Nextflow pipeline. Run it afterwards on `<outdir>`; see
[differential_enrichment.md](differential_enrichment.md).

## Profiles

| Profile | What it sets |
|---|---|
| `crick` | SLURM `ncpu`; cutadapt/Bowtie2/SAMtools from HPC modules; Python from the shared `phipseq` conda env; the shared library design files |
| `test` | a small built-in dataset (7 subsampled PhIP_Seq1 samples), used with `crick`: `-profile crick,test --outdir <dir>`. See [tests/README.md](../tests/README.md) |
