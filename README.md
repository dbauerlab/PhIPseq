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
  ones the figures use; see [Params file](#params-file).
- Add `-resume` to re-run after a failure or a change.

[docs/usage.md](docs/usage.md) is the step-by-step guide, including the
sample sheet format, the figure roles and FASTQ naming.

## Params file

Each run has a YAML params file, passed with `-params-file params.yaml`.
Start from [assets/params_template.yaml](assets/params_template.yaml).
**Use absolute paths**: Nextflow resolves relative paths against the
folder you launch from, not against the params file. A typical file:

```yaml
samples:      /path/to/project/samples.tsv
samples_meta: /path/to/project/samples_meta.csv
fastq_dir:    /path/to/fastq
outdir:       /path/to/project/results

colour_by: [treatment, stock]
split_by:  plate
group_by:  [plate, treatment]

top_detected_control: Vir3+Beads
top_detected_exclude_samples: {include: [N]}
```

The pipeline checks the params and both sample sheets before it submits
any job, and lists any problems in the head job's log. The tables below
list every param. [docs/usage.md](docs/usage.md) gives the full rules:
`NA` values, folder names, replicate numbering and colours.

Quote values YAML would read as true/false, such as `yes`, `no`, `on`
or `off` (e.g. `level_order: {ip: ['yes', 'no']}`). Unquoted, they will
not match the metadata. `Y` and `N` are fine unquoted.

### Required

| Param | What it is |
|---|---|
| `samples` | Sample sheet, tab-separated, with columns `tc_id` (unique sample name), `library` (`CoV` or `Vir3`) and `sample_prefix` (start of the sample's FASTQ file names, up to the lane) |
| `samples_meta` | Sample metadata, comma-separated. It needs a `sample` column (or the column named by `meta_id_col`) holding the `tc_id`s; you can name the other columns anything. Every sample in `samples` needs a row |
| `fastq_dir` | The folder holding every sample's `<sample_prefix>_L###_R{1,2}_001.fastq.gz` files |
| `outdir` | Where results are written. You can give it as `--outdir` on the command line instead |
| `colour_by` | The `samples_meta` (or `samples`) column that colours the figures, e.g. `treatment`. With a list (`[treatment, stock]`), every figure is drawn once per column, with `_by_<column>` added to its file name |
| `cov_xlsx`, `vir3_csv` | The T7CoV and Vir3 library design files. `-profile crick` already sets them to the project's shared `reference/` folder, so leave them out unless you use other files. Not needed when `bowtie2_index` is given |

### Optional: figures

The columns these settings name can come from `samples_meta` or `samples`
(e.g. `library`).

| Param | Default | What it is |
|---|---|---|
| `split_by` | none | One column. Figures are drawn for all samples, then again for each value of this column, in `figures/<value>/` |
| `group_by` | `split_by`, then the first `colour_by` | Column(s) that set the sample order: x-axis, heatmap columns and table rows |
| `style_by` | `split_by` in all-samples figures, replicate within a split | One column that sets the line style and marker shape in the line and PCA figures |
| `colours` | automatic: `tab20` for the first colour column, other palettes for the rest | Colours for chosen values of a column, e.g. `{treatment: {Vir3 only: black}}` |
| `level_order` | order of first appearance (`split_by`: sorted as text) | The order of a column's values in colours, legends and sorting, e.g. `{treatment: [Vir3 only, Vir3+Beads]}` |
| `meta_id_col` | `sample` | The `samples_meta` column that holds the `tc_id`s |

### Optional: top-detected heatmaps

These heatmaps are off unless `top_detected_control` is set. For each
treatment, a heatmap shows its top peptides by median CPM across its
replicates, next to the control samples.

| Param | Default | What it is |
|---|---|---|
| `top_detected_control` | off | The value(s) of the treatment column that make up the control, e.g. `Vir3+Beads`. Setting it turns the heatmaps on |
| `top_detected_by` | the first `colour_by` | The treatment column. It must be one of the `colour_by` columns |
| `top_detected_exclude_samples` | none | Samples to leave out of these heatmaps, as `{column: [values]}`, e.g. `{include: [N]}` |
| `top_detected_n_peptides` | `25` | Peptides (rows) per heatmap |

### Optional: inputs and outputs

| Param | Default | What it is |
|---|---|---|
| `lanes` | every lane found for each sample | The lanes to merge, e.g. `[L001, L002]` |
| `save_bam` | `false` | Set to `true` to also publish each sample's aligned-reads BAM |
| `protect_dirs` | `[]` | Folders the pipeline must never write into, e.g. an earlier run kept for comparison. The run stops if `outdir` overlaps one |
| `bowtie2_index`, `reference_metadata` | build them | Reuse an existing `bowtie2_index/` folder and its `combined_metadata.csv` instead of building the reference. Give both |

### Analysis settings (leave at defaults)

Every analysis setting is also a param, with its default in
[nextflow.config](nextflow.config). Set one in the params file only if you
mean to change the method; [docs/methods.md](docs/methods.md) explains
what each does.

| Group | Params (default) |
|---|---|
| Trimming and alignment | `adapters` (per library, R1/R2), `cutadapt_threads` (2), `bowtie_threads` (4) |
| Reference build | `cov_anchor_5`, `cov_anchor_3`, `vir3_anchor_5`, `vir3_anchor_3`, `min_vir3_insert_len` (15) |
| Low-count filtering | `coverage_min_count` (10), `matrix_filter_min_count` (10), `matrix_filter_min_samples` (2) |
| Figures | `outlier_threshold` (10), `pca_n_top_variable_peptides` (5000), `heatmap_n_top_variable_peptides` (100), `top_abundant_n_peptides` (20), `detection_histogram_ncols` (4), `heatmap_tick_fontsize` (12), `xtick_rotation` (90), `legend_bbox_anchor` ([1.02, 0.5]) |
| Testing only | `subsample_reads` (0 = all reads; otherwise only the first N read pairs per sample) |

`phipseq_conda_env` is set by `-profile crick`. `treatment_colors` is
deprecated: use `colours: {treatment: {...}}` instead.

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
