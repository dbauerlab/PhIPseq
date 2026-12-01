# Plan: converting the PhIP-seq pipeline to Nextflow

Status: **revision 3, agreed**. Branch: `nextflow` (from `nemo` @
`ad95395`), local only; not to be pushed until you're ready.

Decisions from the reviews:

| Topic | Decision |
|---|---|
| Python scripts | Rewritten into the pipeline: CLI tools in `bin/` driven by Nextflow processes. No copying or shimming of the old scripts. |
| Per-sample work | Split into separate steps (merge lanes → trim → align → count). |
| Software | HPC modules + the existing `phipseq` conda env. Containers are future work. |
| SLURM | `ncpu` partition, no account. |
| Baseline | `phipseq_lib2/` is the reference result set. |
| Location | Pipeline at the repo root. Old pipeline and deprecated files removed in a final clean-up phase, once all tests pass. |
| Differential enrichment | Not ported. Its script and exactly the files it depends on are kept through the clean-up, as "legacy, pending port". |
| Legacy `results/` (TC_1–TC_4) | Deleted in the clean-up (stays in git history). |
| Sample sheets | Moved to `assets/phipseq1/`, referenced by `conf/phipseq1.config`. |
| Git | Commit locally on `nextflow`; you push. |

## 1. Goal and scope

Re-implement steps 1–5 of the current pipeline (README "Script running
order") as a Nextflow DSL2 pipeline. It should:

- take the same inputs (raw paired-end FASTQ, the two library source files,
  the sample sheets and the current parameter values);
- process them **identically**: same tools, same versions, same command
  lines, same numerical logic;
- write the same files in the same layout as today's `run_dir`, so every
  output can be compared with `phipseq_lib2/`.

**In scope:** reference build, index build, per-sample trim, align and
count, count matrix + filtering, `qc_summary.csv`, all QC figures (all
samples and per IP), top-variable heatmaps and top-abundant tables.

**Out of scope (for now):** differential enrichment
(`differential_enrichment.py`). It is not ported in this work and stays
runnable as a legacy step on the Nextflow outputs (section 10).

**Constraint while building:** no existing file is modified until the
clean-up phase (M7). The old SLURM pipeline must keep working on the branch
until the Nextflow pipeline has passed all equivalence tests, because it is
also the means of producing the small-test-set baseline (section 8).

## 2. Rewriting the Python into the pipeline

### Principle: change the I/O layer, keep the analysis code identical

Today each script reads JSON config at import time and reads and writes
fixed locations under `run_dir` (via `Path(__file__)` + `paths.json`).
The rewrite:

1. **Moves the analysis into `bin/`** as executable tools
   (`#!/usr/bin/env python3`, `chmod +x`). Nextflow puts `bin/` on `PATH`
   in every task.
2. **Replaces every module-level path constant and JSON read** with an
   `argparse` interface. Inputs, outputs and tunables are explicit flags,
   filled in by the Nextflow process from pipeline params. No tool reads
   `paths.json` or knows about `run_dir`.
3. **Ports the computation and plotting functions verbatim.** This covers
   CPM, Gini, Lorenz, Shannon, Hurlbert rarefaction, binomial thinning,
   PCA, clustering, label shortening, colour/style/order logic and every
   matplotlib call. The only edits are where a function used a
   module-level constant; it now receives that value as an argument. No
   refactoring "while we're here": any behaviour change, however small,
   breaks the equivalence check. Improvements are later, separate work.
4. **Keeps the repo's commenting convention** (line-by-line comments for an
   intermediate Python programmer, a what-in/what-out block per function),
   carried over with the code.
5. **Shared code becomes importable helper modules in `bin/`**
   (`phipseq_samples.py`, from `sample_groups.py`; `phipseq_filters.py`,
   from `count_filters.py`). Python puts the running script's directory on
   `sys.path`, so `bin/` tools can import them. `count_filters.py`
   currently reads `filter_params.json` at import; the port turns its
   thresholds into function arguments. `sample_groups.load_samples()`
   currently reads `sys.argv[1:3]`; it becomes
   `load_samples(samples_tsv, samples_meta_csv, treatment_color_overrides)`.

### Splitting the aggregation into processes

`summarize.py` currently does four jobs in one script. Each becomes its
own tool and process, and the figure processes fan out per figure group
(all samples, IP4, IP5, …). Each group is drawn independently in the
current code (the `figure_groups()` loop), so running groups as separate
tasks is natural. Every task receives the **full** sample sheets, so
treatment colours, sample order and replicate numbering are computed
exactly as now. Only the subset being drawn changes.

| New tool (`bin/`) | Ported from | Outputs | Runs |
|---|---|---|---|
| `build_reference.py` | `build_reference.py` | `combined_peptides.fasta`, `combined_metadata.csv` | once |
| `build_count_matrix.py` | `summarize.py` steps 1–2 (`check_counts_files`, `load_counts`, `build_matrix`, matrix filter) | `count_matrix.csv`, `count_matrix_filtered.csv`, `filter_report.csv` | once |
| `qc_summary.py` | `summarize.py` steps 3–4 (log parsing, per-sample QC metrics) | `qc_summary.csv` | once |
| `core_qc_figures.py` | `summarize.py` step 5 (rank-abundance, Lorenz, batch correlation, Shannon, PCA) | `rank_abundance.png`, `lorenz_curves.png`, `batch_correlation_<lib>.png`, `shannon_entropy.png`, `pca_samples.png`, `pca_scores.csv` | per group |
| `completeness_figures.py` | `completeness_figures.py` | `coverage_bar.png`, `rarefaction_curves{,_min10}.png`, `detection_histogram.png` | per group |
| `evenness_figure.py` | `evenness_summary_figure.py` | `evenness_summary.png` | per group |
| `overview_figure.py` | `overview_figure.py` | `overview_all_samples.png` | per group |
| `top_variable_heatmap.py` | `top_peptides.py` (heatmap part) | `top_variable_heatmap.png` | per group |
| `top_abundant_tables.py` | `top_peptides.py` (table part) | `top_abundant_peptides.csv`, `top_abundant_peptides_wide.csv` | once |

Each figure tool takes `--group <all|IP4|…>` and writes into its working
directory. `publishDir` routes `all` to `results/figures/` and `<ip>` to
`results/figures/<ip>/`, matching today's layout. Helpers shared by both
`top_peptides` tools (`short_name`, `peptide_label`, `cpm_matrix`,
`draw_peptide_heatmap`) go into a third helper module,
`phipseq_peptides.py`.

Stderr progress and QC messages are kept as they are now, and Nextflow
publishes them as per-task logs. This includes the matrix-filter report,
the QC table, "Skipping PCA …" and missing-log warnings.

## 3. Per-sample processing: one step per process

`run_sample.sh` is replaced by four processes with the same commands and
flags:

| Process | Module | Command (equivalent to `run_sample.sh`) | Output |
|---|---|---|---|
| `MERGE_LANES` | – | `cat <lane files in configured lane order> > <tc_id>_R{1,2}.merged.fastq.gz` (per mate) | merged FASTQ pair |
| `CUTADAPT` | `cutadapt/4.2-GCCcore-11.3.0` | `cutadapt -j 2 -g <R1 adapter> -G <R2 adapter> --discard-untrimmed -o R1.trimmed.fastq.gz -p R2.trimmed.fastq.gz <merged R1> <merged R2> > cutadapt.log 2>&1` | trimmed pair + `cutadapt.log` |
| `BOWTIE2_ALIGN` | `Bowtie2/2.5.4-GCC-14.2.0`, `SAMtools/1.22.1-GCC-14.2.0` | `bowtie2 -p 4 -x <index>/combined -1 … -2 … --no-unal 2> bowtie2.log \| samtools view -b -o <tc_id>.bam -` | BAM (aligned records only) + `bowtie2.log` |
| `COUNT_PEPTIDES` | `SAMtools/1.22.1-GCC-14.2.0` | `samtools view -F 4 -f 64 <tc_id>.bam \| cut -f3 \| sort \| uniq -c \| awk '{print $2"\t"$1}' > counts.tsv` | `counts.tsv` |

Notes:

- **Counts are unchanged by the split.** Today the bowtie2 SAM stream
  passes straight to `samtools view -F 4 -f 64`. Writing that stream to BAM
  first and filtering afterwards selects exactly the same records. The BAM
  is an intermediate and is published only with `--save_bam` (off by
  default, to match the baseline layout).
- **Thread flags stay as now** (`cutadapt -j 2`, `bowtie2 -p 4`, from the
  `cutadapt_threads`/`bowtie_threads` params) so command lines are
  identical. SLURM CPU requests match them.
- **Lane merging:** with more than one lane, `cat` exactly as now. With one
  lane (the current run, `L006`), the process passes the file through
  instead of making a byte-identical copy, which saves several GB per
  sample.
- All processes run under `bash -euo pipefail`. Today's script uses the
  same settings.
- `--subsample_reads N` (dev/test only) is kept as a `MERGE_LANES` option.
  It is written so that `head` closing the pipe early doesn't count as a
  failure, which fixes the known SIGPIPE bug. Full runs never take this
  path.

## 4. Repository layout during development

```
PhIPseq/
├── main.nf                        # entry workflow
├── nextflow.config                # params defaults, profiles, manifest
├── nextflow_schema.json           # param definitions + validation (nf-schema plugin)
├── nextflow_plan.md               # this document
├── assets/
│   ├── schema_samples.json        # samples.tsv validation schema
│   └── schema_samples_meta.json   # samples_meta.csv validation schema
├── conf/
│   ├── base.config                # resource labels
│   ├── crick.config               # SLURM ncpu + HPC modules + phipseq conda env
│   ├── phipseq1.config            # this run's paths and sheets (replaces paths.json)
│   └── test.config                # small test dataset
├── modules/local/                 # one .nf per process (sections 2–3)
├── subworkflows/local/
│   ├── prepare_reference.nf       # BUILD_REFERENCE + BUILD_INDEX (skippable)
│   ├── count_peptides.nf          # MERGE_LANES → CUTADAPT → BOWTIE2_ALIGN → COUNT_PEPTIDES
│   └── library_qc.nf              # matrix, qc_summary, per-group figures, tables
├── bin/                           # rewritten Python tools + helper modules (section 2)
├── envs/phipseq.lock.yml          # exact export of the current phipseq env
├── tests/
│   ├── compare_outputs.py         # equivalence checker (section 8)
│   ├── nf-test/…                  # nf-test module/pipeline tests
│   └── README.md                  # how the test data + baselines were made
├── run_nextflow.sbatch            # submits the Nextflow head job to ncpu
├── docs/usage.md                  # how to run
├── scripts/, reference/, results/   # OLD PIPELINE: untouched until M7 (then mostly removed, section 10)
```

## 5. Parameters and configuration

The `reference/*.json` files are replaced by **Nextflow params**. Their
defaults equal today's JSON values, so the values move rather than change.
Run-specific settings (paths, sample sheets) go in a per-run config,
`conf/phipseq1.config`, used with `-profile crick,phipseq1`.

| Param(s) | Default | Replaces |
|---|---|---|
| `samples`, `samples_meta` | from run config | `reference/samples.tsv`, `samples_meta.csv` |
| `fastq_dir`, `cov_xlsx`, `vir3_csv` | from run config | `paths.json` |
| `outdir` | **required** | `paths.json` → `run_dir` |
| `lanes` (`['L006']`), `cutadapt_threads` (2), `bowtie_threads` (4) | as now | `run_params.json` |
| `adapters` (map: library → R1/R2) | as now | `adapters.json` |
| `cov_anchor_5/3`, `vir3_anchor_5/3`, `min_vir3_insert_len` | as now | `build_reference_params.json` |
| `coverage_min_count` (10), `matrix_filter_min_count` (10), `matrix_filter_min_samples` (2) | as now | `filter_params.json` |
| `outlier_threshold`, `legend_bbox_anchor`, `xtick_rotation`, `heatmap_tick_fontsize`, `detection_histogram_ncols`, `pca_n_top_variable_peptides`, `heatmap_n_top_variable_peptides`, `top_abundant_n_peptides`, `treatment_colors` | as now | `figure_params.json` |
| `bowtie2_index`, `reference_metadata` | unset | optional: reuse an existing reference and skip `PREPARE_REFERENCE` |
| `save_bam` (false), `subsample_reads` (0) | – | new / `run_sample.sh` arg 4 |

Validation before any job is submitted (nf-schema plugin + checks in
`main.nf`):

- both sample sheets match their schemas;
- every `library` has adapters;
- every sample has an `ip`/`treatment` and a non-blank treatment (the same
  rules `sample_groups.py` enforces now);
- every expected FASTQ exists (`checkIfExists`);
- treatment names are unique and safe for the per-IP folder names.

Sample channel: `samples.tsv` → `[meta(tc_id, library), R1 lane files, R2
lane files]`, with paths
`${fastq_dir}/${sample_prefix}_${lane}_R{1,2}_001.fastq.gz`. `PhIP_Seq1_18`
(metadata, no FASTQ) works as now, because only `samples.tsv` drives the
run. All 31 rows run; the old `--array=1-29` default goes away.

## 6. Software environments

- **CLI tools via the `module` directive** in `conf/crick.config`:
  `cutadapt/4.2-GCCcore-11.3.0`, `Bowtie2/2.5.4-GCC-14.2.0` (also for
  `bowtie2-build`) and `SAMtools/1.22.1-GCC-14.2.0`. These are the exact
  builds that produced the baseline.
- **Python via the `conda` directive, pointing at the existing env**:
  `/nemo/stp/babs/working/bootj/.conda/envs/phipseq`. It currently has
  Python 3.14.6, pandas 3.0.5, numpy 2.5.2, matplotlib 3.11.1, scipy
  1.18.0 and openpyxl. Using it unchanged keeps floats and PNG rendering
  identical to the baseline.
- **Pinning:** export the env to `envs/phipseq.lock.yml` now, because
  `environment.yml` is unpinned and a rebuild could drift. It becomes the
  basis for the future container.
- **Nextflow:** `Nextflow/25.10.2` module (latest 25.x on the cluster),
  pinned with `manifest.nextflowVersion = '>=25.10'`.
- **Future work (not in this plan):** Apptainer image (`Apptainer/1.4.2`
  is available) built from the lock file + bioconda tool versions.

## 7. Execution on the cluster

`conf/crick.config`: `executor = 'slurm'`, `queue = 'ncpu'`, no account,
`queueSize` cap, `process.shell = ['/bin/bash', '-euo', 'pipefail']`.
Resource labels start from the current `#SBATCH` requests and are
tightened later from the trace report:

| Process | CPUs | Memory | Time |
|---|---|---|---|
| `BUILD_REFERENCE` | 1 | 8G | 1h |
| `BUILD_INDEX` | 4 | 8G | 1h |
| `MERGE_LANES` | 1 | 4G | 4h |
| `CUTADAPT` | 2 | 8G | 2d |
| `BOWTIE2_ALIGN` | 4 | 32G | 5d |
| `COUNT_PEPTIDES` | 1 | 8G | 1d |
| matrix, QC summary, figure and table processes | 1 | 8G | 2h |

- The head job runs via `run_nextflow.sbatch` on `ncpu` (1 CPU, long
  wall-time), not on a login node.
- `errorStrategy 'retry'`, `maxRetries 1`. Retrying doesn't change
  results.
- `-resume` replaces the manual `sbatch --array=<id>` re-runs.
- `workDir` goes on scratch, and `nextflow clean` runs after a validated
  run.
- Execution report, timeline, trace and DAG go to
  `<outdir>/pipeline_info/`.

Several README known issues go away without changing any output:

- **Partial `counts.tsv`:** only successful tasks are published.
- **Late config errors:** params are validated before any task is
  submitted.
- **Subsample SIGPIPE:** handled as described in section 3.
- **Stale outputs:** each run writes fresh task outputs.

## 8. Testing and equivalence

### Published layout (mirrors `phipseq_lib2/`)

```
<outdir>/
├── reference/{combined_peptides.fasta, combined_metadata.csv, bowtie2_index/combined.*}
├── results/
│   ├── <tc_id>/{counts.tsv, cutadapt.log, bowtie2.log}
│   ├── count_matrix.csv, count_matrix_filtered.csv, filter_report.csv, qc_summary.csv
│   ├── top_abundant_peptides.csv, top_abundant_peptides_wide.csv
│   └── figures/{*.png, pca_scores.csv, IP4/…, IP5/…}
├── logs/…            # per-task stderr
└── pipeline_info/
```

### `tests/compare_outputs.py <baseline_dir> <nf_outdir>`

Checks every file in scope (the baseline's `differential*/` folders are
ignored):

| Output | Requirement | Method |
|---|---|---|
| FASTA, `combined_metadata.csv` | identical | md5 |
| `bowtie2_index/*.bt2` | identical | md5 |
| `counts.tsv` | identical content | compare sorted (line order depends on `sort` locale) |
| `cutadapt.log`, `bowtie2.log` | identical statistics | parsed numbers (headers contain paths and timings) |
| all CSVs (incl. `pca_scores.csv`) | identical | md5; on mismatch, cell-by-cell pandas diff to show where |
| all PNGs | identical | md5; on mismatch, pixel diff (`matplotlib.testing.compare`, tol 0) |

It reports every difference plus missing and extra files, and exits
non-zero if anything differs. **Pass criterion: zero differences.** A PNG
that differs only in embedded metadata but is pixel-identical gets reported
and reviewed with you rather than silently accepted.

### Test levels

1. **Unit-level, during the port** (`tests/` pytest, run in the `phipseq`
   env): for each ported function, call the old function (imported from
   `scripts/`) and the new one on the same input and assert identical
   output. This catches porting slips before any Nextflow run. These tests
   are removed with `scripts/` in M7, because by then the end-to-end
   baselines cover the same ground.
2. **nf-test module tests:** each process on a tiny fixture (a few
   thousand read pairs; a small reference slice) with snapshot outputs.
3. **Small end-to-end test** (`-profile crick,test`): 6 samples, 3 per IP
   (so per-IP PCA isn't skipped), subsampled to ~200k read pairs. Its
   baseline is made by running the **old** pipeline on the same subset
   from a scratch copy of the repo with its own `paths.json`/`samples.tsv`.
   The real repo and `phipseq_lib2/` are never written to. Test data lives
   on nemo, not in git; `tests/README.md` records how it was made.
4. **Full PhIP_Seq1 run** (31 samples) compared against `phipseq_lib2/`.
   This is the final gate for the clean-up.

## 9. Milestones

| # | Milestone | Done when |
|---|---|---|
| M0 | Branch + plan | ✅ plan agreed |
| M1 | Skeleton: `main.nf`, configs (`crick`, `phipseq1`, `test`), schema validation, sample channel, `run_nextflow.sbatch`, env lock file | `-preview` resolves every FASTQ for the PhIP_Seq1 run |
| M2 | `PREPARE_REFERENCE`: port `build_reference.py`; `BUILD_INDEX` | unit tests pass; FASTA/metadata/index identical to `phipseq_lib2/reference/` |
| M3 | `COUNT_PEPTIDES` subworkflow (4 processes) | test-set `counts.tsv` + log stats identical to the old pipeline's |
| M4 | Port helper modules + `build_count_matrix.py`, `qc_summary.py` | unit tests pass; test-set matrix/filter/QC CSVs identical |
| M5 | Port figure + table tools; per-group fan-out | unit tests pass; full test set identical (zero differences) |
| M6 | Full PhIP_Seq1 run on `ncpu` | `compare_outputs.py` reports zero differences vs `phipseq_lib2/`; resources tuned from trace |
| M7 | Repo clean-up (section 10) | old pipeline + legacy `results/` removed, sheets moved to `assets/phipseq1/`; Nextflow re-run still passes M6; legacy DE still reproduces `phipseq_lib2` |
| M8 | Docs: README rewritten for the Nextflow pipeline (+ legacy DE section), `docs/usage.md` | someone else can run it from the docs alone |

Each milestone is one or more local commits on `nextflow`. You push and
merge when ready.

## 10. Repo clean-up (M7)

**Gate:** only after M6 passes with zero differences. Before deleting
anything, create a local annotated tag on the last commit that still has
the old pipeline, e.g. `scripts-pipeline-final` (not pushed; you can push
it with the branch). The old pipeline stays recoverable from git history
regardless.

The clean-up is done as separate, reviewable commits: removals, the
sample-sheet move, the legacy-DE adjustments, then `.gitignore`/docs.

### Remove

| File(s) | Why | Replaced by |
|---|---|---|
| `scripts/run_sample.sh`, `run_sample.sbatch`, `build_index.sbatch`, `summarize.sbatch` | old driver/SLURM layer | Nextflow processes + `conf/crick.config` |
| `scripts/build_reference.py`, `summarize.py`, `completeness_figures.py`, `evenness_summary_figure.py`, `overview_figure.py` | ported, not used by DE | `bin/` tools |
| `scripts/__pycache__/` (untracked) | build artefacts | – |
| `reference/run_params.json`, `adapters.json`, `build_reference_params.json`, `hpc_modules.json` | config not used by DE | Nextflow params, `conf/phipseq1.config`, `conf/crick.config` |
| `reference/combined_metadata.csv` | legacy copy, unused | generated by `BUILD_REFERENCE` |
| `slurm_plan.md` | design notes for the retired SLURM layout | git history |
| `results/` (legacy TC_1–TC_4 output, 61 tracked files, 6.2 MB) | unused by any script | git history |
| old-vs-new unit tests for the removed scripts | the code they compare against is gone | end-to-end baselines |

### Keep: legacy differential enrichment, pending its port

`differential_enrichment.py` is not ported. It stays runnable, together
with exactly what it depends on:

| Kept | Needed because |
|---|---|
| `scripts/differential_enrichment.py`, `scripts/differential.sbatch` | the DE step itself |
| `scripts/sample_groups.py`, `count_filters.py`, `top_peptides.py` | imported by `differential_enrichment.py` |
| `reference/paths.json` | `run_dir` (where DE reads `count_matrix.csv` and `combined_metadata.csv`, and writes its results) |
| `reference/filter_params.json`, `figure_params.json`, `de_params.json` | read by DE and its imported modules |
| `scripts/setup_env.sh`, `environment.yml` | build the `phipseq` env, used by DE and by the Nextflow `conda` directive (alongside `envs/phipseq.lock.yml`) |
| old-vs-new unit tests for `sample_groups`/`count_filters`/`top_peptides` | still valid while both copies exist |

The three helper modules then exist twice: the original in `scripts/` for
DE, and the port in `bin/` for Nextflow. The filter and figure thresholds
also exist twice: in the kept JSON files and as Nextflow params. **The two
must be kept in sync by hand until DE is ported.** The README says so
next to the legacy-DE instructions. Porting
DE (future work) removes all of this duplication, along with `scripts/`
and `reference/` entirely.

How the legacy DE fits with the Nextflow outputs: the Nextflow `outdir`
mirrors the old `run_dir` layout (`reference/combined_metadata.csv`,
`results/count_matrix.csv`). So pointing `paths.json` → `run_dir` at a
Nextflow `outdir` is all DE needs to run on it, as a separate step after
the pipeline, exactly as `differential.sbatch` runs after `summarize`
today.

### Move

- `reference/samples.tsv` and `reference/samples_meta.csv` →
  `assets/phipseq1/` (via `git mv`, keeping history).
  `conf/phipseq1.config` points there. This is the pattern for future runs:
  `assets/<run>/` sheets + `conf/<run>.config`.
- Consequence for legacy DE: `sample_groups.load_samples()` defaults to
  `reference/samples.tsv`. The sheets can be passed as arguments, which it
  already supports, so the only change to a kept file is one line in
  `differential.sbatch`. It will call
  `differential_enrichment.py "$PROJECT_DIR/assets/phipseq1/samples.tsv" "$PROJECT_DIR/assets/phipseq1/samples_meta.csv"`.
  No kept Python file is edited.

### Other clean-up edits

- `.gitignore`: drop the stale `reference/*.fasta`,
  `reference/bowtie2_index/` and `results/*.{bam,sam,fastq.gz}` patterns;
  add `work/`, `.nextflow/`, `.nextflow.log*`, `results/`.
- `README.md` (with M8): rewritten around the Nextflow pipeline. A short
  "Legacy: differential enrichment" section covers how to run it on a
  Nextflow `outdir` and the keep-in-sync caveat. The known-issues list is
  pruned to what still applies (the two DE issues remain).

### Clean-up is done when

1. The Nextflow pipeline, re-run from the cleaned branch (test profile +
   full PhIP_Seq1), still gives zero differences against `phipseq_lib2/`.
2. Legacy DE, run on the Nextflow full-run `outdir` (from a scratch copy of
   `paths.json`, so the repo copy keeps pointing at `phipseq_lib2`),
   reproduces `phipseq_lib2/results/differential_vs_beads/`. CSVs are
   compared exactly, falling back to numeric tolerance only if PyDESeq2's
   multi-threading proves non-deterministic, in which case this gets
   reported to you. PNGs are compared as in section 8.
3. `git grep` finds no references to removed files outside git history
   (docs, configs, `.gitignore`).

## 11. Risks

- **Porting slips** (a missed constant, a changed default, a different
  sort). Mitigated by the function-level old-vs-new tests and the
  zero-difference gate at test-set and full-run level.
- **Figure fan-out changing figures**, e.g. a group-level PNG depending on
  state left over from an earlier group in the old loop. Caught by the PNG
  comparison. If found, the port reproduces the old behaviour rather than
  "fixing" it.
- **Accidental writes to `phipseq_lib2/`**: the baseline is only ever
  read. `outdir` is required and the pipeline refuses an `outdir` equal to
  the baseline path.
- **Work-dir disk use** (trimmed FASTQ + BAM for 31 samples): scratch
  `workDir`, plus `nextflow clean` after validation.
- **Env drift** before the full comparison runs: the env lock export is
  the first M1 task.
- **Legacy DE and Nextflow params drifting apart** after the clean-up
  (section 10). Documented; removed for good by porting DE.

## 12. Open questions

None outstanding. Future work, outside this plan:

- port differential enrichment into the pipeline (removes `scripts/` and
  `reference/`);
- containerise (Apptainer image from `envs/phipseq.lock.yml` + bioconda
  tool versions).

## 13. Implementation log: where the build differs from this plan

Recorded as the work goes; the sections above remain the agreed plan.

1. **Lanes differ between samples; the committed config never matched the
   baseline.** In the FASTQ folder, 29 samples exist only on L001–L003 and
   `PhIP_Seq1_35`/`_36` only on L006. The baseline was made with
   L001+L002+L003 for the 29: for `PhIP_Seq1_14`, the three lanes hold
   7,613,625 + 7,589,066 + 7,535,099 = 22,737,790 read pairs, exactly its
   `cutadapt.log` total. The last two samples were then run with `["L006"]`,
   which is what got committed to `run_params.json` (so the README's "one
   lane (L006)" is wrong). The pipeline therefore detects each sample's lanes
   from its FASTQ files by default. `--lanes` still forces an explicit
   list. Lane order cannot change counts.
2. **`summarize.py` and `top_peptides.py` are subcommand tools**
   (`count-matrix` / `qc-summary` / `core-figures`; `heatmap` / `tables`)
   rather than separate files. Each subcommand is still its own process,
   and the shared functions stay in one place. The planned
   `phipseq_peptides.py` helper module is not needed.
3. **Function-level old-vs-new unit tests were replaced by a stronger
   check.** Each ported tool was run on the real PhIP_Seq1 data and its
   output compared with `phipseq_lib2` byte for byte. This covered the
   reference FASTA/metadata, all four matrix/QC CSVs, both top-abundant
   tables and all 39 figure files (PNGs and `pca_scores.csv`), and all
   were identical.
4. **No nf-schema or nf-test.** Validation is in `main.nf`; it checks the
   same things before any job is submitted. nf-test is not installed on
   the cluster, and installing tools was out of scope. The equivalence
   tests use `tests/compare_outputs.py` instead.
5. **The protected-`--outdir` check also runs at config time.** Nextflow
   creates `<outdir>/pipeline_info/` before `main.nf` runs. An early
   check in `main.nf` alone therefore let a refused run leave report
   files in the protected folder. This happened once, in `phipseq_lib2`;
   the 4 files were removed straight away and nothing else was touched.
   The reports are now disabled when `--outdir` is protected.
6. **The test set has 7 samples, not 6.** `PhIP_Seq1_35` (L006 only) was
   added, so the single-lane path is tested alongside lane merging.
7. **First full run (2026-10-28) failed: wrong resources for four processes.**
   `conf/crick.config` set modules with `withName:` blocks. These replaced
   (rather than merged with) the same-named blocks in `conf/base.config`.
   BUILD_INDEX, CUTADAPT, BOWTIE2_ALIGN and COUNT_PEPTIDES therefore ran
   with the defaults (1 CPU, 8 GB, 2 h), and every full-size alignment hit
   the 2 h limit (SLURM exit 140). The small test was too small to notice.
   Modules are now selected by label. `nextflow config -profile crick,phipseq1`
   shows the resources and modules for every process.
8. **M6 passed (2026-10-29).** The full PhIP_Seq1 run (31 samples,
   resumed after the fix in item 7) matched `phipseq_lib2`: 146 of 146
   files identical, with zero differences and nothing missing on either
   side. This covers the reference, the bowtie2 index, every sample's
   counts and trim/alignment statistics, all CSVs and all figures for
   all/IP4/IP5. Resource requests were then cut to the trace's peak use
   plus headroom (`conf/base.config`). Alignment, the largest step, took
   ≤ 59 min and ≤ 231 MB per sample.
9. **M7 + M8 done (2026-10-29).** The old pipeline was removed after the
   tag `scripts-pipeline-final` (local, not pushed). The sample sheets
   moved to `assets/phipseq1/` and the README was rewritten. Checks run
   on the cleaned branch:
   - small test: 74/74 files identical to the old pipeline's test output;
   - full PhIP_Seq1 run (per-sample steps resumed, all aggregation and
     figure steps re-run): 146/146 identical to `phipseq_lib2`;
   - legacy differential enrichment, run through the edited
     `scripts/differential.sbatch` on the Nextflow output: 48/48 files
     identical to `phipseq_lib2/results/differential_vs_beads/`;
   - `git grep` finds no live references to removed files. Only "ported
     from"/"was" notes and the untouched legacy differential files
     mention them.
10. **Baseline folders renamed (2026-12-01).** `phipseq_lib2` is now
    `phipseq1/` and `phipseq_lib1` is now `phipseq_pilot/`; the mentions
    of `phipseq_lib2` above refer to what is now `phipseq1/`. The library
    design files (`--cov_xlsx`, `--vir3_csv`) were copied to the project's
    shared `reference/` folder and are now defaults in `conf/crick.config`.
    `protect_dirs`, `reference/paths.json`, `tests/README.md` and the
    `phipseq_nf_test/baseline/reference/` symlinks point at the new paths.
11. **Run data moved out of profiles (2026-12-01).** Profiles now only say
    how the pipeline runs (`crick`, `test`). A run's data (sample sheets,
    FASTQ folder, outdir, `protect_dirs`) goes in a `-params-file` kept
    with the project; `conf/phipseq1.config` became
    `assets/phipseq1/params.yaml`, with `assets/params_template.yaml` as a
    starting point. Params from `-params-file` are visible when
    `nextflow.config` is read, so the config-time `protect_dirs` check
    (item 5) still keeps reports out of protected folders (tested). The
    conda env path moved from `nextflow.config` to `conf/crick.config`.
    The legacy differential step takes the run folder and sample sheets as
    arguments (`PHIPSEQ_RUN_DIR`), so `reference/paths.json` is gone. Docs
    were split: `README.md` (overview), `docs/usage.md` (new data),
    `docs/methods.md`, `docs/differential_enrichment.md`, and
    `assets/phipseq1/README.md` (run notes and results). Checks:
    - small test via `-profile crick -params-file`, from scratch: 74/74
      identical to the old pipeline's test output;
    - legacy differential enrichment via the new `differential.sbatch`
      arguments, on the full Nextflow output: 48/48 files byte-identical to
      `phipseq1/results/differential_vs_beads/`.
12. **Mixed-library runs supported (2026-12-01).** A run with both CoV and
    Vir3 samples used to fail at the end: `top_peptides.py` exited for any
    sheet spanning libraries. Now the top-variable heatmap and the PCA are
    skipped (with a log message) only for figure groups whose samples span
    libraries, and the top-abundant tables take each sample's peptides from
    its own library. Before, the PCA check looked at the whole sheet, so a
    mixed run had no PCA even for single-library groups. Checks:
    - small single-library test, every step re-run: 74/74 identical;
    - pilot data (4 CoV + 2 Vir3, `phipseq_nf_pilot/`), subsampled to 200k
      read pairs per sample: completes; the `all` group skips heatmap and
      PCA, `CoV_QC` gets both, and each sample's top peptides are from its
      own library.
    `-resume` does not notice edits to `bin/` scripts: an early re-check
    reused the old heatmap/table results. Equivalence checks after code
    changes must run without `-resume`.
13. **CoV path validated on the full pilot (2026-12-01).** All reads of the
    pilot (6 samples, 160–190M read pairs each; 4h44m on `ncpu`) were run
    and compared with `phipseq_pilot/` (old scripts at nemo commit
    fa03acd). The following are byte-identical:
    - reference FASTA, metadata and bowtie2 index;
    - every sample's `counts.tsv` and `bowtie2.log`;
    - `count_matrix.csv`.
    The 14 `qc_summary.csv` columns the old run had are identical too.
    Expected differences:
    - `cutadapt.log`: only the temp-file paths and run time;
    - `qc_summary.csv`: six columns added since fa03acd;
    - figures: restyled and split into figure groups since fa03acd;
    - files added since fa03acd (filtered matrix, filter report,
      top-abundant tables);
    - `summary.md`: dropped.
    Report: `tests/results/pilot_full.txt`.
14. **Test folders cleaned up (2026-12-01).** The small test's data and
    baseline moved from `phipseq_nf_test/` to `phipseq_test_data/`.
    `conf/test.config` was repointed, and a from-scratch `-profile test`
    run there gave 74/74 identical. Before deleting the run folders:
    - comparison reports were saved to `tests/results/`;
    - the pilot inputs were saved to `tests/pilot/`;
    - the PhIP_Seq1 report was regenerated from the last full run
      (146/146).

    Then these were deleted, with their task folders removed from the work
    dir using `nextflow clean`:
    - `phipseq_nf_test/` (its runs and `old_repo/`, which
      `git archive run-phipseq1` recreates);
    - `phipseq_nf_full/`, `phipseq_nf_full_m7/` and `phipseq_nf_pilot/`.

    Paths to these folders in items 10 and 12 are historical.
