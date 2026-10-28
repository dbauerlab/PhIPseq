# Plan: converting the PhIP-seq pipeline to Nextflow

Status: **draft for review**. Branch: `nextflow` (from `nemo` @ `ad95395`).

## 1. Goal and scope

Re-implement the current script-based pipeline (README "Script running
order", steps 1–5) as a Nextflow DSL2 pipeline that:

- takes the same inputs (raw paired-end FASTQ, the two library source
  files, the `reference/*.json` config and the two sample sheets);
- processes them **identically**: same tools, same versions, same command
  lines, same Python code;
- writes the same files, in the same layout as today's `run_dir`, so that
  every output can be checked against the existing PhIP_Seq1 run in
  `phipseq_lib2/`.

**In scope:** `build_reference.py`, `build_index.sbatch`, `run_sample.sh`
(merge lanes → cutadapt → bowtie2 → counts), `summarize.py`,
`completeness_figures.py`, `evenness_summary_figure.py`,
`overview_figure.py`, `top_peptides.py`.

**Out of scope (for now):** `differential_enrichment.py` /
`differential.sbatch`. The design leaves room to add it later as one more
process on `count_matrix.csv`.

**Constraint:** no existing file is modified. Everything new is added
alongside the current scripts on the `nextflow` branch, and the current
SLURM workflow keeps working unchanged.

## 2. How the current steps map to Nextflow processes

| Current step | Nextflow process | Tool / script | Parallelism |
|---|---|---|---|
| `build_reference.py` | `BUILD_REFERENCE` | existing script, run unmodified | once |
| `build_index.sbatch` | `BUILD_INDEX` | `bowtie2-build` (same command) | once |
| `run_sample.sh` merge + trim | `CUTADAPT` | `cat` lanes → `cutadapt` (same flags) | per sample |
| `run_sample.sh` align + count | `ALIGN_COUNT` | `bowtie2 \| samtools view \| cut \| sort \| uniq -c \| awk` (same pipe) | per sample |
| `summarize.py` | `SUMMARIZE` | existing script, run unmodified | once, after all samples |
| `completeness_figures.py` | `COMPLETENESS_FIGURES` | existing script, run unmodified | after `SUMMARIZE` |
| `evenness_summary_figure.py` | `EVENNESS_FIGURE` | existing script, run unmodified | after `SUMMARIZE` |
| `overview_figure.py` | `OVERVIEW_FIGURE` | existing script, run unmodified | after `SUMMARIZE` |
| `top_peptides.py` | `TOP_PEPTIDES` | existing script, run unmodified | after `SUMMARIZE` |

The four step-5 scripts don't depend on each other and write
non-overlapping files, so Nextflow can run them in parallel. Today they run
one after another in `summarize.sbatch`.

```mermaid
flowchart TD
    XLSX[CoV .xlsx] --> BR[BUILD_REFERENCE]
    CSV[Vir3 .csv] --> BR
    BR -->|combined_peptides.fasta| BI[BUILD_INDEX]
    BR -->|combined_metadata.csv| SUM
    SS[samples.tsv + run_params.json lanes] --> CH[(sample channel)]
    FQ[raw FASTQ] --> CH
    CH --> CA[CUTADAPT per sample]
    AD[adapters.json] --> CA
    CA --> AC[ALIGN_COUNT per sample]
    BI --> AC
    AC -->|counts.tsv + logs, collected| SUM[SUMMARIZE]
    CA -->|cutadapt.log| SUM
    SUM -->|count_matrix.csv| CF[COMPLETENESS_FIGURES]
    SUM --> EV[EVENNESS_FIGURE]
    SUM --> OV[OVERVIEW_FIGURE]
    SUM -->|+ count_matrix_filtered.csv| TP[TOP_PEPTIDES]
```

## 3. Key design decision: running the Python scripts unchanged

### The problem

Every Python script finds its config and data like this:

```python
PROJECT_DIR = Path(__file__).resolve().parent.parent
_paths = json.loads((PROJECT_DIR / "reference" / "paths.json").read_text())
RUN_DIR = Path(_paths["run_dir"])        # reads from + writes to here
```

`sample_groups.load_samples()` also reads the sample sheets from
`sys.argv[1]` and `sys.argv[2]`, or falls back to `<repo>/reference/`. None
of the scripts takes input or output paths on the command line.

### Recommended approach (Phase 1): a "shim layout" in each task directory

Each Python process builds a throw-away copy of the repo layout inside its
Nextflow work directory and runs the **unmodified** script there:

```
<task work dir>/
├── scripts/            # COPIED (not symlinked) from ${projectDir}/scripts
├── reference/          # filter/figure/build params JSON (staged),
│   └── paths.json      # GENERATED: run_dir = "$PWD/run", staged source files
└── run/
    ├── reference/combined_metadata.csv        # staged input
    └── results/
        ├── <tc_id>/{counts.tsv,cutadapt.log,bowtie2.log}   # staged inputs (SUMMARIZE)
        ├── count_matrix*.csv                   # staged inputs (figure steps)
        └── ... outputs written here by the script, collected by Nextflow
```

**Critical safety point:** the scripts call `.resolve()`, which **follows
symlinks**. Nextflow stages inputs as symlinks by default. If the scripts
were symlinked, `PROJECT_DIR` would resolve to the real repo checkout and
the script would read the real `paths.json`. It would then write into the
production `run_dir` (`phipseq_lib2/`). The scripts directory must
therefore be `cp`'d into the task directory. Data files can stay
symlinked. Every Python process will start with a guard that fails the
task unless `PROJECT_DIR` resolves inside `$PWD`.

The sample sheets are always passed explicitly as `argv[1]` and `argv[2]`,
which `sample_groups.py` already supports.

Why this approach:

- The code that produces every number and figure is exactly the code on
  `nemo`, so equivalence is guaranteed by construction rather than by
  testing alone.
- No edits to existing files.
- `paths.json`'s `run_dir` is never used by Nextflow. Output goes to
  `--outdir`, so a Nextflow run can't overwrite an existing run directory
  by accident.

Cost: about 10 lines of boilerplate per Python process. This goes in one
shared shell helper, `bin/make_shim.sh`, rather than being repeated in
every process.

### Later option (Phase 2, separate decision)

Refactor the Python scripts into `bin/` with an `argparse` interface
(explicit `--counts-dir`, `--metadata`, `--outdir`, `--config` flags). This
is more idiomatic Nextflow, and the shim goes away. It touches the analysis
code, so it should only happen after Phase 1 is validated. Phase 1 outputs
then become the regression baseline for the refactor.

### Shell steps: re-implemented natively, same command lines

`run_sample.sh` is a thin wrapper around three tools. Wrapping it whole
would hide its steps from Nextflow (no per-step resume or resources). It
also writes to `$RUN_DIR/results/$TC_ID`, which is hard-coded. Instead, the
exact commands are reproduced in two processes:

- **`CUTADAPT`**:
  `cat <lanes in run_params.json order> > R{1,2}_merged.fastq.gz`, then
  `cutadapt -j <cutadapt_threads> -g <R1> -G <R2> --discard-untrimmed -o R1_trimmed.fastq.gz -p R2_trimmed.fastq.gz R1_merged.fastq.gz R2_merged.fastq.gz > cutadapt.log 2>&1`.
  Adapters are chosen by the sample's `library` from `adapters.json`.
- **`ALIGN_COUNT`**:
  `bowtie2 -p <bowtie_threads> -x bowtie2_index/combined -1 … -2 … --no-unal 2> bowtie2.log | samtools view -F 4 -f 64 - | cut -f3 | sort | uniq -c | awk '{print $2"\t"$1}' > counts.tsv`.
- Thread counts come from `run_params.json`, not `task.cpus`. That keeps
  the command lines identical; resource requests are set separately.
- Both processes run under `bash -euo pipefail`, as the current scripts do.
- `scratch true` puts the merged and trimmed FASTQ on node-local `$TMPDIR`,
  as today. Only the trimmed FASTQ pair passes between the two processes.

**Alternative:** a single `RUN_SAMPLE` process that does all three steps,
mirroring `run_sample.sh` exactly. This uses less work-dir disk, because
trimmed FASTQ is never kept, but gives coarser resume. Recommendation: two
processes, with the work dir cleaned after a successful run.

## 4. Repository layout (all new files)

```
PhIPseq/
├── main.nf                    # entry workflow
├── nextflow.config            # params defaults, profiles, manifest
├── nextflow_plan.md           # this document
├── conf/
│   ├── base.config            # resource labels (from current #SBATCH lines)
│   ├── crick.config           # SLURM executor + HPC modules + phipseq conda env
│   ├── conda.config           # portable: pinned conda env incl. bioconda tools
│   └── test.config            # small test dataset
├── modules/local/
│   ├── build_reference.nf
│   ├── build_index.nf
│   ├── cutadapt.nf
│   ├── align_count.nf
│   ├── summarize.nf
│   └── qc_figures.nf          # COMPLETENESS / EVENNESS / OVERVIEW / TOP_PEPTIDES
├── subworkflows/local/
│   ├── prepare_reference.nf   # BUILD_REFERENCE + BUILD_INDEX (skippable)
│   ├── count_peptides.nf      # sample sheet -> channel, CUTADAPT, ALIGN_COUNT
│   └── library_qc.nf          # SUMMARIZE + four figure processes
├── bin/make_shim.sh           # builds the shim layout (section 3)
├── envs/phipseq.lock.yml      # exact export of the current phipseq env
├── tests/
│   ├── compare_outputs.py     # equivalence checker (section 8)
│   └── README.md              # how to build test data + baseline
├── docs/nextflow.md           # usage docs (README gets a short pointer only, later)
├── scripts/, reference/       # UNCHANGED
```

## 5. Inputs, parameters and configuration

Principle: **the existing `reference/*.json` files stay the single source
of truth**. Nextflow reads them, so values aren't duplicated in
`nextflow.config`.

| Param | Default | Replaces |
|---|---|---|
| `--samples` | `${projectDir}/reference/samples.tsv` | `samples.tsv` / sbatch `--array` |
| `--samples_meta` | `${projectDir}/reference/samples_meta.csv` | same |
| `--config_dir` | `${projectDir}/reference` | location of `run_params`, `adapters`, `build_reference_params`, `filter_params`, `figure_params` JSON |
| `--fastq_dir` | `paths.json` → `fastq_dir` | same |
| `--cov_xlsx`, `--vir3_csv` | `paths.json` values | same |
| `--outdir` | **required** | `paths.json` → `run_dir` (deliberately not defaulted) |
| `--bowtie2_index`, `--reference_metadata` | unset | optional: reuse an existing reference/index and skip `PREPARE_REFERENCE` |
| `--subsample_reads` | `0` | `run_sample.sh` 4th argument (test/dev only) |

Sample channel: `samples.tsv` → `splitCsv(sep: '\t', header: true)` →
`[meta(tc_id, library), [R1 lane files], [R2 lane files]]`. Paths follow
`${fastq_dir}/${sample_prefix}_${lane}_R{1,2}_001.fastq.gz`, with lanes in
`run_params.json` order. A missing FASTQ fails at start-up
(`checkIfExists`), not hours into the run.

Validation at start-up: every `samples.tsv` row has a `library` key in
`adapters.json`. Every sample has `ip`/`treatment` in `samples_meta.csv`;
the scripts check this too, but failing before any jobs are submitted is
cheaper. `PhIP_Seq1_18` (metadata, no FASTQ) keeps working, because only
`samples.tsv` drives the run.

Note: `run_sample.sbatch` hard-codes `--array=1-29`, but `samples.tsv` has
31 rows (the baseline has all 31 sample folders, so the last two were run
via `--array`). The Nextflow pipeline always runs every row.

## 6. Software environments

Phase 1 aims for bit-identical results, so it uses **the exact same
software as the baseline run**:

- **Command-line tools via the `module` directive** (the `crick` profile):
  `cutadapt/4.2-GCCcore-11.3.0`, `Bowtie2/2.5.4-GCC-14.2.0`,
  `SAMtools/1.22.1-GCC-14.2.0`. Module names are read from
  `reference/hpc_modules.json`, so that file becomes live config instead of
  documentation.
- **Python via the `conda` directive, pointing at the existing env**
  `/nemo/stp/babs/working/bootj/.conda/envs/phipseq`. Currently: Python
  3.14.6, pandas 3.0.5, numpy 2.5.2, matplotlib 3.11.1, scipy 1.18.0,
  openpyxl, pydeseq2 0.5.4.
- **Pinning:** `environment.yml` is unpinned (`python` and `>=` bounds), so
  a rebuild may resolve different versions and change floats and PNG
  rendering. Add `envs/phipseq.lock.yml` (`conda env export` / `--explicit`
  of the current env) for the portable `conda` profile. That profile also
  pins `bioconda::cutadapt=4.2`, `bowtie2=2.5.4` and `samtools=1.22.1`.
  Note that bioconda builds may not be bit-identical to the EasyBuild
  modules; validation (section 8) will show this.
- **Later:** an Apptainer image (`Apptainer/1.4.2` is available) built from
  the lock file, for full portability.
- **Nextflow itself:** `Nextflow/25.10.2` module (or `26.04.6`; to
  confirm). Pinned via `manifest.nextflowVersion`.

## 7. Execution on the cluster

Resource labels come straight from the current `#SBATCH` headers:

| Process | CPUs | Memory | Time | From |
|---|---|---|---|---|
| `BUILD_REFERENCE` | 1 | 8G | 1h | (was run interactively) |
| `BUILD_INDEX` | 4 | 8G | 1h | `build_index.sbatch` |
| `CUTADAPT` | 2 | 16G | 2d | `run_sample.sbatch` (split) |
| `ALIGN_COUNT` | 4 | 32G | 5d | `run_sample.sbatch` (split) |
| `SUMMARIZE` + 4 figure processes | 1 | 8G | 2h | `summarize.sbatch` |

Times are deliberately generous, to match the current flat 7-day request.
They can be tightened from the Nextflow trace report after the first full
run.

- `executor = 'slurm'`, partition left at the cluster default (as today)
  unless told otherwise. Optional reuse of the nf-core `crick`
  institutional config.
- The Nextflow head job is submitted with a small `run_nextflow.sbatch`
  (1 CPU, long wall-time), not run on a login node.
- `errorStrategy 'retry', maxRetries 1` for transient node failures.
  Retrying doesn't change results.
- `-resume` replaces the current manual `sbatch --array=<id>` re-runs.
- `pipeline_info/` gets the execution report, timeline, trace and DAG.

Two README known issues are resolved as a side effect, without changing
any output:

- *Partial `counts.tsv` after a failed run*: Nextflow only publishes the
  outputs of successful tasks.
- *Late config errors in `run_sample.sh`*: config is parsed and validated
  before any task is submitted.

The *subsample-mode SIGPIPE* bug is avoided for the dev-only
`--subsample_reads` by writing the `zcat | head` step so that `head`
closing early is not treated as failure. Full-data runs never use this
path.

## 8. Output layout and equivalence testing

### Published outputs (mirror the current `run_dir` exactly)

```
<outdir>/
├── reference/{combined_peptides.fasta, combined_metadata.csv, bowtie2_index/combined.*}
├── results/
│   ├── <tc_id>/{counts.tsv, cutadapt.log, bowtie2.log}
│   ├── count_matrix.csv, count_matrix_filtered.csv, filter_report.csv, qc_summary.csv
│   ├── top_abundant_peptides.csv, top_abundant_peptides_wide.csv
│   └── figures/{*.png, pca_scores.csv, IP4/…, IP5/…}
├── logs/<process>/<tc_id or step>.log   # script stderr (QC tables, filter report, warnings)
└── pipeline_info/
```

`publishDir mode: 'copy'`, so the outputs don't depend on the work dir
surviving.

### Equivalence checks (`tests/compare_outputs.py <baseline_dir> <nf_outdir>`)

| Output | Expected | Check |
|---|---|---|
| `combined_peptides.fasta`, `combined_metadata.csv` | identical | md5 |
| `bowtie2_index/*.bt2` | identical | md5 (if not, fall back to counts equality) |
| `counts.tsv` | identical content | compare after sorting (line order depends on `sort`'s locale) |
| `cutadapt.log`, `bowtie2.log` | identical statistics | compare the parsed numbers `summarize.py` uses; headers contain paths and timings |
| all result CSVs, `pca_scores.csv` | identical | md5, then a cell-by-cell pandas diff on mismatch |
| all PNGs | identical | md5, then pixel diff (`matplotlib.testing.compare.compare_images`, tol 0) on mismatch |

The checker exits non-zero and lists every file that differs, plus files
missing or extra on either side.

### Datasets

1. **Small test set** (`-profile test`): 6 samples (3 per IP, so per-IP PCA
   isn't skipped), each subsampled to ~200k read pairs, plus the real
   reference sources. Its baseline comes from running the **current**
   scripts on the same subset. That is done in a scratch copy of the repo
   with its own `paths.json` and `samples.tsv`, so the real repo and
   `phipseq_lib2/` are untouched. The test data lives on nemo, not in git.
2. **Full PhIP_Seq1 run** (31 samples) compared against `phipseq_lib2/`.
   Before using it as the baseline, confirm that `phipseq_lib2/results` was
   produced by the code at `ad95395`, by comparing file timestamps with
   commit dates. If not, regenerate the QC outputs from its existing
   `counts.tsv` with the current scripts (cheap; no realignment needed),
   again from a scratch copy of the repo.

## 9. Milestones

| # | Milestone | Done when |
|---|---|---|
| M0 | Branch + this plan | ✅ plan reviewed and agreed |
| M1 | Skeleton: `main.nf`, `nextflow.config`, profiles, param validation, sample channel | `nextflow run . -profile crick,test -preview` resolves all FASTQ |
| M2 | `PREPARE_REFERENCE` (shim + `BUILD_REFERENCE`, `BUILD_INDEX`) | FASTA/metadata/index match baseline |
| M3 | `COUNT_PEPTIDES` (`CUTADAPT`, `ALIGN_COUNT`) | test-set `counts.tsv` + log stats match |
| M4 | `LIBRARY_QC` (`SUMMARIZE` + four figure processes) | all test-set CSV/PNG match |
| M5 | Full PhIP_Seq1 run on SLURM | `compare_outputs.py` reports zero differences vs `phipseq_lib2/` |
| M6 | Docs + reproducibility: `docs/nextflow.md`, `envs/phipseq.lock.yml`, `conda` profile, README pointer | someone else can run it from the docs alone |
| M7 | (optional, later) Apptainer image; Phase 2 argparse refactor; add DE step | separate decisions |

Each milestone is one or more commits on `nextflow`. Merging into `nemo`
or `main` only happens after M5 and your sign-off.

## 10. Risks

- **Symlink resolution writing into a real `run_dir`** (section 3).
  Mitigated by copying scripts, the start-of-task guard, and making
  `--outdir` required. Section 8's baseline is only ever read, never
  written.
- **Byte-level PNG differences** from different matplotlib, freetype or
  font builds. Mitigated by using the same conda env in Phase 1, with a
  pixel-level fallback comparison.
- **Work-dir disk use**: trimmed FASTQ for 31 samples is many GB. Point
  `workDir` at a scratch area and run `nextflow clean` after a validated
  run.
- **Environment drift**: the unpinned `environment.yml` is a risk for the
  *current* pipeline too. The lock file covers both.

## 11. Open questions

1. **Shim vs refactor.** Is Phase 1's approach acceptable (run the
   existing Python unmodified via a shim layout), with any argparse
   refactor treated as a later, separate piece of work? Or do you want the
   scripts refactored into a proper `bin/` interface from the start
   (cleaner, but changes copies of the analysis code)?
2. **Per-sample granularity.** Two processes (`CUTADAPT`, `ALIGN_COUNT`;
   recommended) or one `RUN_SAMPLE` process mirroring `run_sample.sh`?
3. **Software provisioning.** Is HPC modules + the existing `phipseq` env
   OK for Phase 1? Should a container be part of this work, or later?
4. **SLURM partition / account.** The current sbatch scripts set none. Is
   the default partition right, or should the pipeline use a specific
   queue (e.g. `ncpu`) or the nf-core `crick` config?
5. **Baseline.** Is `phipseq_lib2/` the right reference, and was it
   produced by the code at `ad95395`? Is there a different run you'd rather
   validate against (e.g. the older `TC_*` CoV batches, to exercise the
   multi-library path)?
6. **Location.** Pipeline at the repo root (`main.nf`; can be run as
   `nextflow run dbauerlab/PhIPseq -r nextflow`), or in a `nextflow/`
   subfolder?
7. **Push.** The branch exists locally only. Should it be pushed to
   `origin` (GitHub) now?
