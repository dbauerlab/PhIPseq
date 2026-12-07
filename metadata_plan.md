# Plan: generic sample metadata + configurable plot roles

Status: implemented 2026-12-07 on branch `metadata-roles`; see the implementation log at the end.

## How it worked before

Plotting reads `samples_meta.csv` and expects exactly two columns, `ip` and `treatment`, used in four roles:

| Role | Column today |
|---|---|
| colour | `treatment` (tab20, in order of first appearance; `treatment_colors` overrides) |
| split (separate figure sets) | `ip`, giving `figures/` plus `figures/<ip>/` |
| style (line style / marker) | `ip` in the all-samples figures, `replicate` within each split |
| order / tick label | sorted by `ip`, then `treatment`; label "`<ip> <tc_id>`" in the all-samples figures |

`ip` and `treatment` are also written into:
- `qc_summary.csv`
- `pca_scores.csv`
- `top_abundant_peptides.csv`
- the column headers of `top_abundant_peptides_wide.csv`

phipseq2/meta.csv already breaks these assumptions:
- Its `ip` column is Y/N, not an IP batch.
- The header is `treatment ` with a trailing space, and some values have trailing spaces.
- `plate`, `well` and `rt` are `NA` for samples 1–4.
- It has an `include` column.

## Decisions

| # | Question | Decision |
|---|---|---|
| 1 | What does "group by" mean? | **Sample order** (x-axis and heatmap column order). `split_by` = separate figure sets per value. `style_by` is optional. |
| 2 | Fall back to `ip`/`treatment`? | **No.** `colour_by` is required. `split_by` is optional; without it, only all-samples figures are drawn. |
| 3 | Blank or NA values in a chosen column | Become a level called **"NA"**, and also a split group if they are in `split_by`. |
| 4 | Filter on `include` | **Not now.** |
| 5 | How many `split_by` columns | **One.** The layout stays `figures/<value>/`. |
| 6 | Continuous colour | **Later**, as a follow-up step. Categorical only in this work. |
| 7 | Publish a merged `sample_metadata.csv` | **Yes.** Allow-list it in compare_outputs. |
| 8 | Several `colour_by` columns | **Yes.** Each figure is drawn once per colour column. |
| 8a | File names with several colours | One colour: today's names. Several: **every** figure gets a suffix `_by_<column>`, e.g. `coverage_bar_by_treatment.png`. |
| 8b | Heatmaps (top-variable, batch-correlation) | **One figure with a stacked strip per colour column**, not one copy per column. |

## Parameters

```yaml
samples_meta: /path/meta.csv   # any columns; must have `sample` matching samples.tsv tc_id
colour_by: [treatment, stock]  # required; string or list
split_by:  plate               # optional; one column
group_by:  [plate, treatment]  # optional; sample order. Default: [split_by, colour_by[0]]
style_by:  null                # optional; default = split_by in the all-samples figures,
                               # replicate within a split (today's behaviour)
colours:                       # optional per-column overrides
  treatment: {"Vir3 only": grey}
level_order:                   # optional fixed level order per column
  treatment: [Vir3 only, Vir3+Beads, 12CA5]
```

- `treatment_colors` stays as a deprecated alias for `colours.treatment`.
- Optional `meta_id_col` parameter, default `sample`.
- `library` (from samples.tsv) can be used for any role.
- **Level order defaults** (matching today): first appearance in the metadata file for colour columns, alphabetical for `split_by`.
- **`replicate`** = position among samples sharing the same `split_by` + `group_by` values. For phipseq1 that is `ip` + `treatment`, as today.

## Design

### 1. One cleaned sample table, built at start-up (main.nf `validateInputs()`)

1. Trim whitespace from headers and values. Treat `""`, `NA` and `NaN` as the level "NA".
2. Check that:
   - the `sample` column exists and its values are unique;
   - every `tc_id` has a metadata row;
   - every chosen column exists;
   - no metadata column clashes with `tc_id` or `sample_prefix`;
   - a metadata `library` column, if present, agrees with samples.tsv;
   - no column is given twice within `colour_by`.
3. Warn when a colour column has more than 20 levels, because tab20 then repeats colours.
4. Build the split groups from `split_by` (replacing the hard-coded `ip`), each with a **safe name**:
   - `/`, quotes and spaces are replaced (`B17 s/n 0.56` would otherwise become a sub-folder);
   - a value called `all` is rejected because it collides with the all-samples group;
   - two values that clean to the same name are an error.
5. Write `workDir/inputs/sample_table_<md5>.csv` holding the samples.tsv columns, every metadata column and `replicate`. Naming it by content keeps `-resume` working, as `treatmentColorsFile()` does now.
6. Write the colour overrides as `workDir/inputs/colours_<md5>.json`, nested by column.

Every bin/ tool reads this single table with `keep_default_na=False`. The tools no longer merge or clean anything, so Groovy and pandas cannot disagree. The table is published as `results/sample_metadata.csv`.

### 2. Python (bin/)

**phipseq_samples.py**
- `add_args`: `--sample-table` and `--plot-config` (the roles, level orders, overrides and groups as JSON), plus `--colour-index` for the per-colour tools. These replace `--samples`, `--samples-meta` and `--treatment-colors`. *(As built; the draft had one argument per role.)*
- `load_samples`: sorts by `group_by` levels, then samples.tsv order. Returns one colour map per colour column, built from all metadata rows so colours stay stable across subsets.
- `figure_groups`: built from `split_by` with the safe names.
- `sample_label`: prefixes the `split_by` value in the all-samples figures.
- `treatment_legend_handles` becomes `colour_legend_handles(samples, column, colors)`, with header "— <column> —".
- New `figure_name(base, colour_col, n_colour_cols)` returns `base.png` when there is one colour column, else `base_by_<col>.png`.

**Figure tools** (summarize.py core-figures, completeness_figures.py, evenness_figure.py, overview_figure.py)
- Each takes `--colour-col` (the one colour column for this task).
- The roughly 30 uses of `srow["treatment"]` / `["ip"]` switch to the role columns.
- File names come from `figure_name()`.
- `pca_scores.csv` is written once per split group: only by the task for the first colour column. It carries `split_by` then all colour columns.

**Heatmaps**
- top_peptides.py heatmap and summarize.py `plot_batch_correlation` draw one figure per split group with one stacked strip per colour column, each with its own legend.
- For phipseq1 (one strip) this must stay pixel-identical to today. Keep today's single-strip geometry when `n == 1`.

**Tables**
- `qc_summary.csv`, `top_abundant_peptides.csv` and the wide-table headers carry `split_by` then each `colour_by` column, where `ip, treatment` sit today.
- With `colour_by: treatment, split_by: ip`, phipseq1 stays byte-identical.

### 3. Nextflow

**modules/local/library_qc.nf**
- `sampleArgs()` passes the table, the colour JSON and the role arguments.
- The `samples`, `samples_meta` and `treatment_colors` inputs collapse into `sample_table` + `plot_config`.
- The per-colour figure processes (CORE_QC_FIGURES, COMPLETENESS, EVENNESS, OVERVIEW) take `each group` + `each colour_col`.
- **Task tags and log names must include both, e.g. `${group}.${colour_col}.log`.** Otherwise two tasks write the same log file, and the publish step hits name clashes.
- TOP_VARIABLE_HEATMAP stays once per group (stacked strips).
- The batch-correlation heatmap lives inside CORE_QC_FIGURES. Either move it into its own once-per-group process, or draw it only in the first-colour task. **Recommendation:** move it into its own process, so each task's outputs are clean.

**main.nf / subworkflows/local/library_qc.nf**
- Pass the table, the colour JSON, the group list and the colour list through.

### 4. Out of scope

- Legacy differential enrichment (scripts/) still needs an `ip`/`treatment` sheet. The docs will say so. It gets fixed with the DE port.
- Continuous colour (decision 6) is a follow-up step:
  - auto-detect numeric columns, or make it opt-in per column;
  - use viridis with a colour bar instead of a legend, and grey for NA;
  - this touches every plot's legend code.
- Filtering on `include` (decision 4).

### 5. Docs

- **docs/usage.md:** sample metadata section, parameters, output layout including the `_by_<col>` names, validation rules.
- **assets/params_template.yaml:** add the new parameters.
- **README:** update to match.
- **Explicit roles** in assets/phipseq1/params.yaml, conf/test.config and tests/pilot/params.yaml: `colour_by: treatment`, `split_by: ip`.

## Steps

1. Add the parameters, the Groovy cleaning and validation, and the sample-table / colour-JSON writers. Check them against phipseq1, pilot and phipseq2 metadata, including error cases (missing column, `all` value, `/` in a split value).
2. Refactor phipseq_samples.py. Switch the tools to the role columns and one colour column per task. Add `figure_name()`.
3. Add stacked strips to the two heatmaps.
4. Rewire the modules and subworkflow: per-colour fan-out, moved batch-correlation process, log names.
5. **Regression:**
   - Run test and phipseq1 with `colour_by: treatment, split_by: ip`.
   - Require 74/74 and 146/146 identical, with only `sample_metadata.csv` allow-listed.
   - Rerun the pilot (CoV + Vir3).
6. **Feature run:**
   - phipseq2 with meta.csv: `colour_by: [treatment, stock]`, `split_by: plate`, `group_by: [plate, treatment]`.
   - Check by eye the `_by_` file names, the stacked strips, the NA group for samples 1–4, and the colours being the same across splits.
7. Update the docs and commit (you push).
8. **Later:** continuous colour.

## Implementation log (2026-12-07)

**Where things live**
- `subworkflows/local/sample_metadata.nf` (`buildSamplePlan`, called from
  `main.nf` `validateInputs()`): reads, cleans and checks the metadata,
  applies the roles, and writes the sample table and plot config.
- `bin/phipseq_samples.py`: reads them. It has no sorting, merging or
  level logic of its own.
- `BATCH_CORRELATION` is now its own process (`summarize.py batch-correlation`).
- `CORE_QC_FIGURES`, `COMPLETENESS_FIGURES`, `EVENNESS_FIGURE` and
  `OVERVIEW_FIGURE` run once per group × colour column.

**Small changes from the design**
- **The plot config holds every decision.** As well as the roles and
  overrides, it carries each role column's level order (computed over all
  metadata rows) and the figure groups. The Python tools never reorder
  anything.
- **Colour columns are passed by index** (`--colour-index`), not by name.
  Column names never reach a shell command line.
- **A small RFC 4180 CSV parser** reads the metadata. Nextflow's
  `splitCsv` splits quoted values on their commas (`"a, b"`), and its
  `quote` mode fails on Excel's doubled quotes.
- **Missing values** are blank, `NA`, `N/A`, `NaN` and `nan`. `NA` is
  light grey and is always listed last unless `level_order` places it.
- **One palette per colour column** (added after review): the first column
  keeps `tab20`; later columns get `Dark2`, `Set1`, `Accent`, `Set2` in
  turn (`tab20b` if a column has more values than that palette holds). The
  choice is made in `sample_metadata.nf` and written into the plot config.
  Single-colour runs are unchanged.
- **Warnings** for a `level_order` or `colours` value that matches nothing
  in the sheet. The metadata is read, and the table and config written,
  as explicit UTF-8.
- **`null`, `false` or an empty value means "not set"** for the role
  params. `--split_by null` on the command line arrives as the string
  `"null"`.

**Validation**
- **Preview runs** (`-preview`) of the error cases all fail with the
  intended messages:
  - no `colour_by`;
  - an unknown column;
  - a split value `all`;
  - two split values giving the same folder;
  - a duplicate id, a reserved column name, or samples with no row.
- **A messy but valid sheet** cleans correctly. It has a BOM, CRLF line
  endings, a quoted comma, trailing spaces in headers and values, and
  blank/`NA`/`N/A` values.
- **phipseq1, tools only.** The bin/ tools were run on the phipseq1
  baseline's count matrix and logs, with the new table and config
  (`colour_by: treatment`, `split_by: ip`). All 45 results files (CSVs and
  figures, including both heatmaps) are byte-identical.
- **Small test, end to end** (`-profile crick,test`, `colour_by: treatment`,
  `split_by: ip`): 74/74 files identical to the baseline, with nothing
  missing or extra.
- **Feature run: phipseq2 with `meta.csv`** (`colour_by: [treatment, stock]`,
  `split_by: plate`, `group_by: [plate, treatment]`). The alignment was
  resumed from the 2026-12-02 run's cache; all 43 QC tasks succeeded.
  - `figures/`, `figures/1/`, `figures/2/` and `figures/NA/` (samples 1–4
    have no plate) each have 23 files: 20 `_by_treatment` / `_by_stock`
    PNGs, one `pca_scores.csv` and the two heatmaps with stacked strips.
  - Checked by eye: the strips and legends, the plate-ordered all-samples
    figures with plate-prefixed labels, and NA last.
- **phipseq1, full run** (`assets/phipseq1/params.yaml`, `colour_by:
  treatment`, `split_by: ip`, no `-resume`): 146/146 files identical to
  the baseline, with nothing missing or extra. The report is the same as
  `tests/results/phipseq1_full.txt`.
- **Pilot, full run** (`tests/pilot/params.yaml`, `colour_by: treatment`,
  `split_by: ip`): the same list of differences as
  `tests/results/pilot_full.txt`, line for line. The reference, every
  sample's `counts.tsv` and `bowtie2.log`, `count_matrix.csv` and the shared
  `qc_summary.csv` columns all still match.
- `results/sample_metadata.csv` is skipped by `compare_outputs.py`, as the
  old pipelines did not write it. It is present in all four runs.
- The two full runs started before the palette commit (`4a39dc0`). The
  small test was run again afterwards on the final code: 74/74 identical.
  The first colour column always gets tab20, so the palette change cannot
  alter single-column runs.
