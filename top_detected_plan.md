# Plan: per-treatment "top detected peptides" heatmap

For each treatment, a heatmap of the 25 peptides with the highest median CPM
over that treatment's replicates, with the control samples shown alongside.
Drawn for all samples and for each split_by group, as the other figures are.

## Decisions (agreed 2026-12-09)

1. **Control:** whatever level(s) `top_detected_control` names. In practice
   this is the beads-only mock: `Phage & beads` in phipseq1, `Vir3+Beads` in
   phipseq2. When unset, the step is off.
2. **Plots:** one per non-control treatment level, `Vir3 only` included.
   Samples with `include=N` are left out of everything, treatment and control
   alike. The pipeline has no general include filter, so this is a
   step-specific sample filter param (below).
3. **Measure:** CPM.
   - Rank by median CPM over the treatment's replicates.
   - Colour cells by log10(CPM + 1), like the top-variable heatmap.
   - Each CPM is computed against the sample's full own-library raw total
     (`cpm_matrix()`). The CSV also carries read-pair counts.
4. **Groups:** every figure group: `all`, plus one per split_by value.
   Controls are taken from the same group.

## Data notes

- Sample filter in phipseq2/meta.csv: the `include=N` rows are the
  non-IP inputs (PhIP_Seq2_1–4: `Vir3 18.02`, `Vir3 15.04`,
  `Vir3 in SM plate 1/2`, plate `NA`).
  - With them removed, the `NA` plate group is empty, so it gets no plots.
  - `Vir3 only` has `include=Y` there, so it gets a plot.
- phipseq1 has no `include` column, so the filter param stays unset for
  that run.

## Parameters (nextflow.config, figures section)

| param | default | meaning |
|---|---|---|
| `top_detected_control` | `null` | Level(s) of the treatment column that form the control. A string or a list. Unset = step off. |
| `top_detected_by` | first `colour_by` | The treatment column. Must be one of the `colour_by` columns, so its level order and colours already exist. |
| `top_detected_exclude_samples` | `[:]` | Samples to leave out, as `{column: [values]}`, e.g. `{include: [N]}`. A sample is dropped if any listed column has a listed value. |
| `top_detected_n_peptides` | `25` | Rows per heatmap. |

Example for phipseq2:

```yaml
top_detected_control: Vir3+Beads
top_detected_exclude_samples: {include: [N]}
```

## Design

### 1. Groovy: `subworkflows/local/sample_metadata.nf` (`buildSamplePlan`)

All the logic sits here; Python only reads the result. This follows the rule
the module already has.

**Validation**
- `top_detected_by` must be a `colour_by` column.
- `top_detected_control` levels must exist in it, and must not be `NA`.
- Each `top_detected_exclude_samples` column must be in samples_meta or
  samples.tsv. A listed value that is absent → `log.warn`, like `level_order`.
- Check values after `cleanValue()`, so trimming and blanks match the table.
- At least one control sample must remain after the filter → else an error.

**plot_config entry**

Add a `top_detected` entry only when the step is on. When it is off,
plot_config and its md5 file name are unchanged.

```json
"top_detected": {
  "column": "treatment",
  "control": ["Vir3+Beads"],
  "samples": ["PhIP_Seq2_5", ...],
  "treatments": [{"value": "Vir3 only", "name": "Vir3_only"}, ...]
}
```

- `samples` is the tc_ids kept after the exclude filter. Python then needs no
  filter logic.
- `treatments` is the column's level order, keeping only levels that still
  have samples after the filter. It drops the control levels and `NA`.
- `name` comes from `safeName()`. Add a collision check: two levels that give
  the same file name → error, as for the split folders.

### 2. Python: `bin/top_peptides.py`, new `detected` subcommand

```
top_peptides.py detected --group <g> --top-detected-n-peptides 25 <usual args>
```

The usual args are sample-table, plot-config, metadata and legend anchor. The
input is the raw `count_matrix.csv`.

For the figure group (`select_group(figure_groups(...))`), keep only the
samples in `top_detected.samples`. Then, for each treatment in config order:

1. Take the treatment samples and the control samples from this group.
2. Skip the treatment, with a stderr message, if:
   - it has no samples in the group;
   - the group has no control samples left.
3. Work one library at a time. Treatment and control samples are matched
   by library, and `cpm_matrix()` takes one library.
   - If a treatment spans two libraries (pilot only), draw one plot per
     library, adding `_<library>` to the file name.
   - A library with no control samples gets a skip message.
4. Compute CPM with `cpm_matrix(mat_raw, mat_raw, lib_of_ref, samples)` over
   the treatment and control samples.
5. Rank own-library peptides by median CPM over the treatment replicates.
   - Highest first; break ties by `ref_id`.
   - Keep the top N.
   - No low-count filter: the top 25 are well above it.
6. Build the matrix: log10(CPM + 1) for the top-N rows ×
   [treatment replicates | control replicates], each block in plotting order.
7. Draw it with `draw_peptide_heatmap()` on a pseudo-group dict (`samples` =
   those rows, `name` = the group).
   - Add two kwargs whose defaults keep the existing heatmap identical:
     - `cluster_rows=True`: pass `False` so rows stay in rank order;
     - `split_at=None`: a vertical line between the treatment and control
       blocks.
   - The colour strips (control columns get the control's colour) and the
     legend come for free.
   - Title: `Top 25 detected peptides: <treatment> vs <control><title_suffix>`
   - Subtitle: `ranked by median CPM over n replicates; rows in rank order`.
8. Write `<group fig_dir>/top_detected/top_detected_<name>.png`.

**Table.** Also write `<group fig_dir>/top_detected/top_detected_peptides.csv`
in long format, with these columns:
- treatment, library, rank, ref_id, peptide_label;
- median_cpm_treatment, median_cpm_control;
- per-sample read-pair count and CPM;
- annotation.

It checks the plots, and it is where the raw counts live.

### 3. Nextflow

- **`modules/local/library_qc.nf`:** new process `TOP_DETECTED_HEATMAPS`,
  modelled on `TOP_VARIABLE_HEATMAP`.
  - Inputs: `each group`, plus matrix, metadata, sample_table, plot_config.
  - Output: `figures/**`, `optional: true`, so empty groups are allowed.
  - Log: `${group}.log`.
  - publishDir: `results/` and `logs/top_detected_heatmaps/`.
  - One task per group draws all of its treatments.
- **`subworkflows/local/library_qc.nf`:** call it only when
  `params.top_detected_control` is set.
- **`main.nf`:** one log line next to the `figures:` summary. It gives the
  column, the control, the number of treatments and the number of excluded
  samples.

### 4. Tests

- **`tests/compare_outputs.py`:** no change, since the step is off in the
  baseline runs.
- **Acceptance:**
  1. **Step off:** small test 74/74 and full phipseq1 146/146 identical.
     This confirms plot_config and the top-variable heatmap are unchanged.
  2. **Small test** with `--top_detected_control 'Phage & beads'`:
     - one control per IP (_9, _11), single replicates;
     - `Vir3 only` is in both IPs, `12CA5` and `Serum 0.125%` only in IP4,
       and `IVIG` only in IP5, so the per-group skip paths get exercised.
  3. **phipseq2 feature run** with `top_detected_control: Vir3+Beads` and
     `top_detected_exclude_samples: {include: [N]}`:
     - 4 replicates per treatment per plate;
     - `Vir3 only` plotted;
     - PhIP_Seq2_1–4 absent;
     - the `NA` plate group draws nothing and does not fail.
  4. **Optional, the pilot (CoV+Vir3):** checks the per-library handling.

### 5. Docs and configs

- **`docs/methods.md`:** the top_peptides.py section — ranking by median CPM,
  the control, the sample filter and the skip rules.
- **`docs/usage.md`:** the four params, and `figures/[<split>/]top_detected/`
  in the output tree.
- **`assets/params_template.yaml`:** commented example.
- **phipseq2/params.yaml (user's file):** the user adds the two lines.
- **`assets/phipseq1/params.yaml`, `conf/test.config`:** leave them as they
  are, so the baselines stay identical. Use command-line params for the
  feature tests.
- **Release:** README outputs list; version 1.1.0 at merge.

## Steps

1. **Groovy:** params, validation and the plot_config entry. Check that a
   step-off run gives an identical plot_config.
2. **Python:** `top_peptides.py detected`, plus the `cluster_rows` and
   `split_at` kwargs.
3. **Nextflow:** the process, the wiring and the log line.
4. **Testing:** acceptance tests 1–3.
5. **Wrap-up:** docs. Branch `top-detected-heatmap` → PR; the user merges.

## Implementation log (2026-12-09)

Implemented on branch `top-detected-heatmap` as planned.

Tests (runs in /nemo/stp/babs/scratch/bootj/phipseq_top_detected/):
- Step off, small test (fresh run): `compare_outputs.py` 74/74 identical,
  zero differences.
- Step off, full phipseq1: `top_peptides.py heatmap` (the only existing
  output the Python change touches) redrawn for all/IP4/IP5 from the
  phipseq1 count matrix: byte-identical to the baseline PNGs.
- Step on, small test (`--top_detected_control 'Phage & beads'`): 74/74
  existing files identical; 12 new files. IP-specific treatments are skipped
  in the other IP with a log line; `Serum 0.125%` -> `top_detected_Serum_0.125.png`.
- Step on, phipseq2 (`Vir3+Beads`, `{include: [N]}`): 5 treatments
  (incl. Vir3 only) in all, plate 1 and plate 2; 4 samples excluded; the NA
  plate group logs "no Vir3+Beads samples" and draws nothing.
- Start-up validation: unknown control value, `top_detected_by` not a
  colour_by column, unknown exclude column, and every control sample
  excluded all fail with a clear message before any job is submitted.

### Change: rank by median (2026-12-09)

Ranking by the mean let one replicate with very high counts take most of the
top 25 (phipseq2 12CA5, all samples: PhIP_Seq2_26). Switched to the median
CPM over the treatment's replicates; the CSV's summary columns are now
`median_cpm_treatment` / `median_cpm_control`. Retested:
- small test, fresh run with `Phage & beads`: 74/74 existing files
  identical, 12 new files, same skip messages;
- phipseq2: `top_peptides.py detected` rerun for all/1/2/NA with that run's
  plot config (Nextflow does not hash bin/ scripts, so -resume would have
  reused the old heatmaps). The 12CA5 top 25 is now mostly influenza
  hemagglutinin, consistent across replicates (12CA5 is the anti-HA tag
  antibody).
