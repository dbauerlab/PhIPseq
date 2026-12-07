# Differential enrichment (legacy step)

Differential enrichment has not been ported to Nextflow yet. It runs as a
separate SLURM job, `scripts/differential_enrichment.py`, on a finished
pipeline output folder. It tests which peptides are enriched in each IP
treatment over the **`Phage & beads` mock IP**, separately within each IP.

It needs these files, kept from the old pipeline for this purpose only:

- `scripts/differential_enrichment.py` and `scripts/differential.sbatch`;
- the three modules it imports: `scripts/sample_groups.py`,
  `count_filters.py` and `top_peptides.py`;
- `reference/filter_params.json`, `figure_params.json` and
  `de_params.json` (its settings).

## Running it

```bash
export PHIPSEQ_REPO_DIR=/path/to/PhIPseq
sbatch --output=<outdir>/logs/%x-%j.out \
  $PHIPSEQ_REPO_DIR/scripts/differential.sbatch <outdir> <samples.tsv> <samples_meta.csv>
```

- `<outdir>` is the pipeline's `--outdir`. The step reads
  `results/count_matrix.csv` and `reference/combined_metadata.csv` from it.
- The two sample sheets are the ones the pipeline ran with. This step
  still expects the original metadata layout: `sample`, `ip` and
  `treatment` columns (one IP experiment per `ip`, with `Phage & beads`
  mock-IP samples). The pipeline itself takes any columns (see
  [usage.md](usage.md#1-sample-sheets)), so a metadata sheet with other
  columns needs those three added for this step.
- Results go to `<outdir>/results/differential_vs_beads/`. The folder name
  is `output_dir` in `reference/de_params.json`.
- The job takes 8 CPUs, 32 GB and up to 4 h. It runs in the shared
  `phipseq` conda env; set `PHIPSEQ_CONDA_ENV` to use another.
- **The design must have a mock IP.** Every IP needs samples whose
  `treatment` is exactly `reference_treatment` in `de_params.json`
  (`Phage & beads`). IPs without one are skipped.

> **Keep settings in sync by hand.** The low-count filter thresholds and
> figure settings used here come from `reference/filter_params.json` and
> `figure_params.json`. The Nextflow pipeline's copies of the same
> settings are params in `nextflow.config`. If you change one, change the
> other, until this step is ported.

On the PhIP_Seq1 Nextflow output it reproduces the old pipeline's results
exactly (48/48 files; see `nextflow_plan.md`). The results for that run are
summarised in [assets/phipseq1/README.md](../assets/phipseq1/README.md).

## Method

Settings live in `reference/de_params.json`.

- **Why the mock IP is the comparator.** The mock IP goes through every
  step except the antibody, so comparing against it removes phage that bind
  the beads or plastic. This is the standard PhIP-seq design.
  - To compare against the input library instead, set
    `reference_treatment: "Vir3 only"`, `mock_treatment: "Phage & beads"`
    and a different `output_dir`.
- **Model.** There is one PyDESeq2 negative-binomial GLM fit per contrast:
  each non-reference treatment against `reference_treatment` within that
  IP.
  - This includes the input library (`Vir3 only`) against the mock, kept
    as a QC contrast: few hits means the mock is close to the input.
  - The input is raw integer counts of own-library peptides; DESeq2 models
    counts, not CPM.
  - The test is a two-sided Wald test of LFC = 0, with Benjamini–Hochberg
    `padj` and DESeq2 independent filtering.
  - Each contrast applies the low-count filter (≥ 10 reads in ≥ 2
    samples) to only its treatment and reference samples. Peptides failing
    it are kept in the output with `filtered=True` and NA statistics.
- **Calls.** **Enriched** means `padj < alpha` (0.05) and
  `log2FoldChange > lfc_threshold` (1). **Depleted** means `padj < alpha`
  and `log2FoldChange < -lfc_threshold`. The LFC cutoff is applied *after*
  testing against 0, so FDR is controlled for "LFC ≠ 0", not for
  "|LFC| > 1".
- **Why per contrast, not per IP.** Fitting all of an IP's samples in one
  model shares dispersion across more samples, but:
  - it also admits peptides absent from both reference samples, which pass
    the per-IP filter on other treatments;
  - on PhIP_Seq1, some of those hit PyDESeq2's optimiser bound,
    ±30/ln 2 = ±43.28 log2. This broke apeGLM shrinkage and pushed noise
    at 2–8 CPM to `padj ~1e-17`.
  - Fitting per contrast removes the bound-hitting estimates.
- **Peptides absent from the reference are tested, then flagged.**
  - A peptide with zero reads in both reference replicates is still tested
    whenever the treatment replicates pass the filter. Its true fold change
    is infinite, so the reported LFC is only a lower bound.
  - These peptides are deliberately **not** pre-filtered out:
    - The strongest real hits are often absent from the background. In
      PhIP_Seq1, the 12CA5 HA peptide `Vir3|81117` has 0 reads in both
      input samples and 0 in one beads sample, against ~130,000 in each
      12CA5 sample.
    - A filter requiring presence in *both* groups uses the group labels,
      which breaks the independence that keeps DESeq2's p-values valid
      (Bourgon et al. 2010). The current filter is label-blind.
  - A sparsely sampled background (low library coverage in the mock IP)
    makes this kind of hit common, so check `n_enriched_reference_absent`.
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
  peptides counted in every sample, which is rare in sparse PhIP-seq data;
  `poscounts` is a safe choice either way.
- **LFC shrinkage is off** (`shrink_lfc: false`). PyDESeq2's apeGLM was
  unstable on PhIP_Seq1: for some peptides the shrunken value collapsed to
  ~0.3 while the raw LFC was 13–14. Raw `log2FoldChange` is reported and
  plotted.
- **Cook's-distance outlier filtering** cannot run with 2 replicates (it
  needs ≥ 3).
- **Calibration check.** Under the null, `frac_p_below_alpha` (the
  fraction of raw p < alpha) should be near `alpha`. Contrasts above
  `CALIBRATION_WARN_FRAC` (0.10) get `calibration_flag = True` in
  `enrichment_summary.csv`, a red volcano title, and a warning in the job
  log. Their p-values are anti-conservative and their hit counts are upper
  bounds. A treatment with one replicate is flagged (n = 1) in the volcano.
- **Positive controls.** Include one where possible. In PhIP_Seq1, the
  12CA5 anti-HA antibody's top hits are influenza A hemagglutinin peptides,
  which checks that normalisation and the contrast setup are right.
- IPs with no reference-treatment samples are skipped. A run whose samples
  span more than one library exits with an error.

## Outputs

Under `<outdir>/results/<output_dir>/` (currently `differential_vs_beads/`):

- `differential_results.csv`: every peptide × contrast. Columns: `ip`,
  `treatment`, `reference`, `n_treatment`/`n_reference`, `baseMean`,
  `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`,
  `mean_cpm_treatment`/`_reference`, `mean_norm_treatment`/`_reference`
  (DESeq2-normalised), `filtered`, `enriched`, `depleted`, the flags
  `reference_absent`, `low_count_hit` (and `mock_enriched` when enabled),
  `ref_id`, `peptide_label`, plus annotation. The `*_shrunk` columns appear
  when `shrink_lfc` is on.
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

## Known issues

- **An IP whose only treatment is the reference crashes the script**
  (`pd.concat([])`).
- **Stale figures can remain after a rerun.** If an IP has no enriched
  peptides, its heatmap and organism plots are skipped, so files from an
  earlier run stay in place.
