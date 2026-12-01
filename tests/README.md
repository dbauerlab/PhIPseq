# Equivalence tests

The Nextflow pipeline must reproduce the old script-based pipeline (commit
`ad95395` on `nemo`) exactly. `compare_outputs.py` checks this file by file:

```bash
python tests/compare_outputs.py <baseline_dir> <nextflow_outdir>
```

- `counts.tsv`: same lines after sorting (line order follows `sort`'s locale).
- `cutadapt.log` / `bowtie2.log`: the same statistics. The headers hold
  temp paths and timings, so the files themselves always differ.
- Everything else: byte-identical. On a mismatch it also reports a
  cell-level CSV diff or a pixel-level PNG comparison, to show *how* they
  differ. Any mismatch still counts.

It exits 0 only for zero differences with no file missing on either side.
Run it in the `phipseq` env (it uses pandas/matplotlib for the diff
summaries).

## Datasets

### Full run: PhIP_Seq1 (31 samples)

- **Baseline:** `/nemo/stp/babs/working/bootj/projects/bauerd/tiphaine.cayol/phipseq1`,
  the old pipeline's `run_dir` for this run. It is listed in `protect_dirs`,
  so the pipeline refuses to write there.
- **Run:**
  ```bash
  sbatch run_nextflow.sbatch -profile crick -params-file assets/phipseq1/params.yaml --outdir <dir>
  ```

### Small test (`-profile test`, 7 samples)

All under `/nemo/stp/babs/working/bootj/projects/bauerd/tiphaine.cayol/phipseq_nf_test/`
(not in git):

- **`data/fastq/`:** 7 PhIP_Seq1 samples, so both the lane-merge and the
  single-lane path run.
  - IP4: `PhIP_Seq1_5`, `_9`, `_19`, `_35`; IP5: `_7`, `_11`, `_15`.
  - Each lane is cut to its first reads with
    `zcat <lane file> | head -n <4N> | gzip`:
    - N = 70,000 read pairs per lane for L001–L003;
    - N = 200,000 for `PhIP_Seq1_35`, which is on L006 only.
- **`data/samples.tsv`:** those 7 rows of `assets/phipseq1/samples.tsv`.
- **`old_repo/`:** `git archive` of `nemo` at the commit in
  `OLD_PIPELINE_COMMIT`. Only its `reference/paths.json` (`fastq_dir`,
  `run_dir`) and `reference/samples.tsv` were edited, to point at the test
  data.
- **`baseline/`:** the old pipeline's output on the test data. It was made
  by running, from `old_repo/` with the three tool modules and the
  `phipseq` env loaded:
  1. `run_sample.sh` for the six L001–L003 samples, with `run_params.json`
     `lanes = ["L001","L002","L003"]`;
  2. `run_sample.sh` for `PhIP_Seq1_35`, with `lanes = ["L006"]`;
  3. `summarize.py`, `completeness_figures.py`,
     `evenness_summary_figure.py`, `overview_figure.py` and
     `top_peptides.py`.

  This mirrors how `phipseq1` itself was produced: 29 samples on
  L001–L003, then `PhIP_Seq1_35`/`_36` on L006. The committed
  `run_params.json` says `["L006"]`, which matches only those last two.
  `baseline/reference/` symlinks to `phipseq1/reference/`.
- **Run:**
  ```bash
  nextflow run main.nf -profile crick,test --outdir <dir>
  python tests/compare_outputs.py .../phipseq_nf_test/baseline <dir>
  ```
