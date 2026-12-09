# Equivalence tests

The Nextflow pipeline must reproduce the old script-based pipeline (commit
`ad95395`, tag `run-phipseq1`) exactly. `compare_outputs.py` checks this file by file:

```bash
python tests/compare_outputs.py <baseline_dir> <nextflow_outdir>
```

- `counts.tsv`: same lines after sorting (line order follows `sort`'s locale).
- `cutadapt.log` / `bowtie2.log`: the same statistics. The headers hold
  temp paths and timings, so the files themselves always differ.
- Everything else: byte-identical. On a mismatch it also reports a
  cell-level CSV diff or a pixel-level PNG comparison, to show *how* they
  differ. Any mismatch still counts.
- `results/sample_metadata.csv` is skipped. The old pipeline had no such
  file, so it cannot be compared.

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

All under `/nemo/stp/babs/working/bootj/projects/bauerd/tiphaine.cayol/phipseq_test_data/`
(not in git; `baseline/` is read-only and listed in `protect_dirs`):

- **`data/fastq/`:** 7 PhIP_Seq1 samples, so both the lane-merge and the
  single-lane path run.
  - IP4: `PhIP_Seq1_5`, `_9`, `_19`, `_35`; IP5: `_7`, `_11`, `_15`.
  - Each lane is cut to its first reads with
    `zcat <lane file> | head -n <4N> | gzip`:
    - N = 70,000 read pairs per lane for L001–L003;
    - N = 200,000 for `PhIP_Seq1_35`, which is on L006 only.
- **`data/samples.tsv`:** those 7 rows of `assets/phipseq1/samples.tsv`.
- **`baseline/`:** the old pipeline's output on the test data. It was made
  from `git archive run-phipseq1`, with only its `reference/paths.json`
  (`fastq_dir`, `run_dir`) and `reference/samples.tsv` edited to point at
  the test data. From that copy, with the three tool modules and the
  `phipseq` env loaded, the steps were:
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
  sbatch run_nextflow.sbatch -profile crick,test --outdir <dir>
  python tests/compare_outputs.py .../phipseq_test_data/baseline <dir>
  ```
  About 5 minutes. Run it without `-resume` after changing `bin/`:
  Nextflow does not notice edits there.

### Pilot: CoV library and mixed runs (6 samples)

The only run with CoV samples, and the only one mixing libraries (4 CoV +
2 Vir3, 160–190M read pairs each).

- **Baseline:** `/nemo/stp/babs/working/bootj/projects/bauerd/tiphaine.cayol/phipseq_pilot`,
  made by older scripts (commit `fa03acd`, tag `run-pilot`). Outputs added
  since then (extra QC columns, figure groups, new tables) show up as
  differences, so it is not a zero-difference test. What must match is
  the reference, every sample's `counts.tsv` and `bowtie2.log`,
  `count_matrix.csv`, and the `qc_summary.csv` columns both have.
- **Inputs:** `tests/pilot/`. `samples_meta.csv` is made up so the run
  has one mixed figure group (`all`) and two single-library ones.
- **Run** (about 5 hours):
  ```bash
  sbatch run_nextflow.sbatch -profile crick -params-file tests/pilot/params.yaml --outdir <dir>
  python tests/compare_outputs.py .../phipseq_pilot <dir>
  ```

## Results

Reports from `compare_outputs.py` are in `results/`. The run folders
themselves were deleted after recording.

| Test | Date | Result | Report |
|---|---|---|---|
| PhIP_Seq1 full run (31 samples, Vir3) | 2026-10-29 | 146/146 files identical | `results/phipseq1_full.txt` |
| Legacy differential enrichment on the Nextflow output | 2026-12-01 | 48/48 files byte-identical (checked with `cmp`) | — |
| Small test, `-profile test` | 2026-12-01 | 74/74 files identical | `results/small_test.txt` |
| Pilot full run (4 CoV + 2 Vir3) | 2026-12-01 | every required file identical; the rest differ as expected | `results/pilot_full.txt` |
| Small test after the metadata-roles change (`colour_by: treatment`, `split_by: ip`) | 2026-12-07 | 74/74 files identical | — |
| PhIP_Seq1 full run after the metadata-roles change | 2026-12-07 | 146/146 files identical | `results/phipseq1_full.txt` (unchanged) |
| Pilot full run after the metadata-roles change | 2026-12-07 | same differences as the 2026-12-01 report, line for line | `results/pilot_full.txt` (unchanged) |
| Small test after the palette change (commit `4a39dc0`) | 2026-12-07 | 74/74 files identical | `results/small_test.txt` (unchanged) |

The PhIP_Seq1 report was regenerated on 2026-12-01 from the last full
Nextflow run (after the M7 clean-up). Since then, the Python code has
changed only for mixed-library runs, which PhIP_Seq1 is not. Every change
was checked with the small test.
