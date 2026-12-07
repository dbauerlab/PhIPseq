# PhIP_Seq1 run

Inputs and notes for the PhIP_Seq1 sequencing run (PM26049). This was the
first run through the Nextflow pipeline, and its validation dataset.

| File | |
|---|---|
| `samples.tsv` | sample sheet: `tc_id`, `library`, `sample_prefix` |
| `samples_meta.csv` | sample metadata: `sample`, `ip`, `treatment` |
| `params.yaml` | the run's params file (FASTQ folder, sheets, figure roles `colour_by: treatment` and `split_by: ip`, protected baseline) |

## Running it

```bash
export PHIPSEQ_REPO_DIR=/path/to/PhIPseq
cd /path/to/run_folder
sbatch $PHIPSEQ_REPO_DIR/run_nextflow.sbatch -profile crick \
  -params-file $PHIPSEQ_REPO_DIR/assets/phipseq1/params.yaml --outdir /path/to/outdir
```

Then, for differential enrichment (see
[docs/differential_enrichment.md](../../docs/differential_enrichment.md)):

```bash
sbatch --output=/path/to/outdir/logs/%x-%j.out \
  $PHIPSEQ_REPO_DIR/scripts/differential.sbatch /path/to/outdir \
  $PHIPSEQ_REPO_DIR/assets/phipseq1/samples.tsv $PHIPSEQ_REPO_DIR/assets/phipseq1/samples_meta.csv
```

## Samples

- **31 samples** (`PhIP_Seq1_5` … `PhIP_Seq1_36`), all on the **Vir3**
  library.
- **Lanes differ between samples.** 29 samples were sequenced on lanes
  L001–L003. `PhIP_Seq1_35`/`_36` are on L006 only. The pipeline finds and
  merges each sample's lanes itself.
- **Two IP experiments:** **IP4** (13 samples, 7 treatments) and **IP5**
  (18 samples, 9 treatments), each with 2 replicates per treatment.
- **Controls:** each IP includes a `Vir3 only` input-library sample and a
  `Phage & beads` mock IP. The mock IP is the reference for differential
  enrichment.
- **One missing sample:** `PhIP_Seq1_18` (IP4, `Serum 2%`) has a row in
  `samples_meta.csv` but no FASTQ, so it is left out of `samples.tsv`.
  IP4 `Serum 2%` therefore has only one replicate.

## Baseline

The old script pipeline's output for this run is in the project folder
`phipseq1/` (previously `phipseq_lib2/`). `params.yaml` lists it in
`protect_dirs`, so the pipeline refuses to write there. The Nextflow output
matches it byte for byte: 146/146 pipeline files and 48/48 differential
enrichment files (`nextflow_plan.md`, implementation log).

## Differential enrichment results

Against the `Phage & beads` mock IP (`results/differential_vs_beads/`):

- **Bead binders drop out** compared with the earlier comparison against
  the `Vir3 only` input library (kept in `phipseq1/results/differential/`).
  IP5 monoclonal-antibody hits fall from 36–53 per contrast to 12–16.
- **The recurring herpes signal was mostly bead binding.**
  - Before the switch, 17 peptides were enriched in 5 or more contrasts,
    9 of them herpes. Now 3 are, 1 of them herpes.
  - Herpes peptides now make up 18–21% of hits, the same as their share
    of the library (18%).
- **The positive control holds.** IP4 `12CA5 2ug` is an antibody against
  the influenza HA tag (the 12CA5 epitope is HA residues 98–106). 13 of its
  top 15 hits are influenza A H3N2 hemagglutinin peptides (175 HA peptides
  enriched in total).
- **Input vs mock (QC contrast).** In IP5 it gives 0 enriched and 25
  depleted peptides, so the IP5 mock is almost identical to the input
  library. In IP4 it gives 1,265 enriched and 6,451 depleted, which is
  sampling noise from IP4's sparse samples.
- **IP4 is exploratory.**
  - Its background is sparsely sampled: the beads samples detect only
    36–44% of the library, against 85–99% in IP5.
  - Most IP4 enriched calls are reference-absent (0 reads in both mock
    replicates): 2,870 of 4,189 in `12CA5 2ug`, and 58–69% across the IP4
    contrasts (except `Serum 2%`, which has none). In IP5, at most 7 hits
    per contrast are reference-absent.
  - **All six IP4 contrasts fail the calibration check (0.21–0.43)**,
    worse than against the input library (0.22–0.28). Their p-values are
    anti-conservative and their hit counts are upper bounds. This matches
    IP4's poor replicate correlation.
  - IP4 `Serum 2%` has one replicate. Against beads it gives 187 enriched
    peptides at 0.43 calibration, so treat them as unreliable.
- IP5 contrasts sit at 0.012–0.033, i.e. well calibrated.
- **Size factors.** Only 47 peptides are non-zero in all 13 IP4 samples,
  against 1,198–3,925 within a single 4-sample contrast, so the case for
  `poscounts` over median-of-ratios is weaker than it first appears.
