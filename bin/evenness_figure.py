#!/usr/bin/env python3
"""One figure summarizing library evenness per the plain-language stats
already discussed: for each sample, the P10-P90 "typical range" of
per-peptide read counts, the median, and any near-dropout outliers (<=10
reads) called out explicitly rather than buried in a max/min ratio.
Coloured by one colour_by column and drawn once for all samples
(results/figures/) and once per split_by value (results/figures/<value>/,
see phipseq_samples.py).

Usage (normally run by Nextflow, once per figure group and colour_by column):
  evenness_figure.py --group <all|value> --colour-index <i> --sample-table sample_table.csv \
      --plot-config plot_config.json --metadata combined_metadata.csv --count-matrix count_matrix.csv [options]
Writes under figures/ (group "all") or figures/<value>/, relative to the
current directory; with several colour_by columns the file name gets a
_by_<column> suffix.

Ported from scripts/evenness_summary_figure.py. Changed: the config block (JSON files + run_dir
-> argparse), main(), which draws only --group instead of looping over
every group, and the colour column, which was always treatment.
"""
import argparse  # command-line parsing (replaces the JSON config files)
import sys  # sys.stderr for progress messages
from pathlib import Path  # object-oriented file paths ("/" joins path parts)

import numpy as np  # used for percentiles and building x-position arrays
import pandas as pd  # tables: count matrix and peptide metadata
import matplotlib

# Select the non-interactive "Agg" backend (renders straight to PNG files, no
# window/display needed -- important on HPC nodes). Must happen before pyplot
# is imported, which is why this import order looks unusual.
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # the plotting interface (figures, axes)
# Line2D lets us build "fake" line/marker artists purely to use as legend entries.
from matplotlib.lines import Line2D

# Shared helpers (bin/phipseq_samples.py): which sample subsets to draw, the
# outside-the-axes legend, tick labels, the colour legend, and sample loading.
import phipseq_samples
from phipseq_samples import (color_of, colour_legend_handles, colour_scheme, figure_groups, figure_name,
                             legend_outside, load_samples, number, sample_label, select_group)

# Module-level settings used by the functions below, set by configure() from
# the command line; the placeholders here just document what each one is.
FIG_DIR = Path("figures")  # all-samples figures here; per-split ones in FIG_DIR/<value>/
OUTLIER_THRESHOLD = None  # reads; peptides at or below this are called out individually
XTICK_ROTATION = None  # degrees to rotate x tick labels (90 = vertical)


# parse_args: the command line.
#   In:  argv (None = the real command line).
#   Out: argparse.Namespace.
def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    phipseq_samples.add_args(p)
    p.add_argument("--metadata", required=True, help="combined_metadata.csv from build_reference.py")
    p.add_argument("--count-matrix", default="count_matrix.csv", help="raw count matrix")
    p.add_argument("--group", required=True, help='figure group to draw: "all" or a split_by value')
    phipseq_samples.add_colour_arg(p)
    p.add_argument("--outlier-threshold", type=number, required=True)
    p.add_argument("--xtick-rotation", type=number, required=True)
    return p.parse_args(argv)


# configure: copy the command-line settings into the module-level names above
# (and into the helper modules). `global` rebinds module-level names.
def configure(args):
    global OUTLIER_THRESHOLD, XTICK_ROTATION
    phipseq_samples.configure_from_args(args)
    OUTLIER_THRESHOLD = args.outlier_threshold
    XTICK_ROTATION = args.xtick_rotation

# Near-dropout markers are black so they stay distinct from the level palette.
OUTLIER_COLOR = "black"

# Room below the axes for the rotated "<split value> <tc_id> (N ND, N miss)" tick labels.
TICK_LABEL_HEIGHT_IN = 3.2


# plot_evenness: draw and save one evenness figure for one sample group.
#   In:  mat        -- raw count matrix (rows = peptide ref_ids, columns = sample tc_ids)
#        lib_of_ref -- Series mapping ref_id -> library name ("CoV"/"Vir3")
#        group      -- dict from figure_groups(): samples (DataFrame), fig_dir, title_suffix, name
#        colour     -- colour scheme (phipseq_samples.colour_scheme: column, level -> colour, suffix)
#   Out: nothing returned; writes <group fig_dir>/evenness_summary.png.
#   Per sample (one x position each) it draws the P10-P90 "typical range" bar, the
#   median dot and every near-dropout peptide (1..OUTLIER_THRESHOLD reads) as a marker.
def plot_evenness(mat, lib_of_ref, group, colour):
    samples = group["samples"]  # the sample-sheet rows in this group, already in plotting order
    # One figure + one axes; width grows with the number of samples (1.4 in each + 2 in
    # for margins), height = 5.5 in of plot plus the space reserved for tick labels.
    fig, ax = plt.subplots(figsize=(1.4 * len(samples) + 2, 5.5 + TICK_LABEL_HEIGHT_IN))
    xtick_labels = []  # filled with one label per sample, applied after the loop

    # iterrows() yields (index, row) pairs; enumerate adds i = 0, 1, 2... used as the x position.
    for i, (_, srow) in enumerate(samples.iterrows()):
        tc_id, library = srow["tc_id"], srow["library"]  # sample ID and the library it was grown from
        # "Own-library" peptides: boolean mask picks ref_ids whose library matches this
        # sample's, .index gives those ref_ids, and intersection() keeps only ones that are
        # actually rows of the count matrix (so the row lookup in .loc below cannot raise a KeyError).
        # Peptides from the other library are ignored -- they are not expected in this sample.
        own_refs = lib_of_ref[lib_of_ref == library].index.intersection(mat.index)
        counts = mat.loc[own_refs, tc_id]  # Series: read count of each own-library peptide
        detected = counts[counts > 0]  # boolean mask: peptides seen at least once
        # Dropouts: designed peptides with zero reads. (counts == 0) is a boolean Series;
        # .sum() counts the Trues; int() turns the numpy integer into a plain int.
        n_missing = int((counts == 0).sum())
        # Near-dropouts: detected (>0) but only at a very low count (<= threshold reads).
        outliers = detected[detected <= OUTLIER_THRESHOLD]
        # Only draw if something was detected (percentiles of an empty array would fail).
        if len(detected):
            # 10th, 50th (median) and 90th percentiles of the detected counts in one call.
            # P10-P90 = the range the middle 80% of peptides fall in: a robust evenness
            # measure that, unlike min/max, is not dominated by a few extreme peptides.
            p10, p50, p90 = np.percentile(detected, [10, 50, 90])

            # the tight "typical" band most peptides fall in
            # Drawn as a thick vertical line from (i, p10) to (i, p90) in the sample's colour;
            # "butt" caps make the bar end exactly at P10/P90; alpha = slight transparency.
            ax.plot([i, i], [p10, p90], color=color_of(srow, colour), linewidth=6, solid_capstyle="butt",
                    alpha=0.85)
            # Median as a white circle with a black edge; zorder=5 draws it on top of the bar.
            ax.plot(i, p50, "o", color="white", markeredgecolor="black", markersize=8, zorder=5)

            # near-dropout outliers, called out individually rather than folded into a min/max ratio
            # np.full(n, i) = an array of n copies of i, so every outlier sits at this sample's x;
            # "v" = downward triangle marker, linestyle="" = markers only (no connecting line).
            ax.plot(np.full(len(outliers), i), outliers.values, "v", color=OUTLIER_COLOR, markersize=9,
                    linestyle="", zorder=6)
        # Build the tick-label suffix, e.g. " (3 ND, 12 miss)", from whichever counts are non-zero.
        label_bits = []
        if len(outliers):  # any near-dropouts?
            label_bits.append(f"{len(outliers)} ND")
        if n_missing:  # any peptides with zero reads?
            label_bits.append(f"{n_missing} miss")
        # Join the bits inside brackets; a sample with neither is labelled " (clean)".
        extra = " (" + ", ".join(label_bits) + ")" if label_bits else " (clean)"
        # Kept as a single line: rotated multi-line tick labels lay out very
        # differently from rotated single-line ones (each line becomes its
        # own column) and need much more room than is practical here.
        # sample_label() gives "<split value> <tc_id>" in the all-samples figure, just tc_id per split.
        xtick_labels.append(f"{sample_label(srow, group)}{extra}")

    # Log y-axis: read counts span several orders of magnitude (a few reads to thousands).
    ax.set_yscale("log")
    # Half a slot of padding either side of the first (x=0) and last (x=n-1) sample.
    ax.set_xlim(-0.6, len(samples) - 0.4)
    ax.set_xticks(range(len(samples)))  # one tick per sample at x = 0, 1, 2, ...
    # Replace the numeric ticks with the sample labels, rotated so long labels don't overlap.
    ax.set_xticklabels(xtick_labels, rotation=XTICK_ROTATION, ha="center", fontsize=8)
    ax.set_ylabel("Reads per peptide (log scale)")
    # Two-line title: question + group suffix (e.g. " (IP4)"), then the ND definition.
    ax.set_title("Library evenness: how tightly clustered is representation?" + group["title_suffix"]
                 + f"\n(ND = near-dropout, <={OUTLIER_THRESHOLD} reads)")
    # Legend entries for the plot elements, built from empty Line2D "proxy" artists that are
    # never drawn on the axes -- they only carry the style + label shown in the legend.
    handles = [Line2D([], [], color="gray", linewidth=6, label="typical range (10th-90th percentile)"),
               Line2D([], [], marker="o", linestyle="", color="white", markeredgecolor="black", markersize=8,
                      label="median"),
               Line2D([], [], marker="v", linestyle="", color=OUTLIER_COLOR, markersize=9,
                      label=f"near-dropout (<={OUTLIER_THRESHOLD} reads)")]
    # One legend to the right of the axes (bbox_to_anchor in phipseq_samples.py): the plot-element
    # entries above plus a "— <colour column> —" header and one coloured square per level present.
    legend_outside(ax, handles + colour_legend_handles(samples, colour), fontsize=8)
    # Fixed widths/heights (in inches, converted to figure fractions) are
    # reserved for the outside legend and the rotated tick labels. Not using
    # bbox_inches="tight" here: with this matplotlib version it can blow up
    # the canvas to a pathological size when combined with a log-scaled axis
    # and many plotted markers.
    # subplots_adjust takes fractions of the figure: the axes end 3.2 in from the right edge
    # (legend space) and start TICK_LABEL_HEIGHT_IN in above the bottom (tick label space).
    fig.subplots_adjust(right=1 - 3.2 / fig.get_figwidth(), bottom=TICK_LABEL_HEIGHT_IN / fig.get_figheight())
    out = group["fig_dir"] / figure_name("evenness_summary.png", colour)
    fig.savefig(out, dpi=150)  # write the PNG at 150 dpi
    plt.close(fig)  # free the figure's memory (several groups are drawn in one run)
    # Progress message on stderr so it doesn't mix with any stdout output.
    print(f"Wrote {out}", file=sys.stderr)


# main: load inputs, then draw the figure for the --group sample group.
#   In:  args from parse_args(): the sample table, plot config,
#        combined_metadata.csv and count_matrix.csv.
#   Out: evenness_summary.png in figures/ (group \"all\") or figures/<value>/.
def main(args):
    # Merged, sorted sample table (samples.tsv + metadata + replicate) and the
    # --colour-index colour column's scheme.
    samples = load_samples(args.sample_table)
    colour = colour_scheme(args.colour_index)
    meta = pd.read_csv(args.metadata, dtype=str)  # dtype=str: keep every column as text (IDs stay exact)
    # Series indexed by ref_id whose values are the library name -- a ref_id -> library lookup.
    lib_of_ref = meta.set_index("ref_id")["library"]
    # Raw (unfiltered) peptide x sample count matrix; index_col=0 makes ref_id the row index.
    mat = pd.read_csv(args.count_matrix, index_col=0)

    # figure_groups() returns the "all samples" group plus one group per split value (and creates
    # their output folders); draw one figure per group.
    # Only --group is drawn (Nextflow runs this once per group).
    for group in [select_group(figure_groups(samples, FIG_DIR), args.group)]:
        plot_evenness(mat, lib_of_ref, group, colour)


# Only run main() when executed as a script, not when imported as a module.
if __name__ == "__main__":
    args = parse_args()
    configure(args)
    main(args)
