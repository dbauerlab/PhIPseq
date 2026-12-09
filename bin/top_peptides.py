#!/usr/bin/env python3
"""Peptide-level views of the count matrix:
  1. top_variable_heatmap.png -- the N most variable peptides (by variance
     of log10(CPM + 1) across the group's samples), rows clustered,
     columns in plotting order (group_by) under one colour strip per
     colour_by column. Drawn once for all samples (results/figures/) and
     once per split_by value (results/figures/<value>/, see
     phipseq_samples.py), each group picking its own top N.
  2. results/top_abundant_peptides.csv -- the N most abundant peptides in
     each sample (long format: one row per sample x rank), with read-pair
     count, CPM, fraction of the sample's reads and peptide annotation;
     results/top_abundant_peptides_wide.csv -- the same as a rank x sample
     grid of short peptide labels, for scanning by eye. Both carry the
     split_by and colour_by values (columns / header) of each sample.
  3. top_detected/top_detected_<treatment>.png -- optional (on when the
     pipeline's top_detected_control is set): for each treatment, the N
     peptides with the highest median CPM over its replicates, rows in rank
     order, its samples next to the control samples of the same figure
     group and library. top_detected/top_detected_peptides.csv holds the
     values behind them (one row per peptide x sample). Drawn per figure
     group, like the top-variable heatmap.

The heatmap applies the matrix filter within each group, on that group's
samples only (phipseq_filters.passes_filter); the tables use the
all-sample filtered matrix (count_matrix_filtered.csv). Counts are CPM-normalised first -- per sample, against
its full own-library read total from the raw matrix, so CPM means the same
as before filtering -- since sequencing depth differs several-fold between
samples.

Usage (normally run by Nextflow):
  top_peptides.py heatmap --group <all|value> [options]   # one figure group's heatmap
  top_peptides.py tables [options]                     # the two top-abundant tables
  top_peptides.py detected --group <all|value> [options]  # one group's top-detected heatmaps
Outputs are written relative to the current directory: figures/ (group
"all") or figures/<value>/ for the heatmap, the working directory for the
tables.

Ported from scripts/top_peptides.py (which differential_enrichment.py still
imports). Changed: the config block (JSON files + run_dir -> argparse),
main(), split into one function per subcommand, and the fixed ip/treatment
columns, replaced by the configurable figure roles (phipseq_samples.py).
"""
# --- Imports -----------------------------------------------------------------
import argparse  # command-line parsing (replaces the JSON config files)
import sys  # sys.exit for fatal errors, sys.stderr for progress messages
from pathlib import Path  # object-oriented file paths ("/" joins path parts)

import numpy as np  # vectorised maths (log10, arrays for the colour strip)
import pandas as pd  # DataFrames: count matrices, metadata, output tables
import matplotlib

# Select the non-interactive "Agg" backend BEFORE importing pyplot so figures
# render straight to PNG without a display (e.g. on a cluster node).
matplotlib.use("Agg")
import matplotlib.colors as mcolors  # colour-name/tuple -> RGBA conversion
import matplotlib.pyplot as plt  # the plotting interface (figures, axes)
from matplotlib.lines import Line2D  # blank legend entries that pad the colour blocks
# make_axes_locatable lets us attach extra thin axes (colour strip, colorbar)
# to the sides of the heatmap axes, sized in inches and aligned to it.
from mpl_toolkits.axes_grid1 import make_axes_locatable
# Hierarchical clustering: linkage() builds the cluster tree; leaves_list()
# returns the row order of the tree's leaves (similar rows end up adjacent).
from scipy.cluster.hierarchy import leaves_list, linkage

# passes_filter(counts) -> boolean per peptide: >= matrix_filter_min_count reads
# in >= matrix_filter_min_samples of the given samples (set by configure()).
# GROUP_FILTER_DESCRIPTION, the human-readable form used in the title, is only
# set once configure() runs, so it is copied from the module there.
import phipseq_filters
from phipseq_filters import passes_filter
# Shared sample-table loading, figure grouping (all samples / per split value) and
# label/legend helpers, so every figure tool looks the same.
import phipseq_samples
from phipseq_samples import (color_of, colour_legend_handles, colour_schemes, figure_groups, load_samples,
                             number, sample_label, select_group, table_columns)

# Module-level settings used by the functions below, set by configure() from
# the command line; the placeholders here just document what each one is.
FIG_DIR = Path("figures")  # all-samples heatmap here; per-split ones in FIG_DIR/<value>/
N_TOP_VARIABLE = None  # heatmap rows per group
N_TOP_ABUNDANT = None  # table rows per sample
N_TOP_DETECTED = None  # top-detected heatmap rows per treatment
HEATMAP_TICK_FONTSIZE = None  # base size; x labels use 75% of it
GROUP_FILTER_DESCRIPTION = None  # copied from phipseq_filters by configure()


# parse_args: the command line, one subparser per subcommand.
#   In:  argv (None = the real command line).
#   Out: argparse.Namespace; args.command is the subcommand name.
def parse_args(argv=None):
    p = argparse.ArgumentParser(description="Top-variable heatmaps and top-abundant peptide tables.")
    sub = p.add_subparsers(dest="command", required=True)
    ph = sub.add_parser("heatmap", help="top_variable_heatmap.png for one figure group")
    pt = sub.add_parser("tables", help="top_abundant_peptides.csv and top_abundant_peptides_wide.csv")
    pd_ = sub.add_parser("detected", help="top_detected/ heatmaps (one per treatment) for one figure group")
    for sp in (ph, pt):
        phipseq_samples.add_args(sp)
        phipseq_filters.add_args(sp)
    # `detected` applies no low-count filter, so it takes no filter options.
    phipseq_samples.add_args(pd_)
    for sp in (ph, pt, pd_):
        sp.add_argument("--metadata", required=True, help="combined_metadata.csv from build_reference.py")
        sp.add_argument("--count-matrix", default="count_matrix.csv", help="raw count matrix")
    for sp in (ph, pd_):
        sp.add_argument("--group", required=True, help='figure group to draw: "all" or a split_by value')
        sp.add_argument("--heatmap-tick-fontsize", type=number, required=True)
    ph.add_argument("--heatmap-n-top-variable-peptides", type=int, required=True)
    pt.add_argument("--count-matrix-filtered", default="count_matrix_filtered.csv")
    pt.add_argument("--top-abundant-n-peptides", type=int, required=True)
    pd_.add_argument("--top-detected-n-peptides", type=int, required=True)
    return p.parse_args(argv)


# configure: copy the command-line settings into the module-level names above
# (and into the helper modules). `global` rebinds module-level names.
def configure(args):
    global N_TOP_VARIABLE, N_TOP_ABUNDANT, N_TOP_DETECTED, HEATMAP_TICK_FONTSIZE, GROUP_FILTER_DESCRIPTION
    phipseq_samples.configure_from_args(args)
    if args.command == "detected":
        N_TOP_DETECTED = args.top_detected_n_peptides
        HEATMAP_TICK_FONTSIZE = args.heatmap_tick_fontsize
        return
    phipseq_filters.configure_from_args(args)
    GROUP_FILTER_DESCRIPTION = phipseq_filters.GROUP_FILTER_DESCRIPTION
    if args.command == "heatmap":
        N_TOP_VARIABLE = args.heatmap_n_top_variable_peptides
        HEATMAP_TICK_FONTSIZE = args.heatmap_tick_fontsize
    else:
        N_TOP_ABUNDANT = args.top_abundant_n_peptides


# Heatmap geometry: figure size is derived from the number of rows/columns so
# that each cell gets a fixed physical size and labels stay readable.
ROW_LABEL_FONTSIZE = 7  # font size of the peptide labels on the y axis
ROW_HEIGHT_IN = 0.14  # per peptide row: keeps ROW_LABEL_FONTSIZE labels from overlapping
COL_WIDTH_IN = 0.35  # inches per sample column


# ---------------------------------------------------------------------------
# short_name(text, max_len, strip_parens=True) -> str
#   In:  an annotation string (organism/protein name; may be NaN), max length.
#   Out: a tidied, length-capped label ("unknown" if missing).
#   Used by peptide_label() here. (scripts/top_peptides.py, a copy, is
#   imported by differential_enrichment.py.)
# ---------------------------------------------------------------------------
def short_name(text, max_len, strip_parens=True):
    """Annotation trimmed for an axis label: underscores -> spaces, then
    truncate. strip_parens drops parenthesised synonyms / EC numbers --
    turn it off where they are the only thing distinguishing two entries
    (e.g. virus strains sharing a species name)."""
    # Missing pandas values arrive as float NaN (not str), and "" is falsy.
    if not isinstance(text, str) or not text:
        return "unknown"
    text = text.replace("_", " ")  # underscores -> spaces for readability
    if strip_parens:
        # Keep only the part before the first " (" e.g. "Spike (S protein)" -> "Spike".
        text = text.split(" (")[0]
    text = text.strip()  # trim leading/trailing whitespace
    # If too long, cut to max_len - 1 characters and add an ellipsis (total max_len).
    return text if len(text) <= max_len else text[:max_len - 1] + "…"


# ---------------------------------------------------------------------------
# peptide_label(ann) -> str like "source_id | organism | protein start-end"
#   In:  one peptide's annotation row (a Series from combined_metadata.csv).
#   Used for heatmap row labels and table columns here.
# ---------------------------------------------------------------------------
def peptide_label(ann):
    """Short one-line peptide label, shared by the heatmap rows and the tables."""
    # Organism capped at 32 chars, protein name at 24; start/end are the
    # peptide's position within the protein.
    return (f"{ann['source_id']} | {short_name(ann['organism'], 32)} | "
            f"{short_name(ann['protein_name'], 24)} {ann['start']}-{ann['end']}")


# peptide_labels(meta, ref_ids) -> list of labels, one per ref_id, in order.
# meta must be indexed by ref_id. Called by draw_peptide_heatmap().
def peptide_labels(meta, ref_ids):
    return [peptide_label(meta.loc[ref_id]) for ref_id in ref_ids]  # meta.loc[id] = one row


# ---------------------------------------------------------------------------
# cpm_matrix(mat_filtered, mat_raw, lib_of_ref, samples) -> DataFrame
#   In:  mat_filtered = the counts to normalise (raw or filtered matrix);
#        mat_raw = raw matrix used for each sample's library size (denominator);
#        lib_of_ref = ref_id -> library Series; samples = sample-sheet rows.
#   Out: own-library peptides x samples matrix of counts per million (CPM).
#   Called by main() twice (raw matrix for the heatmap, filtered for the tables).
#
# CPM = count / (sample's total reads) * 1,000,000 -- puts samples sequenced
# to different depths on a common scale. The denominator always comes from the
# RAW matrix so a peptide's CPM is the same whether or not filtering ran.
# ---------------------------------------------------------------------------
def cpm_matrix(mat_filtered, mat_raw, lib_of_ref, samples):
    """Counts per million for the filtered matrix's own-library peptides,
    scaled by each sample's raw own-library read total. Callers pass one
    library's samples, so this is one peptides x samples frame
    (other-library peptides dropped)."""
    libraries = samples["library"].unique()  # distinct libraries in the sample sheet
    if len(libraries) != 1:
        # One shared denominator set only makes sense for a single library.
        sys.exit(f"ERROR: top_peptides.py expects samples from one library, got {', '.join(libraries)}")
    own = lib_of_ref[lib_of_ref == libraries[0]].index  # ref_ids of that library (boolean mask)
    # Per-sample library size: sum down the rows (axis=0 -> one total per column)
    # of the raw counts over own-library peptides present in the raw matrix.
    lib_sizes = mat_raw.loc[own.intersection(mat_raw.index), samples["tc_id"]].sum(axis=0)
    # DataFrame / Series divides each column by the Series value with the
    # matching label (pandas aligns the Series index to the columns), then x 1e6.
    return mat_filtered.loc[own.intersection(mat_filtered.index), samples["tc_id"]] / lib_sizes * 1e6


# ---------------------------------------------------------------------------
# draw_peptide_heatmap(values, meta, group, colours, title, out_path,
#                      cbar_label="log10(CPM + 1)") -> None (writes a PNG)
#   In:  values = peptides x samples DataFrame of values to colour (normally
#        log10(CPM + 1)); meta = annotation indexed by ref_id; group = a
#        figure-group dict (needs "samples" and "name"); colours = one colour
#        scheme per colour_by column (phipseq_samples.colour_schemes);
#        title; out_path = PNG to write.
#        cluster_rows: False keeps the rows in the given order;
#        split_at: column index before which to draw a separating line.
#   Out: the heatmap PNG -- rows clustered, columns in sample order, one
#        colour strip per colour column on top, a colorbar on the left,
#        peptide labels on the right.
#   Called by plot_top_variable_heatmap() and plot_top_detected().
# ---------------------------------------------------------------------------
def draw_peptide_heatmap(values, meta, group, colours, title, out_path, cbar_label="log10(CPM + 1)",
                         cluster_rows=True, split_at=None):
    """Peptides x samples heatmap (rows clustered, columns in the group's
    sample order under one colour strip per colour column, rows labelled
    with peptide_label)."""
    samples = group["samples"]  # sample-sheet rows for this group, in plotting order
    values = values[samples["tc_id"]]  # select + reorder columns to match that order
    # Cluster rows only when there are enough to make ordering meaningful.
    # linkage(): agglomerative clustering on Euclidean distance between row
    # profiles, merging clusters by "average" linkage (UPGMA: mean pairwise
    # distance); optimal_ordering=True flips branches so neighbouring leaves
    # are as similar as possible. leaves_list() gives the resulting row order,
    # and .iloc reorders the rows by position.
    if cluster_rows and len(values) > 2:
        values = values.iloc[leaves_list(linkage(values.to_numpy(), method="average", metric="euclidean",
                                                 optimal_ordering=True))]
    n_rows, n_cols = values.shape  # peptides, samples

    # Figure size scales with the grid; the +7 / +3 inches leave room for labels,
    # colorbar and legend.
    fig, ax = plt.subplots(figsize=(COL_WIDTH_IN * n_cols + 7, ROW_HEIGHT_IN * n_rows + 3))
    # imshow draws the 2-D array as coloured cells (row 0 at the top).
    # aspect="auto" lets cells be non-square to fill the axes; "nearest" keeps
    # sharp cell edges (no smoothing). The returned image feeds the colorbar.
    im = ax.imshow(values.to_numpy(), aspect="auto", cmap="viridis", interpolation="nearest")
    ax.set_xticks(range(n_cols))  # one tick per sample column
    # Sample labels, vertical, at 75% of the configured heatmap tick font size.
    ax.set_xticklabels([sample_label(srow, group) for _, srow in samples.iterrows()],
                       rotation=90, fontsize=HEATMAP_TICK_FONTSIZE * 0.75)
    ax.set_yticks(range(n_rows))  # one tick per peptide row
    # Peptide labels in the (clustered) row order.
    ax.set_yticklabels(peptide_labels(meta, values.index), fontsize=ROW_LABEL_FONTSIZE)
    ax.yaxis.tick_right()  # put the (long) peptide labels on the right-hand side
    if split_at is not None:
        # A white line between two column blocks (e.g. treatment | control).
        ax.axvline(split_at - 0.5, color="white", linewidth=2)

    # Divider carves extra axes off the heatmap's edges, aligned with it.
    divider = make_axes_locatable(ax)
    # One thin (0.25 in) strip above the heatmap per colour column; sharex
    # keeps its columns aligned. Each strip is added above the previous one,
    # so the columns go in last-first and the first ends up top-most.
    tops = []
    for colour in reversed(colours):
        ax_top = divider.append_axes("top", size=0.25, pad=0.05, sharex=ax)
        tops.insert(0, ax_top)
        # One RGBA colour per sample -> array of shape (n_cols, 4).
        strip = np.array([mcolors.to_rgba(color_of(srow, colour)) for _, srow in samples.iterrows()])
        # np.newaxis adds a row dimension -> (1, n_cols, 4): a 1-pixel-high RGBA
        # image that imshow shows directly (RGBA arrays need no colormap).
        ax_top.imshow(strip[np.newaxis, :, :], aspect="auto")
        ax_top.set_yticks([])  # no y ticks on the strip
        ax_top.tick_params(axis="x", bottom=False, labelbottom=False)  # nor x ticks/labels
        if len(colours) > 1:
            # Name the strip, on its left.
            ax_top.set_ylabel(colour["column"], rotation=0, ha="right", va="center",
                              fontsize=HEATMAP_TICK_FONTSIZE * 0.75)
    tops[0].set_title(title, fontsize=11)  # the title sits above the top-most strip

    # Narrow axes on the left for the colorbar (0.6 in gap, clear of the heatmap).
    cax = divider.append_axes("left", size=0.2, pad=0.6)
    fig.colorbar(im, cax=cax, label=cbar_label)  # colour scale for the heatmap values
    cax.yaxis.set_ticks_position("left")  # colorbar ticks on its outer (left) side
    cax.yaxis.set_label_position("left")  # and its label too
    # below the sample tick labels, clear of the long peptide labels on the right.
    # bbox_to_anchor y is in axes fractions: -0.02 minus roughly 2.2 inches
    # expressed as a fraction of figure height (approximates the label space).
    anchor = (0.5, -0.02 - 2.2 / fig.get_figheight())
    if len(colours) == 1:
        # [1:] drops the "— <column> —" header entry (legend title used instead).
        ax.legend(handles=colour_legend_handles(samples, colours[0])[1:], title=colours[0]["column"],
                  loc="upper center", bbox_to_anchor=anchor, ncol=3, fontsize=9)
    else:
        # One legend column per colour column: each block (header + levels) is
        # padded with blank entries to the same length, and the legend fills
        # column by column, so each block lands in its own column.
        blocks = [colour_legend_handles(samples, colour) for colour in colours]
        height = max(len(b) for b in blocks)
        handles = [h for b in blocks for h in b + [Line2D([], [], linestyle="", label="")] * (height - len(b))]
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=anchor, ncol=len(colours), fontsize=9)
    fig.savefig(out_path, dpi=150, bbox_inches="tight")  # "tight" includes outside legend/labels
    plt.close(fig)  # release memory
    print(f"Wrote {out_path}", file=sys.stderr)  # progress message


# ---------------------------------------------------------------------------
# plot_top_variable_heatmap(log_cpm, mat_raw, meta, group, colours) -> None
#   In:  log_cpm = log10(CPM + 1) for all own-library peptides x all samples;
#        mat_raw = raw counts (for the within-group filter); meta, group,
#        colours (one colour scheme per colour_by column).
#   Out: <group fig_dir>/top_variable_heatmap.png via draw_peptide_heatmap().
#   Called by main() once per figure group.
#
# Picks the N peptides whose log10(CPM + 1) varies most across THIS group's
# samples -- the ones that best distinguish samples. log10(x + 1) compresses
# the huge dynamic range (so a few very abundant peptides don't dominate the
# variance) and the +1 avoids log10(0).
# ---------------------------------------------------------------------------
def plot_top_variable_heatmap(log_cpm, mat_raw, meta, group, colours):
    samples = group["samples"]  # this group's samples
    sub = log_cpm[samples["tc_id"]]  # keep only this group's columns
    # Within-group low-count filter: passes_filter returns a boolean Series
    # (one per peptide) computed on raw counts of just these samples; .loc
    # with that mask keeps the passing rows.
    sub = sub.loc[passes_filter(mat_raw.loc[sub.index, samples["tc_id"]])]
    n_eligible = len(sub)  # number of peptides passing (reported in the title)
    # Variance across samples for each row (axis=1 = along columns), largest
    # first; take the top N row labels and select those rows.
    top = sub.loc[sub.var(axis=1).sort_values(ascending=False).head(N_TOP_VARIABLE).index]
    # Two-line title: what is shown, then how the peptides were chosen.
    title = (f"Top {len(top)} most variable peptides{group['title_suffix']}\n"
             f"(variance of log10(CPM + 1) among {n_eligible} peptides with {GROUP_FILTER_DESCRIPTION}; "
             "rows clustered)")
    draw_peptide_heatmap(top, meta, group, colours, title, group["fig_dir"] / "top_variable_heatmap.png")


# ---------------------------------------------------------------------------
# top_abundant_table(mat, cpm, meta, samples) -> long-format DataFrame
#   In:  mat = filtered count matrix (for raw read-pair counts); cpm = CPM of
#        that matrix (from cpm_matrix); meta = annotation indexed by ref_id;
#        samples = sample-sheet rows.
#   Out: one row per (sample, rank) for the N_TOP_ABUNDANT highest-CPM
#        peptides of each sample, with counts and annotation.
#   Called by main().
# ---------------------------------------------------------------------------
def top_abundant_table(mat, cpm, meta, samples):
    rows = []  # list of dicts -> DataFrame at the end (faster than appending to a frame)
    for _, srow in samples.iterrows():
        tc_id = srow["tc_id"]  # this sample's column name
        # This sample's CPM column, sorted high to low, first N entries.
        top = cpm[tc_id].sort_values(ascending=False).head(N_TOP_ABUNDANT)
        # .items() yields (ref_id, cpm) pairs; enumerate(start=1) numbers them 1..N.
        for rank, (ref_id, sample_cpm) in enumerate(top.items(), start=1):
            ann = meta.loc[ref_id]  # this peptide's annotation row
            rows.append({
                "tc_id": tc_id,
                # The split_by and colour_by columns ({**dict} unpacks a dict's
                # entries into this one, in order).
                **{col: srow[col] for col in table_columns()},
                "rank": rank,
                "ref_id": ref_id,
                "peptide_label": peptide_label(ann),  # short human-readable label
                "read_pairs": int(mat.at[ref_id, tc_id]),  # .at = fast single-cell lookup
                "cpm": sample_cpm,
                # CPM / 1e6 = fraction of the sample's (raw own-library) reads.
                "fraction_of_sample_reads": sample_cpm / 1e6,
                # Full (untrimmed) annotation for reference.
                "organism": ann["organism"],
                "protein_name": ann["protein_name"],
                "start": ann["start"],
                "end": ann["end"],
                "peptide_aa": ann["peptide_aa"],  # amino-acid sequence
            })
    return pd.DataFrame(rows)  # each dict becomes one row; keys become columns


# ---------------------------------------------------------------------------
# main_heatmap(args) -- `heatmap` subcommand.
#   In:  args from parse_args(): the sample table, plot config,
#        combined_metadata.csv and count_matrix.csv (written by summarize.py count-matrix).
#   Out: top_variable_heatmap.png for the --group figure group.
# main_tables(args) -- `tables` subcommand.
#   In:  as above, plus count_matrix_filtered.csv.
#   Out: top_abundant_peptides.csv and top_abundant_peptides_wide.csv.
# (The old main() did both in one run.)
# ---------------------------------------------------------------------------
def main_heatmap(args):
    # samples: merged, plot-ordered sample table.
    samples = load_samples(args.sample_table)
    # Annotation table, all columns as text, indexed by ref_id for fast lookups.
    meta = pd.read_csv(args.metadata, dtype=str).set_index("ref_id")
    lib_of_ref = meta["library"]  # Series: ref_id -> library name
    # Raw counts (every peptide); the first column (ref_id) becomes the row index.
    mat_raw = pd.read_csv(args.count_matrix, index_col=0)

    # Only --group is drawn (Nextflow runs this once per group).
    group = select_group(figure_groups(samples, FIG_DIR), args.group)
    group_samples = group["samples"]
    # Peptides differ between libraries, so variance across samples only
    # makes sense within one. A group spanning several libraries gets no
    # heatmap (like the PCA in summarize.py core-figures).
    libraries = group_samples["library"].unique()
    if len(libraries) != 1:
        print(f"Skipping top-variable heatmap for {group['name']}: samples span several libraries "
              f"({', '.join(libraries)}).", file=sys.stderr)
        return
    # heatmap: raw matrix, filtered within the group by plot_top_variable_heatmap.
    # log10(CPM + 1), element-wise. CPM is computed per sample column, so
    # using only the group's samples gives the same values as using all.
    log_cpm_raw = np.log10(cpm_matrix(mat_raw, mat_raw, lib_of_ref, group_samples) + 1)
    plot_top_variable_heatmap(log_cpm_raw, mat_raw, meta, group, colour_schemes())


# ---------------------------------------------------------------------------
# top_detected(mat_raw, lib_of_ref, treat, control) -> (cpm, top)
#   In:  mat_raw = raw counts; lib_of_ref = ref_id -> library; treat /
#        control = sample-table rows of one treatment and of the control,
#        all from one library.
#   Out: cpm = own-library peptides x (treatment then control samples) CPM;
#        top = the N_TOP_DETECTED peptides with the highest median CPM over
#        the treatment samples (ties broken by ref_id; peptides the
#        treatment's median is 0 are left out), as a Series ref_id -> median CPM,
#        highest first.
#   Called by main_detected().
# ---------------------------------------------------------------------------
def top_detected(mat_raw, lib_of_ref, treat, control):
    samples = pd.concat([treat, control])
    cpm = cpm_matrix(mat_raw, mat_raw, lib_of_ref, samples)
    # Median, not mean, so one replicate with a very high count cannot put a
    # peptide at the top on its own.
    median = cpm[treat["tc_id"]].median(axis=1)
    median = median[median > 0]
    # Sort by median (high first), then ref_id, so equal medians keep a fixed order.
    # (Plain lists: the index is named ref_id, which a column may not share.)
    order = pd.DataFrame({"median": median.to_numpy(), "ref": list(median.index)}).sort_values(
        ["median", "ref"], ascending=[False, True])
    return cpm, median.loc[order["ref"].head(N_TOP_DETECTED)]


# ---------------------------------------------------------------------------
# top_detected_rows(treatment, library, cpm, top, mat_raw, meta, treat, control)
#   -> list of dicts, one per (peptide, sample): the rows of
#      top_detected_peptides.csv for one heatmap.
#   Called by main_detected().
# ---------------------------------------------------------------------------
def top_detected_rows(treatment, library, cpm, top, mat_raw, meta, treat, control):
    median_control = cpm.loc[top.index, control["tc_id"]].median(axis=1)
    rows = []
    for rank, (ref_id, median_treat) in enumerate(top.items(), start=1):
        ann = meta.loc[ref_id]
        for role, block in (("treatment", treat), ("control", control)):
            for tc_id in block["tc_id"]:
                rows.append({
                    "treatment": treatment,
                    "library": library,
                    "rank": rank,
                    "ref_id": ref_id,
                    "peptide_label": peptide_label(ann),
                    "median_cpm_treatment": median_treat,
                    "median_cpm_control": median_control[ref_id],
                    "tc_id": tc_id,
                    "role": role,
                    "read_pairs": int(mat_raw.at[ref_id, tc_id]),
                    "cpm": cpm.at[ref_id, tc_id],
                    "organism": ann["organism"],
                    "protein_name": ann["protein_name"],
                    "start": ann["start"],
                    "end": ann["end"],
                    "peptide_aa": ann["peptide_aa"],
                })
    return rows


# ---------------------------------------------------------------------------
# main_detected(args) -- `detected` subcommand.
#   In:  args from parse_args(): the sample table, plot config (its
#        top_detected entry, written by sample_metadata.nf), combined_metadata.csv
#        and count_matrix.csv.
#   Out: for the --group figure group, <fig_dir>/top_detected/
#        top_detected_<treatment>.png (one per treatment with samples in the
#        group) and top_detected_peptides.csv (the values behind them).
#
# Each treatment's samples are drawn next to the group's control samples
# (same split_by value, same library). Samples left out by
# top_detected_exclude_samples are not in config["top_detected"]["samples"]
# and so take no part. No low-count filter: the top peptides of a treatment
# are well above it.
# ---------------------------------------------------------------------------
def main_detected(args):
    td = phipseq_samples.CONFIG.get("top_detected")
    if not td:
        sys.exit("ERROR: the plot config has no top_detected entry (set --top_detected_control)")
    samples = load_samples(args.sample_table)
    meta = pd.read_csv(args.metadata, dtype=str).set_index("ref_id")
    lib_of_ref = meta["library"]
    mat_raw = pd.read_csv(args.count_matrix, index_col=0)

    group = select_group(figure_groups(samples, FIG_DIR), args.group)
    column = td["column"]
    kept = group["samples"][group["samples"]["tc_id"].isin(td["samples"])].reset_index(drop=True)
    control_all = kept[kept[column].isin(td["control"])]
    control_name = " + ".join(td["control"])
    if control_all.empty:
        print(f"Skipping top-detected heatmaps for {group['name']}: no {control_name} samples in this group.",
              file=sys.stderr)
        return
    colours = colour_schemes()
    out_dir = group["fig_dir"] / "top_detected"
    rows = []
    for t in td["treatments"]:
        treat_all = kept[kept[column] == t["value"]]
        if treat_all.empty:
            print(f"Skipping {t['value']} in {group['name']}: no samples in this group.", file=sys.stderr)
            continue
        libraries = list(dict.fromkeys(treat_all["library"]))
        for library in libraries:
            treat = treat_all[treat_all["library"] == library]
            control = control_all[control_all["library"] == library]
            if control.empty:
                print(f"Skipping {t['value']} ({library}) in {group['name']}: no {control_name} samples "
                      f"from library {library}.", file=sys.stderr)
                continue
            cpm, top = top_detected(mat_raw, lib_of_ref, treat, control)
            if top.empty:
                print(f"Skipping {t['value']} ({library}) in {group['name']}: no reads.", file=sys.stderr)
                continue
            # One heatmap per library only when the treatment spans several.
            suffix = f"_{library}" if len(libraries) > 1 else ""
            out_dir.mkdir(parents=True, exist_ok=True)
            cols = pd.concat([treat, control]).reset_index(drop=True)
            values = np.log10(cpm.loc[top.index, cols["tc_id"]] + 1)
            lib_note = f", {library}" if len(libraries) > 1 else ""
            title = (f"Top {len(top)} detected peptides: {t['value']} vs {control_name}{group['title_suffix']}\n"
                     f"(ranked by median CPM over {len(treat)} {t['value']} sample(s){lib_note}; "
                     f"rows in rank order; {control_name} on the right)")
            draw_peptide_heatmap(values, meta, {**group, "samples": cols}, colours, title,
                                 out_dir / f"top_detected_{t['name']}{suffix}.png",
                                 cluster_rows=False, split_at=len(treat))
            rows += top_detected_rows(t["value"], library, cpm, top, mat_raw, meta, treat, control)
    if rows:
        out = out_dir / "top_detected_peptides.csv"
        pd.DataFrame(rows).to_csv(out, index=False)
        print(f"Wrote {out}", file=sys.stderr)


def main_tables(args):
    samples = load_samples(args.sample_table)
    meta = pd.read_csv(args.metadata, dtype=str).set_index("ref_id")
    lib_of_ref = meta["library"]  # Series: ref_id -> library name
    # Raw counts (every peptide) and the all-sample filtered counts; the first
    # column (ref_id) becomes the row index in both.
    mat_raw = pd.read_csv(args.count_matrix, index_col=0)
    mat = pd.read_csv(args.count_matrix_filtered, index_col=0)

    # Each sample's top peptides come from its own library, so the table is
    # built one library at a time (CPM of the filtered matrix, denominators
    # from the raw matrix), then put back in plotting order. A single-library
    # run is one pass.
    parts = []
    for library in samples["library"].unique():
        lib_samples = samples[samples["library"] == library]
        cpm = cpm_matrix(mat, mat_raw, lib_of_ref, lib_samples)
        parts.append(top_abundant_table(mat, cpm, meta, lib_samples))
    order = {tc_id: i for i, tc_id in enumerate(samples["tc_id"])}  # plotting position of each sample
    table = pd.concat(parts, ignore_index=True)
    # Stable sort by sample position keeps each sample's rows in rank order.
    table = table.sort_values("tc_id", key=lambda s: s.map(order), kind="stable").reset_index(drop=True)
    out = Path("top_abundant_peptides.csv")
    table.to_csv(out, index=False)  # index=False: don't write the 0..n row numbers
    # Reshape long -> wide: one row per rank, one column per sample, cells =
    # peptide labels; [samples["tc_id"]] puts columns in plotting order.
    wide = table.pivot(index="rank", columns="tc_id", values="peptide_label")[samples["tc_id"]]
    # Friendlier column headers: the sample's split_by and colour_by values,
    # then its tc_id, e.g. "IP4 Vir3 only PhIP_Seq1_5" (same order as above).
    wide.columns = [" ".join([srow[col] for col in table_columns()] + [srow["tc_id"]])
                    for _, srow in samples.iterrows()]
    wide.to_csv("top_abundant_peptides_wide.csv")  # keeps "rank" as the first column
    print(f"Wrote {out} and top_abundant_peptides_wide.csv", file=sys.stderr)


# Run only when executed as a script, not when imported.
if __name__ == "__main__":
    args = parse_args()
    configure(args)
    {"heatmap": main_heatmap, "tables": main_tables, "detected": main_detected}[args.command](args)
