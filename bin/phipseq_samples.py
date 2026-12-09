"""Shared sample handling for the figure-generating tools: reads the sample
table and plot config that the pipeline writes at start-up (see
subworkflows/local/sample_metadata.nf), fixes one level -> colour mapping
per colour_by column for every figure, and defines the figure groups each
script draws (all samples together, then one group per split_by value,
written to results/figures/<value>/).

The sample table is samples.tsv merged with the sample metadata sheet: one
row per sample, already in plotting order (sorted by the group_by columns),
with a `replicate` column. Blank and missing metadata values are already
the level "NA". The plot config (JSON) says which columns play which role:

  colour_by   list of {column, suffix, palette}: every per-sample figure is
              drawn once per colour column; `suffix` ("" when there is only
              one colour column, else "_by_<column>") goes into the file
              names; `palette` is the matplotlib colour map for its levels
              (tab20 for the first column, a different one for later ones)
  split_by    column whose values give the per-value figure groups, or null
  group_by    the columns the table was sorted by
  style_by    column for line styles / marker shapes, or null (= split_by
              in the all-samples figures, replicate within a split)
  levels      {column: [level, ...]}: each role column's level order
  colours     {column: {level: colour}}: optional colour overrides
  groups      [{name, value}]: "all" first, then one per split_by value
              (name = folder name, value = the split_by value)
  table_columns  role columns copied into the output tables

Imported by the bin/ tools summarize.py, completeness_figures.py,
evenness_figure.py, overview_figure.py and top_peptides.py (Python
puts the running script's folder, bin/, on sys.path, so this sibling module
is importable).

Ported from scripts/sample_groups.py, which merged samples.tsv with a
fixed sample, ip, treatment sheet itself; the merging, sorting and replicate
numbering moved into the pipeline, and the fixed ip (split) and treatment
(colour) columns became the configurable roles above.
"""
import json  # reads the plot config
import sys  # sys.exit (error out)
from pathlib import Path  # object-oriented file paths

import pandas as pd  # sample tables
import matplotlib.pyplot as plt  # only used for the tab20 colour map
from matplotlib.lines import Line2D  # invisible "proxy" artists used as legend entries

# Settings shared by all figure tools, set by configure(); the placeholders
# here just document what each one is.
# The plot config (see the module docstring), as a dict.
CONFIG = None
# (x, y) in axes-fraction coordinates where legends are pinned, e.g. (1.02, 0.5)
# = just right of the plot, vertically centred.
LEGEND_BBOX_ANCHOR = None

# The level blank/missing metadata values become, and its colour (kept
# neutral so it never looks like a real level).
NA_LEVEL = "NA"
NA_COLOR = "lightgray"


# configure(legend_bbox_anchor, config)
#   In:  (x, y) legend anchor; the plot config dict.
#   Out: None; sets the two module-level settings above.
#   Called by: configure_from_args() below.
def configure(legend_bbox_anchor, config):
    global LEGEND_BBOX_ANCHOR, CONFIG
    LEGEND_BBOX_ANCHOR = tuple(legend_bbox_anchor)
    CONFIG = config


# number(text)
#   In:  a command-line string such as "1.02" or "90".
#   Out: an int if the text is a whole number, else a float -- so values keep
#        the type they had in the old JSON config files (90, not 90.0).
#   Called by: argparse (type=number) in add_args() and the bin/ tools.
def number(text):
    try:
        return int(text)
    except ValueError:
        return float(text)


# add_args(parser) / add_colour_arg(parser) / configure_from_args(args)
#   In:  an argparse.ArgumentParser / the parsed Namespace.
#   Out: None. add_args adds the options every tool shares: the sample table,
#        the plot config and the legend anchor. add_colour_arg adds
#        --colour-index, for the tools drawn once per colour_by column.
#        configure_from_args reads the plot config and calls configure().
#   Called by: each bin/ tool's parse_args() / configure().
def add_args(parser):
    parser.add_argument("--sample-table", required=True,
                        help="samples.tsv merged with the sample metadata, in plotting order (CSV)")
    parser.add_argument("--plot-config", required=True,
                        help="figure roles, level orders, colour overrides and groups (JSON)")
    parser.add_argument("--legend-bbox-anchor", type=number, nargs=2, required=True, metavar=("X", "Y"))


def add_colour_arg(parser):
    parser.add_argument("--colour-index", type=int, default=0,
                        help="which colour_by column to colour by (0 = the first)")


def configure_from_args(args):
    configure(args.legend_bbox_anchor, json.loads(Path(args.plot_config).read_text()))


# Line styles / marker shapes for the per-group "style" column: by default
# split_by in the all-samples figures, replicate number in the per-split ones.
LINESTYLE_CYCLE = ["-", "--", ":", "-."]  # solid, dashed, dotted, dash-dot
# Marker shapes: circle, square, triangle, diamond, down-triangle, plus, x,
# star, hexagon, left/right triangles. Reused (cycled) if there are more values.
MARKER_CYCLE = ["o", "s", "^", "D", "v", "P", "X", "*", "h", "<", ">"]


# load_samples(table_path)
#   In:  the sample table path (CSV).
#   Out: samples DataFrame: the samples.tsv columns (tc_id, library,
#        sample_prefix), every metadata column and replicate, all as text,
#        in plotting order.
#   Called by: summarize.py, completeness_figures.py, evenness_figure.py,
#              overview_figure.py, top_peptides.py.
def load_samples(table_path):
    # dtype=str keeps every value as text; keep_default_na=False stops pandas
    # turning "NA" (the missing-value level) or blank cells into NaN.
    return pd.read_csv(table_path, dtype=str, keep_default_na=False)


# split_column() / table_columns()
#   Out: the split_by column (or None); the role columns the output tables
#        carry after tc_id and library (split_by, then each colour_by column).
#   Called by: the figure tools and the table writers.
def split_column():
    return CONFIG["split_by"]


def table_columns():
    return CONFIG["table_columns"]


# colour_scheme(index)
#   In:  index into the colour_by list (0 = the first colour column).
#   Out: dict with keys
#          column  the colour_by column
#          colors  dict level -> matplotlib colour
#          suffix  file-name suffix ("" with one colour column, else "_by_<column>")
#   Called by: the tools drawn once per colour column (index from
#              --colour-index) and, via colour_schemes(), the heatmaps.
def colour_scheme(index):
    entries = CONFIG["colour_by"]
    if not 0 <= index < len(entries):
        sys.exit(f"ERROR: --colour-index {index}, but there are {len(entries)} colour_by column(s)")
    column = entries[index]["column"]
    # .get(): configs written before palettes were added have none -> tab20.
    palette = entries[index].get("palette", "tab20")
    return {"column": column, "colors": level_colors(column, palette), "suffix": entries[index]["suffix"]}


# colour_schemes()
#   Out: one colour_scheme() per colour_by column, in colour_by order.
#   Called by: the heatmaps, which stack one colour strip per column.
def colour_schemes():
    return [colour_scheme(i) for i in range(len(CONFIG["colour_by"]))]


# level_colors(column, palette="tab20")
#   In:  a colour_by column; the name of a qualitative matplotlib colour map.
#   Out: dict level -> matplotlib colour (RGBA tuple or override string).
#   Called by: colour_scheme() above.
def level_colors(column, palette="tab20"):
    """One colour per level, fixed across every figure (so the per-split
    figures are directly comparable): the palette in the column's level order
    (built from every row of the metadata sheet, not just this run's
    samples, so it stays the same across subsets), NA in light grey, then
    the `colours` param's overrides for this column."""
    # A qualitative colour map: tab20 (20 distinct colours) for the first
    # colour column, e.g. Dark2 (8) for the second.
    cmap = plt.get_cmap(palette)
    levels = [lv for lv in CONFIG["levels"][column] if lv != NA_LEVEL]
    # Dict comprehension: i-th level -> i-th tab20 colour. cmap(int) picks
    # that palette entry; `% cmap.N` (N = number of colours) wraps around,
    # so a level past the end would reuse the first colour.
    colors = {lv: cmap(i % cmap.N) for i, lv in enumerate(levels)}
    colors[NA_LEVEL] = NA_COLOR
    # Replace any entries given explicitly in the colours param.
    colors.update(CONFIG["colours"].get(column, {}))
    return colors


# figure_name(base, colour)
#   In:  a figure's file name, e.g. "coverage_bar.png"; a colour scheme.
#   Out: the name with the colour column's suffix before the extension,
#        e.g. "coverage_bar_by_treatment.png" (unchanged with one colour column).
#   Called by: every figure drawn once per colour column.
def figure_name(base, colour):
    path = Path(base)
    return f"{path.stem}{colour['suffix']}{path.suffix}"


# color_of(srow, colour)
#   In:  one sample row; a colour scheme.
#   Out: that sample's colour.
def color_of(srow, colour):
    return colour["colors"][srow[colour["column"]]]


# figure_groups(samples, fig_dir)
#   In:  samples DataFrame from load_samples(); fig_dir = base figures Path.
#   Out: list of group dicts: first "all", then one per split_by value.
#        Creates each group's output directory as a side effect.
#   Called by: summarize.py, completeness_figures.py, evenness_figure.py,
#              overview_figure.py, top_peptides.py.
def figure_groups(samples, fig_dir):
    """The sample subsets each figure is drawn for: all samples (written to
    fig_dir, styled by split_by) and each split_by value on its own (written
    to fig_dir/<name>/, styled by replicate). style_by, if set, replaces
    both styles. Each group is a dict with keys name, value, samples,
    fig_dir, title_suffix, style_col."""
    split = split_column()
    style = CONFIG["style_by"]
    groups = []
    for g in CONFIG["groups"]:
        if g["value"] is None:
            # The all-samples group: line style / marker distinguishes the
            # split_by values (or replicates, if there is no split).
            groups.append({"name": "all", "value": None, "samples": samples, "fig_dir": fig_dir,
                           "title_suffix": " (all samples)", "style_col": style or split or "replicate"})
        else:
            # Per-value group, written to e.g. figures/IP4/. Within one value
            # the style distinguishes replicates. reset_index renumbers the
            # subset's rows 0..n-1.
            sub = samples[samples[split] == g["value"]].reset_index(drop=True)
            groups.append({"name": g["name"], "value": g["value"], "samples": sub, "fig_dir": fig_dir / g["name"],
                           "title_suffix": f" ({g['value']})", "style_col": style or "replicate"})
    # Make sure every output folder exists (no error if it already does).
    for g in groups:
        g["fig_dir"].mkdir(parents=True, exist_ok=True)
    return groups


# select_group(groups, name)
#   In:  list of group dicts from figure_groups(); a group name ("all" or a
#        split_by value's folder name).
#   Out: the one group dict with that name (exits with an error if absent).
#   Called by: the per-group figure tools, which Nextflow runs once per group.
def select_group(groups, name):
    for g in groups:
        if g["name"] == name:
            return g
    sys.exit(f"ERROR: no figure group {name!r}; groups are: {', '.join(g['name'] for g in groups)}")


# style_map(group, cycle)
#   In:  a group dict from figure_groups(); cycle = LINESTYLE_CYCLE or MARKER_CYCLE.
#   Out: dict style-column value -> line style / marker.
#   Called by: summarize.py, completeness_figures.py.
def style_map(group, cycle):
    """Map each value of the group's style column to an entry of `cycle`."""
    # Distinct values of the style column (e.g. split_by values or replicate
    # labels), sorted as strings so the assignment is deterministic.
    values = sorted(group["samples"][group["style_col"]].unique())
    # i-th value -> i-th style, wrapping round the cycle if it runs out.
    return {v: cycle[i % len(cycle)] for i, v in enumerate(values)}


# sample_label(srow, group)
#   In:  srow = one row (Series) of the samples DataFrame; group = group dict.
#   Out: label string, e.g. "IP4 PhIP_Seq1_5" (all-samples) or "PhIP_Seq1_5".
#   Called by: summarize.py, completeness_figures.py, evenness_figure.py,
#              overview_figure.py, top_peptides.py.
def sample_label(srow, group):
    """Tick/title label for one sample: prefixed with its split_by value in
    the all-samples figures, where samples of every value sit side by side."""
    split = split_column()
    return f"{srow[split]} {srow['tc_id']}" if group["name"] == "all" and split else srow["tc_id"]


# colour_legend_handles(samples, colour, kind="patch")
#   In:  samples DataFrame (usually one group's), a colour scheme, and kind:
#        "patch" (squares), "line" (coloured lines) or anything else
#        (circles; callers pass "marker").
#   Out: list of Line2D legend handles, starting with a text-only header
#        naming the colour column (e.g. "— treatment —").
#   Called by: summarize.py, completeness_figures.py, evenness_figure.py,
#              overview_figure.py, top_peptides.py.
def colour_legend_handles(samples, colour, kind="patch"):
    """Legend handles (a header plus one entry per level present in
    `samples`) as filled squares (kind="patch"), lines or circles."""
    # An empty, invisible line whose label acts as a section header in the legend.
    handles = [Line2D([], [], linestyle="", label=f"— {colour['column']} —")]
    colors = colour["colors"]
    # Each level present in these samples, once, in their plotting order.
    for t in dict.fromkeys(samples[colour["column"]]):
        if kind == "line":
            # A short coloured line (for line plots such as rarefaction curves).
            handles.append(Line2D([], [], color=colors[t], linewidth=2, label=t))
        else:
            # No line, just a marker: square for "patch", circle otherwise.
            marker = "s" if kind == "patch" else "o"
            handles.append(Line2D([], [], marker=marker, linestyle="", color=colors[t],
                                  markeredgecolor="black", markersize=8, label=t))
    return handles


# style_legend_handles(group, styles, kind="line")
#   In:  group dict; styles = dict from style_map(); kind "line" or anything
#        else (markers).
#   Out: list of grey Line2D legend handles, starting with a header naming
#        the style column (e.g. "— replicate —").
#   Called by: summarize.py, completeness_figures.py.
def style_legend_handles(group, styles, kind="line"):
    """Legend handles explaining the group's style column (line styles or
    marker shapes)."""
    # Invisible header entry, e.g. "— ip —" or "— replicate —".
    handles = [Line2D([], [], linestyle="", label=f"— {group['style_col']} —")]
    for value, style in styles.items():
        if kind == "line":
            # Grey (colour-neutral) line in this value's line style.
            handles.append(Line2D([], [], color="gray", linestyle=style, linewidth=1.5, label=value))
        else:
            # Grey marker in this value's marker shape.
            handles.append(Line2D([], [], marker=style, linestyle="", color="gray",
                                  markeredgecolor="black", markersize=8, label=value))
    return handles


# legend_outside(target, handles, **kwargs)
#   In:  target = a matplotlib Axes or Figure; handles = legend handles;
#        **kwargs = any extra legend() options (e.g. fontsize=8), passed through.
#   Out: the created Legend object.
#   Called by: summarize.py, completeness_figures.py, evenness_figure.py,
#              overview_figure.py.
def legend_outside(target, handles, **kwargs):
    """Legend to the right of an axes (or figure) rather than over the data."""
    # loc="center left" means the legend's left-middle point is placed at
    # LEGEND_BBOX_ANCHOR, i.e. just outside the right edge of the plot.
    return target.legend(handles=handles, loc="center left", bbox_to_anchor=LEGEND_BBOX_ANCHOR,
                         borderaxespad=0, **kwargs)
