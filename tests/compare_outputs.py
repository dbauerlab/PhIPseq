#!/usr/bin/env python3
"""Compare a Nextflow run's outputs with a baseline produced by the old
script-based pipeline, file by file.

Usage: compare_outputs.py <baseline_dir> <nextflow_outdir>

Both directories use the old run_dir layout:
  reference/{combined_peptides.fasta, combined_metadata.csv, bowtie2_index/*}
  results/<tc_id>/{counts.tsv, cutadapt.log, bowtie2.log}
  results/*.csv, results/figures/**

Rules (see nextflow_plan.md, section 8):
  - counts.tsv: same lines after sorting (line order follows `sort`'s locale);
  - cutadapt.log / bowtie2.log: the same statistics (headers hold temp paths
    and timings, so the files themselves always differ);
  - everything else: byte-identical. On a mismatch, CSVs get a cell-level
    diff summary and PNGs a pixel comparison, to show *how* they differ --
    but any mismatch still counts as a difference.
The baseline's differential*/ folders, the Nextflow run's pipeline_info/ and
logs/, log files written by the old scripts' wrappers, and files only the
Nextflow pipeline writes (NEW_ONLY_FILES) are not compared.
Exits 0 only when nothing differs and no file is missing on either side.
"""
import hashlib
import os
import re
import sys
from pathlib import Path

# Folders/files that only one of the two pipelines writes.
SKIP_DIRS = {"differential", "differential_vs_beads", "pipeline_info", "logs", "data"}
SKIP_SUFFIXES = {".bam"}
# Outputs the old pipeline never wrote: the merged sample metadata table.
NEW_ONLY_FILES = {Path("results/sample_metadata.csv")}


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def collect(root):
    """Relative paths of the comparable files under root/reference and root/results."""
    files = set()
    for sub in ("reference", "results"):
        base = root / sub
        if not base.exists():
            continue
        # os.walk(followlinks=True): a baseline may symlink its reference
        # folder (e.g. bowtie2_index/) rather than copy it.
        for dirpath, _dirnames, filenames in os.walk(base, followlinks=True):
            for fn in filenames:
                p = Path(dirpath) / fn
                rel = p.relative_to(root)
                if any(part in SKIP_DIRS for part in rel.parts) or rel in NEW_ONLY_FILES:
                    continue
                if p.suffix not in SKIP_SUFFIXES:
                    files.add(rel)
    return files


def cutadapt_stats(path):
    """The pair-level numbers cutadapt reports in its summary."""
    text = Path(path).read_text()
    keys = ["Total read pairs processed", "Read 1 with adapter", "Read 2 with adapter",
            "Pairs discarded as untrimmed", r"Pairs written \(passing filters\)",
            "Total basepairs processed", r"Total written \(filtered\)"]
    stats = {}
    for k in keys:
        m = re.search(rf"{k}:\s*([\d,]+)", text)
        stats[k] = m.group(1) if m else None
    return stats


def bowtie2_stats(path):
    """bowtie2's alignment summary, minus anything that is not a count/rate."""
    lines = [l.strip() for l in Path(path).read_text().splitlines()]
    return [l for l in lines if re.match(r"^[\d.]+%? ", l) or l.endswith("overall alignment rate")]


def sorted_lines(path):
    return sorted(Path(path).read_text().splitlines())


def describe_csv_diff(a, b):
    import pandas as pd
    try:
        da, db = pd.read_csv(a), pd.read_csv(b)
    except Exception as e:  # unreadable as CSV: just report the mismatch
        return f"(not parsed as CSV: {e})"
    if da.shape != db.shape:
        return f"shape {da.shape} vs {db.shape}"
    if list(da.columns) != list(db.columns):
        return "column names differ"
    diff = (da != db) & ~(da.isna() & db.isna())
    n = int(diff.values.sum())
    if n == 0:
        return "same values, different text formatting"
    num = da.select_dtypes("number").columns
    maxabs = (da[num] - db[num]).abs().max().max() if len(num) else float("nan")
    return f"{n} differing cells; max numeric abs difference {maxabs}"


def describe_png_diff(a, b):
    try:
        from matplotlib.testing.compare import compare_images
        res = compare_images(str(a), str(b), tol=0, in_decorator=True)
    except Exception as e:
        return f"(pixel comparison failed: {e})"
    if res is None:
        return "pixel-identical (only file metadata differs)"
    return f"pixels differ (RMS {res['rms']:.4g})"


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    base, new = Path(sys.argv[1]), Path(sys.argv[2])
    a, b = collect(base), collect(new)
    problems = []
    for rel in sorted(a - b):
        problems.append(f"MISSING in Nextflow output: {rel}")
    for rel in sorted(b - a):
        problems.append(f"EXTRA in Nextflow output:   {rel}")

    n_same = 0
    for rel in sorted(a & b):
        pa, pb = base / rel, new / rel
        name = rel.name
        if name == "counts.tsv":
            same, how = sorted_lines(pa) == sorted_lines(pb), "sorted lines differ"
        elif name == "cutadapt.log":
            sa, sb = cutadapt_stats(pa), cutadapt_stats(pb)
            same, how = sa == sb, f"stats {sa} vs {sb}"
        elif name == "bowtie2.log":
            same, how = bowtie2_stats(pa) == bowtie2_stats(pb), "alignment summary differs"
        else:
            same = md5(pa) == md5(pb)
            if same:
                how = ""
            elif rel.suffix == ".csv":
                how = describe_csv_diff(pa, pb)
            elif rel.suffix == ".png":
                how = describe_png_diff(pa, pb)
            else:
                how = "bytes differ"
        if same:
            n_same += 1
        else:
            problems.append(f"DIFFERS: {rel}: {how}")

    print(f"Compared {len(a & b)} files present in both: {n_same} identical.")
    print(f"Baseline-only: {len(a - b)}, Nextflow-only: {len(b - a)}.")
    for p in problems:
        print(p)
    if problems:
        print(f"RESULT: {len(problems)} difference(s)")
        sys.exit(1)
    print("RESULT: zero differences")


if __name__ == "__main__":
    main()
