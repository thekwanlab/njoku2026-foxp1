#!/usr/bin/env python3
"""
csar_disabled_by_foxp1.py

For each interval in celltype_specific_AR, report how much of it is covered by
foxp1_binding, by h3k4me1_down, and by either/both, then summarize the
distribution of those percentages.

Usage:
    python3 csar_disabled_by_foxp1.py \
        --celltype_specific_AR astro.sorted.bed \
        --foxp1_binding merged.filtered.narrowPeak \
        --h3k4me1_down downDB_sites.bed \
        --out results

Needs: python3, pandas, numpy. (matplotlib is optional, for the histogram.)

How overlap is counted:
  * By bases, not by number of hits. If three foxp1_binding intervals cover
    the same stretch of a celltype_specific_AR interval, that stretch is only
    counted once.
  * Percentages are therefore always between 0 and 100.
  * Touching ends (one interval ends at 100, the next starts at 100) is NOT an
    overlap in BED, because BED coordinates are 0-based and half-open.

Output files (in the folder given by --out):
  overlap_table.tsv     one row per celltype_specific_AR interval
  summary.txt           the distribution analysis, in plain text
  overlap_hist.png      histograms (only if matplotlib is installed)
"""

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Short names used in the output, so the files and plots read clearly.
AR = "celltype_specific_AR"
FOXP1 = "foxp1_binding"
H3K4 = "h3k4me1_down"


def read_bed(path):
    """Read a BED file. Keeps chrom, start, end, and name (if present)."""
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        comment="#",
        dtype=str,
        skip_blank_lines=True,
    )
    # Skip UCSC "track" or "browser" header lines if there are any.
    df = df[~df[0].str.startswith(("track", "browser"))].copy()
    if df.shape[1] < 3:
        sys.exit(f"ERROR: {path} needs at least 3 tab-separated columns.")
    out = pd.DataFrame(
        {
            "chrom": df[0],
            "start": df[1].astype(np.int64),
            "end": df[2].astype(np.int64),
        }
    )
    out["name"] = df[3] if df.shape[1] >= 4 else "."
    return out.reset_index(drop=True)


def merge_intervals(starts, ends):
    """Merge overlapping intervals so each base is covered at most once."""
    order = np.argsort(starts, kind="stable")
    starts, ends = starts[order], ends[order]
    merged_s, merged_e = [], []
    cur_s, cur_e = None, None
    for s, e in zip(starts, ends):
        if e <= s:  # ignore empty intervals
            continue
        if cur_s is None:
            cur_s, cur_e = s, e
        elif s <= cur_e:  # overlapping or touching, so extend
            cur_e = max(cur_e, e)
        else:
            merged_s.append(cur_s)
            merged_e.append(cur_e)
            cur_s, cur_e = s, e
    if cur_s is not None:
        merged_s.append(cur_s)
        merged_e.append(cur_e)
    return np.array(merged_s, dtype=np.int64), np.array(merged_e, dtype=np.int64)


def build_coverage_index(bed):
    """For each chromosome, store merged intervals and running totals."""
    index = {}
    for chrom, g in bed.groupby("chrom"):
        s, e = merge_intervals(g["start"].to_numpy(), g["end"].to_numpy())
        if len(s) == 0:
            continue
        lengths = e - s
        cum_before = np.concatenate(([0], np.cumsum(lengths)[:-1]))
        index[chrom] = (s, e, cum_before)
    return index


def covered_up_to(x, s, e, cum_before):
    """How many covered bases lie before position x (vectorized)."""
    idx = np.searchsorted(s, x, side="right") - 1
    result = np.zeros(len(x), dtype=np.int64)
    ok = idx >= 0
    i = idx[ok]
    result[ok] = cum_before[i] + np.minimum(x[ok], e[i]) - s[i]
    return result


def overlapping_bases(ar, index):
    """Number of bases of each celltype_specific_AR interval that are covered."""
    out = np.zeros(len(ar), dtype=np.int64)
    for chrom, rows in ar.groupby("chrom").groups.items():
        if chrom not in index:
            continue
        s, e, cum_before = index[chrom]
        starts = ar.loc[rows, "start"].to_numpy()
        ends = ar.loc[rows, "end"].to_numpy()
        out[ar.index.get_indexer(rows)] = covered_up_to(
            ends, s, e, cum_before
        ) - covered_up_to(starts, s, e, cum_before)
    return out


def label_source(pct_foxp1, pct_h3k4):
    if pct_foxp1 > 0 and pct_h3k4 > 0:
        return f"{FOXP1} and {H3K4}"
    if pct_foxp1 > 0:
        return f"{FOXP1} only"
    if pct_h3k4 > 0:
        return f"{H3K4} only"
    return "none"


def describe(series):
    d = series.describe(percentiles=[0.25, 0.5, 0.75, 0.9])
    return (
        f"  count   {int(d['count'])}\n"
        f"  mean    {d['mean']:.2f}\n"
        f"  std     {d['std']:.2f}\n"
        f"  min     {d['min']:.2f}\n"
        f"  25%     {d['25%']:.2f}\n"
        f"  median  {d['50%']:.2f}\n"
        f"  75%     {d['75%']:.2f}\n"
        f"  90%     {d['90%']:.2f}\n"
        f"  max     {d['max']:.2f}\n"
    )


def bin_counts(series):
    """Put percentages into easy-to-read groups."""
    bins = [-0.001, 0, 25, 50, 75, 99.999, 100]
    labels = ["0% (none)", ">0 to 25%", ">25 to 50%", ">50 to 75%",
              ">75 to <100%", "100% (fully covered)"]
    cut = pd.cut(series, bins=bins, labels=labels)
    counts = cut.value_counts().reindex(labels)
    total = len(series)
    lines = []
    for lab, n in counts.items():
        lines.append(f"  {lab:<22}{n:>8}   ({100 * n / total:5.1f}%)")
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--celltype_specific_AR", required=True,
                   help="BED file of cell-type-specific accessible regions (the intervals to measure)")
    p.add_argument("--foxp1_binding", required=True,
                   help="BED/narrowPeak file of Foxp1 binding sites")
    p.add_argument("--h3k4me1_down", required=True,
                   help="BED file of sites with decreased H3K4me1")
    p.add_argument("--out", default="overlap_results",
                   help="output folder (default: overlap_results)")
    args = p.parse_args()

    os.makedirs(args.out, exist_ok=True)

    ar = read_bed(args.celltype_specific_AR)
    foxp1 = read_bed(args.foxp1_binding)
    h3k4 = read_bed(args.h3k4me1_down)

    # Intervals with no length can't have a percentage; drop them and say so.
    empty = ar["end"] <= ar["start"]
    if empty.any():
        print(f"WARNING: skipping {int(empty.sum())} zero-length or invalid "
              f"{AR} interval(s).", file=sys.stderr)
        ar = ar[~empty].reset_index(drop=True)
    if ar.empty:
        sys.exit(f"ERROR: {AR} has no usable intervals.")

    ar_len = (ar["end"] - ar["start"]).to_numpy()

    foxp1_index = build_coverage_index(foxp1)
    h3k4_index = build_coverage_index(h3k4)

    # Union of the two files: merge them together, so bases covered by both
    # files are only counted once.
    union = pd.concat([foxp1, h3k4], ignore_index=True)
    union_index = build_coverage_index(union)

    foxp1_bases = overlapping_bases(ar, foxp1_index)
    h3k4_bases = overlapping_bases(ar, h3k4_index)
    either_bases = overlapping_bases(ar, union_index)

    col_foxp1 = f"pct_{FOXP1}"
    col_h3k4 = f"pct_{H3K4}"
    col_either = f"pct_either_{FOXP1}_or_{H3K4}"

    res = ar.copy()
    res["length"] = ar_len
    res[col_foxp1] = 100 * foxp1_bases / ar_len
    res[col_h3k4] = 100 * h3k4_bases / ar_len
    res[col_either] = 100 * either_bases / ar_len
    res["overlapped_by"] = [label_source(x, y)
                            for x, y in zip(res[col_foxp1], res[col_h3k4])]
    res = res.round({col_foxp1: 2, col_h3k4: 2, col_either: 2})

    table_path = os.path.join(args.out, "overlap_table.tsv")
    res.to_csv(table_path, sep="\t", index=False)

    # ---------- Summary / distribution ----------
    n = len(res)
    lines = []
    lines.append("OVERLAP SUMMARY")
    lines.append("=" * 60)
    lines.append(f"{AR} intervals analyzed: {n}")
    lines.append(f"{FOXP1} intervals: {len(foxp1)}    {H3K4} intervals: {len(h3k4)}")
    lines.append("")
    lines.append(f"Which file(s) overlapped each {AR} interval:")
    src = res["overlapped_by"].value_counts()
    for lab in [f"{FOXP1} only", f"{H3K4} only", f"{FOXP1} and {H3K4}", "none"]:
        k = int(src.get(lab, 0))
        lines.append(f"  {lab:<36}{k:>8}   ({100 * k / n:5.1f}%)")
    lines.append("")

    for col, title in [
        (col_foxp1, f"Percent of each {AR} interval covered by {FOXP1}"),
        (col_h3k4, f"Percent of each {AR} interval covered by {H3K4}"),
        (col_either, f"Percent of each {AR} interval covered by {FOXP1} or {H3K4} (combined)"),
    ]:
        lines.append(title)
        lines.append("-" * len(title))
        lines.append(f"All {AR} intervals:")
        lines.append(describe(res[col]))
        hit = res.loc[res[col] > 0, col]
        if len(hit) > 0:
            lines.append(f"Only {AR} intervals with some overlap (>0%):")
            lines.append(describe(hit))
        else:
            lines.append(f"No {AR} intervals have any overlap here.\n")
        lines.append("Grouped:")
        lines.append(bin_counts(res[col]))
        lines.append("")

    summary_path = os.path.join(args.out, "summary.txt")
    with open(summary_path, "w") as f:
        f.write("\n".join(lines))

    # ---------- Histogram (optional) ----------
    plot_path = None
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 3, figsize=(15, 4), sharey=True)
        for ax, col, title in zip(
            axes,
            [col_foxp1, col_h3k4, col_either],
            [f"Covered by {FOXP1}", f"Covered by {H3K4}",
             f"Covered by {FOXP1} or {H3K4}"],
        ):
            ax.hist(res[col], bins=np.linspace(0, 100, 21),
                    edgecolor="white", color="#4C78A8")
            ax.set_title(title)
            ax.set_xlabel(f"% of {AR} interval overlapped")
        axes[0].set_ylabel(f"Number of {AR} intervals")
        fig.tight_layout()
        plot_path = os.path.join(args.out, "overlap_hist.png")
        fig.savefig(plot_path, dpi=150)
        fig.savefig(Path(plot_path).with_suffix('.pdf'))
    except ImportError:
        print("matplotlib not found, so skipping the histogram.", file=sys.stderr)

    print("\n".join(lines))
    print(f"\nWrote: {table_path}")
    print(f"Wrote: {summary_path}")
    if plot_path:
        print(f"Wrote: {plot_path}")


if __name__ == "__main__":
    main()