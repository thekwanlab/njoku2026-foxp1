#!/usr/bin/env python3
"""
summarize_all_celltypes.py

Reads the overlap_table.tsv from every cell type folder made by
csar_disabled_by_foxp1.py, and draws three bar charts, one bar per cell type:

  1. % of celltype_specific_AR intervals overlapped by foxp1_binding
  2. % of celltype_specific_AR intervals overlapped by h3k4me1_down
  3. % of celltype_specific_AR intervals overlapped by either file
  4. % of celltype_specific_AR intervals overlapped by both files

In each chart the cell types are ordered left to right by increasing value.

"Overlapped" means at least one shared base. "Either" is a logical OR: the
interval overlaps foxp1_binding, or h3k4me1_down, or both. "Both" is a
logical AND: the interval overlaps foxp1_binding and also overlaps
h3k4me1_down (the two overlaps can be at different spots in the interval).

Usage:
    python3 summarize_all_celltypes.py --results_root figures/csar_foxp1_action

Output goes to <results_root>/all_celltypes/ unless you give --out.
"""

import argparse
import os
import sys
from pathlib import Path

import pandas as pd

FOXP1 = "foxp1_binding"
H3K4 = "h3k4me1_down"
AR = "celltype_specific_AR"


def load_celltype_counts(results_root):
    rows = []
    for name in sorted(os.listdir(results_root)):
        table = os.path.join(results_root, name, "overlap_table.tsv")
        if not os.path.isfile(table):
            continue
        df = pd.read_csv(table, sep="\t")
        has_foxp1 = df[f"pct_{FOXP1}"] > 0
        has_h3k4 = df[f"pct_{H3K4}"] > 0
        has_either = has_foxp1 | has_h3k4  # logical OR
        has_both = has_foxp1 & has_h3k4    # logical AND
        n = len(df)
        rows.append(
            {
                "celltype": name,
                f"n_{AR}": n,
                f"n_overlapped_by_{FOXP1}": int(has_foxp1.sum()),
                f"n_overlapped_by_{H3K4}": int(has_h3k4.sum()),
                "n_overlapped_by_either": int(has_either.sum()),
                "n_overlapped_by_both": int(has_both.sum()),
                f"pct_overlapped_by_{FOXP1}": 100 * has_foxp1.sum() / n,
                f"pct_overlapped_by_{H3K4}": 100 * has_h3k4.sum() / n,
                "pct_overlapped_by_either": 100 * has_either.sum() / n,
                "pct_overlapped_by_both": 100 * has_both.sum() / n,
            }
        )
    if not rows:
        sys.exit(f"ERROR: no <celltype>/overlap_table.tsv files found in {results_root}")
    return pd.DataFrame(rows)


def bar_chart(summary, column, title, color, out_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = summary.sort_values(column, ascending=True)
    fig, ax = plt.subplots(figsize=(max(8, 0.55 * len(d) + 2), 5))
    ax.bar(d["celltype"], d[column], color=color, edgecolor="white")
    ax.set_ylabel(f"% of {AR} intervals")
    ax.set_title(title)
    ax.set_ylim(0, max(d[column].max() * 1.12, 1))
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    for x, v in enumerate(d[column]):
        ax.text(x, v, f"{v:.1f}", ha="center", va="bottom", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    fig.savefig(Path(out_path).with_suffix('.pdf'))
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results_root", required=True,
                   help="folder holding one sub-folder per cell type")
    p.add_argument("--out", default=None,
                   help="output folder (default: <results_root>/all_celltypes)")
    args = p.parse_args()

    out = args.out or os.path.join(args.results_root, "all_celltypes")
    os.makedirs(out, exist_ok=True)

    summary = load_celltype_counts(args.results_root)
    summary = summary.sort_values("celltype").round(2)
    table_path = os.path.join(out, "celltype_overlap_summary.tsv")
    summary.to_csv(table_path, sep="\t", index=False)

    charts = [
        (f"pct_overlapped_by_{FOXP1}",
         f"{AR} intervals overlapped by {FOXP1}",
         "#4C78A8", f"bar_{FOXP1}.png"),
        (f"pct_overlapped_by_{H3K4}",
         f"{AR} intervals overlapped by {H3K4}",
         "#E4864A", f"bar_{H3K4}.png"),
        ("pct_overlapped_by_either",
         f"{AR} intervals overlapped by {FOXP1} or {H3K4} (either)",
         "#54A24B", "bar_either.png"),
        ("pct_overlapped_by_both",
         f"{AR} intervals overlapped by both {FOXP1} and {H3K4}",
         "#B279A2", "bar_both.png"),
    ]
    for column, title, color, fname in charts:
        path = os.path.join(out, fname)
        bar_chart(summary, column, title, color, path)
        print(f"Wrote: {path}")
    print(f"Wrote: {table_path}")


if __name__ == "__main__":
    main()