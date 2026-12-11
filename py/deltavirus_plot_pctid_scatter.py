#!/usr/bin/env python3
"""Scatterplot of usearch vs circuclust % identity for sequence pairs found by both.

Self-hits are excluded. A-B and B-A count as one pair (mean of the two
directions). If a query-target pair is reported twice, the best hit is used.
Needs matplotlib (conda env std).

    python deltavirus_plot_pctid_scatter.py usearch.tsv circuclust.tsv out.png
"""

import statistics
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_pairs(path, query_col):
    """(acc1, acc2) sorted -> pctid; target and pctid follow the query column."""
    best = {}
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            q = fields[query_col].split()[0]
            t = fields[query_col + 1].split()[0]
            if q != t:
                pctid = float(fields[query_col + 2])
                best[q, t] = max(pctid, best.get((q, t), 0))
    pairs = {}
    for (q, t), pctid in best.items():
        pairs.setdefault(tuple(sorted((q, t))), []).append(pctid)
    return {k: statistics.mean(v) for k, v in pairs.items()}


def main():
    usearch_tsv, circuclust_tsv, out_png = sys.argv[1:]
    u = read_pairs(usearch_tsv, 0)
    c = read_pairs(circuclust_tsv, 1)
    shared = sorted(u.keys() & c.keys())
    x = [u[k] for k in shared]
    y = [c[k] for k in shared]
    r = statistics.correlation(x, y)

    diffs = [b - a for a, b in zip(x, y)]
    print(f"pairs: usearch {len(u)}, circuclust {len(c)}, both {len(shared)}")
    print(f"Pearson r = {r:.4f}")
    print(f"circuclust - usearch: mean {statistics.mean(diffs):.2f}, "
          f"median {statistics.median(diffs):.2f}, "
          f"min {min(diffs):.1f}, max {max(diffs):.1f}")
    print("largest differences (usearch, circuclust):")
    for k in sorted(shared, key=lambda k: -abs(c[k] - u[k]))[:5]:
        print(f"  {k[0]} {k[1]} {u[k]:.1f} {c[k]:.1f}")

    lo = min(x + y) - 1
    hi = 100.5
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.plot([lo, hi], [lo, hi], color="#898781", lw=1, ls="--", zorder=1)
    ax.annotate("y = x", (lo + 1.5, lo + 1.5), xytext=(8, -8),
                textcoords="offset points", color="#52514e", va="top")
    ax.scatter(x, y, s=20, color="#2a78d6", alpha=0.3, linewidths=0, zorder=2)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.grid(color="#e1e0d9", lw=0.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("usearch identity (%)")
    ax.set_ylabel("circuclust identity (%)")
    ax.set_title(f"Deltavirus pairwise identity, Pearson r = {r:.3f}\n"
                 f"(n = {len(shared)} pairs found by both, self-hits excluded)",
                 fontsize=12)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
