#!/usr/bin/env python3
"""Cluster size distributions: what the expensive clustering actually buys.

The end-to-end A/B showed the diverse clustering halves the false-positive rate
and nearly doubles rare-family excess, while overall sensitivity is close to a
wash. This figure shows the structural reason, which is not about the identity
spread within a cluster (that is nearly identical between the two methods) but
about how the sequences are apportioned.

Left:  size against rank, sorted decreasing, log y. The horizontal line is
       --min-size, below which a cluster is unusable for building an alignment.
Right: cumulative sequences held in clusters of at least a given size, which is
       how much of the dataset ever reaches a usable alignment.
"""

import argparse
import csv
import os
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--uclust", default="dez_cluster_quality/uclust60.tsv")
    p.add_argument("--members", default="dez_denovo/min_id60/dez.members.tsv")
    p.add_argument("--min-size", type=int, default=8)
    p.add_argument("--total", type=int, default=10944,
                   help="sequences available to both methods")
    p.add_argument("--outdir", default="dez_cluster_quality")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    uc = defaultdict(int)
    for line in open(args.uclust):
        f = line.rstrip("\n").split("\t")
        if not f:
            continue
        if f[0] == "C":
            uc[f[1]] += 1
        elif f[0] == "H" and len(f) >= 3:
            uc[f[2]] += 1
    u = sorted(uc.values(), reverse=True)

    dv = defaultdict(int)
    for r in csv.DictReader(open(args.members), delimiter="\t"):
        if r["role"] != "redundant":
            dv[r["cluster"]] += 1
    d = sorted(dv.values(), reverse=True)

    out = os.path.join(args.outdir, "cluster_sizes.tsv")
    with open(out, "w") as f:
        print("method\trank\tsize", file=f)
        for name, v in (("uclust", u), ("diverse", d)):
            for i, s in enumerate(v, 1):
                print(f"{name}\t{i}\t{s}", file=f)

    print(f"{'method':<9}{'clusters':>9}{'singletons':>12}{'max':>6}"
          f"{'>=8':>6}{'seqs in >=8':>13}{'% of data':>11}")
    for name, v in (("uclust", u), ("diverse", d)):
        big = [x for x in v if x >= args.min_size]
        print(f"{name:<9}{len(v):>9}{sum(1 for x in v if x == 1):>12}"
              f"{max(v):>6}{len(big):>6}{sum(big):>13}"
              f"{100 * sum(big) / args.total:>10.1f}%")
    print(f"\ntop 12 sizes")
    print(f"  uclust : {u[:12]}")
    print(f"  diverse: {d[:12]}")
    plot(u, d, args)


def plot(u, d, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
    cu, cd = "#b5651d", "#1f6f8b"

    ax[0].step(range(1, len(u) + 1), u, where="post", color=cu, lw=1.6,
               label=f"circuclust -cluster  ({len(u)} clusters)")
    ax[0].step(range(1, len(d) + 1), d, where="post", color=cd, lw=1.8,
               label=f"msa_diverse_clusters  ({len(d)} clusters)")
    ax[0].axhline(args.min_size, ls="--", lw=1.0, color="0.35")
    ax[0].text(1.25, args.min_size * 1.12,
               f"min usable size = {args.min_size}", fontsize=8, color="0.3")
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xlabel("cluster rank (largest first)", fontsize=9)
    ax[0].set_ylabel("cluster size (sequences)", fontsize=9)
    ax[0].set_title("Size against rank", fontsize=10)
    ax[0].legend(fontsize=8, frameon=False)
    ax[0].tick_params(labelsize=8)

    xs = list(range(1, 60))
    for v, c, lab in ((u, cu, "circuclust -cluster"),
                      (d, cd, "msa_diverse_clusters")):
        ys = [sum(x for x in v if x >= s) for s in xs]
        ax[1].plot(xs, ys, color=c, lw=1.8, label=lab)
    ax[1].axvline(args.min_size, ls="--", lw=1.0, color="0.35")
    ax[1].set_xlabel("minimum cluster size", fontsize=9)
    ax[1].set_ylabel("sequences in clusters at least that large", fontsize=9)
    ax[1].set_title(f"How much of the {args.total:,}-sequence set stays usable",
                    fontsize=10)
    ax[1].legend(fontsize=8, frameon=False)
    ax[1].tick_params(labelsize=8)
    ax[1].grid(alpha=0.25, lw=0.5)

    fig.suptitle("Where the two clustering methods differ: apportionment, "
                 "not identity spread", fontsize=11.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    png = os.path.join(args.outdir, "cluster_sizes.png")
    fig.savefig(png, dpi=165)
    print(f"\nwrote {png}")


if __name__ == "__main__":
    main()
