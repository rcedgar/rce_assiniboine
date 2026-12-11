#!/usr/bin/env python3
"""Plot the result of rod_window_cm_search.py and rod_window_mfe_zscore.py.

Three panels, the first two on the reference coordinates of the MSA figures:
  1  the cross arm CM test: for each window, in how many sequences its CM finds its
     partner arm, against the complementarity a partner hit gets for free,
  2  the MFE Z-score of each window folded on its own, each strand separately,
  3  conservation against the better of the two Z-scores, which is the pair of
     statistics that separates the ribozymes.

The annotated ribozymes are read from the GFF and only marked on the plots. They
are never used to find anything.
"""

import argparse
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from msa_pairing import choose_reference, read_msa
from visualize_msa_and_gff import read_gff, read_rotate

BLUE = "#1f5fa8"
ORANGE = "#d1621a"
GRAY = "#9aa0a6"
MARK = "#dfe3e6"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", required=True, help="directory written by the search")
    p.add_argument("--msa", required=True)
    p.add_argument("--gff", required=True, help="only to mark the known ribozymes")
    p.add_argument("--rotate")
    p.add_argument("--output", required=True)
    p.add_argument("--title", default="")
    return p.parse_args()


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def get_known_ribozymes(args):
    """(start, end, strand) of the ribozymes annotated on the reference sequence"""
    msa = read_msa(args.msa)
    is_gap = np.array([[c in "-." for c in seq] for _, seq in msa])
    acc = msa[choose_reference(is_gap)][0]
    start, strand = read_rotate(args.rotate)[acc] if args.rotate else (0, "+")
    if start or strand == "-":
        sys.exit(f"the reference {acc} is rotated, mapping is not implemented")
    feats, _ = read_gff(args.gff, {acc})
    return acc, sorted((a, b, s) for t, a, b, s, i in feats[acc] if t == "ribozyme")


def overlaps(w, a, b):
    """does the window overlap a-b by at least half of its length"""
    start, end = int(w["start"]), int(w["end"])
    return min(b, end) - max(a, start) >= 0.5 * (end - start)


def main():
    args = parse_args()
    windows = read_tsv(os.path.join(args.run, "windows.tsv"))
    acc, known = get_known_ribozymes(args)
    zpath = os.path.join(args.run, "mfe_zscore.tsv")
    z = {w["window"]: w for w in read_tsv(zpath)} if os.path.exists(zpath) else {}

    hits = {}
    for h in read_tsv(os.path.join(args.run, "hits.tsv")):
        if float(h["evalue"]) <= 0.01 and h["place"] == "partner":
            hits.setdefault(h["window"], []).append(h)
    for w in windows:
        found = hits.get(w["window"], [])
        w["partner_pct"] = 100 * len({h["target"] for h in found}) / int(
            w["sequences"])
        bits = sorted(float(h["bits"]) for h in found)
        w["partner_bits"] = bits[len(bits) // 2] if bits else 0.0
        w["mid"] = (int(w["start"]) + int(w["end"])) / 2
        w["ribozyme"] = next((s for a, b, s in known if overlaps(w, a, b)), "")
        for key in ("z_plus", "z_minus", "z_plus_se", "z_minus_se"):
            w[key] = float(z[w["window"]][key]) if z else 0.0
        w["z_best"] = min(w["z_plus"], w["z_minus"])
        w["z_strand"] = "+" if w["z_plus"] <= w["z_minus"] else "-"

    fig, axes = plt.subplots(3, 1, figsize=(11, 11),
                             gridspec_kw=dict(height_ratios=[1, 1, 1.25]))
    fig.subplots_adjust(hspace=0.55, top=0.93, bottom=0.07, left=0.1, right=0.98)
    if args.title:
        fig.suptitle(args.title, x=0.1, ha="left", fontsize=13)

    def mark(ax, label=True):
        top = ax.get_ylim()[1]
        for a, b, s in known:
            ax.axvspan(a, b, color=MARK, zorder=0, lw=0)
            if label:
                ax.text((a + b) / 2, top, f"ribozyme {s}", ha="center", va="top",
                        fontsize=8, color="#5f6368")

    def steps(ax, key, color):
        for w in windows:
            ax.plot([int(w["start"]), int(w["end"])], [float(w[key])] * 2,
                    color=color, lw=2, solid_capstyle="butt")

    ax = axes[0]
    ax.set_title("1. the cross arm test: does a window's CM find its partner arm "
                 "across the rod?", fontsize=10, loc="left")
    steps(ax, "complementarity", GRAY)
    steps(ax, "partner_pct", BLUE)
    ax.plot([], [], color=GRAY, lw=2,
            label="complementarity to the partner arm (% of letters)")
    ax.plot([], [], color=BLUE, lw=2,
            label="sequences where the CM finds the partner arm, E < 0.01 (%)")
    ax.set_ylim(-3, 100)
    ax.set_ylabel("complementarity, and\nsequences the CM hits (%)")
    ax.legend(fontsize=8, loc="upper left", frameon=False)
    mark(ax)

    ax = axes[1]
    ax.set_title("2. the window folded on its own, against a dinucleotide shuffle "
                 "of itself", fontsize=10, loc="left")
    steps(ax, "z_plus", BLUE)
    steps(ax, "z_minus", ORANGE)
    for w in windows:
        for key, color in (("z_plus", BLUE), ("z_minus", ORANGE)):
            ax.errorbar(w["mid"], w[key], yerr=w[key + "_se"], color=color, lw=1,
                        capsize=2)
    ax.plot([], [], color=BLUE, lw=2, label="plus strand")
    ax.plot([], [], color=ORANGE, lw=2, label="minus strand")
    ax.axhline(0, color="#000000", lw=0.8)
    ax.set_ylabel("MFE Z-score")
    ax.set_xlabel(f"position in {acc} (nt)")
    ax.legend(fontsize=8, loc="lower center", frameon=False, ncol=2)
    ax.invert_yaxis()
    mark(ax, label=False)

    for a in axes[:2]:
        a.set_xlim(0, max(int(w["end"]) for w in windows) + 20)
        a.spines[["top", "right"]].set_visible(False)

    ax = axes[2]
    ax.set_title("3. what separates the ribozymes: conservation, and folding better "
                 "than their own composition", fontsize=10, loc="left")
    plain = [w for w in windows if not w["ribozyme"]]
    rbz = [w for w in windows if w["ribozyme"]]
    ax.scatter([float(w["conservation"]) * 100 for w in plain],
               [w["z_best"] for w in plain], s=28, color=GRAY,
               label="other rod windows")
    ax.scatter([float(w["conservation"]) * 100 for w in rbz],
               [w["z_best"] for w in rbz], s=52, color=ORANGE, zorder=3,
               label="overlaps an annotated ribozyme")
    for w in rbz:
        ax.annotate(f"{w['start']}-{w['end']} ({w['z_strand']})",
                    (float(w["conservation"]) * 100, w["z_best"]),
                    textcoords="offset points", xytext=(8, -3), fontsize=8,
                    color=ORANGE)
    ax.set_xlim(right=ax.get_xlim()[1] + 2.5)
    ax.set_xlabel("nucleotide conservation of the window (%)")
    ax.set_ylabel("MFE Z-score, better strand")
    ax.invert_yaxis()
    ax.legend(fontsize=9, frameon=False, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)

    ranked = os.path.join(args.run, "ranked_windows.tsv")
    with open(ranked, "w") as f:
        f.write("rank\twindow\tstart\tend\tpartner_start\tpartner_end\t"
                "conservation\tcomplementarity\tcovariation\tz_plus\tz_minus\t"
                "partner_pct\tpartner_bits\tannotated_ribozyme\n")
        for i, w in enumerate(sorted(windows, key=lambda w: w["z_best"]), 1):
            f.write(f"{i}\t{w['window']}\t{w['start']}\t{w['end']}\t"
                    f"{w['partner_start']}\t{w['partner_end']}\t"
                    f"{float(w['conservation']) * 100:.1f}\t"
                    f"{float(w['complementarity']):.1f}\t"
                    f"{float(w['covariation']):.2f}\t{w['z_plus']:.2f}\t"
                    f"{w['z_minus']:.2f}\t{w['partner_pct']:.1f}\t"
                    f"{w['partner_bits']:.1f}\t{w['ribozyme'] or 'no'}\n")

    print(f"{sum(1 for w in windows if w['ribozyme'])} of {len(windows)} windows "
          f"overlap an annotated ribozyme by half their length")
    for key, name, sign in (("z_best", "MFE Z-score, better strand", 1),
                            ("conservation", "nucleotide conservation", -1),
                            ("complementarity", "complementarity", -1),
                            ("partner_bits", "partner arm bit score", -1),
                            ("partner_pct", "partner arm hit rate", -1)):
        order = sorted(windows, key=lambda w: sign * float(w[key]))
        ranks = [i for i, w in enumerate(order, 1) if w["ribozyme"]]
        top = ", ".join(f"{w['start']}-{w['end']}{'*' if w['ribozyme'] else ''}"
                        for w in order[:4])
        print(f"  by {name:28s} ribozyme windows rank {str(ranks):14s} "
              f"top 4: {top}")
    print(ranked)
    fig.savefig(args.output, dpi=130)
    print(args.output)


if __name__ == "__main__":
    main()
