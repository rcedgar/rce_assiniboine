#!/usr/bin/env python3
"""Score distributions and tail precision under the three-way window labels.

Two panels, because the two questions a screen asks are different and a single
figure answering both is answering neither.

  left   where the three classes sit on the score. Clean positives and clean
         background are what the benchmark is built from; FLAGGED windows are
         drawn too, because the whole argument for excluding them is that they
         sit between the other two, and a reader should be able to check that
         rather than take it on trust.
  right  precision among the top N windows, which is the only thing a screen
         running at a threshold experiences. Plotted against N on a log axis so
         the tail, where N is small, gets the space it deserves; AUC and the
         bulk of the distribution are not informative about it, as this thread
         established three separate times.

The base rate is drawn as a reference on the right: precision below it means
the score is worse than flagging windows at random, and a curve that starts
high and decays toward it is what a working score looks like.

Colours are Okabe-Ito, colourblind-safe, and match the existing convention in
rbz_rbzness.py (TP blue, FP vermillion). The dataviz skill's own validator needs
node, which is not installed here, so the palette is taken from that published
set rather than re-derived.
"""

import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OK = {"pos": "#0072B2", "neg": "#D55E00", "flag": "#999999",
      "ref": "#4A4A4A"}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--scores", required=True,
                   help="TSV: label<TAB>score, label in pos/neg/flag")
    p.add_argument("--title", default="")
    p.add_argument("--png", required=True)
    p.add_argument("--curve-out")
    return p.parse_args()


def kde(x, grid, bw=None):
    """Gaussian KDE, hand-rolled so scipy is not required."""
    x = np.asarray(x, dtype=float)
    if bw is None:
        s = x.std(ddof=1) or 1.0
        bw = 1.06 * s * len(x) ** (-1 / 5)
    bw = max(bw, 1e-6)
    d = (grid[:, None] - x[None, :]) / bw
    return np.exp(-0.5 * d * d).sum(axis=1) / (len(x) * bw * np.sqrt(2 * np.pi))


def main():
    args = parse_args()
    groups = {"pos": [], "neg": [], "flag": []}
    with open(args.scores) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 2 or f[0] not in groups:
                continue
            groups[f[0]].append(float(f[1]))
    npos, nneg = len(groups["pos"]), len(groups["neg"])
    if not npos or not nneg:
        raise SystemExit("need both positives and background")
    base = npos / (npos + nneg)

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(11.5, 4.4))

    allv = np.concatenate([np.asarray(v) for v in groups.values() if v])
    lo, hi = np.percentile(allv, 0.2), np.percentile(allv, 99.8)
    grid = np.linspace(lo, hi, 400)
    label = {"pos": f"ribozyme window  (n={npos:,})",
             "neg": f"background  (n={nneg:,})",
             "flag": f"flagged, excluded  (n={len(groups['flag']):,})"}
    for k in ("neg", "flag", "pos"):
        if not groups[k]:
            continue
        y = kde(groups[k], grid)
        axL.plot(grid, y, color=OK[k], lw=2.0, label=label[k],
                 zorder=3 if k == "pos" else 2)
        axL.fill_between(grid, y, color=OK[k], alpha=0.12, lw=0)
    axL.set_xlabel("rbzness")
    axL.set_ylabel("density")
    axL.set_title("Score distribution by label", loc="left", fontsize=11)
    axL.legend(frameon=False, fontsize=8.5, loc="upper right")
    axL.spines[["top", "right"]].set_visible(False)
    axL.grid(axis="y", color="#DDDDDD", lw=0.6)
    axL.set_axisbelow(True)

    # right: precision among the top N, positives vs background only
    scored = sorted([(s, 1) for s in groups["pos"]] +
                    [(s, 0) for s in groups["neg"]], key=lambda t: -t[0])
    tp = 0
    ns, prec = [], []
    for i, (_, y) in enumerate(scored, 1):
        tp += y
        if i >= 10:
            ns.append(i)
            prec.append(tp / i)
    axR.axhline(base, color=OK["ref"], lw=1.4, ls=(0, (4, 3)), zorder=2)
    axR.annotate(f"base rate {base:.1%}", (ns[-1], base), xytext=(-4, 5),
                 textcoords="offset points", ha="right", fontsize=8.5,
                 color=OK["ref"])
    axR.plot(ns, prec, color=OK["pos"], lw=2.0, zorder=3)
    for target in (0.9, 0.7, 0.5):
        got = [n for n, p in zip(ns, prec) if p >= target]
        if got:
            n = max(got)
            r = sum(1 for s, y in scored[:n] if y) / npos
            axR.plot([n], [target], "o", ms=6, color=OK["pos"], zorder=4,
                     markeredgecolor="white", markeredgewidth=1.2)
            axR.annotate(f"{target:.0%} prec: {n:,} kept, recall {r:.0%}",
                         (n, target), xytext=(7, -2),
                         textcoords="offset points", fontsize=8.5,
                         color=OK["pos"])
    axR.set_xscale("log")
    axR.set_xlabel("windows kept, highest scoring first")
    axR.set_ylabel("precision")
    axR.set_ylim(0, 1.02)
    axR.set_title("Precision in the tail", loc="left", fontsize=11)
    axR.spines[["top", "right"]].set_visible(False)
    axR.grid(color="#DDDDDD", lw=0.6)
    axR.set_axisbelow(True)

    if args.title:
        fig.suptitle(args.title, x=0.005, ha="left", fontsize=12.5)
        fig.tight_layout(rect=(0, 0, 1, 0.94))
    else:
        fig.tight_layout()
    fig.savefig(args.png, dpi=150)
    print(f"wrote {args.png}")

    if args.curve_out:
        with open(args.curve_out, "w") as fh:
            print("n_kept\tprecision\trecall", file=fh)
            tp = 0
            for i, (_, y) in enumerate(scored, 1):
                tp += y
                if i >= 10 and (i < 100 or i % 25 == 0):
                    print(f"{i}\t{tp/i:.4f}\t{tp/npos:.4f}", file=fh)
        print(f"wrote {args.curve_out}")


if __name__ == "__main__":
    main()
