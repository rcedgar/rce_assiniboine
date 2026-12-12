#!/usr/bin/env python3
"""The rbzness result stated in the unit that counts: the rod family.

Windows are an implementation detail inside the algorithm. What a user of this
pipeline gets is a verdict on a FAMILY of rods -- a cluster of related circular
contigs -- so that is the unit to score and to quote precision in. Each family
here stands for a median of 11 rods: 129 dez families covering 2,000 rods, and
258 ROD background families covering 3,889.

A family's score is its best window's rbzness. Its label is whether it holds a
known ribozyme: 130 of the 387 families do, 129 dez and 1 background.

Restating at this unit changes the result in both directions, and the second
change is the important one:

  - Recall rises sharply. At rbzness 10, 40% of ribozyme-bearing families are
    recovered, against 5.7% of ribozyme windows, because a family only needs
    one good window.
  - Enrichment collapses, from 259x at the window level to 17x. A family gets
    about 100 windows' worth of chances to throw a high score, so the
    window-level figure was flattered by multiple testing across windows that
    a per-window view never charged for.

The prior is the fraction of rod families carrying a ribozyme pair, and it is
small. Measured in this project's background, 1 of 258 dereplicated ROD
clusters, 0.39%; in the undereplicated high-identity clusters, 28 of 645, 4.3%.

A hard limit of this background: 257 negative families resolve a
false-positive rate no finer than 1/257, 0.4%. Precision at a realistic prior
depends on the FP rate well below that, so the right-hand curves are
extrapolations beyond rbzness 12 and the figure stops where the data stops.
"""

import argparse
import os
import sys
from collections import defaultdict

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbz_rbzness as rz                                    # noqa: E402
import rbz_precision_weights as pw                          # noqa: E402

OKABE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7"]
BG_FAMILY_RATE = 1 / 258.0     # measured in the d85 ROD background


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--background", default="dez_rbz_background_null/d85")
    p.add_argument("--priors", default="0.10,0.01,0.004,0.001",
                   help="fractions of rod families carrying a ribozyme pair")
    p.add_argument("--png", default="dez_window_grid/rbzness_summary.png")
    p.add_argument("--out", default="dez_window_grid/rbzness_by_family.tsv")
    return p.parse_args()


def main():
    args = parse_args()
    obs = pw.scored_windows(args)
    priors = [float(x) for x in args.priors.split(",")]

    best, has_rbz = defaultdict(lambda: -99.0), defaultdict(bool)
    for v in obs:
        c = v["cluster"]
        best[c] = max(best[c], v["rbzness"])
        has_rbz[c] |= v["tp"]
    P = np.array([best[c] for c in best if has_rbz[c]])
    N = np.array([best[c] for c in best if not has_rbz[c]])
    a = rz.auc(P, N)

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.9))

    # ---- left: the two distributions, one observation per family
    ax = axes[0]
    bins = np.linspace(float(min(P.min(), N.min())),
                       float(max(P.max(), N.max())), 26)
    ax.hist(N, bins=bins, density=True, histtype="step", linewidth=1.6,
            color=OKABE[1], label=f"no ribozyme ({len(N)})")
    ax.hist(P, bins=bins, density=True, histtype="step", linewidth=1.6,
            color=OKABE[0], label=f"has a ribozyme ({len(P)})")
    ax.set_xlabel("family's best-window rbzness", fontsize=9)
    ax.set_ylabel("probability density", fontsize=9)
    ax.set_title("Rod families separate\nbetter than windows do", fontsize=10)
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")
    ax.annotate(f"AUC {a:.2f}", xy=(0.96, 0.62), xycoords="axes fraction",
                fontsize=9, ha="right", va="top")

    # ---- right: precision, per family, at family-level priors
    ax = axes[1]
    # Stop where the background runs out. With 257 negative families the FP
    # rate is resolvable no finer than 1/257; beyond that precision would be
    # extrapolation, so the curve ends rather than climbing on no data.
    hi = float(np.sort(N)[-2])
    grid = np.linspace(float(np.percentile(N, 1)), hi, 300)
    rec = np.array([(P >= s).mean() for s in grid])
    fpr = np.array([(N >= s).mean() for s in grid])
    keep = (rec > 0) & (fpr > 0)
    for c, p in zip(OKABE, priors):
        pr = p * rec / (p * rec + (1 - p) * fpr)
        lw = 2.4 if abs(p - 0.004) < 1e-9 else 1.6
        lab = f"{p:.1%}" + (" (measured)" if abs(p - 0.004) < 1e-9 else "")
        ax.plot(grid[keep], pr[keep], color=c, linewidth=lw, label=lab)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel("rbzness threshold", fontsize=9)
    ax.set_ylabel("precision (per rod family)", fontsize=9)
    ax.set_title("Precision at a realistic prior\nis the open problem",
                 fontsize=10)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left",
              title="rod families carrying\na ribozyme pair",
              title_fontsize=7.5)
    ax.annotate("background exhausted:\nonly 257 negatives",
                xy=(hi, 0.50), xytext=(hi, 0.50), fontsize=7,
                ha="right", va="center", color="#555555")

    for ax in axes:
        ax.grid(alpha=0.15, linewidth=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    fig.suptitle("rbzness, per rod family", fontsize=11)
    fig.tight_layout(rect=(0, 0.19, 1, 0.96))
    fig.text(0.5, 0.145,
             "One observation per rod family: a cluster of related circular "
             "contigs, median 11 rods, scored by its best window.\n"
             "387 families, 130 holding a known ribozyme. Negatives are the "
             "CM-negative ROD background. Prior is the fraction of\n"
             "families carrying a ribozyme pair; measured in that background, "
             "1 of 258 (0.4%). Per family, enrichment is 17x at\n"
             "rbzness 10, not the 259x a per-window view reports, which "
             "ignored multiple testing across a family's windows.",
             fontsize=7.5, ha="center", va="top", color="#444444")
    fig.savefig(args.png, dpi=150)

    print(f"unit = rod family. {len(P)} with a ribozyme, {len(N)} without")
    print(f"AUC {a:.3f}   median best rbzness {np.median(P):+.2f} vs "
          f"{np.median(N):+.2f}")
    print(f"measured background rate {BG_FAMILY_RATE:.2%} of families\n")
    hdr = "".join(f"{f'{p:.1%}':>11}" for p in priors)
    print(f"{'rbzness':>8}{'called':>8}{'recall':>8}{'FPrate':>9}"
          f"{'enrich':>8}{hdr}")
    rows = []
    for t in (2, 4, 6, 8, 10, 12):
        r = float((P >= t).mean())
        f = float((N >= t).mean())
        called = int((P >= t).sum() + (N >= t).sum())
        if f <= 0:
            continue
        precs = [p * r / (p * r + (1 - p) * f) for p in priors]
        print(f"{t:>8}{called:>8}{r:>8.3f}{f:>9.4f}{r / f:>7.0f}x"
              + "".join(f"{x:>11.3f}" for x in precs))
        rows.append((t, called, r, f, r / f, precs))

    with open(args.out, "w") as fh:
        print("threshold\tfamilies_called\trecall\tfp_rate\tenrichment\t"
              + "\t".join(f"precision_prior{p:g}" for p in priors), file=fh)
        for t, called, r, f, e, precs in rows:
            print(f"{t}\t{called}\t{r:.4f}\t{f:.5f}\t{e:.2f}\t"
                  + "\t".join(f"{x:.4f}" for x in precs), file=fh)
    print(f"\nwrote {args.png}\nwrote {args.out}")


if __name__ == "__main__":
    main()
