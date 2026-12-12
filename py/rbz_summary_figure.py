#!/usr/bin/env python3
"""One figure for the main rbzness result: separation, and precision in the tail.

Left: the two distributions. Every window from dez and from the ROD background
is one observation, labelled only by whether it contains a known ribozyme.
Density on a LOG axis over the full range, because clipping the x axis to a
percentile hides the tail, which is the half of the story the right panel is
about.

Right: precision against the rbzness threshold. AUC 0.72 is a bulk statistic
and understates what matters, because a screen only uses the top of the
ranking, exactly as with a BLAST E-value: most true positives score
unremarkably and are swamped, yet the high-scoring tail is almost all real.

On the prior. The quantity to reason about is the fraction of RODS carrying a
ribozyme pair, and it is small. Measured in this project's ROD background,
1 of 258 dereplicated clusters contains a known ribozyme, 0.39%; in the
undereplicated high-identity clusters it was 28 of 645, 4.3%. So the curves are
drawn at 10%, 1% and 0.1% of rods, which spans both estimates.

Precision is a per-window quantity, so the rod fraction is converted:

    window prior  =  fraction of rods carrying a ribozyme  x  0.231

A rod is cut into many overlapping windows and only some cover its ribozyme.
The factor is measured on dez, where all 129 families hold a ribozyme and
4,116 of 17,784 windows are true positives.

The FP set is the CM-negative background, which is conservative: those windows
come from clusters more conserved than dez's, so they score higher than dez's
own negatives and inflate the apparent false-positive rate.
"""

import argparse
import os
import sys

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbz_rbzness as rz                                    # noqa: E402
import rbz_precision_weights as pw                          # noqa: E402

OKABE = ["#0072B2", "#D55E00", "#009E73"]
TP_FRAC_IN_FAMILY = 0.231      # measured: TP share of a ribozyme-bearing
                               # family's windows; the rod -> window conversion
BG_ROD_RATE = 1 / 258.0        # measured in the d85 ROD background


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--background", default="dez_rbz_background_null/d85")
    p.add_argument("--rod-priors", default="0.10,0.01,0.001",
                   help="fractions of RODS carrying a ribozyme pair")
    p.add_argument("--png", default="dez_window_grid/rbzness_summary.png")
    return p.parse_args()


def main():
    args = parse_args()
    obs = pw.scored_windows(args)
    tp_all = [v for v in obs if v["tp"]]
    fp_all = [v for v in obs if not v["tp"]]
    rods = [float(x) for x in args.rod_priors.split(",")]

    T_all = np.array([v["rbzness"] for v in tp_all])
    F_all = np.array([v["rbzness"] for v in fp_all])
    T = np.array([v["rbzness"] for v in tp_all if v["source"] == "dez"])
    F = np.array([v["rbzness"] for v in fp_all if v["source"] == "background"])
    a = rz.auc(T_all, F_all)

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.9))

    # ---- left: the two distributions
    ax = axes[0]
    lo = float(np.percentile(np.concatenate([T_all, F_all]), 0.5))
    hi = float(max(T_all.max(), F_all.max()))
    bins = np.linspace(lo, hi, 60)
    ax.hist(F_all, bins=bins, density=True, histtype="step", linewidth=1.5,
            color=OKABE[1], label=f"no ribozyme ({len(F_all):,})")
    ax.hist(T_all, bins=bins, density=True, histtype="step", linewidth=1.5,
            color=OKABE[0], label=f"has a ribozyme ({len(T_all):,})")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_xlabel("rbzness", fontsize=9)
    ax.set_ylabel("probability density (log)", fontsize=9)
    ax.set_title("Overlap in the bulk,\nseparation in the tail", fontsize=10)
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")
    ax.annotate(f"AUC {a:.2f}", xy=(0.96, 0.66), xycoords="axes fraction",
                fontsize=9, ha="right", va="top")

    # ---- right: precision in the tail
    ax = axes[1]
    grid = np.linspace(float(np.percentile(F, 1)), float(T.max()), 400)
    rec = np.array([(T >= s).mean() for s in grid])
    fpr = np.array([(F >= s).mean() for s in grid])
    keep = (rec > 0) & (fpr > 0)
    for c, rod in zip(OKABE, rods):
        p = rod * TP_FRAC_IN_FAMILY
        pr = p * rec / (p * rec + (1 - p) * fpr)
        ax.plot(grid[keep], pr[keep], color=c, linewidth=2.0,
                label=f"{rod:.1%} of rods")
    ax.set_ylim(0, 1.03)
    # The curve stops where the background runs out: above the highest-scoring
    # of the FP windows the false-positive rate is 0/n, so precision there can
    # be bounded but not estimated.
    xmax = float(grid[keep].max())
    ax.axvline(xmax, color="#999999", linewidth=1.0, linestyle=":")
    ax.set_xlabel("rbzness threshold", fontsize=9)
    ax.set_ylabel("precision", fontsize=9)
    ax.set_title("Precision depends strongly\non how rare ribozymes are",
                 fontsize=10)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left",
              title="rods carrying\na ribozyme pair", title_fontsize=7.5)
    ax.annotate(f"no FP window\nscores above {F.max():.0f}",
                xy=(xmax, 0.31), xytext=(xmax - 0.5, 0.31), fontsize=7,
                ha="right", va="center", color="#555555")

    for ax in axes:
        ax.grid(alpha=0.15, linewidth=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    fig.suptitle("rbzness: weak separation overall, strong in the tail",
                 fontsize=11)
    # Captions sit in a reserved strip in FIGURE coordinates; in axes
    # coordinates they collide with the x label, which tight_layout ignores.
    fig.tight_layout(rect=(0, 0.19, 1, 0.96))
    fig.text(0.5, 0.145,
             "Left: every window from dez and the ROD background, labelled "
             "only by whether it holds a known ribozyme.\n"
             "Right: prior is the fraction of RODS carrying a ribozyme pair. "
             "Measured in the ROD background, 1 of 258\n"
             "clusters (0.4%); in undereplicated clusters, 4.3%. Per-window "
             "prior = 0.231 $\\times$ that, since only 23% of a\n"
             "ribozyme-bearing family's windows cover it. FP set is the "
             "CM-negative background.",
             fontsize=7.5, ha="center", va="top", color="#444444")
    fig.savefig(args.png, dpi=150)

    print(f"AUC {a:.3f} over {len(T_all):,} TP and {len(F_all):,} FP windows")
    print(f"measured ROD background rate: {BG_ROD_RATE:.3%} of clusters\n")
    hdr = "".join(f"{f'{r:.1%} rods':>12}" for r in rods)
    print(f"{'rbzness':>8}{'recall':>8}{'enrich':>9}{hdr}")
    for s in (2, 4, 6, 8, 10):
        r = float((T >= s).mean())
        f = float((F >= s).mean())
        if f <= 0:
            continue
        row = []
        for rod in rods:
            p = rod * TP_FRAC_IN_FAMILY
            row.append(p * r / (p * r + (1 - p) * f))
        print(f"{s:>8}{r:>8.3f}{r / f:>8.0f}x"
              + "".join(f"{x:>12.3f}" for x in row))
    print(f"\nwrote {args.png}")


if __name__ == "__main__":
    main()
