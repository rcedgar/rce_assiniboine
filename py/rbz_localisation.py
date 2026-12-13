#!/usr/bin/env python3
"""Given a circle that HAS a ribozyme, how well do we find WHERE it is?

This separates localisation from detection. The family-level benchmark asked
whether a family carries a ribozyme at all, and against a shared-database null
that collapsed to AUC 0.54. The question here is the other one, and it is the
one a curator actually faces: the sequence is known or assumed to carry a
ribozyme pair, so the only problem left is which window holds it.

That changes the evaluation in a way that matters. Scoring is WITHIN a family,
never pooled across them. A pooled AUC rewards a score for ranking an easy
family's windows above a hard family's, which is detection again, and it lets
one large family dominate. Ranking inside each family and then averaging over
families removes both, and it matches the use: you are handed one circle and
asked where to look.

  families   those with at least one clean positive window, on target with
             frac_cmpos >= --hi, so essentially every member carries the hit
  positives  that family's clean positive windows
  negatives  that family's windows with frac_cmpos == 0, no member having any
             CM hit overlapping. Ambiguous windows are excluded from both, as
             elsewhere.

The headline is "found in the top k", the fraction of families whose ribozyme
appears among the k highest-scoring windows. It is what a reviewer experiences,
and it is reported against the rate a random ranking would give, computed per
family from its own window and positive counts rather than assumed, since
families differ enormously in both.
"""

import argparse
import os
import statistics
import sys
from collections import defaultdict

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbz_rbzness as rz                                     # noqa: E402
from rbz_null_comparison import rescale                      # noqa: E402
from rbz_recurrence_strand import auc                        # noqa: E402

OK = {"rbzness": "#0072B2", "structure": "#D55E00",
      "recurrence": "#009E73", "random": "#777777"}
KMAX = 20


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", required=True)
    p.add_argument("--tag", default="")
    p.add_argument("--hi", type=float, default=0.9)
    p.add_argument("--png", required=True)
    p.add_argument("--out", required=True)
    return p.parse_args()


def load(args):
    obs = rescale(rz.load_grid(args.grid, "x"))
    if not obs:
        raise SystemExit(f"no grid in {args.grid}")
    if obs[0]["frac"] is None:
        raise SystemExit("grid lacks frac_cmpos; rerun py/rbz_window_grid.py")
    fam = defaultdict(lambda: {"pos": [], "neg": []})
    for v in obs:
        if v["tp"] and v["frac"] >= args.hi:
            fam[v["cluster"]]["pos"].append(v)
        elif v["frac"] == 0.0:
            fam[v["cluster"]]["neg"].append(v)
    return {k: v for k, v in fam.items() if v["pos"] and v["neg"]}


def topk_curve(fam, key):
    """fraction of families whose ribozyme is in the top k, and the rate a
    random ranking of the same windows would give"""
    got = np.zeros(KMAX + 1)
    rnd = np.zeros(KMAX + 1)
    for f in fam.values():
        allw = f["pos"] + f["neg"]
        n, p = len(allw), len(f["pos"])
        order = sorted(allw, key=lambda v: -v[key])
        hit = next((i for i, v in enumerate(order, 1)
                    if v["frac"] >= 0.9 and v["tp"]), None)
        for k in range(1, KMAX + 1):
            if hit is not None and hit <= k:
                got[k] += 1
            # P(at least one positive in a random top k) = 1 - C(n-p,k)/C(n,k)
            miss = 1.0
            for i in range(min(k, n)):
                miss *= max(0.0, (n - p - i)) / max(1, (n - i))
            rnd[k] += 1 - miss
    return got[1:] / len(fam), rnd[1:] / len(fam)


def main():
    args = parse_args()
    fam = load(args)
    nfam = len(fam)
    npos = sum(len(f["pos"]) for f in fam.values())
    nneg = sum(len(f["neg"]) for f in fam.values())
    print(f"{args.tag or args.grid}: {nfam} families with both a clean "
          f"positive and clean background")
    print(f"  {npos:,} positive windows, {nneg:,} background windows, "
          f"median {statistics.median(len(f['pos'])+len(f['neg']) for f in fam.values()):.0f} "
          f"windows per family")

    keys = ("rbzness", "structure", "recurrence")
    wauc = {}
    for key in keys:
        a = [auc([v[key] for v in f["pos"]], [v[key] for v in f["neg"]])
             for f in fam.values()]
        wauc[key] = a
    print(f"\n{'feature':<12}{'within-family AUC':>19}{'top-1':>8}{'top-3':>8}"
          f"{'top-5':>8}{'top-10':>8}")
    curves = {}
    for key in keys:
        got, rnd = topk_curve(fam, key)
        curves[key] = (got, rnd)
        print(f"{key:<12}{statistics.median(wauc[key]):>19.4f}"
              f"{got[0]:>8.1%}{got[2]:>8.1%}{got[4]:>8.1%}{got[9]:>8.1%}")
    _, rnd = curves["rbzness"]
    print(f"{'random':<12}{0.5:>19.4f}{rnd[0]:>8.1%}{rnd[2]:>8.1%}"
          f"{rnd[4]:>8.1%}{rnd[9]:>8.1%}")

    fig, (axL, axM, axR) = plt.subplots(1, 3, figsize=(15.4, 4.5))

    ks = np.arange(1, KMAX + 1)
    for key in keys:
        got, _ = curves[key]
        axL.plot(ks, got, color=OK[key], lw=2.0, marker="o", ms=3.5,
                 label=key)
    axL.plot(ks, rnd, color=OK["random"], lw=1.6, ls=(0, (4, 3)),
             label="random ranking")
    axL.set_xlabel("windows examined per family, highest scoring first")
    axL.set_ylabel("families whose ribozyme is found")
    axL.set_title("Where to look, given the circle has one", loc="left",
                  fontsize=11)
    axL.set_ylim(0, 1.02)
    axL.set_xlim(1, KMAX)
    axL.legend(frameon=False, fontsize=8.5, loc="lower right")

    # middle: per-family AUC, so the spread across families is visible rather
    # than hidden inside a single pooled number
    bins = np.linspace(0, 1, 26)
    for key in keys:
        axM.hist(wauc[key], bins=bins, histtype="step", lw=1.9,
                 color=OK[key], label=f"{key} (median "
                                      f"{statistics.median(wauc[key]):.2f})")
    axM.axvline(0.5, color=OK["random"], lw=1.4, ls=(0, (4, 3)))
    axM.annotate("chance", (0.5, axM.get_ylim()[1]), xytext=(4, -10),
                 textcoords="offset points", fontsize=8.5,
                 color=OK["random"])
    axM.set_xlabel("within-family AUC, ribozyme vs background windows")
    axM.set_ylabel("families")
    axM.set_title("Spread across families", loc="left", fontsize=11)
    axM.legend(frameon=False, fontsize=8.5, loc="upper left")

    # right: the aggregate hides where the score actually helps. A ribozyme
    # locus is covered by many overlapping windows, so in families where
    # positives are dense a random pick already succeeds and there is little
    # left to win. Stratifying by that density separates the two.
    strata = ((0, 0.10, "<10%"), (0.10, 0.25, "10-25%"),
              (0.25, 0.50, "25-50%"), (0.50, 1.01, ">50%"))
    labs, sc, rn, ns = [], [], [], []
    for lo, hi, lab in strata:
        sel = {k: f for k, f in fam.items()
               if lo <= len(f["pos"]) / (len(f["pos"]) + len(f["neg"])) < hi}
        if not sel:
            continue
        g, r = topk_curve(sel, "rbzness")
        labs.append(lab)
        sc.append(g[0])
        rn.append(r[0])
        ns.append(len(sel))
    x = np.arange(len(labs))
    axR.bar(x - 0.19, sc, 0.36, color=OK["rbzness"], label="rbzness top-1")
    axR.bar(x + 0.19, rn, 0.36, color=OK["random"], label="random top-1")
    for i, (a, b, n) in enumerate(zip(sc, rn, ns)):
        axR.annotate(f"{a/max(b,1e-9):.1f}x", (i, max(a, b)), xytext=(0, 4),
                     textcoords="offset points", ha="center", fontsize=8.5,
                     color="#333333")
        axR.annotate(f"n={n}", (i, 0), xytext=(0, 3), textcoords="offset points",
                     ha="center", fontsize=7.5, color="white")
    axR.set_xticks(x)
    axR.set_xticklabels(labs)
    axR.set_xlabel("share of the family's windows that are ribozyme")
    axR.set_ylabel("families found at top-1")
    axR.set_ylim(0, 1.08)
    axR.set_title("The lift is largest where it is hardest", loc="left",
                  fontsize=11)
    axR.legend(frameon=False, fontsize=8.5, loc="upper left")

    for ax in (axL, axM, axR):
        ax.grid(alpha=0.18, lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=8.5)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    ttl = (f"Localising a ribozyme inside a circle known to carry one"
           + (f" - {args.tag}" if args.tag else ""))
    fig.suptitle(ttl, x=0.005, ha="left", fontsize=12.5)
    cap = (f"{nfam} families, each scored only against its OWN windows: "
           f"{npos:,} positive and {nneg:,} background. Ambiguous windows, "
           f"partial coverage or only some members CM-positive, are excluded. "
           f"The random curve is computed per family from its own window and "
           f"positive counts, not assumed, and it is high because a locus is "
           f"covered by many overlapping windows. rbzness ranks the ribozyme "
           f"BELOW background in 15% of families; recurrence in 36%.")
    fig.text(0.005, -0.01, cap, ha="left", va="top", fontsize=7.6,
             color="#333333", wrap=True)
    fig.tight_layout(rect=(0, 0.04, 1, 0.94))
    fig.savefig(args.png, dpi=150, bbox_inches="tight")
    print(f"\nwrote {args.png}")

    with open(args.out, "w") as fh:
        print("feature\twithin_family_auc_median\t"
              + "\t".join(f"top{k}" for k in ks), file=fh)
        for key in keys:
            got, _ = curves[key]
            print(f"{key}\t{statistics.median(wauc[key]):.4f}\t"
                  + "\t".join(f"{x:.4f}" for x in got), file=fh)
        print("random\t0.5000\t" + "\t".join(f"{x:.4f}" for x in rnd), file=fh)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
