#!/usr/bin/env python3
"""rbzness per family under the old null and the new one, side by side.

rbzness_summary.png scored 130 ribozyme-bearing families against 257 CM-negative
ROD families and ended with the limit written into its own caption: 257
negatives resolve a false-positive rate no finer than 1/257, so the precision
curves became extrapolation exactly where a screen operates.

The new null is the 391 CM-negative families of the broad VLE collection. Two
things change, and the second matters more than the first.

  resolution  391 negatives instead of 257, so the finest resolvable FP rate
              goes from 1/257 to 1/391. A real gain, but only 1.5x.
  matching    the ROD background families were a different kind of object,
              rod-like clusters assembled to stand in for VLEs. These are VLE
              families drawn from the same pool and built by the same recipe as
              the positives, differing only in carrying no known ribozyme.

A family's score is its best window's rbzness, as before, so the unit and the
statistic are unchanged and only the negatives move.

Labels use the three-way rule. A positive family has at least one window that
is on target AND has frac_cmpos >= --hi, so essentially every member carries the
hit. A negative family has NO window with any CM overlap anywhere, frac_cmpos
== 0 throughout. Families that are neither are excluded rather than forced into
one side, because a family whose only ribozyme evidence is partial is exactly
the ambiguous case the rule exists to quarantine.

The priors differ between the two panels and the figure says so rather than
hiding it. In ROD, families carrying a ribozyme are rare, 1 of 258 measured. In
a curated VLE collection a third of families carry one, but that is a property
of the curation, not of any screening population. Precision is therefore drawn
against a common assumed prior so the two nulls can be compared at all, and the
measured rates are stated in the caption instead of being plotted as if
equivalent.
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
from rbz_recurrence_strand import auc                        # noqa: E402

OKABE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7"]
GREY = "#555555"


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--old-grid", default="dez_window_grid")
    p.add_argument("--old-background", default="dez_rbz_background_null/d85")
    p.add_argument("--new-grid", default="vle_window_grid")
    p.add_argument("--hi", type=float, default=0.9)
    p.add_argument("--prior", type=float, default=0.01)
    p.add_argument("--png", default="vle_window_grid/null_comparison.png")
    p.add_argument("--out", default="vle_window_grid/null_comparison.tsv")
    return p.parse_args()


def rescale(obs):
    """per-feature z, scale fitted per width using no labels"""
    coef, cen = {}, {}
    for W in rz.WIDTHS:
        bw = [v for v in obs if v["width"] == W]
        if len(bw) < 200:
            continue
        for _, key in rz.FEATURES:
            co = rz.fit([v[key] for v in bw],
                        [[1.0, v["sp"], v["ed"]] for v in bw])
            res = [v[key] - (co[0] + co[1] * v["sp"] + co[2] * v["ed"])
                   for v in bw]
            med = statistics.median(res)
            mad = statistics.median([abs(x - med) for x in res]) or 1e-9
            coef[(W, key)] = co
            cen[(W, key)] = (med, 1.4826 * mad)
    out = []
    for v in obs:
        ok = True
        for name, key in rz.FEATURES:
            if (v["width"], key) not in coef:
                ok = False
                break
            a, b, c = coef[(v["width"], key)]
            med, sd = cen[(v["width"], key)]
            v[name] = -(((v[key] - (a + b * v["sp"] + c * v["ed"])) - med) / sd)
        if ok:
            v["rbzness"] = (v["structure"] + v["recurrence"]) / 2.0
            out.append(v)
    return out


def families_old(args):
    import glob
    obs = rz.load_grid(args.old_grid, "dez")
    for d in sorted(glob.glob(f"{args.old_background}/rep*/grid")):
        obs += rz.load_grid(d, "background")
    obs = rescale(obs)
    best, has = defaultdict(lambda: -99.0), defaultdict(bool)
    for v in obs:
        best[v["cluster"]] = max(best[v["cluster"]], v["rbzness"])
        has[v["cluster"]] |= v["tp"]
    P = np.array([best[c] for c in best if has[c]])
    N = np.array([best[c] for c in best if not has[c]])
    return P, N, 0


def families_new(args):
    """three-way at the family level: clean positive, clean negative, excluded"""
    obs = rescale(rz.load_grid(args.new_grid, "vle"))
    if not obs:
        raise SystemExit(f"no window grid in {args.new_grid}")
    if obs[0]["frac"] is None:
        raise SystemExit("grid manifest lacks frac_cmpos; rerun rbz_window_grid")
    best = defaultdict(lambda: -99.0)
    clean_pos, any_cm = defaultdict(bool), defaultdict(bool)
    for v in obs:
        c = v["cluster"]
        best[c] = max(best[c], v["rbzness"])
        clean_pos[c] |= (v["tp"] and v["frac"] >= args.hi)
        any_cm[c] |= (v["frac"] > 0)
    P = np.array([best[c] for c in best if clean_pos[c]])
    N = np.array([best[c] for c in best if not any_cm[c]])
    excl = sum(1 for c in best if not clean_pos[c] and any_cm[c])
    return P, N, excl


def panel_dist(ax, P, N, title, note):
    bins = np.linspace(float(min(P.min(), N.min())),
                       float(max(P.max(), N.max())), 26)
    ax.hist(N, bins=bins, density=True, histtype="step", linewidth=1.6,
            color=OKABE[1], label=f"no ribozyme ({len(N)})")
    ax.hist(P, bins=bins, density=True, histtype="step", linewidth=1.6,
            color=OKABE[0], label=f"has a ribozyme ({len(P)})")
    ax.set_xlabel("family's best-window rbzness", fontsize=9)
    ax.set_ylabel("probability density", fontsize=9)
    ax.set_title(title, fontsize=10)
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")
    a = auc(list(P), list(N))
    ax.annotate(f"AUC {a:.2f}\n{note}", xy=(0.96, 0.60),
                xycoords="axes fraction", fontsize=8, ha="right", va="top")
    return a


def main():
    args = parse_args()
    Po, No, _ = families_old(args)
    Pn, Nn, excl = families_new(args)
    ao = auc(list(Po), list(No))
    an = auc(list(Pn), list(Nn))

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.6))
    panel_dist(axes[0], Po, No, "Old null:\nCM-negative ROD families",
               f"FP floor 1/{len(No)}")
    panel_dist(axes[1], Pn, Nn, "New null:\nCM-negative VLE families",
               f"FP floor 1/{len(Nn)}")

    # right: recall against FP rate, which needs no prior, so the two nulls
    # are compared on what actually changed
    ax = axes[2]
    for (P, N, lab, col) in ((Po, No, f"old null ({len(No)} neg)", OKABE[1]),
                             (Pn, Nn, f"new null ({len(Nn)} neg)", OKABE[2])):
        grid = np.unique(np.concatenate([P, N]))
        fpr = np.array([(N >= s).mean() for s in grid])
        rec = np.array([(P >= s).mean() for s in grid])
        k = fpr > 0
        ax.plot(fpr[k], rec[k], color=col, lw=2.0, label=lab)
        ax.axvline(1.0 / len(N), color=col, lw=1.0, ls=(0, (3, 3)), alpha=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("false-positive rate (per family)", fontsize=9)
    ax.set_ylabel("recall (per family)", fontsize=9)
    ax.set_title("What the null can resolve\n(dashed: 1/n floor)", fontsize=10)
    ax.set_ylim(0, 1.03)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")

    for ax in axes:
        ax.grid(alpha=0.15, linewidth=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    fig.suptitle("rbzness per family: the old null and the new one", fontsize=11)
    cap = (f"Each point is a family scored by its best window. Old: {len(Po)} "
           f"ribozyme-bearing families against {len(No)} CM-negative ROD "
           f"families, AUC {ao:.2f}. New: {len(Pn)} against {len(Nn)} "
           f"CM-negative VLE families, AUC {an:.2f}, with {excl} families "
           f"excluded as ambiguous.\nThe new negatives come from the same pool "
           f"and recipe as its positives; the ROD background did not. Measured "
           f"prior differs by setting and is not comparable: 1 of 258 ROD "
           f"clusters, against a curated VLE collection where a third of "
           f"families carry a known ribozyme.")
    fig.text(0.5, -0.02, cap, ha="center", va="top", fontsize=7.4,
             color="#333333", wrap=True)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(args.png, dpi=150, bbox_inches="tight")
    print(f"wrote {args.png}")

    with open(args.out, "w") as fh:
        print("null\tpositives\tnegatives\texcluded\tauc\tfp_floor", file=fh)
        print(f"old\t{len(Po)}\t{len(No)}\t0\t{ao:.4f}\t{1/len(No):.5f}",
              file=fh)
        print(f"new\t{len(Pn)}\t{len(Nn)}\t{excl}\t{an:.4f}\t{1/len(Nn):.5f}",
              file=fh)
    print(f"old: {len(Po)} pos, {len(No)} neg, AUC {ao:.4f}, "
          f"FP floor {1/len(No):.4f}")
    print(f"new: {len(Pn)} pos, {len(Nn)} neg, {excl} excluded, "
          f"AUC {an:.4f}, FP floor {1/len(Nn):.4f}")


if __name__ == "__main__":
    main()
