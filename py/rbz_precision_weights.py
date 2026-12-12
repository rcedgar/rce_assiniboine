#!/usr/bin/env python3
"""Precision in the rbzness tail, and whether non-uniform weights help.

AUC 0.717 sounds poor, but it is a property of the bulk and says nothing about
the tail, which is the only part a screen uses. The situation is BLAST's: most
true positives score unremarkably and are swamped, yet the top of the ranking
can still be almost all real. So measure the tail directly.

The FP reference is the CM-negative background: ROD background windows with no
known ribozyme in them. That choice is conservative, because those windows are
drawn from clusters more conserved than dez's (mean identity 0.762 against
0.689) and so score higher than dez's own negatives, which inflates the
apparent false-positive rate at any threshold.

Three quantities, from the TP and FP score distributions:

  recall      fraction of TP windows at or above the threshold
  enrichment  recall / FP-rate, the positive likelihood ratio. This is
              PRIOR-FREE: it does not depend on how many ribozymes are in the
              data, only on how the two distributions sit relative to one
              another, and it converts to precision for any prior.
  precision   prior * recall / (prior * recall + (1 - prior) * FP-rate)

Precision is reported at several stated priors because the prior in this data,
23% of dez windows, is an artifact of assembling a ribozyme-rich set; a real
screen would be far lower. An E-value analogue is also given: the expected
number of false windows in a grid of 17,784, which is what one dez-sized run
produces.

The second question is whether weighting helps. rbzness assumes the two
features are commensurate and averages them. Sweeping

    score(w) = w * structure + (1 - w) * recurrence

over w answers it. The in-sample optimum always beats w = 0.5 by construction,
so the sweep is also cross-validated by cluster: w is chosen on four fifths of
the dez clusters and scored on the fifth that was held out.
"""

import argparse
import csv
import glob
import os
import random
import statistics
import sys

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rbz_rbzness as rz                                    # noqa: E402

OKABE = ["#0072B2", "#D55E00", "#009E73", "#CC79A7"]


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--background", default="dez_rbz_background_null/d85")
    p.add_argument("--priors", default="0.23,0.05,0.01")
    p.add_argument("--grid-size", type=int, default=17784,
                   help="windows in one dez-sized run, for the E-value")
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--seed", type=int, default=17)
    p.add_argument("--png", default="dez_window_grid/rbzness_precision.png")
    p.add_argument("--out", default="dez_window_grid/rbzness_precision.tsv")
    return p.parse_args()


def scored_windows(args):
    """every window with per-feature z, scale fitted per width using no labels"""
    obs = rz.load_grid(args.grid, "dez")
    for d in sorted(glob.glob(f"{args.background}/rep*/grid")):
        obs += rz.load_grid(d, "background")
    if not obs:
        raise SystemExit("no window grids found")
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


def main():
    args = parse_args()
    obs = scored_windows(args)
    tp = [v for v in obs if v["tp"] and v["source"] == "dez"]
    fp = [v for v in obs if not v["tp"] and v["source"] == "background"]
    priors = [float(x) for x in args.priors.split(",")]
    print(f"TP {len(tp):,} dez ribozyme windows")
    print(f"FP {len(fp):,} CM-negative background windows")

    T = np.array([v["rbzness"] for v in tp])
    F = np.array([v["rbzness"] for v in fp])

    # ---- tail table at round thresholds
    print(f"\n{'rbzness':>8}{'recall':>9}{'FP rate':>10}{'enrich':>9}"
          + "".join(f"{'prec@' + str(p):>11}" for p in priors)
          + f"{'exp FP/grid':>13}")
    rows = []
    for s in (0, 1, 2, 3, 4, 5, 6, 8, 10):
        rec = float((T >= s).mean())
        fpr = float((F >= s).mean())
        if rec == 0:
            continue
        enr = rec / fpr if fpr > 0 else float("inf")
        precs = [p * rec / (p * rec + (1 - p) * fpr) if (rec or fpr) else 0.0
                 for p in priors]
        efp = fpr * args.grid_size
        print(f"{s:>8}{rec:>9.3f}{fpr:>10.5f}"
              + (f"{enr:>9.1f}" if np.isfinite(enr) else f"{'inf':>9}")
              + "".join(f"{x:>11.3f}" for x in precs) + f"{efp:>13.1f}")
        rows.append((s, rec, fpr, enr, precs, efp))

    # ---- weights, in sample and cross-validated by cluster
    ws = np.round(np.arange(0.0, 1.0001, 0.05), 3)

    def auc_w(w, tps, fps):
        return rz.auc([w * v["structure"] + (1 - w) * v["recurrence"]
                       for v in tps],
                      [w * v["structure"] + (1 - w) * v["recurrence"]
                       for v in fps])

    insample = [auc_w(w, tp, fp) for w in ws]
    best_i = int(np.argmax(insample))
    print(f"\nweight sweep, score = w*structure + (1-w)*recurrence")
    print(f"  w = 0.00 (recurrence only)   AUC {insample[0]:.4f}")
    print(f"  w = 0.50 (rbzness)           AUC {insample[10]:.4f}")
    print(f"  w = 1.00 (structure only)    AUC {insample[-1]:.4f}")
    print(f"  best in sample w = {ws[best_i]:.2f}      AUC {insample[best_i]:.4f}"
          f"   (+{insample[best_i] - insample[10]:.4f} over rbzness)")

    # Folds are over CLUSTERS, not windows. Windows from one cluster overlap
    # each other and share an alignment, so splitting them would leak: a
    # held-out window would sit beside its own neighbours in the training set.
    rng = random.Random(args.seed)
    clusters = sorted({v["cluster"] for v in tp})
    rng.shuffle(clusters)
    fold_of = {c: k % args.folds for k, c in enumerate(clusters)}
    gains, picks = [], []
    for f in range(args.folds):
        tr = [v for v in tp if fold_of[v["cluster"]] != f]
        te = [v for v in tp if fold_of[v["cluster"]] == f]
        if not te or not tr:
            continue
        a_tr = [auc_w(w, tr, fp) for w in ws]
        w_hat = ws[int(np.argmax(a_tr))]
        a_sel = auc_w(w_hat, te, fp)
        a_half = auc_w(0.5, te, fp)
        picks.append(w_hat)
        gains.append(a_sel - a_half)
    print(f"  {args.folds}-fold by cluster ({len(clusters)} clusters), "
          f"w chosen on train: picks "
          f"{', '.join(f'{x:.2f}' for x in picks)}")
    print(f"  held-out AUC gain over w = 0.5: mean {statistics.fmean(gains):+.4f}"
          f", worst {min(gains):+.4f}, best {max(gains):+.4f}")

    # ---- distinct loci found, which is the objective that matters.
    # Window AUC is not the task: a locus is covered by several windows, so a
    # rule can raise AUC by piling high scores onto loci it already found.
    #
    # Thresholds MUST be matched on false-positive rate, not on score. The
    # score's scale changes with w, structure z spanning about +-2 while
    # recurrence reaches +30, so a fixed cutoff is a different selectivity at
    # each w and at w = 1 nothing clears it at all. Comparing at a fixed score
    # produced a confidently wrong answer here, that weighting loses loci.
    loci = rz.read_tsv(f"{args.grid}/rbz_loci.tsv")
    bycl = {}
    for v in obs:
        if v["source"] == "dez":
            bycl.setdefault(v["raw_cluster"], []).append(v)
    w_best = float(ws[best_i])
    FPRS = (0.05, 0.01, 0.003, 0.001)

    def score_w(v, w):
        return w * v["structure"] + (1 - w) * v["recurrence"]

    def loci_at_fpr(w, target):
        F = np.sort([score_w(v, w) for v in fp])[::-1]
        t = F[max(0, int(target * len(F)) - 1)]
        n = 0
        for l in loci:
            lo, hi = int(l["col_lo"]), int(l["col_hi"])
            need = 0.5 * (hi - lo + 1)
            for v in bycl.get(l["cluster"], ()):
                if min(hi, v["col_hi"]) - max(lo, v["col_lo"]) + 1 >= need \
                        and score_w(v, w) >= t:
                    n += 1
                    break
        return n

    print(f"\ndistinct loci found of {len(loci)}, thresholds matched on "
          f"false-positive rate")
    print(f"{'w':>6}" + "".join(f"{'FPR ' + f'{r:g}':>12}" for r in FPRS))
    loci_rows = []
    for w in (0.0, 0.25, 0.5, 0.6, 0.75, 1.0):
        row = [loci_at_fpr(w, r) for r in FPRS]
        print(f"{w:>6.2f}" + "".join(f"{x:>12d}" for x in row))
        loci_rows.append((w, row))

    # ---- figure
    fig, axes = plt.subplots(1, 4, figsize=(17.0, 4.1))
    grid = np.linspace(float(np.percentile(F, 1)), float(T.max()), 400)
    rec = np.array([(T >= s).mean() for s in grid])
    fpr = np.array([(F >= s).mean() for s in grid])
    keep = (rec > 0) & (fpr > 0)

    ax = axes[0]
    for c, p in zip(OKABE, priors):
        pr = p * rec / (p * rec + (1 - p) * fpr)
        ax.plot(grid[keep], pr[keep], color=c, linewidth=2.0,
                label=f"prior {p:g}")
    ax.set_xlabel("rbzness threshold", fontsize=9)
    ax.set_ylabel("precision", fontsize=9)
    ax.set_title("precision rises in the tail", fontsize=10)
    ax.set_ylim(0, 1.02)
    ax.legend(frameon=False, fontsize=8, loc="lower right")

    ax = axes[1]
    ax.plot(grid[keep], rec[keep] / fpr[keep], color=OKABE[0], linewidth=2.0)
    ax.set_yscale("log")
    ax.set_xlabel("rbzness threshold", fontsize=9)
    ax.set_ylabel("enrichment (recall / FP rate)", fontsize=9)
    ax.set_title("enrichment, prior-free", fontsize=10)

    # Two measures on different scales get two panels, never two y-axes.
    ax = axes[2]
    ax.plot(ws, insample, color=OKABE[0], linewidth=2.0)
    ax.axvline(0.5, color="#666666", linewidth=1.0, linestyle=":")
    ax.annotate("rbzness", xy=(0.5, min(insample)), fontsize=8, ha="center",
                va="bottom", color="#444444")
    ax.set_xlabel("w: weight on structure", fontsize=9)
    ax.set_ylabel("AUC (TP vs CM-negative background)", fontsize=9)
    ax.set_title("weights raise window AUC", fontsize=10)

    ax = axes[3]
    for c, r in zip(OKABE, (0.05, 0.01, 0.001)):
        ax.plot(ws, [loci_at_fpr(float(w), r) for w in ws], color=c,
                linewidth=2.0, label=f"FP rate {r:g}")
    ax.axvline(0.5, color="#666666", linewidth=1.0, linestyle=":")
    ax.set_xlabel("w: weight on structure", fontsize=9)
    ax.set_ylabel("distinct loci found of 280", fontsize=9)
    ax.set_title("and find more loci, at matched FP rate", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="lower left")

    for ax in axes:
        ax.grid(alpha=0.15, linewidth=0.6)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.suptitle("rbzness: tail precision, and whether weighting the two "
                 "features helps", fontsize=11)
    fig.tight_layout()
    fig.savefig(args.png, dpi=150)
    print(f"\nwrote {args.png}")

    with open(args.out.replace(".tsv", "_loci.tsv"), "w") as fh:
        print("w\t" + "\t".join(f"loci_at_fpr{r:g}" for r in FPRS), file=fh)
        for w, row in loci_rows:
            print(f"{w:g}\t" + "\t".join(str(x) for x in row), file=fh)

    with open(args.out, "w") as fh:
        print("threshold\trecall\tfp_rate\tenrichment\t"
              + "\t".join(f"precision_prior{p:g}" for p in priors)
              + "\texpected_fp_per_grid", file=fh)
        for s, r, f_, e, precs, efp in rows:
            print(f"{s}\t{r:.4f}\t{f_:.6f}\t{e:.3f}\t"
                  + "\t".join(f"{x:.4f}" for x in precs)
                  + f"\t{efp:.2f}", file=fh)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
