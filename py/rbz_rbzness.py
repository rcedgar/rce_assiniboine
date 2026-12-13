#!/usr/bin/env python3
"""rbzness: does the combined window score separate ribozyme windows from the rest?

Every window from every source is one observation, labelled only by whether it
contains a known ribozyme. Where it came from, dez or the ROD background, is
bookkeeping and is pooled away. That leaves two distributions to compare.

  TP   the window covers at least --min-cover (0.5) of a known ribozyme in the
       median sequence, by the grid's own on_target column
  FP   it does not

rbzness is the two round-1 features, each put on a common scale and averaged
with no weights:

  structure    consensus base pairs from RNAalifold over the window alignment
  recurrence   the cross-cluster nhmmer ratio, how far the window's profile
               reaches into OTHER clusters

Each is residualised on the rod geometry (self_paired, end_dist) and scaled by
a median and MAD, per window width, then the sign is flipped so HIGHER means
more ribozyme-like. The scale is fitted on ALL windows without using any label,
which is what could be done on new data; true positives are about 9% of them,
so they barely move a median or a MAD.

Averaging without weights assumes the two features are commensurate. The
per-feature AUCs test that: if one carries the separation, weighting is worth
trying, and if they lead on different kinds of family, a single weight would
trade one for the other.

Colours are Okabe-Ito, a published colourblind-safe set. The dataviz skill's
own validator needs node, which is not installed here.
"""

import argparse
import csv
import glob
import os
import statistics

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RARE = {"new_vs5", "hairpin-meta", "twister-P1"}
WIDTHS = (50, 75, 100, 150, 200)
OKABE = {"TP": "#0072B2", "FP": "#D55E00"}
FEATURES = (("structure", "npairs"), ("recurrence", "cross"))
KEYS = ("structure", "recurrence", "rbzness")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--background", default="dez_rbz_background_null/d85")
    p.add_argument("--png", default="dez_window_grid/rbzness.png")
    p.add_argument("--out", default="dez_window_grid/rbzness_auc.tsv")
    return p.parse_args()


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_grid(d, source, tag=None):
    """tag namespaces the cluster ids. The background replicates each number
    their clusters 1..129, so without a per-replicate tag rep1 and rep2 collide
    and a 258-cluster background reads as 129 clusters of twice the size."""
    if tag is None:
        tag = d.replace("/", "_")
    need = ["manifest.tsv", "alifold_plus.tsv", "windows.tsv",
            "self_paired.tsv", "end_dist.tsv"]
    if any(not os.path.exists(os.path.join(d, n)) for n in need):
        return []
    man = {r["model"]: r for r in read_tsv(f"{d}/manifest.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{d}/alifold_plus.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{d}/windows.tsv")}
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{d}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{d}/end_dist.tsv")}
    out = []
    for m in ali:
        if m in man and m in win and m in sp and m in ed:
            try:
                out.append(dict(source=source,
                                model=m,
                                cluster=f'{tag}:{man[m]["cluster"]}',
                                raw_cluster=man[m]["cluster"],
                                col_lo=int(man[m]["col_lo"]),
                                col_hi=int(man[m]["col_hi"]),
                                width=int(man[m]["window"]),
                                tp=man[m]["on_target"] == "yes",
                                cms=man[m].get("cms", ""),
                                # fraction of the window's OWN members with an
                                # overlapping CM hit; absent in grids built
                                # before rbz_window_grid emitted it
                                frac=(float(man[m]["frac_cmpos"])
                                      if man[m].get("frac_cmpos") not in
                                      (None, "") else None),
                                npairs=-float(ali[m]["n_pairs"]),
                                cross=-float(win[m]["outlier"]),
                                sp=sp[m], ed=ed[m]))
            except (ValueError, KeyError):
                continue
    return out


def fit(y, X):
    k = len(X[0])
    A = [[sum(X[i][a] * X[i][c] for i in range(len(X))) for c in range(k)]
         for a in range(k)]
    v = [sum(X[i][a] * y[i] for i in range(len(X))) for a in range(k)]
    for c in range(k):
        p = max(range(c, k), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        v[c], v[p] = v[p], v[c]
        if abs(A[c][c]) < 1e-12:
            return [0.0] * k
        for r in range(k):
            if r != c:
                f = A[r][c] / A[c][c]
                for cc in range(c, k):
                    A[r][cc] -= f * A[c][cc]
                v[r] -= f * v[c]
    return [v[c] / A[c][c] for c in range(k)]


def auc(pos, neg):
    """P(random positive scores above random negative); 0.5 is no separation"""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    if not len(pos) or not len(neg):
        return float("nan")
    allv = np.concatenate([pos, neg])
    order = allv.argsort()
    ranks = np.empty(len(allv), float)
    ranks[order] = np.arange(1, len(allv) + 1)
    _, inv, cnt = np.unique(allv, return_inverse=True, return_counts=True)
    sums = np.zeros(len(cnt))
    np.add.at(sums, inv, ranks)
    ranks = (sums / cnt)[inv]
    r1 = ranks[:len(pos)].sum()
    return (r1 - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def main():
    args = parse_args()
    obs = load_grid(args.grid, "dez")
    for d in sorted(glob.glob(f"{args.background}/rep*/grid")):
        obs += load_grid(d, "background")
    if not obs:
        raise SystemExit("no window grids found")

    # scale fitted per width on every window, using no labels
    coef, cen = {}, {}
    for W in WIDTHS:
        bw = [v for v in obs if v["width"] == W]
        if len(bw) < 200:
            continue
        for _, key in FEATURES:
            co = fit([v[key] for v in bw],
                     [[1.0, v["sp"], v["ed"]] for v in bw])
            res = [v[key] - (co[0] + co[1] * v["sp"] + co[2] * v["ed"])
                   for v in bw]
            med = statistics.median(res)
            mad = statistics.median([abs(x - med) for x in res]) or 1e-9
            coef[(W, key)] = co
            cen[(W, key)] = (med, 1.4826 * mad)

    for v in obs:
        ok = True
        for name, key in FEATURES:
            if (v["width"], key) not in coef:
                ok = False
                break
            a, b, c = coef[(v["width"], key)]
            med, sd = cen[(v["width"], key)]
            v[name] = -(((v[key] - (a + b * v["sp"] + c * v["ed"])) - med) / sd)
        v["ok"] = ok
        if ok:
            v["rbzness"] = (v["structure"] + v["recurrence"]) / 2.0
    obs = [v for v in obs if v["ok"]]

    tp = [v for v in obs if v["tp"]]
    fp = [v for v in obs if not v["tp"]]
    rare = [v for v in tp
            if (v["cms"].split(",")[0] if v["cms"] else "") in RARE]
    print(f"{len(obs):,} windows pooled from dez and the ROD background")
    print(f"  TP  {len(tp):>7,}  (dez {sum(1 for v in tp if v['source'] == 'dez'):,}"
          f", background {sum(1 for v in tp if v['source'] == 'background'):,})")
    print(f"  FP  {len(fp):>7,}  (dez {sum(1 for v in fp if v['source'] == 'dez'):,}"
          f", background {sum(1 for v in fp if v['source'] == 'background'):,})")
    print(f"  of the TP, {len(rare):,} are rare-family windows")

    print(f"\n{'feature':<12}{'AUC TP vs FP':>14}{'AUC rare vs FP':>16}"
          f"{'median TP':>11}{'median FP':>11}")
    rows = []
    for k in KEYS:
        a = auc([v[k] for v in tp], [v[k] for v in fp])
        ar = auc([v[k] for v in rare], [v[k] for v in fp])
        mt = statistics.median([v[k] for v in tp])
        mf = statistics.median([v[k] for v in fp])
        print(f"{k:<12}{a:>14.3f}{ar:>16.3f}{mt:>+11.2f}{mf:>+11.2f}")
        rows.append((k, a, ar, mt, mf))

    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0), sharey=True)
    titles = {"structure": "structure (consensus pairs)",
              "recurrence": "recurrence (cross-cluster)",
              "rbzness": "rbzness = mean of the two, no weights"}
    for ax, k in zip(axes, KEYS):
        allv = np.array([v[k] for v in obs], float)
        lo, hi = np.percentile(allv, [1, 98])
        pad = 0.04 * (hi - lo)
        bins = np.linspace(lo - pad, hi + pad, 55)
        for lab, grp in (("FP", fp), ("TP", tp)):
            ax.hist([v[k] for v in grp], bins=bins, density=True,
                    histtype="step", linewidth=2.0, color=OKABE[lab],
                    label=f"{lab} (n={len(grp):,})")
        a = auc([v[k] for v in tp], [v[k] for v in fp])
        ax.set_title(titles[k], fontsize=10)
        ax.set_xlabel("score (higher = more ribozyme-like)", fontsize=9)
        ax.set_xlim(lo - pad, hi + pad)
        ax.annotate(f"AUC {a:.3f}", xy=(0.97, 0.95), xycoords="axes fraction",
                    fontsize=10, ha="right", va="top")
        ax.grid(alpha=0.15, linewidth=0.6)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel("probability density", fontsize=9)
    axes[0].legend(frameon=False, fontsize=9, loc="upper left")
    fig.suptitle("Windows containing a known ribozyme (TP) against all others (FP)",
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(args.png, dpi=150)
    print(f"\nwrote {args.png}")

    with open(args.out, "w") as fh:
        print("feature\tauc_tp_vs_fp\tauc_rare_vs_fp\tmedian_tp\tmedian_fp",
              file=fh)
        for k, a, ar, mt, mf in rows:
            print(f"{k}\t{a:.4f}\t{ar:.4f}\t{mt:.4f}\t{mf:.4f}", file=fh)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
