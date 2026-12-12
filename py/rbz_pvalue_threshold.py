#!/usr/bin/env python3
"""A calibrated q-value threshold instead of "top k per cluster", cross-validated.

The problem with top-k. Taking the best 4 windows of every cluster encodes a
property of THIS dataset, that a cluster holds about two ribozyme loci. On new
data the right number is unknown and probably different, and the rule cannot
express "this cluster has nothing" or "this one has five". It also cannot be
validated out of sample, because k is not estimated from anything.

What replaces it. Give every window a q-value and keep the windows below a
fixed q. The number of predictions per cluster then follows from the data.

Choosing the null. A dinucleotide shuffle is the obvious decoy and is wrong
here: it destroys the rod, so shuffled windows have little structure and
everything in the real data looks significant. Instead the null is the bulk of
the observed score distribution. Ribozyme columns are 17.5% of all columns, so
the great majority of windows are null, and a robust location and scale (median
and MAD) describe that bulk while the signal tail barely shifts them. Scores are
left-tailed here, since both statistics are negated so that better means lower.
p comes from the normal tail, then Benjamini-Hochberg gives q.

Everything is fitted out of fold. For each fold the regression coefficients that
remove the rod confound, and the null's median and MAD, are estimated on the
training clusters only and applied to the held-out clusters. Nothing about a
test cluster informs its own threshold. Top-k is scored on the same held-out
clusters for comparison, which is generous to top-k: its k was chosen on the
full dataset.
"""

import argparse
import csv
import math
import random
import statistics
from collections import defaultdict

RARE = {"new_vs5", "hairpin-meta", "twister-P1"}
WIDTHS = (50, 75, 100, 150, 200)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--k", type=int, default=4, help="top-k baseline")
    p.add_argument("--qs", default="0.001,0.005,0.01,0.05,0.10,0.20")
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--seed", type=int, default=67)
    p.add_argument("--out", default="dez_window_grid/qvalue_cv.tsv")
    return p.parse_args()


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def fit_regression(y, X):
    """least squares coefficients of y on X (X includes an intercept column)"""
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


def norm_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def bh(pvals):
    """Benjamini-Hochberg q-values, returned in the input order"""
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        idx = n - rank + 1
        val = min(prev, pvals[i] * n / idx)
        q[i] = val
        prev = val
    return q


def main():
    args = parse_args()
    g = args.grid
    man = {r["model"]: r for r in read_tsv(f"{g}/manifest.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{g}/alifold_plus.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{g}/windows.tsv")}
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{g}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{g}/end_dist.tsv")}
    loci = read_tsv(f"{g}/rbz_loci.tsv")

    models = [m for m in ali if m in man and m in sp and m in ed and m in win]
    byc_loci = defaultdict(list)
    for l in loci:
        byc_loci[l["cluster"]].append(l)
    by_cluster = defaultdict(list)
    for m in models:
        by_cluster[man[m]["cluster"]].append(m)

    clusters = sorted(by_cluster, key=lambda x: int(x))
    rng = random.Random(args.seed)
    shuffled = clusters[:]
    rng.shuffle(shuffled)
    fold_of = {c: i % args.folds for i, c in enumerate(shuffled)}

    raw = {"npairs": lambda m: -float(ali[m]["n_pairs"]),
           "cross": lambda m: -float(win[m]["outlier"])}

    def merge(iv):
        out = []
        for lo, hi in sorted(iv):
            if out and lo - out[-1][1] - 1 <= args.merge_gap:
                out[-1][1] = max(out[-1][1], hi)
            else:
                out.append([lo, hi])
        return out

    def score_intervals(intervals, test_clusters):
        """recovery and FP restricted to the held-out clusters"""
        cols = defaultdict(set)
        tp = fp = 0
        for cn, lo, hi in intervals:
            cols[cn].update(range(lo, hi + 1))
            if any(min(hi, int(l["col_hi"])) - max(lo, int(l["col_lo"])) + 1 > 0
                   for l in byc_loci[cn]):
                tp += 1
            else:
                fp += 1
        tl = [l for l in loci if l["cluster"] in test_clusters]
        tr = [l for l in tl
              if (l["cms"].split(",")[0] if l["cms"] else "") in RARE]
        found = sum(1 for l in tl
                    if len(set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
                           & cols[l["cluster"]])
                    >= 0.5 * (int(l["col_hi"]) - int(l["col_lo"]) + 1))
        fr = sum(1 for l in tr
                 if len(set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
                        & cols[l["cluster"]])
                 >= 0.5 * (int(l["col_hi"]) - int(l["col_lo"]) + 1))
        return found, len(tl), fr, len(tr), tp, fp

    qs = [float(x) for x in args.qs.split(",")]
    agg = {q: [0, 0, 0, 0, 0, 0] for q in qs}
    agg["topk"] = [0, 0, 0, 0, 0, 0]

    for f in range(args.folds):
        train = [c for c in clusters if fold_of[c] != f]
        test = [c for c in clusters if fold_of[c] == f]
        trm = [m for c in train for m in by_cluster[c]]
        tem = [m for c in test for m in by_cluster[c]]

        # fit the confound regression and the null, per width, on TRAIN only
        zs = defaultdict(dict)
        for key, fn in raw.items():
            for W in WIDTHS:
                tr_w = [m for m in trm if int(man[m]["window"]) == W]
                te_w = [m for m in tem if int(man[m]["window"]) == W]
                if len(tr_w) < 50 or not te_w:
                    continue
                co = fit_regression([fn(m) for m in tr_w],
                                    [[1.0, sp[m], ed[m]] for m in tr_w])
                res_tr = [fn(m) - (co[0] + co[1] * sp[m] + co[2] * ed[m])
                          for m in tr_w]
                mu = statistics.median(res_tr)
                mad = statistics.median([abs(x - mu) for x in res_tr]) or 1e-9
                sd = 1.4826 * mad
                for m in te_w:
                    r = fn(m) - (co[0] + co[1] * sp[m] + co[2] * ed[m])
                    zs[key][m] = (r - mu) / sd

        comb = {m: (zs["npairs"][m] + zs["cross"][m]) / 2
                for m in tem if m in zs["npairs"] and m in zs["cross"]}
        if not comb:
            continue
        # left tail: more negative is better. The mean of two standard normals
        # has sd 1/sqrt(2) under independence, which is conservative here
        # because the two statistics are positively correlated.
        names = list(comb)
        pv = [norm_cdf(comb[m] * math.sqrt(2.0)) for m in names]
        qv = dict(zip(names, bh(pv)))

        for q in qs:
            iv = []
            for cn in test:
                sel = [m for m in by_cluster[cn] if qv.get(m, 1.0) <= q]
                if sel:
                    iv += [(cn, a, b) for a, b in merge(
                        [(int(man[m]["col_lo"]), int(man[m]["col_hi"]))
                         for m in sel])]
            r = score_intervals(iv, set(test))
            for i in range(6):
                agg[q][i] += r[i]

        iv = []
        for cn in test:
            sel = sorted(by_cluster[cn],
                         key=lambda m: comb.get(m, 9.0))[:args.k]
            iv += [(cn, a, b) for a, b in merge(
                [(int(man[m]["col_lo"]), int(man[m]["col_hi"])) for m in sel])]
        r = score_intervals(iv, set(test))
        for i in range(6):
            agg["topk"][i] += r[i]

    print(f"{args.folds}-fold cross-validation over {len(clusters)} clusters. "
          f"Regression and null fitted on training clusters only.\n")
    print(f"{'rule':<18}{'preds':>7}{'recall':>8}{'rare':>8}{'FP%':>7}"
          f"{'preds/cluster':>15}")
    rows = []
    for key in list(qs) + ["topk"]:
        found, nl, fr, nr, tp, fp = agg[key]
        n = tp + fp
        lab = f"q <= {key}" if key != "topk" else f"top {args.k} per cluster"
        print(f"{lab:<18}{n:>7}{found / max(1, nl):>8.3f}{fr / max(1, nr):>8.3f}"
              f"{100 * fp / max(1, n):>7.1f}{n / len(clusters):>15.2f}")
        rows.append((lab, n, found / max(1, nl), fr / max(1, nr),
                     fp / max(1, n)))
    with open(args.out, "w") as fh:
        print("rule\tpredictions\trecall\trare_recall\tfpr", file=fh)
        for lab, n, rc, rr, fp in rows:
            print(f"{lab}\t{n}\t{rc:.4f}\t{rr:.4f}\t{fp:.4f}", file=fh)
    print(f"\nwritten to {args.out}")


if __name__ == "__main__":
    main()
