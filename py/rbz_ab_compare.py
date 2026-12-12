#!/usr/bin/env python3
"""A/B the clustering methods end to end, against the same geometry-matched null.

Raw recovery cannot be compared between the two arms directly: they have
different numbers of clusters, windows and loci, and a design that flags more of
each alignment finds more loci by chance. Each arm is therefore scored as an
excess over its OWN null, which permutes which windows are picked while keeping
the per-cluster count and the window-width multiset exactly as the real design
chose them. The excess is comparable; the raw number is not.

Both arms run the identical design (py/rbz_round1_predict.py): mean of the
consensus-base-pair rank and the cross-cluster rank, each residualised on
self_paired and end_dist within window width, top k per cluster, merged.

A locus counts as recovered when at least half its columns are covered.
"""

import argparse
import csv
import os
import random
import statistics
from collections import defaultdict

RARE = {"new_vs5", "hairpin-meta", "twister-P1"}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grids", nargs="+", required=True,
                   help="grid directories, e.g. dez_window_grid uclust_window_grid")
    p.add_argument("--labels", nargs="+",
                   help="a label per grid; defaults to the directory names")
    p.add_argument("--k", type=int, default=4)
    p.add_argument("--reps", type=int, default=300)
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--seed", type=int, default=31)
    p.add_argument("--out", default="dez_cluster_quality/ab_compare.tsv")
    return p.parse_args()


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def regress_out(y, X):
    k = len(X[0])
    A = [[sum(X[i][a] * X[i][c] for i in range(len(X))) for c in range(k)]
         for a in range(k)]
    v = [sum(X[i][a] * y[i] for i in range(len(X))) for a in range(k)]
    for c in range(k):
        p = max(range(c, k), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        v[c], v[p] = v[p], v[c]
        if abs(A[c][c]) < 1e-12:
            return y
        for r in range(k):
            if r != c:
                f = A[r][c] / A[c][c]
                for cc in range(c, k):
                    A[r][cc] -= f * A[c][cc]
                v[r] -= f * v[c]
    co = [v[c] / A[c][c] for c in range(k)]
    return [y[i] - sum(co[c] * X[i][c] for c in range(k)) for i in range(len(X))]


def evaluate(grid, args, rng):
    man = {r["model"]: r for r in read_tsv(f"{grid}/manifest.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{grid}/alifold_plus.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{grid}/windows.tsv")}
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{grid}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{grid}/end_dist.tsv")}
    loci = read_tsv(f"{grid}/rbz_loci.tsv")

    models = [m for m in ali if m in man and m in sp and m in ed and m in win]
    by_cluster = defaultdict(list)
    for m in models:
        by_cluster[man[m]["cluster"]].append(m)
    n_loci = len(loci)
    n_rare = sum(1 for l in loci
                 if (l["cms"].split(",")[0] if l["cms"] else "") in RARE)

    def standardise(valf):
        v = {}
        for W in (50, 75, 100, 150, 200):
            b = [m for m in models if int(man[m]["window"]) == W]
            if len(b) < 60:
                continue
            y = regress_out([valf(m) for m in b],
                            [[1.0, sp[m], ed[m]] for m in b])
            mu, sd = statistics.fmean(y), statistics.pstdev(y) or 1.0
            for m, yy in zip(b, y):
                v[m] = (yy - mu) / sd
        return v

    npairs = standardise(lambda m: -int(ali[m]["n_pairs"]))
    cross = standardise(lambda m: -float(win[m]["outlier"]))
    comb = {m: (npairs.get(m, 9.0) + cross.get(m, 9.0)) / 2 for m in models}

    def merge(iv):
        out = []
        for lo, hi in sorted(iv):
            if out and lo - out[-1][1] - 1 <= args.merge_gap:
                out[-1][1] = max(out[-1][1], hi)
            else:
                out.append([lo, hi])
        return out

    def score(picks):
        tp = fp = 0
        cols = defaultdict(set)
        for cn, ms in picks.items():
            for lo, hi in merge([(int(man[m]["col_lo"]), int(man[m]["col_hi"]))
                                 for m in ms]):
                cols[cn].update(range(lo, hi + 1))
                if any(min(hi, int(l["col_hi"])) - max(lo, int(l["col_lo"])) + 1 > 0
                       for l in loci if l["cluster"] == cn):
                    tp += 1
                else:
                    fp += 1
        found = rare = 0
        for l in loci:
            span = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
            if len(span & cols[l["cluster"]]) >= 0.5 * len(span):
                found += 1
                if (l["cms"].split(",")[0] if l["cms"] else "") in RARE:
                    rare += 1
        return (found / n_loci, rare / max(1, n_rare),
                fp / max(1, tp + fp), tp + fp)

    picks = {cn: sorted(ms, key=lambda m: comb.get(m, 9.0))[:args.k]
             for cn, ms in by_cluster.items()}
    sens, rare, fpr, npred = score(picks)
    shape = {cn: [man[m]["window"] for m in ms] for cn, ms in picks.items()}
    NS, NR, NF = [], [], []
    for _ in range(args.reps):
        np_ = {}
        for cn, sizes in shape.items():
            pool = defaultdict(list)
            for m in by_cluster[cn]:
                pool[man[m]["window"]].append(m)
            np_[cn] = [rng.choice(pool[s]) for s in sizes if pool[s]]
        a, b, c, _ = score(np_)
        NS.append(a); NR.append(b); NF.append(c)
    ge = sum(1 for x in NS if x >= sens)
    ger = sum(1 for x in NR if x >= rare)
    return dict(clusters=len(by_cluster), windows=len(models), loci=n_loci,
                rare_loci=n_rare, npred=npred, sens=sens,
                null=statistics.fmean(NS), excess=sens - statistics.fmean(NS),
                p=(ge + 1) / (args.reps + 1), fpr=fpr,
                null_fpr=statistics.fmean(NF), rare=rare,
                null_rare=statistics.fmean(NR),
                rare_excess=rare - statistics.fmean(NR),
                p_rare=(ger + 1) / (args.reps + 1))


def main():
    args = parse_args()
    labels = args.labels or [os.path.basename(g.rstrip("/")) for g in args.grids]
    rng = random.Random(args.seed)
    rows = []
    for g, lab in zip(args.grids, labels):
        print(f"evaluating {lab} ({g}) ...")
        r = evaluate(g, args, rng)
        r["label"] = lab
        rows.append(r)

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    cols = ["label", "clusters", "windows", "loci", "rare_loci", "npred",
            "sens", "null", "excess", "p", "fpr", "null_fpr",
            "rare", "null_rare", "rare_excess", "p_rare"]
    with open(args.out, "w") as f:
        print(*cols, sep="\t", file=f)
        for r in rows:
            print(*[f"{r[c]:.4f}" if isinstance(r[c], float) else r[c]
                    for c in cols], sep="\t", file=f)

    print(f"\n{'arm':<16}{'clust':>6}{'wins':>7}{'loci':>6}{'pred':>6}"
          f"{'sens':>7}{'null':>7}{'excess':>8}{'p':>7}"
          f"{'FP%':>7}{'nFP%':>7}{'rare':>7}{'nrare':>7}{'rexc':>7}{'p_r':>7}")
    for r in rows:
        print(f"{r['label']:<16}{r['clusters']:>6}{r['windows']:>7}{r['loci']:>6}"
              f"{r['npred']:>6}{r['sens']:>7.3f}{r['null']:>7.3f}"
              f"{r['excess']:>+8.3f}{r['p']:>7.3f}{100 * r['fpr']:>7.1f}"
              f"{100 * r['null_fpr']:>7.1f}{r['rare']:>7.3f}{r['null_rare']:>7.3f}"
              f"{r['rare_excess']:>+7.3f}{r['p_rare']:>7.3f}")
    print(f"\nwritten to {args.out}")


if __name__ == "__main__":
    main()
