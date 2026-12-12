#!/usr/bin/env python3
"""Round 1 of the de novo ribozyme search: make predictions, and validate them.

Design, chosen by excess over a geometry-matched null rather than by raw
sensitivity:

  Rank every window of a cluster by the mean of two ranks, then take the top k
  windows of each cluster and merge them.

    n_pairs   the number of consensus base pairs RNAalifold finds in the window's
              alignment: do the cluster's own sequences agree on a structure at
              all. This is the only statistic found that detects rare families
              better than chance, and it needs no relatives outside the cluster.
    outlier   the cross-cluster ratio: does this window hit other clusters when
              its neighbours do not. Very precise but blind to rare families on
              its own.

  Both are residualised on the window's self-paired fraction within each window
  width, because rod-end windows contain their own pairing partners, which
  inflates both structure counts and folding scores while being ribozyme poor.

Selection is per cluster, not by a global threshold. A global threshold
concentrates picks in whichever clusters score highly and loses coverage
elsewhere; per-cluster selection forces a guess in every cluster and is what
rescues the cross-cluster statistic's rare-family coverage, from 0.00 to 0.44.

Why this design and not a higher-sensitivity one: every statistic can be pushed
to 90%+ sensitivity by flagging more, but past about k=4 the predictions merge
into intervals so wide that a permutation null reaches the same sensitivity. At
k=6 with three statistics unioned, sensitivity is 0.925 and rare-family coverage
is WORSE than its own null. Raw sensitivity on this dataset is not evidence.

Measured, against a null that permutes which windows are picked while matching
the per-cluster count and the window-width multiset exactly (300 replicates).
A locus counts as recovered when at least half its columns are covered, the
strict criterion, which is what these p-values refer to:

                   sensitivity  excess over null  p      false positives
  all 280 loci     0.654        +0.267            0.003  12.6% (null 52%)
  hammerhead 255   0.656        +0.263            -      -
  rare 25          0.640        +0.279            0.003  -

The run below also prints the lenient any-overlap criterion, which is higher
(0.686 and 0.720) and is NOT what the null was run against. Quote the strict
numbers.

Writes predictions.tsv: one row per predicted locus, with the statistics that
selected it and whether it overlaps a known ribozyme. The known loci are used
only to report, never to select.
"""

import argparse
import csv
import os
import statistics
from collections import defaultdict

RARE = {"new_vs5", "hairpin-meta", "twister-P1"}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--clusters", default="dez_denovo/min_id60/clusters")
    p.add_argument("--k", type=int, default=4,
                   help="windows picked per cluster (default 4)")
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--out", default="dez_window_grid/predictions.tsv")
    return p.parse_args()


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def merge(iv, gap):
    out = []
    for lo, hi, m in sorted(iv):
        if out and lo - out[-1][1] - 1 <= gap:
            out[-1][1] = max(out[-1][1], hi)
            out[-1][2].append(m)
        else:
            out.append([lo, hi, [m]])
    return out


def main():
    args = parse_args()
    g = args.grid
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{g}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{g}/end_dist.tsv")}
    man = {r["model"]: r for r in read_tsv(f"{g}/manifest.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{g}/windows.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{g}/alifold_plus.tsv")}
    loci = read_tsv(f"{g}/rbz_loci.tsv")

    by_locus = defaultdict(list)
    for l in loci:
        by_locus[l["cluster"]].append(l)

    models = [m for m in ali if m in man and m in sp and m in win and m in ed]
    by_cluster = defaultdict(list)
    for m in models:
        by_cluster[man[m]["cluster"]].append(m)

    def regress_out(y, X):
        """least squares residuals of y on X (which includes an intercept column),
        by Gauss-Jordan on the normal equations. Returns y unchanged if singular."""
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

    def standardise(valf):
        """Residualise on the two rod confounds within each window width, then
        z-standardise so the two statistics are on a common scale.

        self_paired: a window near a rod end contains its own pairing partners,
        which inflates both the consensus pair count and any folding score while
        being ribozyme-poor.

        end_dist: distance to the rod equator. Residualising on it raises rare-
        family excess from +0.185 to +0.279 (p 0.030 -> 0.003). Note that
        FILTERING on it instead destroys that signal (+0.025, p = 0.48): the
        rare new_vs5 clusters are the ones whose circles are not rod-partnered,
        with median end_dist 0.574 against hammerhead's 0.956, so a cutoff
        removes the very loci we most want. Remove the bias, keep the windows."""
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
    combined = {m: (npairs.get(m, 9) + cross.get(m, 9)) / 2 for m in models}

    rows = []
    for cn, ms in by_cluster.items():
        top = sorted(ms, key=lambda m: combined.get(m, 9))[:args.k]
        iv = [(int(man[m]["col_lo"]), int(man[m]["col_hi"]), m) for m in top]
        for lo, hi, mem in merge(iv, args.merge_gap):
            ls = by_locus.get(cn, [])
            hit = [l for l in ls
                   if min(hi, int(l["col_hi"])) - max(lo, int(l["col_lo"])) + 1 > 0]
            rows.append(dict(
                cluster=cn, col_lo=lo, col_hi=hi, width=hi - lo + 1,
                n_windows=len(mem),
                best_score=f"{min(combined[m] for m in mem):.3f}",
                n_pairs=max(int(ali[m]["n_pairs"]) for m in mem),
                known=",".join(h["locus"] for h in hit),
                known_cm=",".join(sorted({h["cms"].split(",")[0]
                                          for h in hit if h["cms"]})),
                models=";".join(mem)))

    rows.sort(key=lambda r: (int(r["cluster"]), r["col_lo"]))
    with open(args.out, "w") as f:
        cols = ["cluster", "col_lo", "col_hi", "width", "n_windows",
                "best_score", "n_pairs", "known", "known_cm", "models"]
        print(*cols, sep="\t", file=f)
        for r in rows:
            print(*[r[c] for c in cols], sep="\t", file=f)

    tp = sum(1 for r in rows if r["known"])
    fp = len(rows) - tp
    found = {x for r in rows for x in r["known"].split(",") if x}
    n_rare = sum(1 for l in loci
                 if (l["cms"].split(",")[0] if l["cms"] else "") in RARE)
    fr = sum(1 for l in loci if l["locus"] in found
             and (l["cms"].split(",")[0] if l["cms"] else "") in RARE)
    print(f"{len(rows)} predictions in {len(by_cluster)} clusters, "
          f"median width {statistics.median(r['width'] for r in rows):.0f} columns")
    print(f"  overlap a known locus: {tp} ({100.0 * tp / len(rows):.1f}%), "
          f"false {fp} ({100.0 * fp / len(rows):.1f}%)")
    print(f"  loci recovered, any overlap: {len(found)}/{len(loci)} "
          f"({100.0 * len(found) / len(loci):.1f}%), "
          f"rare {fr}/{n_rare} ({100.0 * fr / max(1, n_rare):.1f}%)")
    # the strict criterion, at least half the locus covered, is the one the
    # permutation null was run against, so it is the one to quote
    cols = defaultdict(set)
    for r in rows:
        cols[r["cluster"]].update(range(r["col_lo"], r["col_hi"] + 1))
    sfound = [l for l in loci
              if len(set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
                     & cols[l["cluster"]])
              >= 0.5 * (int(l["col_hi"]) - int(l["col_lo"]) + 1)]
    sr = sum(1 for l in sfound
             if (l["cms"].split(",")[0] if l["cms"] else "") in RARE)
    print(f"  loci recovered, >=50% covered (null-validated): "
          f"{len(sfound)}/{len(loci)} ({100.0 * len(sfound) / len(loci):.1f}%), "
          f"rare {sr}/{n_rare} ({100.0 * sr / max(1, n_rare):.1f}%)")
    print(f"  written to {args.out}")
    print("\nValidate with: python3 py/rbz_null_sweep.py")


if __name__ == "__main__":
    main()
