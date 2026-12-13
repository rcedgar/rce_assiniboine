#!/usr/bin/env python3
"""A single score from flatness and pct_bulge, for one threshold downstream.

Two things rule out a weighted sum. Flatness is non-monotonic, so -flatness is
the wrong transform: precision peaks near flatness 0.01 and falls to 22% below
0.002, where a flawless rod is a low-complexity artifact rather than a viroid.
And the useful structure is that BOTH features must be favourable, which a sum
cannot express, since a very flat circle compensates for having no bulges.
Sweeping the weight confirms it: the best weight is 0, i.e. flatness alone.

Scoring in log-odds fixes both. Each feature is binned and converted to an
empirical log-likelihood ratio, log(P(bin|ribozyme) / P(bin|not)), and the two
are added. Adding log-odds multiplies odds, which is the soft form of AND, and
a binned LLR assumes nothing about monotonicity: it reads the dip straight off
the data. The features correlate at only -0.25, so treating them as independent
given the class is not badly wrong.

The bin edges are explicit rather than quantiles because the informative part
of flatness is its low tail: circles below 0.002 are 0.1% of the data and a
quantile binning would bury them in the lowest bin.

The score is a pure likelihood ratio and carries no prior, so it transfers
between datasets with different base rates. Add log(prior odds) to get
calibrated log-odds for a particular population.
"""

import argparse
import math
import random

F_EDGES = [0.0, 0.002, 0.005, 0.01, 0.02, 0.04, 0.08, 0.13, 0.20, 0.30, 1.01]
B_EDGES = [0.0, 5, 8, 10, 12, 15, 18, 21, 24, 27, 101.0]
PSEUDO = 1.0


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--features", required=True)
    p.add_argument("--tblout", required=True)
    p.add_argument("--folds", type=int, default=5)
    p.add_argument("--emit-table", action="store_true",
                   help="print the LLR table fitted on all the data")
    return p.parse_args()


def binof(v, edges):
    for i in range(len(edges) - 1):
        if edges[i] <= v < edges[i + 1]:
            return i
    return len(edges) - 2


def fit_llr(keys, val, lab, edges):
    """log(P(bin|pos)/P(bin|neg)) per bin, with add-one smoothing."""
    nb = len(edges) - 1
    pos = [PSEUDO] * nb
    neg = [PSEUDO] * nb
    for k in keys:
        b = binof(val[k], edges)
        if lab[k]:
            pos[b] += 1
        else:
            neg[b] += 1
    tp, tn = sum(pos), sum(neg)
    return [math.log((pos[i] / tp) / (neg[i] / tn)) for i in range(nb)]


def recall_at_precision(scored, target):
    """max recall with precision >= target; scored is [(score, is_pos)]."""
    s = sorted(scored, key=lambda t: -t[0])
    npos = sum(1 for _, y in s if y)
    tp = fp = 0
    best = 0.0
    for _, y in s:
        if y:
            tp += 1
        else:
            fp += 1
        if tp + fp < 20:
            continue
        if tp / (tp + fp) >= target:
            best = max(best, tp / npos)
    return best


def main():
    args = parse_args()
    fl, pb = {}, {}
    with open(args.features) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip().split("\t")
            fl[f[0]], pb[f[0]] = float(f[1]), float(f[2])
    hit = set()
    with open(args.tblout) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) > 5:
                hit.add(f[0])
    keys = sorted(fl)
    lab = {k: (k in hit) for k in keys}
    print(f"{len(keys):,} circles, {sum(lab.values())} positives, "
          f"base rate {sum(lab.values())/len(keys):.2%}\n")

    rng = random.Random(17)
    sh = keys[:]
    rng.shuffle(sh)
    folds = [sh[i::args.folds] for i in range(args.folds)]

    rules = {"flatness alone": [], "pct_bulge alone": [], "sum of log-odds": []}
    for i in range(args.folds):
        te = folds[i]
        tr = [k for j, f in enumerate(folds) if j != i for k in f]
        lf = fit_llr(tr, fl, lab, F_EDGES)
        lb = fit_llr(tr, pb, lab, B_EDGES)
        for k in te:
            rules["flatness alone"].append((-fl[k], lab[k]))
            rules["pct_bulge alone"].append((pb[k], lab[k]))
            rules["sum of log-odds"].append(
                (lf[binof(fl[k], F_EDGES)] + lb[binof(pb[k], B_EDGES)], lab[k]))

    print(f"recall at fixed precision, {args.folds}-fold cross-validated")
    print(f"{'rule':>20}" + "".join(f"{t:>12}" for t in
                                    ("prec>=30%", "prec>=50%", "prec>=70%")))
    for name, sc in rules.items():
        print(f"{name:>20}" + "".join(
            f"{recall_at_precision(sc, t):>12.1%}" for t in (0.30, 0.50, 0.70)))

    if args.emit_table:
        lf = fit_llr(keys, fl, lab, F_EDGES)
        lb = fit_llr(keys, pb, lab, B_EDGES)
        print("\nLLR table fitted on all data; score = flatness term + "
              "pct_bulge term")
        print("\n  flatness")
        for i in range(len(F_EDGES) - 1):
            print(f"    [{F_EDGES[i]:>5.3f}, {F_EDGES[i+1]:>5.3f})  "
                  f"{lf[i]:+.3f}")
        print("  pct_bulge")
        for i in range(len(B_EDGES) - 1):
            print(f"    [{B_EDGES[i]:>5.1f}, {B_EDGES[i+1]:>5.1f})  "
                  f"{lb[i]:+.3f}")


if __name__ == "__main__":
    main()
