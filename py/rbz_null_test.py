#!/usr/bin/env python3
"""Is the round-1 locus-level result better than geometry alone?

Round 1 reports 259 predictions, 182 true, 29.7% false, 91.4% sensitivity. But
each prediction is a median 195 alignment columns in a cluster of 700-900, there
are about two of them per cluster, and there are about two true loci per cluster.
A wide interval placed anywhere in such a cluster has a fair chance of touching a
locus, and the false-positive rate is suspiciously flat across every threshold.
So the number has to be compared with a null that keeps the geometry and destroys
only the claim about position.

Three nulls, each scored by exactly the same code as the real ranking:

  permute   The residual-Z rank is permuted among the windows of the same
            cluster. This preserves, exactly, how many windows each cluster
            contributes at a given threshold, the set of window positions and
            widths available, and cluster sizes. It destroys only which positions
            are chosen. This is the null for "does the statistic know where in a
            cluster the ribozyme is".
  random    Intervals matched to the real predictions in number per cluster and
            in width, placed uniformly at random. The null for "is a wide
            interval in a small cluster enough".
  shift     The known loci are circularly shifted by a random offset within each
            cluster, preserving their number, widths and mutual spacing. The null
            for the scoring function itself.

Prints the real value and the null distribution, with an empirical p-value.
"""

import argparse
import csv
import os
import random
import statistics
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--zscores", default="dez_window_grid/mfe_zscore.tsv")
    p.add_argument("--selfpaired", default="dez_window_grid/self_paired.tsv")
    p.add_argument("--manifest", default="dez_window_grid/manifest.tsv")
    p.add_argument("--loci", default="dez_window_grid/rbz_loci.tsv")
    p.add_argument("--clusters", default="dez_denovo/min_id60/clusters")
    p.add_argument("--cut", type=float, default=0.25,
                   help="quantile of the ranking to flag (default 0.25)")
    p.add_argument("--replicates", type=int, default=200)
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--min-found", type=float, default=0.5)
    p.add_argument("--seed", type=int, default=1)
    return p.parse_args()


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def merge(intervals, gap):
    out = []
    for lo, hi in sorted(intervals):
        if out and lo - out[-1][1] - 1 <= gap:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return out


def score(flagged, loci_by_cluster, alen, gap, min_found, n_loci, rare):
    """(sensitivity, n_pred, tp, fp, sens_rare, median width)"""
    tp = fp = found = found_rare = 0
    widths = []
    for cn in alen:
        pred = merge(flagged.get(cn, []), gap)
        ls = loci_by_cluster.get(cn, [])
        cols = set()
        for lo, hi in pred:
            widths.append(hi - lo + 1)
            cols.update(range(lo, hi + 1))
            if any(min(hi, int(l["col_hi"])) - max(lo, int(l["col_lo"])) + 1 > 0
                   for l in ls):
                tp += 1
            else:
                fp += 1
        for l in ls:
            span = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
            if len(span & cols) >= min_found * len(span):
                found += 1
                if (l["cms"].split(",")[0] if l["cms"] else "") in rare:
                    found_rare += 1
    n_rare = sum(1 for v in loci_by_cluster.values() for l in v
                 if (l["cms"].split(",")[0] if l["cms"] else "") in rare)
    return (found / max(1, n_loci), tp + fp, tp, fp,
            found_rare / max(1, n_rare),
            statistics.median(widths) if widths else 0)


def main():
    args = parse_args()
    rng = random.Random(args.seed)
    rare = {"new_vs5", "hairpin-meta", "twister-P1"}

    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(args.selfpaired)}
    man = {r["model"]: r for r in read_tsv(args.manifest)}
    Z = [r for r in read_tsv(args.zscores) if r["model"] in sp]
    loci = read_tsv(args.loci)

    alen = {}
    for fn in os.listdir(args.clusters):
        if not fn.endswith(".afa"):
            continue
        n, started = 0, False
        for line in open(os.path.join(args.clusters, fn)):
            if line.startswith(">"):
                if started:
                    break
                started = True
                continue
            n += len(line.strip())
        alen[fn[7:-4]] = n

    loci_by_cluster = defaultdict(list)
    for l in loci:
        loci_by_cluster[l["cluster"]].append(l)
    n_loci = len(loci)

    # the real ranking: residual Z on self_paired, within window size
    rank = {}
    for W in (50, 75, 100, 150, 200):
        b = [r for r in Z if int(r["window"]) == W]
        if len(b) < 100:
            continue
        x = [sp[r["model"]] for r in b]
        y = [float(r["z_best"]) for r in b]
        mx, my = statistics.fmean(x), statistics.fmean(y)
        sxx = sum((a - mx) ** 2 for a in x)
        sl = (sum((a - mx) * (c - my) for a, c in zip(x, y)) / sxx) if sxx else 0
        rv = sorted((yy - (my + sl * (xx - mx)), r["model"])
                    for r, xx, yy in zip(b, x, y))
        for i, (v, m) in enumerate(rv):
            rank[m] = i / max(1, len(rv) - 1)

    Z = [r for r in Z if r["model"] in rank]
    vals = sorted(rank.values())
    cut = vals[int(args.cut * (len(vals) - 1))]

    def flag_from(rk):
        fl = defaultdict(list)
        for r in Z:
            if rk[r["model"]] <= cut:
                m = man[r["model"]]
                fl[r["cluster"]].append((int(m["col_lo"]), int(m["col_hi"])))
        return fl

    real = score(flag_from(rank), loci_by_cluster, alen, args.merge_gap,
                 args.min_found, n_loci, rare)
    print(f"cut {args.cut}, {len(Z)} windows, {n_loci} loci\n")
    print(f"{'':<12}{'sens':>8}{'n_pred':>8}{'TP':>6}{'FP':>6}{'FP%':>7}"
          f"{'sens_rare':>11}{'med_w':>7}")
    print(f"{'REAL':<12}{real[0]:>8.3f}{real[1]:>8}{real[2]:>6}{real[3]:>6}"
          f"{100 * real[3] / max(1, real[1]):>7.1f}{real[4]:>11.3f}{real[5]:>7.0f}")

    by_cluster = defaultdict(list)
    for r in Z:
        by_cluster[r["cluster"]].append(r["model"])

    # null 1: permute the rank within each cluster
    res = defaultdict(list)
    for _ in range(args.replicates):
        rk = {}
        for cn, ms in by_cluster.items():
            vs = [rank[m] for m in ms]
            rng.shuffle(vs)
            for m, v in zip(ms, vs):
                rk[m] = v
        s = score(flag_from(rk), loci_by_cluster, alen, args.merge_gap,
                  args.min_found, n_loci, rare)
        for i, k in enumerate(("sens", "n_pred", "tp", "fp", "sens_rare", "w")):
            res[k].append(s[i])
    report("permute", res, real, args.replicates)

    # null 2: random intervals matched in number and width per cluster
    real_fl = flag_from(rank)
    shape = {cn: [(hi - lo + 1) for lo, hi in merge(v, args.merge_gap)]
             for cn, v in real_fl.items()}
    res = defaultdict(list)
    for _ in range(args.replicates):
        fl = defaultdict(list)
        for cn, ws in shape.items():
            n = alen[cn]
            for w in ws:
                lo = rng.randint(0, max(0, n - w))
                fl[cn].append((lo, min(n - 1, lo + w - 1)))
        s = score(fl, loci_by_cluster, alen, args.merge_gap, args.min_found,
                  n_loci, rare)
        for i, k in enumerate(("sens", "n_pred", "tp", "fp", "sens_rare", "w")):
            res[k].append(s[i])
    report("random", res, real, args.replicates)

    # null 3: circularly shift the loci within each cluster
    res = defaultdict(list)
    for _ in range(args.replicates):
        shifted = defaultdict(list)
        for cn, ls in loci_by_cluster.items():
            n = alen[cn]
            off = rng.randint(0, max(0, n - 1))
            for l in ls:
                lo = (int(l["col_lo"]) + off) % n
                w = int(l["col_hi"]) - int(l["col_lo"])
                d = dict(l)
                d["col_lo"], d["col_hi"] = lo, min(n - 1, lo + w)
                shifted[cn].append(d)
        s = score(real_fl, shifted, alen, args.merge_gap, args.min_found,
                  n_loci, rare)
        for i, k in enumerate(("sens", "n_pred", "tp", "fp", "sens_rare", "w")):
            res[k].append(s[i])
    report("shift", res, real, args.replicates)


def report(label, res, real, n):
    s = res["sens"]
    fpr = [100 * f / max(1, p) for f, p in zip(res["fp"], res["n_pred"])]
    ge = sum(1 for v in s if v >= real[0])
    print(f"{label:<12}{statistics.fmean(s):>8.3f}"
          f"{statistics.fmean(res['n_pred']):>8.0f}"
          f"{statistics.fmean(res['tp']):>6.0f}{statistics.fmean(res['fp']):>6.0f}"
          f"{statistics.fmean(fpr):>7.1f}{statistics.fmean(res['sens_rare']):>11.3f}"
          f"{statistics.fmean(res['w']):>7.0f}"
          f"   sens sd {statistics.pstdev(s):.3f}, "
          f"p(null >= real) = {(ge + 1) / (n + 1):.3f}")


if __name__ == "__main__":
    main()
