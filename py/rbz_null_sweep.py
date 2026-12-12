#!/usr/bin/env python3
"""Where, if anywhere, does a round-1 statistic beat a geometry-matched null?

The locus-level headline for the MFE Z-score, 91.4% sensitivity at 29.7% false
positives, turned out to be reachable by a null that keeps the geometry and
scrambles only position. This sweeps the threshold for each candidate statistic
and reports the excess over that null, so the operating point is chosen by how
much the statistic actually knows rather than by the raw number.

The null permutes the ranking among windows of the same cluster AND the same
window width. That preserves exactly how many windows of each width each cluster
contributes, so the merged interval widths match the real predictions; permuting
across widths lets the null pick wider windows and inflates its sensitivity.

Statistics compared: the de-confounded MFE Z-score, the cross-cluster outlier
ratio, and distance from the nearest rod end.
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
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--clusters", default="dez_denovo/min_id60/clusters")
    p.add_argument("--replicates", type=int, default=60)
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--min-found", type=float, default=0.5)
    p.add_argument("--seed", type=int, default=1)
    return p.parse_args()


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def merge(iv, gap):
    out = []
    for lo, hi in sorted(iv):
        if out and lo - out[-1][1] - 1 <= gap:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return out


RARE = {"new_vs5", "hairpin-meta", "twister-P1"}


def score(flagged, loci_by_cluster, alen, gap, min_found, n_loci, n_rare):
    tp = fp = found = found_rare = 0
    widths = []
    kept = 0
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
        kept += len(cols)
        for l in ls:
            span = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
            if len(span & cols) >= min_found * len(span):
                found += 1
                if (l["cms"].split(",")[0] if l["cms"] else "") in RARE:
                    found_rare += 1
    return dict(sens=found / max(1, n_loci), n_pred=tp + fp, tp=tp, fp=fp,
                fpr=fp / max(1, tp + fp),
                sens_rare=found_rare / max(1, n_rare),
                width=statistics.median(widths) if widths else 0,
                keep=kept / sum(alen.values()))


def main():
    args = parse_args()
    rng = random.Random(args.seed)
    g = args.grid

    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{g}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{g}/end_dist.tsv")}
    man = {r["model"]: r for r in read_tsv(f"{g}/manifest.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{g}/windows.tsv")}
    Z = [r for r in read_tsv(f"{g}/mfe_zscore.tsv") if r["model"] in sp]
    loci = read_tsv(f"{g}/rbz_loci.tsv")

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
    n_rare = sum(1 for l in loci
                 if (l["cms"].split(",")[0] if l["cms"] else "") in RARE)

    models = [r["model"] for r in Z if r["model"] in man]

    # de-confounded MFE Z: residual on self_paired, ranked within width
    zres = {}
    for W in (50, 75, 100, 150, 200):
        b = [r for r in Z if int(r["window"]) == W and r["model"] in man]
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
            zres[m] = i / max(1, len(rv) - 1)

    def rank_of(values, reverse):
        """0 = best"""
        order = sorted(values.items(), key=lambda kv: kv[1], reverse=reverse)
        return {m: i / max(1, len(order) - 1) for i, (m, v) in enumerate(order)}

    stats = {
        "mfe_z_resid": {m: zres[m] for m in models if m in zres},
        "cross_cluster": rank_of(
            {m: float(win[m]["outlier"]) for m in models if m in win}, True),
        "end_dist": rank_of({m: ed[m] for m in models if m in ed}, True),
    }

    by_cw = defaultdict(list)
    for m in models:
        by_cw[(man[m]["cluster"], man[m]["window"])].append(m)

    def flag(rk, cut):
        fl = defaultdict(list)
        for m, v in rk.items():
            if v <= cut:
                mm = man[m]
                fl[mm["cluster"]].append((int(mm["col_lo"]), int(mm["col_hi"])))
        return fl

    for name, rk in stats.items():
        vals = sorted(rk.values())
        print(f"\n################ {name}  ({len(rk)} windows ranked)")
        print(f"{'cut':>6}{'sens':>7}{'null':>7}{'excess':>8}{'p':>7}"
              f"{'FP%':>7}{'nullFP':>8}{'n_pred':>8}{'med_w':>7}"
              f"{'keep%':>7}{'rare':>7}{'nullrare':>9}")
        for q in (0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.25):
            cut = vals[int(q * (len(vals) - 1))]
            real = score(flag(rk, cut), loci_by_cluster, alen, args.merge_gap,
                         args.min_found, n_loci, n_rare)
            ns, nf, nr = [], [], []
            for _ in range(args.replicates):
                perm = {}
                for key, ms in by_cw.items():
                    vs = [rk[m] for m in ms if m in rk]
                    msk = [m for m in ms if m in rk]
                    rng.shuffle(vs)
                    for m, v in zip(msk, vs):
                        perm[m] = v
                s = score(flag(perm, cut), loci_by_cluster, alen,
                          args.merge_gap, args.min_found, n_loci, n_rare)
                ns.append(s["sens"])
                nf.append(s["fpr"])
                nr.append(s["sens_rare"])
            ge = sum(1 for v in ns if v >= real["sens"])
            print(f"{q:>6.3f}{real['sens']:>7.3f}{statistics.fmean(ns):>7.3f}"
                  f"{real['sens'] - statistics.fmean(ns):>+8.3f}"
                  f"{(ge + 1) / (args.replicates + 1):>7.3f}"
                  f"{100 * real['fpr']:>7.1f}{100 * statistics.fmean(nf):>8.1f}"
                  f"{real['n_pred']:>8}{real['width']:>7.0f}"
                  f"{100 * real['keep']:>7.1f}{real['sens_rare']:>7.3f}"
                  f"{statistics.fmean(nr):>9.3f}")


if __name__ == "__main__":
    main()
