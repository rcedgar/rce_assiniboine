#!/usr/bin/env python3
"""Is recurrence counting rod reverse-complementarity as homology?

recurrence is outlier = (n_other_clusters + 1) / (median over the same cluster
and width + 1), and n_other_clusters counts a cross-cluster nhmmer hit
regardless of strand. Cross-cluster reach splits almost exactly evenly by
strand, 38,359 plus against 38,787 minus, which has two possible readings.

  real     a ribozyme is ambisense, 85% of known loci have another known locus
           at their rod partner, so a window holding one legitimately matches
           the opposite strand of its homologues.
  artifact a window of plain rod resembles the reverse complement of its own
           rod partner, so homologous rods match on the minus strand for
           reasons that have nothing to do with function.

Both produce minus hits, so the question is settled by whether minus-strand
reach discriminates ribozyme windows from the rest. This rebuilds outlier from
plus hits only, minus hits only, and both, and scores each the way rbzness
does, against the masked-dez benchmark: positives are windows on a CM hit,
negatives are windows listing no CM at all, and the 180 windows that partly
overlap a hit are dropped.
"""

import argparse
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_rbzness import read_tsv, fit, WIDTHS                # noqa: E402
from rbz_dez_masked import recall_at_precision                # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--strand-counts", required=True)
    p.add_argument("--out", required=True)
    return p.parse_args()


def auc(pos, neg):
    allv = sorted(pos + neg)
    rank, i = {}, 0
    while i < len(allv):
        j = i
        while j + 1 < len(allv) and allv[j + 1] == allv[i]:
            j += 1
        rank[allv[i]] = (i + j) / 2.0 + 1.0
        i = j + 1
    s = sum(rank[v] for v in pos)
    n1, n2 = len(pos), len(neg)
    return (s - n1 * (n1 + 1) / 2.0) / (n1 * n2)


def main():
    args = parse_args()
    g = args.grid

    nplus, nminus = defaultdict(int), defaultdict(int)
    with open(args.strand_counts) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) != 3:
                continue
            if f[1] == "+":
                nplus[f[0]] = int(f[2])
            else:
                nminus[f[0]] = int(f[2])

    man = {r["model"]: r for r in read_tsv(f"{g}/manifest.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{g}/windows.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{g}/alifold_plus.tsv")}
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{g}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{g}/end_dist.tsv")}

    rows = []
    for m, r in man.items():
        if m not in win or m not in ali or m not in sp or m not in ed:
            continue
        cms = (r.get("cms") or "").strip()
        rows.append(dict(
            model=m, cluster=r["cluster"], width=int(r["window"]),
            tp=r["on_target"] == "yes",
            has_cm=cms not in ("", "-", "NA"),
            npairs=-float(ali[m]["n_pairs"]),
            old=float(win[m]["outlier"]),
            raw_both=nplus[m] + nminus[m],
            raw_plus=nplus[m], raw_minus=nminus[m],
            sp=sp[m], ed=ed[m]))

    # rebuild outlier with the same within cluster+width median normalisation
    for key, src in (("both", "raw_both"), ("plus", "raw_plus"),
                     ("minus", "raw_minus")):
        grp = defaultdict(list)
        for r in rows:
            grp[(r["cluster"], r["width"])].append(r[src])
        med = {k: sorted(v)[len(v) // 2] for k, v in grp.items()}
        for r in rows:
            r["out_" + key] = ((r[src] + 1.0)
                               / (med[(r["cluster"], r["width"])] + 1.0))

    d = [abs(r["out_both"] - r["old"]) for r in rows]
    print(f"{len(rows):,} windows; rebuilt 'both' vs the committed outlier: "
          f"median |diff| {statistics.median(d):.4f}, max {max(d):.4f}")
    if statistics.median(d) > 0.01:
        print("  WARNING: rebuild does not reproduce the committed column")
    print()

    feats = [("structure", "npairs"), ("rec_both", "out_both"),
             ("rec_plus", "out_plus"), ("rec_minus", "out_minus")]
    for name, src in feats:
        for W in WIDTHS:
            bw = [r for r in rows if r["width"] == W]
            if len(bw) < 200:
                continue
            sign = 1.0 if name == "structure" else -1.0
            co = fit([sign * r[src] for r in bw],
                     [[1.0, r["sp"], r["ed"]] for r in bw])
            res = [sign * r[src] - (co[0] + co[1] * r["sp"] + co[2] * r["ed"])
                   for r in bw]
            m0 = statistics.median(res)
            mad = statistics.median([abs(x - m0) for x in res]) or 1e-9
            for r, v in zip(bw, res):
                r[name] = -((v - m0) / (1.4826 * mad))

    rows = [r for r in rows if all(n in r for n, _ in feats)]
    pos = [r for r in rows if r["tp"]]
    neg = [r for r in rows if not r["tp"] and not r["has_cm"]]
    print(f"masked dez: {len(pos):,} positives, {len(neg):,} negatives\n")

    print(f"{'feature':<12}{'AUC':>8}{'rec@50%':>10}{'rec@70%':>10}"
          f"{'rec@80%':>10}")
    res_tbl = []
    for name, _ in feats:
        a = auc([r[name] for r in pos], [r[name] for r in neg])
        sc = [(r[name], True) for r in pos] + [(r[name], False) for r in neg]
        rr = [recall_at_precision(sc, t)[0] for t in (0.5, 0.7, 0.8)]
        res_tbl.append((name, a, rr))
        print(f"{name:<12}{a:>8.4f}" + "".join(f"{x:>10.1%}" for x in rr))

    print("\nminus-strand share of cross-cluster reach")
    for lab, g2 in (("ribozyme windows", pos), ("other windows", neg)):
        tot = [r for r in g2 if r["raw_both"] > 0]
        sh = [r["raw_minus"] / r["raw_both"] for r in tot]
        print(f"  {lab:<18} {len(tot):>6,} with any reach, "
              f"median minus share {statistics.median(sh):.2f}")

    with open(args.out, "w") as fh:
        print("feature\tauc\trecall_at_50\trecall_at_70\trecall_at_80",
              file=fh)
        for name, a, rr in res_tbl:
            print(f"{name}\t{a:.4f}\t{rr[0]:.4f}\t{rr[1]:.4f}\t{rr[2]:.4f}",
                  file=fh)


if __name__ == "__main__":
    main()
