#!/usr/bin/env python3
"""Leave-one-family-out test: can round 1 find a family that is genuinely novel?

The question this answers. Round 1 recovers 64% of the rare-family loci without
any ribozyme model in the selection, which looks like de novo discovery. But one
of its two statistics, the cross-cluster ratio, works by finding a window's
relatives in OTHER clusters. Hammerhead sits in 41 clusters, so hammerhead
windows support each other. A truly novel family has no relatives anywhere, so
that support would not exist, and the apparent discovery could be an artifact of
the family already being abundant.

The test. For each family F, simulate F being confined to a single cluster by
discarding every hit that lands in a different cluster that also contains F. That
removes exactly the support F's own members give each other and leaves all other
similarity, including rod homology, untouched. Then re-rank, re-select and ask
whether F's loci are still recovered.

Three arms per family:

  full        the shipped statistic, for reference
  holdout     F's self-support removed: the novel-family simulation
  npairs      cross-cluster dropped entirely, structure agreement alone, which
              is the floor and needs no homology at all

Each is scored against the same geometry-matched null used elsewhere: permute
which windows are picked, keeping the per-cluster count and window-width multiset
exactly. An arm passes if recovery stays clearly above its null.

Reads dez_window_grid/all_hits.tbl (the raw nhmmer table, 552 MB, streamed once).
"""

import argparse
import csv
import random
import statistics
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--hits", default="dez_window_grid/all_hits.tbl")
    p.add_argument("--max-evalue", type=float, default=0.01)
    p.add_argument("--k", type=int, default=4)
    p.add_argument("--reps", type=int, default=300)
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--min-loci", type=int, default=3,
                   help="skip families with fewer loci than this")
    p.add_argument("--out", default="dez_window_grid/holdout.tsv")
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


def main():
    args = parse_args()
    g = args.grid
    man = {r["model"]: r for r in read_tsv(f"{g}/manifest.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{g}/alifold_plus.tsv")}
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{g}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{g}/end_dist.tsv")}
    loci = read_tsv(f"{g}/rbz_loci.tsv")

    models = [m for m in ali if m in man and m in sp and m in ed]
    by_cluster = defaultdict(list)
    for m in models:
        by_cluster[man[m]["cluster"]].append(m)

    by_locus = defaultdict(list)
    for l in loci:
        by_locus[l["cluster"]].append(l)
    fam_loci = defaultdict(list)
    for l in loci:
        fam_loci[l["cms"].split(",")[0] if l["cms"] else "none"].append(l)
    # which clusters contain each family: the support to be removed
    fam_clusters = defaultdict(set)
    for l in loci:
        fam_clusters[l["cms"].split(",")[0] if l["cms"] else "none"].add(l["cluster"])

    print(f"streaming {args.hits} ...")
    hits = defaultdict(set)
    n = 0
    for line in open(args.hits):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 14:
            continue
        try:
            ev = float(f[12])
        except ValueError:
            continue
        if ev > args.max_evalue:
            continue
        model = f[2]
        tc = f[0].split("|")[0][1:]
        if tc == model.split("_")[0][1:]:
            continue
        hits[model].add(tc)
        n += 1
    print(f"  {n} hits under E={args.max_evalue}, "
          f"{len(hits)} models with at least one")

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

    def cross_stat(exclude):
        """the outlier ratio, with hits to the excluded clusters discarded"""
        cnt = {m: len(hits.get(m, set()) - exclude) for m in models}
        grp = defaultdict(list)
        for m in models:
            grp[(man[m]["cluster"], man[m]["window"])].append(cnt[m])
        med = {k: sorted(v)[len(v) // 2] for k, v in grp.items()}
        return standardise(lambda m: -((cnt[m] + 1.0) /
                                       (med[(man[m]["cluster"],
                                             man[m]["window"])] + 1.0)))

    def merge(iv):
        out = []
        for lo, hi in sorted(iv):
            if out and lo - out[-1][1] - 1 <= args.merge_gap:
                out[-1][1] = max(out[-1][1], hi)
            else:
                out.append([lo, hi])
        return out

    def recovered(picks, target_loci):
        """fraction of target_loci with at least half their columns covered"""
        cols = defaultdict(set)
        for cn, ms in picks.items():
            for lo, hi in merge([(int(man[m]["col_lo"]), int(man[m]["col_hi"]))
                                 for m in ms]):
                cols[cn].update(range(lo, hi + 1))
        ok = 0
        for l in target_loci:
            span = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
            if len(span & cols[l["cluster"]]) >= 0.5 * len(span):
                ok += 1
        return ok / max(1, len(target_loci))

    rng = random.Random(17)

    def evaluate(rank, target_loci):
        picks = {cn: sorted(ms, key=lambda m: rank.get(m, 9.0))[:args.k]
                 for cn, ms in by_cluster.items()}
        obs = recovered(picks, target_loci)
        shape = {cn: [man[m]["window"] for m in ms] for cn, ms in picks.items()}
        nulls = []
        for _ in range(args.reps):
            np_ = {}
            for cn, sizes in shape.items():
                pool = defaultdict(list)
                for m in by_cluster[cn]:
                    pool[man[m]["window"]].append(m)
                np_[cn] = [rng.choice(pool[s]) for s in sizes if pool[s]]
            nulls.append(recovered(np_, target_loci))
        mu = statistics.fmean(nulls)
        ge = sum(1 for x in nulls if x >= obs)
        return obs, mu, obs - mu, (ge + 1) / (args.reps + 1)

    full_cross = cross_stat(set())
    full_rank = {m: (npairs.get(m, 9.0) + full_cross.get(m, 9.0)) / 2
                 for m in models}

    fams = sorted((f for f, ls in fam_loci.items()
                   if len(ls) >= args.min_loci and f != "none"),
                  key=lambda f: -len(fam_loci[f]))
    out = open(args.out, "w")
    print("family\tn_loci\tn_clusters\tarm\tfound\tnull\texcess\tp", file=out)
    print(f"\n{'family':<18}{'loci':>5}{'clus':>5}  {'arm':<9}"
          f"{'found':>7}{'null':>7}{'excess':>8}{'p':>7}")
    for fam in fams:
        tl = fam_loci[fam]
        arms = {"full": full_rank}
        hc = cross_stat(fam_clusters[fam])
        arms["holdout"] = {m: (npairs.get(m, 9.0) + hc.get(m, 9.0)) / 2
                           for m in models}
        arms["npairs"] = npairs
        for arm in ("full", "holdout", "npairs"):
            obs, mu, exc, p = evaluate(arms[arm], tl)
            print(f"{fam}\t{len(tl)}\t{len(fam_clusters[fam])}\t{arm}"
                  f"\t{obs:.3f}\t{mu:.3f}\t{exc:+.3f}\t{p:.3f}", file=out)
            lbl = f"{fam:<18}{len(tl):>5}{len(fam_clusters[fam]):>5}  " \
                if arm == "full" else " " * 30
            print(f"{lbl}{arm:<9}{obs:>7.3f}{mu:>7.3f}{exc:>+8.3f}{p:>7.3f}")
        print()
    out.close()
    print(f"written to {args.out}")
    print("""
Reading this table: compare holdout against full. If holdout stays well above
its null, the family is found without help from its own relatives, which is what
a novel family would face. If holdout collapses to its null while full is high,
that family was only found because it is already abundant.""")


if __name__ == "__main__":
    main()
