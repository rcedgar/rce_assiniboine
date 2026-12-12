#!/usr/bin/env python3
"""Select background clusters matching the dez clusters in BOTH size and length.

The null must differ from the dez data in one respect only: that its clusters
are mostly ribozyme-free. Everything else that moves the window score has to
match, and there are two such factors, not one.

Cluster size, because RNAalifold finds more consensus pairs in a deeper
alignment, and because the cross-cluster ratio depends on how many sequences
there are to hit.

Circle length, which matters at least as much. It sets the alignment length and
so how many windows a cluster yields, and the rod geometry that self_paired and
end_dist measure is defined relative to circle length. Matching on size alone
drew a background with median length 293 nt against dez's 548, because the
size>=8 background is dominated by short circles.

So each dez cluster is matched on both, weighted equally on a log scale:

    cost = |log(bg_size / dez_size)| + |log(bg_len / dez_len)|

Each replicate is a mock dez: 129 clusters matching the real ones pair for pair.
Clusters are drawn without replacement across replicates, so no background
cluster is ever reused.

Background clusters come from ROD v1.1 circles clustered at 70% identity. That
is tighter than the dez clustering at 60%, which is not matched here and is
checked after alignment instead: a more conserved alignment yields consensus
pairs more easily, so a residual mismatch inflates the null and makes the
resulting p-values conservative rather than permissive.
"""

import argparse
import bisect
import csv
import glob
import math
import os
import statistics
from collections import defaultdict

GAPS = set("-.~")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stats", default="dez_rbz_background_null/cluster_stats.tsv")
    p.add_argument("--dez-clusters", default="dez_denovo/min_id60/clusters")
    p.add_argument("--reps", type=int, default=5)
    p.add_argument("--max-size-ratio", type=float, default=1.6,
                   help="widest size ratio considered before giving up")
    p.add_argument("--out", default="dez_rbz_background_null/selection.tsv")
    return p.parse_args()


def dez_profile(d):
    """(size, mean ungapped length) for every dez cluster"""
    out = []
    for f in sorted(glob.glob(f"{d}/cluster*.afa")):
        lens, n = [], 0
        for line in open(f):
            if line.startswith(">"):
                lens.append(0)
            elif lens:
                lens[-1] += sum(1 for c in line.strip() if c not in GAPS)
        if lens:
            out.append((os.path.basename(f), len(lens), statistics.fmean(lens)))
    return out


def main():
    args = parse_args()
    dez = dez_profile(args.dez_clusters)
    print(f"{len(dez)} dez clusters: sizes "
          f"{min(d[1] for d in dez)}-{max(d[1] for d in dez)}, mean lengths "
          f"{min(d[2] for d in dez):.0f}-{max(d[2] for d in dez):.0f}")

    # background indexed by size, each size's clusters sorted by mean length
    by_size = defaultdict(list)
    with open(args.stats) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            by_size[int(row["size"])].append(
                (float(row["mean_len"]), row["cluster"]))
    for s in by_size:
        by_size[s].sort()
    keys = {s: [x[0] for x in by_size[s]] for s in by_size}
    used = set()
    sizes_sorted = sorted(by_size)
    print(f"background: {sum(len(v) for v in by_size.values())} clusters "
          f"over {len(by_size)} sizes")

    def draw(s, L):
        """unused background cluster minimising the joint log cost"""
        best, bestc = None, 1e9
        for cand in sizes_sorted:
            sc = abs(math.log(cand / s))
            if sc > math.log(args.max_size_ratio):
                continue
            if sc >= bestc:
                continue              # size penalty alone already too big
            arr = keys[cand]
            i = bisect.bisect_left(arr, L)
            for j in range(max(0, i - 40), min(len(arr), i + 40)):
                ln, cid = by_size[cand][j]
                if cid in used:
                    continue
                c = sc + abs(math.log(ln / L))
                if c < bestc:
                    best, bestc = (cid, cand, ln), c
        return best, bestc

    rows = []
    for rep in range(1, args.reps + 1):
        for name, s, L in dez:
            got, cost = draw(s, L)
            if got is None:
                print(f"  no match for {name} (size {s}, len {L:.0f})")
                continue
            cid, bs, bl = got
            used.add(cid)
            rows.append((rep, name, cid, s, bs, round(L), round(bl), cost))

    idx = defaultdict(int)
    with open(args.out, "w") as fh:
        print("rep\tindex\tbg_cluster\tdez_cluster\tdez_size\tbg_size"
              "\tdez_len\tbg_len\tcost", file=fh)
        for rep, name, cid, s, bs, L, bl, cost in rows:
            idx[rep] += 1
            print(f"{rep}\t{idx[rep]}\t{cid}\t{name}\t{s}\t{bs}\t{L}\t{bl}"
                  f"\t{cost:.4f}", file=fh)

    ex_s = sum(1 for r in rows if r[3] == r[4])
    lr = [r[6] / r[5] for r in rows]
    sr = [r[4] / r[3] for r in rows]
    print(f"\nselected {len(rows)} clusters over {args.reps} replicates, "
          f"{sum(r[4] for r in rows)} sequences")
    print(f"  exact size match      {ex_s}/{len(rows)} "
          f"({100.0 * ex_s / len(rows):.1f}%)")
    print(f"  size ratio   bg/dez   median {statistics.median(sr):.3f}, "
          f"q1 {statistics.quantiles(sr, n=4)[0]:.3f}, "
          f"q3 {statistics.quantiles(sr, n=4)[2]:.3f}")
    print(f"  length ratio bg/dez   median {statistics.median(lr):.3f}, "
          f"q1 {statistics.quantiles(lr, n=4)[0]:.3f}, "
          f"q3 {statistics.quantiles(lr, n=4)[2]:.3f}")
    within = sum(1 for x in lr if 0.85 <= x <= 1.18)
    print(f"  length within +-15%   {within}/{len(rows)} "
          f"({100.0 * within / len(rows):.1f}%)")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
