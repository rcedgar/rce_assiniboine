#!/usr/bin/env python3
"""Per-sequence rodness for the whole ROD set, from precomputed RNAfold output.

big_output/ROD_v1.1_dotbracket.tsv holds a dot-bracket for every one of the
11.3M ROD contigs, folded with -circ. That removes the sampling that limited
the earlier screen, which took a median over four sequences per cluster and
only looked at clusters of size >= 16.

The gain is not speed. It is that rodness becomes a property of a SEQUENCE
rather than of a cluster. Requiring a whole cluster to be rod-like is what
collapsed supply: rod-like AND large AND diverse AND dez-length left 23 to 34
families. A cluster whose median rodness is 0.20 may still contain ten members
at 0.13, and those ten are a rod-like family. Selecting members rather than
clusters is therefore the lever, and it also reaches the long rod-like
sequences that the cluster-median view could not isolate.

Circular folding does not change the measure: on 400 dez rods, median rodness
is 0.053 folded linearly and 0.051 with -circ. Validated against 320 ROD
sequences folded here, the median absolute difference from the TSV is 0.004.
"""

import argparse
import csv
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_window_rod_geometry import pair_table, rod_ends    # noqa: E402


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--folds", required=True, help="ROD_v1.1_dotbracket.tsv")
    p.add_argument("--clusters-tsv", required=True)
    p.add_argument("--min-cluster-size", type=int, default=8)
    p.add_argument("--min-len", type=int, default=250)
    p.add_argument("--max-len", type=int, default=1500)
    p.add_argument("--jobs", type=int, default=32)
    p.add_argument("--out", required=True)
    return p.parse_args()


def rodness_of(rec):
    lab, cl, L, db = rec
    if len(db) != L:
        return None
    e = rod_ends(pair_table(db), L)
    if not e:
        return None
    return f"{lab}\t{cl}\t{L}\t{e[3]:.4f}"


def main():
    args = parse_args()
    # cluster_size is carried only on the CENTROID row; member rows have NA.
    # So the size has to be learned first and then applied to every member,
    # or the selection silently collapses to centroids alone.
    size = {}
    with open(args.clusters_tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 3 and f[3].isdigit():
                size[f[1]] = int(f[3])
    big = {c for c, n in size.items() if n >= args.min_cluster_size}
    print(f"{len(size):,} clusters, {len(big):,} of size >= "
          f"{args.min_cluster_size}", flush=True)
    of = {}
    with open(args.clusters_tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 1 and f[1] in big:
                of[f[0]] = f[1]
    print(f"{len(of):,} member labels in those clusters", flush=True)

    n = kept = 0
    with open(args.folds) as fh, open(args.out, "w") as out, \
            Pool(args.jobs) as pool:
        next(fh)
        print("label\tcluster\tlength\trodness", file=out)

        def recs():
            nonlocal n
            for line in fh:
                n += 1
                if n % 2000000 == 0:
                    print(f"  read {n:,}", flush=True)
                f = line.rstrip("\n").split("\t")
                if len(f) < 4:
                    continue
                cl = of.get(f[0])
                if cl is None:
                    continue
                try:
                    L = int(f[1])
                except ValueError:
                    continue
                if not (args.min_len <= L <= args.max_len):
                    continue
                yield (f[0], cl, L, f[3])

        for r in pool.imap_unordered(rodness_of, recs(), chunksize=2000):
            if r:
                print(r, file=out)
                kept += 1
    print(f"read {n:,} folds, wrote rodness for {kept:,} sequences")


if __name__ == "__main__":
    main()
