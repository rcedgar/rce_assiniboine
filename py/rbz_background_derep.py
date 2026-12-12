#!/usr/bin/env python3
"""Dereplicate each candidate background cluster at a given identity.

A ROD 70% cluster is mostly a stack of near-identical circles from different SRA
runs: dereplicating at 97% keeps only 16.7% of members, and median mean pairwise
identity falls from 0.972 to 0.806. dez sits at 0.689, so the threshold has to
be swept lower and the one landing closest to dez is the one to use.

Written as a driver rather than shell because the pool holds thousands of files
per threshold and shell globs exceed ARG_MAX once a few thresholds have run.
Outputs go in a per-threshold subdirectory, nr<id>/cluster<N>.fa, so each run is
self-contained and nothing has to be moved afterwards.
"""

import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pool", default="dez_rbz_background_null/pool")
    p.add_argument("--id", type=int, required=True,
                   help="identity as a percentage, e.g. 85 for -id 0.85")
    p.add_argument("--jobs", type=int, default=32)
    p.add_argument("--circuclust", default="circuclust")
    p.add_argument("--out")
    return p.parse_args()


def count_and_meanlen(path):
    """(sequences, mean ungapped length) of a FASTA file"""
    n, tot, cur = 0, 0, 0
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    if cur:
                        tot += cur
                    n += 1
                    cur = 0
                else:
                    cur += len(line.strip())
        if cur:
            tot += cur
    except OSError:
        return 0, 0
    return n, (tot // n if n else 0)


def main():
    args = parse_args()
    pool = args.pool
    dest = os.path.join(pool, f"nr{args.id}")
    os.makedirs(dest, exist_ok=True)

    srcs = []
    with os.scandir(pool) as it:
        for e in it:
            if e.is_file() and e.name.startswith("cluster") \
                    and e.name.endswith(".fna"):
                srcs.append(e.name)
    srcs.sort()
    if not srcs:
        raise SystemExit(f"no cluster*.fna in {pool}")
    print(f"{len(srcs)} candidate clusters, dereplicating at 0.{args.id} "
          f"with {args.jobs} jobs")

    def one(name):
        cl = name[len("cluster"):-len(".fna")]
        src = os.path.join(pool, name)
        out = os.path.join(dest, f"cluster{cl}.fa")
        if not (os.path.exists(out) and os.path.getsize(out) > 0):
            r = subprocess.run(
                [args.circuclust, "-cluster", src, "-id", f"0.{args.id}",
                 "-threads", "1", "-centroids", out, "-tsvout", os.devnull],
                capture_output=True, text=True)
            if r.returncode != 0 and not os.path.exists(out):
                return cl, 0, 0, 0, False
        n, ml = count_and_meanlen(out)
        s, _ = count_and_meanlen(src)
        return cl, s, n, ml, True

    rows, failed, done = [], 0, 0
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for cl, s, n, ml, ok in ex.map(one, srcs):
            done += 1
            if not ok:
                failed += 1
                continue
            rows.append((cl, s, n, ml))
            if done % 1000 == 0:
                print(f"  {done}/{len(srcs)}", file=sys.stderr)

    out = args.out or f"dez_rbz_background_null/survivors_{args.id}.tsv"
    with open(out, "w") as fh:
        print("cluster\tsrc_size\tnr_size\tmean_len", file=fh)
        for cl, s, n, ml in sorted(rows, key=lambda r: int(r[0])):
            print(f"{cl}\t{s}\t{n}\t{ml}", file=fh)

    keep = [r[2] / r[1] for r in rows if r[1] > 0]
    big = [r for r in rows if r[2] >= 8]
    band = [r for r in big if 350 <= r[3] <= 1300]
    print(f"  {len(rows)} clusters ({failed} failed), "
          f"mean keep rate {sum(keep) / max(1, len(keep)):.3f}")
    print(f"  >=8 survivors: {len(big)}, of those in the dez length band: "
          f"{len(band)}")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
