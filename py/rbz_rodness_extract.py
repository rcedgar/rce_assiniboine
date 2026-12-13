#!/usr/bin/env python3
"""Extract every member of the rod-like clusters, for the matched background.

Stage 2 of the rodness-matched background. The screen gives a median rodness
per cluster from four folded sequences; this pulls all members of the clusters
that passed, in one streaming pass of the ROD FASTA, so they can be
dereplicated and then have their rodness re-measured on the surviving members.

Re-measuring afterwards is the point. The previous background was depleted of
rod-like families, 0.4% against the 6 to 7% of random ROD clusters, and the
cause was never identified: it could be the size-and-length matching, the
length band, or the dereplication itself. Selecting on rodness measured on the
FINAL members makes the match hold whatever the mechanism was.
"""

import argparse
import csv
import os
import sys


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--fasta", required=True)
    p.add_argument("--clusters-tsv", required=True)
    p.add_argument("--screen", required=True, help="rodness_screen.tsv")
    p.add_argument("--max-rodness", type=float, default=0.13)
    p.add_argument("--min-len", type=int, default=250)
    p.add_argument("--max-len", type=int, default=1500)
    p.add_argument("--min-members", type=int, default=16)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    keep = {r["cluster"] for r in csv.DictReader(open(args.screen),
                                                 delimiter="\t")
            if float(r["median_rodness"]) <= args.max_rodness}
    print(f"{len(keep):,} clusters at rodness <= {args.max_rodness}")
    of = {}
    with open(args.clusters_tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 1 and f[1] in keep:
                of[f[0]] = f[1]
    print(f"{len(of):,} member labels to collect")

    os.makedirs(args.outdir, exist_ok=True)
    # Accumulate in memory rather than holding a file handle per cluster:
    # there are tens of thousands of clusters, far past any open-file limit.
    acc, name, buf, n = {}, None, [], 0

    def emit(nm, seq):
        c = of.get(nm)
        if c is None or not (args.min_len <= len(seq) <= args.max_len):
            return
        acc.setdefault(c, []).append((nm, seq))

    with open(args.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    emit(name, "".join(buf))
                name = line[1:].split()[0]
                buf = []
                n += 1
                if n % 2000000 == 0:
                    print(f"  scanned {n:,}", flush=True)
            else:
                buf.append(line.strip())
    if name is not None:
        emit(name, "".join(buf))

    counts = {}
    for c, v in acc.items():
        if len(v) < args.min_members:
            continue
        with open(f"{args.outdir}/cluster{c}.fna", "w") as fh:
            for nm, seq in v:
                print(f">{nm}\n{seq}", file=fh)
        counts[c] = len(v)
    print(f"wrote {len(counts):,} clusters to {args.outdir} "
          f"({len(acc) - len(counts):,} dropped under {args.min_members} "
          f"in-band members)")
    return


if __name__ == "__main__":
    main()
