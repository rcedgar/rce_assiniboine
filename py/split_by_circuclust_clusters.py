#!/usr/bin/env python3
"""Write one FASTA per circuclust -cluster cluster with at least --min_size sequences.

Input is circuclust -cluster -tsvout, with records
  C <centroid label> . .
  H <query label> <centroid label> <strand> <pctid> <offset>
and the FASTA that was clustered. Each cluster is written as OUTDIR/scN.fa, centroid
first, then members in input order, with N the rank by size (1 = largest). Sequences
are written as they are in the input, not rotated. OUTDIR/superclusters.tsv has one
line per cluster written (sc, size, centroid).

Caveat: UCLUST assigns a sequence to the first centroid it matches at -id, not
the best, so a few sequences near a boundary between clusters can land in a
neighbouring cluster, and two sequences that are similar to each other can be in
different clusters.

    python3 split_by_circuclust_clusters.py clusters.tsv seqs.fa OUTDIR [--min_size 8]
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fasta import ReadSeqsDict, WriteSeq


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tsv", help="circuclust -cluster -tsvout")
    p.add_argument("fasta", help="the FASTA that was clustered")
    p.add_argument("outdir")
    p.add_argument("--min_size", type=int, default=8,
                   help="write clusters with at least this many sequences (default 8)")
    return p.parse_args()


def read_clusters(path):
    """centroid label -> [labels], centroid first"""
    clusters = {}
    with open(path) as f:
        for line_nr, line in enumerate(f, 1):
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "C":
                if fields[1] in clusters:
                    sys.exit(f"{path}:{line_nr}: centroid twice: {fields[1]}")
                clusters[fields[1]] = [fields[1]]
            elif fields[0] == "H":
                if fields[2] not in clusters:
                    sys.exit(f"{path}:{line_nr}: centroid not seen yet: {fields[2]}")
                clusters[fields[2]].append(fields[1])
            else:
                sys.exit(f"{path}:{line_nr}: unexpected record type '{fields[0]}'")
    return clusters


def main():
    args = parse_args()
    clusters = read_clusters(args.tsv)
    seqs = ReadSeqsDict(args.fasta)
    n_seqs = sum(map(len, clusters.values()))
    if n_seqs != len(seqs):
        sys.exit(f"{n_seqs} sequences in {args.tsv}, {len(seqs)} in {args.fasta}")

    os.makedirs(args.outdir, exist_ok=True)
    ordered = sorted(clusters.values(), key=lambda c: -len(c))  # stable: input order
    n_written = n_in = 0
    with open(os.path.join(args.outdir, "superclusters.tsv"), "w") as f:
        print("sc", "size", "centroid", sep="\t", file=f)
        for sc, labels in enumerate(ordered, 1):
            if len(labels) < args.min_size:
                break
            with open(os.path.join(args.outdir, f"sc{sc}.fa"), "w") as fa:
                for label in labels:
                    if label not in seqs:
                        sys.exit(f"{args.fasta}: missing {label}")
                    WriteSeq(fa, seqs[label], label)
            print(sc, len(labels), labels[0], sep="\t", file=f)
            n_written += 1
            n_in += len(labels)

    sizes = [len(c) for c in ordered]
    print(f"{len(clusters)} clusters of {n_seqs} sequences, largest {sizes[0]}; "
          f"{n_written} clusters with >= {args.min_size} written, {n_in} sequences "
          f"({100 * n_in / n_seqs:.1f}%), sum of size^2 "
          f"{sum(s * s for s in sizes[:n_written]):.3g}")
    for lo, hi in ((args.min_size, 15), (16, 31), (32, 63), (64, 127), (128, 255),
                   (256, 511), (512, 1023), (1024, 2047), (2048, 4095), (4096, 10**9)):
        n = sum(lo <= s <= hi for s in sizes)
        if n:
            print(f"  size {lo}-{hi if hi < 10**9 else 'max'}: {n} clusters")


if __name__ == "__main__":
    main()
