#!/usr/bin/env python3
"""Per-circle ribozyme CM hit statistics, for comparing real circles with a
shuffled control.

The question is not how many CM hits there are but how often one circle carries a
hit on BOTH strands, which is what rolling-circle replication of both polarities
needs and what noise has no reason to produce.

Input is cmsearch --tblout of the DOUBLED sequences and the undoubled FASTA they
were doubled from, which gives the circle lengths. Hits are filtered exactly as
py/cluster_ribozyme_gff.py does: E-value at most --max_evalue, starting in the
first copy, no longer than the circle, and overlapping hits on one strand resolved
to the lowest E-value model, so that one site counts once however many CMs
describe it. Resolution is per strand and so cannot change which strands have a
hit: the both-strand count is the same with or without it.

    python3 rbz_pair_stats.py hits.tbl circles.fa --label real [--cm NAME]
"""

import argparse
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_ribozyme_gff import resolve_overlaps
from fasta import ReadSeqsDict


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tbl", help="cmsearch --tblout of the doubled sequences")
    p.add_argument("fasta", help="the undoubled FASTA, for circle lengths")
    p.add_argument("--max_evalue", type=float, default=1e-3,
                   help="keep hits with E-value at most this (default 1e-3)")
    p.add_argument("--max_overlap", type=float, default=0.5,
                   help="hits on one strand overlapping by more than this keep "
                        "only the lowest E-value model (default 0.5)")
    p.add_argument("--cm", help="count only this CM (default all)")
    p.add_argument("--label", default="", help="name for this set in the output")
    p.add_argument("--tsv", help="write the per-CM table here as well")
    return p.parse_args()


def main():
    args = parse_args()
    lengths = {label.split()[0]: len(seq)
               for label, seq in ReadSeqsDict(args.fasta).items()}

    hits = []
    with open(args.tbl) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 16:
                continue
            acc, cm, strand = fields[0], fields[2], fields[9]
            lo, hi = sorted((int(fields[7]), int(fields[8])))
            score, evalue = float(fields[14]), float(fields[15])
            if evalue > args.max_evalue or (args.cm and cm != args.cm):
                continue
            if acc not in lengths:
                sys.exit(f"{args.tbl}: {acc} is not in {args.fasta}")
            length = lengths[acc]
            if lo > length or hi - lo + 1 > length:
                continue            # second copy, or longer than the circle
            # The shape resolve_overlaps expects, with 0-based lo/hi
            hits.append((0, acc, cm, lo - 1, hi - 1, strand, score, evalue))

    n_found = len(hits)
    hits, _ = resolve_overlaps(hits, lengths, args.max_overlap)
    strands = defaultdict(set)          # acc -> strands with any kept hit
    cm_strands = defaultdict(set)       # (cm, acc) -> strands
    for _, acc, cm, _, _, strand, _, _ in hits:
        strands[acc].add(strand)
        cm_strands[cm, acc].add(strand)
    n_kept = len(hits)

    n = len(lengths)
    with_hit = len(strands)
    both = sum(1 for s in strands.values() if len(s) == 2)
    name = args.label or os.path.basename(args.tbl)
    print(f"=== {name}: {n} circles, {n_kept} hits kept of {n_found} "
          f"({n_found - n_kept} resolved to a better model) (E <= {args.max_evalue:g}"
          + (f", CM {args.cm}" if args.cm else "") + ")")
    print(f"  circles with any hit   {with_hit:7d}  {100 * with_hit / n:6.2f}%")
    print(f"  circles with BOTH      {both:7d}  {100 * both / n:6.2f}%")
    print(f"  circles with one only  {with_hit - both:7d}  "
          f"{100 * (with_hit - both) / n:6.2f}%")

    per_cm = defaultdict(lambda: [set(), 0])
    for (cm, acc), ss in cm_strands.items():
        per_cm[cm][0].add(acc)
        if len(ss) == 2:
            per_cm[cm][1] += 1
    rows = sorted(per_cm.items(), key=lambda x: -len(x[1][0]))
    if rows:
        print(f"  {'CM':24s} {'circles':>8s} {'both strands':>13s}")
        for cm, (accs, nboth) in rows:
            print(f"  {cm:24s} {len(accs):8d} {nboth:13d}")
    if args.tsv:
        with open(args.tsv, "w") as f:
            print("set", "cm", "circles", "both_strands", sep="\t", file=f)
            for cm, (accs, nboth) in rows:
                print(name, cm, len(accs), nboth, sep="\t", file=f)


if __name__ == "__main__":
    main()
