#!/usr/bin/env python3
"""Members that are CM-negative at a locus where most of their family is not.

A known ribozyme locus in a family MSA is usually occupied by every member. Where
it is occupied by most but not all, the members that are missing are more likely
to carry a diverged copy the covariance model fails to hit than to genuinely lack
the element: they are in the same family, aligned at the same columns, flanked by
the same sequence. Those members are the candidates.

This names them, which the window-level flag cannot: it reports counts only, and
overlapping windows of one locus are counted many times over.

Reported per (family, locus), so one hammerhead is one row however many windows
cover it. A locus is included when the CM-positive share is at least --min-share
and below 1.0.

The output is a hypothesis, not a result. A CM-negative member at an occupied
locus can also be a true loss, a truncated assembly, or an alignment artifact,
and nothing here distinguishes those. Confirming one means folding the member's
own sequence at those columns and checking it forms the catalytic structure.
"""

import argparse
import csv
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rbz_window_grid import (read_ribozymes, span_positions,    # noqa: E402
                             col_maps, read_fasta, GAPS)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--clusters", required=True)
    p.add_argument("--loci", required=True)
    p.add_argument("--ribozymes", required=True)
    p.add_argument("--min-share", type=float, default=0.5)
    p.add_argument("--out", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    rbz = read_ribozymes(args.ribozymes)

    loci = defaultdict(list)
    with open(args.loci) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            loci[r["cluster"]].append(r)

    out = open(args.out, "w")
    print("cluster\tlocus\tcol_lo\tcol_hi\tcms\tn_members\tn_cmpos\t"
          "cmpos_share\tcandidate", sep="", file=out)
    nrow = ncand = 0
    fams = set()
    for cn, rows in sorted(loci.items(), key=lambda kv: int(kv[0])):
        fa = os.path.join(args.clusters, f"cluster{cn}.afa")
        if not os.path.exists(fa):
            continue
        names, seqs = read_fasta(fa)
        maps = col_maps(seqs)
        lengths = [sum(1 for c in s2 if c not in GAPS) for s2 in seqs]
        # per MEMBER, the positions its CM hits occupy, in its own coordinates.
        # Per-sequence annotation is not enough: a member with a hit at one
        # locus would otherwise count as positive at every locus.
        hits = {}
        for i, nm in enumerate(names):
            hits[i] = [span_positions(a, b, lengths[i])
                       for a, b, cm, st in rbz.get(cn, {}).get(nm, [])]
        for r in rows:
            lo, hi = int(r["col_lo"]), int(r["col_hi"])
            # members actually present at these columns
            present = [i for i, sq in enumerate(seqs)
                       if sum(1 for c in sq[lo:hi + 1] if c not in GAPS)
                       >= 0.5 * (hi - lo + 1)]
            if len(present) < 4:
                continue
            # a member is positive AT THIS LOCUS when one of its own hits
            # overlaps the columns the locus spans
            hit = []
            for i in present:
                cols = {maps[i][c] for c in range(lo, hi + 1)
                        if maps[i][c] >= 0}
                if any(cols & h for h in hits[i]):
                    hit.append(i)
            share = len(hit) / len(present)
            if not (args.min_share <= share < 1.0):
                continue
            miss = [names[i] for i in present if i not in set(hit)]
            nrow += 1
            ncand += len(miss)
            fams.add(cn)
            for nm in miss:
                print(f'{cn}\t{r["locus"]}\t{lo}\t{hi}\t{r["cms"]}\t'
                      f'{len(present)}\t{len(hit)}\t{share:.3f}\t{nm}',
                      file=out)
    out.close()
    print(f"{nrow} partially occupied loci in {len(fams)} families")
    print(f"{ncand} candidate members, CM-negative where "
          f">= {args.min_share:.0%} of their family is positive")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
