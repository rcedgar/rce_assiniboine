#!/usr/bin/env python3
"""Are a circle's two ribozymes the same piece of rod read on opposite strands?

doc/finding_ribozymes_de_novo_in_a_rod.md found that for HDV they are: the
genomic ribozyme is paired across the rod to the antigenomic one, so "arm A
resembles the reverse complement of arm B" is predicted by rod complementarity
and by the ribozymes being structural homologs alike, and no cross arm test can
separate them. A family whose two ribozymes sit at DIFFERENT places in the rod
does not have that confound, so the structural tests are interpretable there.

For each circle with a plus and a minus hit of the same CM, the best scoring of
each is taken, and the question asked of the circle's own RNAfold structure is:
of the plus hit's positions that are paired at all, what fraction pair into the
minus hit's span? Near 1 means the two ribozymes are rod partners (HDV-like,
confounded). Near 0 has two readings, which overlap_frac separates: if the two
hits also overlap each other the circle has one ribozyme site read both ways, and
if their spans are disjoint the two ribozymes really are at independent places in
the rod, which is the interpretable case.

Coordinates are 1-based plus-strand positions of the rotated sequence, as in
ribozymes.tsv and in clusterN.rnafold.txt, which are the same frame of reference.

    python3 rbz_rod_partner.py RUNDIR [--cm hhr_all_270322] [--out TSV]
"""

import argparse
import os
import sys
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("rundir", help="dez_denovo/min_idN, with ribozymes.tsv and clusters/")
    p.add_argument("--cm", default="hhr_all_270322",
                   help="CM to pair up (default hhr_all_270322), all for any")
    p.add_argument("--out", help="per circle TSV (default RUNDIR/rod_partner.tsv)")
    p.add_argument("--min_frac", type=float, default=0.5,
                   help="a circle is called rod-partnered at this fraction (default 0.5)")
    return p.parse_args()


def read_rnafold(path):
    """acc -> dot-bracket of the MFE structure"""
    folds = {}
    acc = seq = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                acc, seq = line[1:].split()[0], None
            elif line and acc is not None:
                if seq is None:
                    seq = line
                elif acc not in folds:
                    folds[acc] = line.split()[0]
    return folds


def pair_table(ss):
    """0-based partner of each position, or -1. Circular folds are still written
    as balanced brackets, because chords that do not cross on the circle do not
    cross when it is cut."""
    partner = [-1] * len(ss)
    stack = []
    for i, c in enumerate(ss):
        if c == "(":
            stack.append(i)
        elif c == ")":
            if not stack:
                return None
            j = stack.pop()
            partner[i], partner[j] = j, i
    return None if stack else partner


def positions(start, end, length):
    """0-based positions of a 1-based inclusive span that may wrap the origin"""
    if start <= end:
        return set(range(start - 1, end))
    return set(range(start - 1, length)) | set(range(0, end))


def main():
    args = parse_args()
    rbz_tsv = os.path.join(args.rundir, "ribozymes.tsv")
    if not os.path.exists(rbz_tsv):
        sys.exit(f"{rbz_tsv} not found, run dez_denovo.bash first")

    # Best scoring hit per (cluster, acc, cm, strand)
    best = {}
    with open(rbz_tsv) as f:
        header = next(f).rstrip("\n").split("\t")
        for line in f:
            r = dict(zip(header, line.rstrip("\n").split("\t")))
            if args.cm != "all" and r["cm"] != args.cm:
                continue
            key = (int(r["cluster"]), r["acc"], r["cm"], r["strand"])
            hit = (float(r["score"]), int(r["start"]), int(r["end"]))
            if key not in best or hit > best[key]:
                best[key] = hit

    pairs = defaultdict(dict)       # (cluster, acc, cm) -> strand -> hit
    for (cluster, acc, cm, strand), hit in best.items():
        pairs[cluster, acc, cm][strand] = hit

    folds = {}
    rows = []
    for (cluster, acc, cm), by_strand in sorted(pairs.items()):
        if len(by_strand) != 2:
            continue
        if cluster not in folds:
            path = os.path.join(args.rundir, "clusters", f"cluster{cluster}.rnafold.txt")
            folds[cluster] = read_rnafold(path)
        ss = folds[cluster].get(acc)
        if ss is None:
            sys.exit(f"cluster{cluster}.rnafold.txt: {acc} not found")
        partner = pair_table(ss)
        if partner is None:
            sys.exit(f"cluster{cluster}.rnafold.txt: {acc} structure is unbalanced")
        length = len(ss)
        plus = positions(by_strand["+"][1], by_strand["+"][2], length)
        minus = positions(by_strand["-"][1], by_strand["-"][2], length)
        paired = [i for i in sorted(plus) if partner[i] >= 0]
        into = [i for i in paired if partner[i] in minus]
        frac = len(into) / len(paired) if paired else 0.0
        overlap = len(plus & minus) / len(plus)
        rows.append((cluster, acc, cm, length, by_strand["+"][1], by_strand["+"][2],
                     by_strand["-"][1], by_strand["-"][2], len(plus), len(paired),
                     len(into), overlap, frac))

    out = args.out or os.path.join(args.rundir, "rod_partner.tsv")
    with open(out, "w") as f:
        print("cluster", "acc", "cm", "length", "plus_start", "plus_end",
              "minus_start", "minus_end", "plus_nt", "plus_paired",
              "paired_into_minus", "overlap_frac", "frac_into_minus",
              sep="\t", file=f)
        for r in rows:
            print(*r[:-2], f"{r[-2]:.3f}", f"{r[-1]:.3f}", sep="\t", file=f)

    if not rows:
        sys.exit("no circle has a plus and a minus hit of the same CM")
    fracs = sorted(r[-1] for r in rows)
    mid = fracs[len(fracs) // 2]
    n_partner = sum(f >= args.min_frac for f in fracs)
    print(f"{len(rows)} circles with a plus and a minus {args.cm} hit, "
          f"median frac_into_minus {mid:.3f}")
    low = [r for r in rows if r[-1] < args.min_frac]
    disjoint = sum(1 for r in low if r[-2] < 0.1)
    print(f"  rod partners (frac >= {args.min_frac:g}): {n_partner} "
          f"({100 * n_partner / len(rows):.1f}%), not partnered: "
          f"{len(low)} ({100 * len(low) / len(rows):.1f}%)")
    print(f"  of those not partnered, {disjoint} have disjoint spans (two "
          f"ribozymes at independent places) and {len(low) - disjoint} overlap "
          "each other (one site read both ways)")
    print("  distribution of frac_into_minus:")
    for lo in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]:
        n = sum(lo <= f < lo + 0.1 or (lo == 0.9 and f == 1.0) for f in fracs)
        if n:
            print(f"    {lo:.1f}-{lo + 0.1:.1f}: {n}")

    # Per cluster, so that the interpretable families can be picked out
    by_cluster = defaultdict(list)
    for r in rows:
        by_cluster[r[0]].append(r[-1])
    print("  clusters with the lowest median (ribozymes at independent places):")
    meds = sorted(((sorted(v)[len(v) // 2], c, len(v)) for c, v in by_cluster.items()))
    for med, c, n in meds[:10]:
        print(f"    cluster {c}\t{n} circles\tmedian {med:.3f}")
    print(f"{out}")


if __name__ == "__main__":
    main()
