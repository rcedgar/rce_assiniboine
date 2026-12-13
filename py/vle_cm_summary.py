#!/usr/bin/env python3
"""CM hits over the broad VLE collection, by VLE family and by ribozyme type.

The question is whether this collection supplies the non-hammerhead families
that dez and ROD could not. Two things have to hold: a large majority of
sequences carry a CM hit at all, and the hits are not all hammerhead.

Sequences were searched doubled, so a hit can be reported twice for one locus,
once in each copy. Hits are therefore deduplicated per (sequence, CM) before
anything is counted, and a locus is only counted once however many copies it
appears in.

Hammerhead CMs in the key, for the split: hhr_all_270322, Hammerhead_II,
mini_newhhr_FINAL, newhhr2_b, fusarihhr1_NCBI_2_10. The other ten are not.
"""

import argparse
import sys
from collections import defaultdict

HH = {"hhr_all_270322", "Hammerhead_II", "mini_newhhr_FINAL",
      "newhhr2_b", "fusarihhr1_NCBI_2_10"}


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--tbl", required=True)
    p.add_argument("--fasta", required=True, help="to count sequences with no hit")
    p.add_argument("--max-evalue", type=float, default=1e-3)
    p.add_argument("--out", required=True)
    p.add_argument("--positives", help="write the CM-positive labels here")
    return p.parse_args()


def main():
    args = parse_args()
    fam_tot = defaultdict(int)
    allseq = []
    with open(args.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                lab = line[1:].split()[0]
                allseq.append(lab)
                fam_tot[lab.split("_")[0]] += 1

    hits = defaultdict(set)          # label -> {cm}
    with open(args.tbl) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 16:
                continue
            try:
                ev = float(f[15])
            except ValueError:
                continue
            if ev > args.max_evalue:
                continue
            hits[f[0]].add(f[2])

    print(f"{len(hits):,} of {len(allseq):,} sequences carry a CM hit at "
          f"E <= {args.max_evalue:g}  ({len(hits)/len(allseq):.1%})\n")

    print(f"{'VLE family':<10}{'seqs':>8}{'with CM':>9}{'rate':>8}"
          f"{'hammerhead':>12}{'other only':>12}{'both':>7}")
    rows = []
    for fam in sorted(fam_tot):
        labs = [l for l in allseq if l.split("_")[0] == fam]
        n = len(labs)
        wh = [l for l in labs if l in hits]
        h = sum(1 for l in wh if hits[l] & HH)
        o = sum(1 for l in wh if hits[l] - HH)
        both = sum(1 for l in wh if (hits[l] & HH) and (hits[l] - HH))
        print(f"{fam:<10}{n:>8,}{len(wh):>9,}{len(wh)/n:>8.1%}"
              f"{h:>12,}{o-both:>12,}{both:>7,}")
        rows.append((fam, n, len(wh), h, o - both, both))

    print(f"\n{'CM':<24}{'sequences':>11}{'VLE families':>14}")
    bycm = defaultdict(set)
    for l, cms in hits.items():
        for c in cms:
            bycm[c].add(l)
    for c in sorted(bycm, key=lambda c: -len(bycm[c])):
        fams = {l.split("_")[0] for l in bycm[c]}
        tag = "" if c in HH else "   <- not hammerhead"
        print(f"{c:<24}{len(bycm[c]):>11,}{len(fams):>14}{tag}")

    nonhh = {l for l, c in hits.items() if c - HH}
    print(f"\n{len(nonhh):,} sequences carry a NON-hammerhead CM "
          f"({len(nonhh)/len(allseq):.1%} of all, "
          f"{len(nonhh)/max(1,len(hits)):.1%} of CM-positive)")

    with open(args.out, "w") as fh:
        print("vle_family\tseqs\twith_cm\thammerhead\tother_only\tboth", file=fh)
        for r in rows:
            print("\t".join(str(x) for x in r), file=fh)
    if args.positives:
        with open(args.positives, "w") as fh:
            for l in allseq:
                if l in hits:
                    print(l, file=fh)
        print(f"wrote {len(hits):,} CM-positive labels to {args.positives}")


if __name__ == "__main__":
    main()
