#!/usr/bin/env python3
"""Append mcl_cluster and nr_species columns to ambi_rbz_no_orf.tsv.

Usage:
  extend_ambi_rbz_no_orf.py ambi_rbz_no_orf.tsv clusters.I2.txt circuclust.tsv > out.tsv

mcl_cluster: distinct MCL clusters (C<i>, i = 0-based line in mcl output,
  largest first, same IDs as I2.clusters.tsv) of the contig's ORFs
  (labels contig_orfN), comma-separated in increasing i. '*' if none
  (no ORFs, ORFs only singletons, or contig not clustered).
nr_species: circuclust centroid label (C record: itself; H record: column 3).
  '*' if contig not in circuclust TSV.
"""

import re
import sys


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    fn_tsv, fn_mcl, fn_cc = sys.argv[1:]

    contig_cls = {}
    with open(fn_mcl) as f:
        for i, line in enumerate(f):
            for orf in line.rstrip("\n").split("\t"):
                m = re.match(r"^(.+)_orf\d+$", orf)
                assert m, f"bad ORF label {orf}"
                s = contig_cls.setdefault(m.group(1), set())
                s.add(i)

    species = {}
    with open(fn_cc) as f:
        for line in f:
            fs = line.rstrip("\n").split("\t")
            if fs[0] == "C":
                species[fs[1]] = fs[1]
            elif fs[0] == "H":
                species[fs[1]] = fs[2]
            else:
                sys.exit(f"bad circuclust record {fs}")

    n_cl = n_sp = 0
    with open(fn_tsv) as f:
        hdr = f.readline().rstrip("\n")
        sys.stdout.write(hdr + "\tmcl_cluster\tnr_species\n")
        for line in f:
            lab = line.split("\t", 1)[0]
            cl = "*"
            if lab in contig_cls:
                cl = ",".join("C%d" % i for i in sorted(contig_cls[lab]))
                n_cl += 1
            sp = species.get(lab, "*")
            if sp != "*":
                n_sp += 1
            sys.stdout.write(line.rstrip("\n") + "\t" + cl + "\t" + sp + "\n")
    sys.stderr.write(f"with mcl_cluster {n_cl}, with nr_species {n_sp}\n")


if __name__ == "__main__":
    main()
