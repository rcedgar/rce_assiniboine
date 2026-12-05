#!/usr/bin/env python3
"""Extract the aa sequences of one MCL cluster on one candidate family's contigs.

Usage:
  extract_family_cluster_faa.py I2.members.tsv input.faa members.tsv GROUP CLUSTER > out.faa

I2.members.tsv  MCL membership (label, cluster, is_rep)
input.faa       ORF aa sequences (labels contig_orfN)
members.tsv     novel_circ_virus_candidates_members.tsv (group, contig_label, ...)
GROUP           family id, e.g. G1
CLUSTER         MCL cluster id, e.g. C0

Every ORF of CLUSTER whose contig is in GROUP is written (all contigs, not
just species representatives; a contig with two ORFs in the cluster gives
two records). Header: >contig_orfN group=G cluster=C species=S
"""

import sys


def contig_of(orf):
    i = orf.rfind("_orf")
    assert i > 0, f"bad ORF label {orf}"
    return orf[:i]


def read_faa(fn):
    seqs = {}
    lab = None
    with open(fn) as f:
        for line in f:
            if line.startswith(">"):
                lab = line[1:].split()[0]
                seqs[lab] = []
            else:
                seqs[lab].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def main():
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    fn_members, fn_faa, fn_fam, group, cluster = sys.argv[1:]

    orfs = []
    with open(fn_members) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        i_lab, i_cl = hdr.index("label"), hdr.index("cluster")
        for line in f:
            fs = line.rstrip("\n").split("\t")
            if fs[i_cl] == cluster:
                orfs.append(fs[i_lab])
    assert orfs, f"no ORFs in cluster {cluster}"

    species = {}
    with open(fn_fam) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        i_g, i_c = hdr.index("group"), hdr.index("contig_label")
        i_sp = hdr.index("nr_species")
        for line in f:
            fs = line.rstrip("\n").split("\t")
            if fs[i_g] == group:
                species[fs[i_c]] = fs[i_sp]
    assert species, f"no contigs in group {group}"

    seqs = read_faa(fn_faa)
    n = 0
    for orf in sorted(orfs):
        c = contig_of(orf)
        if c not in species:
            continue
        assert orf in seqs, f"{orf} not in {fn_faa}"
        sys.stdout.write(f">{orf} group={group} cluster={cluster}"
                         f" species={species[c]}\n{seqs[orf]}\n")
        n += 1
    sys.stderr.write(f"{n} seqs, cluster {cluster} has {len(orfs)} ORFs,"
                     f" group {group} has {len(species)} contigs\n")


if __name__ == "__main__":
    main()
