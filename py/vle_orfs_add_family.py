#!/usr/bin/env python3
# Prefix FASTA labels with family name, mapping nucleotide accession -> family
# via family_gbntacc.tsv (family<TAB>acc.version).
# Accession taken from "[ACC:loc]" (gb2aa labels) or first word (reorf labels).
# Usage: vle_orfs_add_family.py family_gbntacc.tsv in.faa out.faa
import re
import sys

tsv_fn, in_fn, out_fn = sys.argv[1:4]

acc2fam = {}
for line in open(tsv_fn):
    f = line.rstrip("\n").split("\t")
    if len(f) < 2:
        continue
    acc2fam[f[1].split(".")[0]] = f[0]

n = 0
nmissing = 0
with open(out_fn, "w") as out:
    for line in open(in_fn):
        if line.startswith(">"):
            label = line[1:].rstrip("\n")
            m = re.search(r"\[([A-Za-z0-9_]+)(\.\d+)?:", label)
            acc = m.group(1) if m else label.split()[0].split(".")[0]
            fam = acc2fam.get(acc)
            n += 1
            if fam is None:
                nmissing += 1
                sys.stderr.write("No family for %s\n" % label)
                fam = "unknown"
            line = ">%s_%s\n" % (fam, label)
        out.write(line)
sys.stderr.write("%s: %d seqs, %d without family\n" % (out_fn, n, nmissing))
