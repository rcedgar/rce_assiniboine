#!/usr/bin/env python3
"""Write one FASTA per group: each member region plus --flank nt each side,
circularly, reverse-complemented for '-' members so all members share the
center's orientation. Label: group.rank|sid:start-end:strand.
Output: OUTDIR/gNNN/gNNNNNN.fa (1000 groups per subdirectory).
Usage: cmf_extract.py members.tsv corpus.single.fa OUTDIR [--flank 50]
"""
import argparse
import os

import cmf_lib

p = argparse.ArgumentParser()
p.add_argument("members")
p.add_argument("fasta")
p.add_argument("outdir")
p.add_argument("--flank", type=int, default=50)
a = p.parse_args()

seqs = cmf_lib.read_fasta(a.fasta)
cur, out = None, None
f = open(a.members)
f.readline()
n = 0
for line in f:
	g, rank, el, label, L, s, e, strand = line.split("\t")[:8]
	if g != cur:
		if out:
			out.close()
		d = os.path.join(a.outdir, g[:4])
		os.makedirs(d, exist_ok=True)
		out = open(os.path.join(d, g + ".fa"), "w")
		cur = g
		n += 1
	sid = "s" + el
	x = cmf_lib.circ_extract(seqs[sid], int(s), int(e), a.flank)
	if strand == "-":
		x = cmf_lib.revcomp(x)
	out.write(">%s.%s|%s:%s-%s:%s\n%s\n" % (g, rank, sid, s, e, strand, x))
if out:
	out.close()
print("wrote %d groups" % n)
