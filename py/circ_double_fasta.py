#!/usr/bin/env python3
# Write each sequence concatenated with itself (seq+seq) so that any rotation
# of a circular sequence aligns contiguously. Also writes label<TAB>length.
# Usage: circ_double_fasta.py input.fa doubled.fa lengths.tsv
import sys
import fasta

fin, fout, flens = sys.argv[1:4]
out = open(fout, "w")
lens = open(flens, "w")

def OnSeq(Label, Seq):
	Label = Label.split()[0]
	fasta.WriteSeq(out, Seq + Seq, Label)
	lens.write("%s\t%d\n" % (Label, len(Seq)))

fasta.ReadSeqsOnSeq(fin, OnSeq)
out.close()
lens.close()
