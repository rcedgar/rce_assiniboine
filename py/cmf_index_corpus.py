#!/usr/bin/env python3
# Give each corpus sequence a short integer id (s0, s1, ...) so blast and
# cmsearch never mangle labels containing ';' or '|'.
# Usage: cmf_index_corpus.py in.fa single.fa doubled.fa index.tsv
# index.tsv: id<TAB>label<TAB>length
import sys
import fasta

fin, fsingle, fdoubled, findex = sys.argv[1:5]
single = open(fsingle, "w")
doubled = open(fdoubled, "w")
index = open(findex, "w")
index.write("id\tlabel\tlength\n")
n = [0]

def OnSeq(Label, Seq):
	Label = Label.split()[0]
	Seq = Seq.upper().replace("U", "T")
	sid = "s%d" % n[0]
	n[0] += 1
	fasta.WriteSeq(single, Seq, sid)
	fasta.WriteSeq(doubled, Seq + Seq, sid)
	index.write("%s\t%s\t%d\n" % (sid, Label, len(Seq)))

fasta.ReadSeqsOnSeq(fin, OnSeq)
for f in (single, doubled, index):
	f.close()
sys.stderr.write("%d sequences\n" % n[0])
