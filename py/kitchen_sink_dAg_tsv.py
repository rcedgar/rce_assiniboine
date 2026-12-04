#!/usr/bin/python3

# Per-contig summary: best dAg HMM hit, best rbz hit per strand, ambisense Y/N.
# Y if contig has dAg hit (E <= MaxE) and is in ambisense TSV
# (from dv_find_ambisense_rbzs.py), else N.
# Usage: kitchen_sink_dAg_tsv.py hmm.tbl MaxE cmscan.tbl ambisense.tsv out.tsv

import sys
import re

HmmTblFN, MaxE, CmTblFN, AmbiFN, OutFN = sys.argv[1:6]
MaxE = float(MaxE)

def Contig(Label):
	i = Label.find("_circle_")
	return Label[:i] if i >= 0 else Label

# Contig -> (evalue, hmm)
BestHmm = {}
Contigs = []
for Line in open(HmmTblFN):
	if Line.startswith('#'):
		continue
	Fields = Line.split()
	if len(Fields) < 5:
		continue
	E = float(Fields[4])
	if E > MaxE:
		continue
	m = re.match(r"^(.+)_orf\d+$", Fields[0])
	assert m, Fields[0]
	c = m.group(1)
	if c not in BestHmm:
		Contigs.append(c)
		BestHmm[c] = (E, Fields[2])
	elif E < BestHmm[c][0]:
		BestHmm[c] = (E, Fields[2])

# Contig -> strand -> (evalue, rbz)
BestRbz = {}
for Line in open(CmTblFN):
	if Line.startswith('#'):
		continue
	Fields = Line.split()
	if len(Fields) < 16:
		continue
	c = Contig(Fields[2])
	Strand = Fields[9]
	E = float(Fields[15])
	assert Strand in ('+', '-'), Line
	d = BestRbz.setdefault(c, {})
	if Strand not in d or E < d[Strand][0]:
		d[Strand] = (E, Fields[0])

Ambi = set()
for Line in open(AmbiFN):
	if Line.startswith("label\t"):
		continue
	Ambi.add(Contig(Line.split('\t')[0]))

nY = 0
with open(OutFN, "w") as f:
	f.write("contig\tdAg_hmm\tdAg_evalue\trbz+\trbz+_evalue\trbz-\trbz-_evalue\tambisense\n")
	for c in sorted(Contigs, key=lambda x: BestHmm[x][0]):
		E, Hmm = BestHmm[c]
		Row = [c, Hmm, "%.2g" % E]
		d = BestRbz.get(c, {})
		for s in ('+', '-'):
			if s in d:
				Row += [d[s][1], "%.2g" % d[s][0]]
			else:
				Row += ["*", "*"]
		YN = "Y" if c in Ambi else "N"
		if YN == "Y":
			nY += 1
		Row.append(YN)
		f.write('\t'.join(Row) + '\n')

sys.stderr.write("%d contigs, %d Y -> %s\n" % (len(Contigs), nY, OutFN))
