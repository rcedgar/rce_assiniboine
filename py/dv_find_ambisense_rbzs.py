#!/usr/bin/python3

# Find query sequences with ribozyme CM hits on both strands
# in cmscan --tblout output. Reports best (lowest E-value) hit per strand.
# Usage: dv_find_ambisense_rbzs.py [input.tbl] [output.tsv]

import sys

TblFN = "dv/dAg_v210114_search.ROD_E0.001_cmscan.tbl"
OutFN = "dv/find_ambisense_rbzs.tsv"
if len(sys.argv) > 1:
	TblFN = sys.argv[1]
if len(sys.argv) > 2:
	OutFN = sys.argv[2]

# Label -> strand -> (evalue, rbz)
Best = {}
Labels = []
for Line in open(TblFN):
	if Line.startswith('#'):
		continue
	Fields = Line.split()
	if len(Fields) < 16:
		continue
	Rbz = Fields[0]
	Label = Fields[2]
	Strand = Fields[9]
	EValue = float(Fields[15])
	assert Strand in ('+', '-'), Line
	if Label not in Best:
		Best[Label] = {}
		Labels.append(Label)
	d = Best[Label]
	if Strand not in d or EValue < d[Strand][0]:
		d[Strand] = (EValue, Rbz)

n = 0
with open(OutFN, "w") as f:
	f.write("label\trbz+\tE-value+\trbz-\tE-value-\n")
	for Label in Labels:
		d = Best[Label]
		if '+' not in d or '-' not in d:
			continue
		EP, RP = d['+']
		EM, RM = d['-']
		f.write("%s\t%s\t%.2g\t%s\t%.2g\n" % (Label, RP, EP, RM, EM))
		n += 1

sys.stderr.write("%d / %d queries ambisense -> %s\n" % (n, len(Labels), OutFN))
