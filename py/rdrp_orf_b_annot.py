#!/usr/bin/python3

# Add orf_b_evalue column to rdrp_ambisense.tsv (best hmmsearch hit over
# all ORFs on the rod, "-" if none), and write combined per-ORF fev from
# palm_annot.fev plus orf_b_evalue= and best ribozyme CM hit per strand
# (rbz_plus_cm=, rbz_plus_evalue=, rbz_minus_cm=, rbz_minus_evalue=).
# Fields are omitted if no hit.
# Usage: rdrp_orf_b_annot.py orf_b.tbl cmscan.tbl ambisense.tsv palm_annot.fev out.tsv out.fev

import sys
import re

HmmTblFN, CmTblFN, AmbiFN, FevFN, OutTsvFN, OutFevFN = sys.argv[1:7]

def RodOf(OrfLabel):
	m = re.match(r"^(.+)_orf\d+$", OrfLabel)
	assert m, OrfLabel
	return m.group(1)

def RodPrefix(Label):
	i = Label.find("_circle_")
	return Label[:i] if i >= 0 else Label

# ORF -> (evalue, str); Rod -> (evalue, str)
OrfE = {}
RodE = {}
for Line in open(HmmTblFN):
	if Line.startswith('#'):
		continue
	Fields = Line.split()
	Orf = Fields[0]
	EStr = Fields[4]
	E = float(EStr)
	if Orf not in OrfE or E < OrfE[Orf][0]:
		OrfE[Orf] = (E, EStr)
	Rod = RodOf(Orf)
	if Rod not in RodE or E < RodE[Rod][0]:
		RodE[Rod] = (E, EStr)

# Rod -> strand -> (evalue, str, cm)
Rbz = {}
for Line in open(CmTblFN):
	if Line.startswith('#'):
		continue
	Fields = Line.split()
	if len(Fields) < 16:
		continue
	Cm = Fields[0]
	Rod = RodPrefix(Fields[2])
	Strand = Fields[9]
	assert Strand in ('+', '-'), Line
	EStr = Fields[15]
	E = float(EStr)
	d = Rbz.setdefault(Rod, {})
	if Strand not in d or E < d[Strand][0]:
		d[Strand] = (E, EStr, Cm)

with open(OutTsvFN, "w") as out:
	for LineNr, Line in enumerate(open(AmbiFN)):
		Fields = Line.rstrip('\n').split('\t')
		if LineNr == 0:
			Fields.append("orf_b_evalue")
		else:
			Rod = RodPrefix(Fields[0])
			Fields.append(RodE[Rod][1] if Rod in RodE else "-")
		out.write('\t'.join(Fields) + '\n')

nb = 0
with open(OutFevFN, "w") as out:
	for Line in open(FevFN):
		Line = Line.rstrip('\n')
		Orf = Line.split('\t')[0]
		if Orf == "":
			continue
		s = Line
		if Orf in OrfE:
			s += "\torf_b_evalue=" + OrfE[Orf][1]
			nb += 1
		d = Rbz.get(RodOf(Orf), {})
		for Strand, Name in (('+', "plus"), ('-', "minus")):
			if Strand in d:
				s += "\trbz_%s_cm=%s\trbz_%s_evalue=%s" % (Name, d[Strand][2], Name, d[Strand][1])
		out.write(s + '\n')

sys.stderr.write("%d ORFs, %d rods with orf_b hits\n" % (len(OrfE), len(RodE)))
