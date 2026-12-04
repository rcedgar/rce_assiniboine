#!/usr/bin/python3

# Add RdRp motif and palm_annot fields to ambisense rbz table.
# Rods may have >1 ORF (often a split RdRp, e.g. A in one ORF, B+C in another),
# so motifs are merged across all ORFs on the rod (first ORF wins if two ORFs
# have the same motif), pssm_group is the comma-separated distinct values,
# and motif_hmm/motif_hmm_evalue are from the ORF with the lowest evalue.
# Usage: rdrp_ambisense_annot.py ambisense_rbzs.tsv rdrp.fa palm_annot.fev out.tsv

import sys
import re

InFN, FaFN, FevFN, OutFN = sys.argv[1:5]

def RodOf(OrfLabel):
	m = re.match(r"^(.+)_orf\d+$", OrfLabel)
	assert m, OrfLabel
	return m.group(1)

# Rod -> {A,B,C} -> seq
Motifs = {}
for Line in open(FaFN):
	if not Line.startswith('>'):
		continue
	Fields = Line[1:].split()
	d = Motifs.setdefault(RodOf(Fields[0]), {})
	for f in Fields[1:]:
		Letter, Pos, Seq = f.split(':')
		assert Letter in ('A', 'B', 'C'), Line
		if Letter not in d:
			d[Letter] = Seq

# Rod -> list of field dicts
Fevs = {}
for Line in open(FevFN):
	Fields = Line.rstrip('\n').split('\t')
	if Fields[0] == "":
		continue
	d = {}
	for f in Fields[1:]:
		n, v = f.split('=', 1)
		d[n] = v
	Fevs.setdefault(RodOf(Fields[0]), []).append(d)

def RodPrefix(Label):
	i = Label.find("_circle_")
	return Label[:i] if i >= 0 else Label

with open(OutFN, "w") as out:
	for LineNr, Line in enumerate(open(InFN)):
		Fields = Line.rstrip('\n').split('\t')
		if LineNr == 0:
			Fields += ["motifA", "motifB", "motifC", "pssm_group", "motif_hmm", "motif_hmm_evalue"]
			out.write('\t'.join(Fields) + '\n')
			continue
		Rod = RodPrefix(Fields[0])
		assert Rod in Fevs, Rod
		m = Motifs.get(Rod, {})
		for Letter in "ABC":
			Fields.append(m.get(Letter, "---"))
		Groups = []
		BestE = None
		BestHMM = "-"
		for d in Fevs[Rod]:
			g = d.get("pssm_group")
			if g is not None and g not in Groups:
				Groups.append(g)
			if "motif_hmm" in d:
				e = float(d["motif_hmm_evalue"])
				if BestE is None or e < BestE:
					BestE = e
					BestHMM = d["motif_hmm"]
					BestEStr = d["motif_hmm_evalue"]
		Fields.append(",".join(Groups) if Groups else "-")
		Fields.append(BestHMM)
		Fields.append(BestEStr if BestE is not None else "-")
		out.write('\t'.join(Fields) + '\n')
