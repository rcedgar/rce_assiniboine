#!/usr/bin/python3

# Extract ORFs with hmmsearch hits (tblout full-sequence E-value <= MaxE)
# and the corresponding ROD nt sequences.
# ORF label e.g. DRR000346_804025_orf1 -> contig DRR000346_804025
# ROD label e.g. DRR000346_804025_circle_804025 ...
# Usage: kitchen_sink_dAg_extract.py hits.tbl MaxE orfs.faa ROD.fa out.faa out.fna

import sys
import re

TblFN, MaxE, OrfFN, RodFN, OutFaaFN, OutFnaFN = sys.argv[1:7]
MaxE = float(MaxE)

Orfs = set()
Contigs = set()
for Line in open(TblFN):
	if Line.startswith('#'):
		continue
	Fields = Line.split()
	if len(Fields) < 5:
		continue
	if float(Fields[4]) > MaxE:
		continue
	Label = Fields[0]
	m = re.match(r"^(.+)_orf\d+$", Label)
	assert m, Label
	Orfs.add(Label)
	Contigs.add(m.group(1))

nOrfs = 0
Keep = False
with open(OutFaaFN, "w") as f:
	for Line in open(OrfFN):
		if Line.startswith('>'):
			Keep = Line[1:].split()[0] in Orfs
			if Keep:
				nOrfs += 1
		if Keep:
			f.write(Line)

Found = set()
Keep = False
with open(OutFnaFN, "w") as f:
	for Line in open(RodFN):
		if Line.startswith('>'):
			Name = Line[1:].split()[0]
			i = Name.find("_circle_")
			Contig = Name[:i] if i >= 0 else Name
			Keep = Contig in Contigs
			if Keep:
				assert Contig not in Found, "dupe " + Contig
				Found.add(Contig)
		if Keep:
			f.write(Line)

sys.stderr.write("%d / %d ORFs, %d / %d contigs found\n" % \
  (nOrfs, len(Orfs), len(Found), len(Contigs)))
for Name in sorted(Contigs - Found)[:10]:
	sys.stderr.write("missing " + Name + "\n")
