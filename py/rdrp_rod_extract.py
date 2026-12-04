#!/usr/bin/python3

# Extract distinct rods having an ORF in palm_annot.fev.
# ORF label e.g. DRR088404_277611_orf1 -> rod DRR088404_277611_circle_*.
# Usage: rdrp_rod_extract.py palm_annot.fev ROD.fa out.nfa

import sys
import re

FevFN, RodFN, OutFN = sys.argv[1:4]

Wanted = set()
for Line in open(FevFN):
	Label = Line.split('\t', 1)[0].strip()
	if Label == "":
		continue
	m = re.match(r"^(.+)_orf\d+$", Label)
	assert m, Label
	Wanted.add(m.group(1))

Found = set()
Keep = False
with open(OutFN, "w") as f:
	for Line in open(RodFN):
		if Line.startswith('>'):
			Name = Line[1:].split()[0]
			i = Name.find("_circle_")
			Prefix = Name[:i] if i >= 0 else Name
			Keep = Prefix in Wanted
			if Keep:
				assert Prefix not in Found, "dupe " + Prefix
				Found.add(Prefix)
		if Keep:
			f.write(Line)

Missing = Wanted - Found
sys.stderr.write("%d wanted, %d found, %d missing\n" % (len(Wanted), len(Found), len(Missing)))
for Name in sorted(Missing)[:10]:
	sys.stderr.write("missing " + Name + "\n")
