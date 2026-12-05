#!/usr/bin/env python3
# Convert cmsearch --tblout output to per-contig TSV with best + and - strand hits.
#
# Usage: cmsearch_small2tsv.py input.tbl ROD_v1.1.fa output.tsv
#
# The FASTA is needed for contig lengths, to convert - strand hits to
# coordinates relative to the start of the - strand.
# All coordinates are 0-based, lo <= hi, inclusive.
# Best hit = lowest E-value (ties broken by higher bit score).

import sys

tbl_fn, fa_fn, out_fn = sys.argv[1:4]

def strip_label(label):
	i = label.find("_circle_")
	return label[:i] if i >= 0 else label

# full target label -> {"+": hit, "-": hit}, hit = (evalue, -score, cm, lo, hi)
best = {}
order = []
for line in open(tbl_fn):
	if line.startswith("#"):
		continue
	f = line.split()
	if len(f) < 16:
		continue
	target, cm = f[0], f[2]
	seq_from, seq_to, strand = int(f[7]), int(f[8]), f[9]
	score, evalue = float(f[14]), float(f[15])
	assert strand in ("+", "-"), line
	if target not in best:
		best[target] = {}
		order.append(target)
	# seq_from/seq_to are 1-based plus-strand coords; for - strand from > to
	lo1, hi1 = min(seq_from, seq_to), max(seq_from, seq_to)
	hit = (evalue, -score, cm, lo1, hi1)
	cur = best[target].get(strand)
	if cur is None or hit[:2] < cur[:2]:
		best[target][strand] = hit

# Contig lengths, only for targets with a - strand hit
need = set(t for t in best if "-" in best[t])
lengths = {}
if need:
	label = None
	n = 0
	with open(fa_fn, "rb") as fa:
		for line in fa:
			if line.startswith(b">"):
				if label is not None:
					lengths[label] = n
					if len(lengths) == len(need):
						label = None
						break
				lab = line[1:].split(None, 1)[0].decode()
				label = lab if lab in need else None
				n = 0
			elif label is not None:
				n += len(line.rstrip())
	if label is not None:
		lengths[label] = n
	missing = need - set(lengths)
	assert not missing, "%d labels not found in FASTA, e.g. %s" % (len(missing), next(iter(missing)))

with open(out_fn, "w") as out:
	out.write("contig_label\tcm_plus\tcm_plus_evalue\tcm_plus_lo\tcm_plus_hi" +
		"\tcm_minus\tcm_minus_evalue\tcm_minus_lo\tcm_minus_hi\n")
	for target in order:
		row = [strip_label(target)]
		h = best[target].get("+")
		if h is None:
			row += ["*"] * 4
		else:
			evalue, _, cm, lo1, hi1 = h
			row += [cm, "%.2g" % evalue, str(lo1 - 1), str(hi1 - 1)]
		h = best[target].get("-")
		if h is None:
			row += ["*"] * 4
		else:
			evalue, _, cm, lo1, hi1 = h
			L = lengths[target]
			# plus 1-based pos p -> minus 0-based pos L - p
			row += [cm, "%.2g" % evalue, str(L - hi1), str(L - lo1)]
		out.write("\t".join(row) + "\n")
