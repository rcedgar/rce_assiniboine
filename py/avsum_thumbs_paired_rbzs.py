#!/usr/bin/env python3

import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
TBL = os.path.join(ROOT, "big_avsum_thumbs", "cmscan", "hits.tbl")
FA = os.path.join(
	ROOT, "big_avsum_thumbs", "circuclust",
	"avsun_plus_ROD_plant_prec90.circuclust.id90.fa")

def read_lengths(path):
	lengths = {}
	label = None
	n = 0
	for line in open(path):
		line = line.strip()
		if len(line) == 0:
			continue
		if line[0] == ">":
			if label is not None:
				lengths[label] = n
			label = line[1:].split()[0]
			n = 0
		else:
			n += len(line.replace(" ", ""))
	if label is not None:
		lengths[label] = n
	return lengths

lengths = read_lengths(FA)

# label -> strand -> (evalue, target, start, end, evalue_text)
best = {}
order = []

for line in open(TBL):
	if line.startswith("#"):
		continue
	fields = line.split()
	if len(fields) < 16:
		sys.stderr.write("WARNING < 16 fields in %s\n" % TBL)
		continue
	target = fields[0]
	label = fields[2]
	seq_from = int(fields[7])
	seq_to = int(fields[8])
	strand = fields[9]
	evalue_text = fields[15]
	evalue = float(evalue_text)
	assert strand == "+" or strand == "-"
	start = seq_from
	end = seq_to
	if start > end:
		start, end = end, start
	if label not in best:
		best[label] = {}
		order.append(label)
	prev = best[label].get(strand)
	if prev is None or evalue < prev[0]:
		best[label][strand] = (evalue, target, start, end, evalue_text)

print("\t".join([
	"label", "length",
	"target+", "start+", "end+", "evalue+",
	"target-", "start-", "end-", "evalue-",
]))
for label in order:
	hits = best[label]
	plus = hits.get("+")
	minus = hits.get("-")
	if plus is None or minus is None:
		continue
	assert label in lengths
	print("\t".join([
		label, str(lengths[label]),
		plus[1], str(plus[2]), str(plus[3]), plus[4],
		minus[1], str(minus[2]), str(minus[3]), minus[4],
	]))
