#!/usr/bin/env python3
# Convert GenBank (.gb) / GenPept (.gp) flat-file records to FASTA.
# Defline: >SHORTNAME_VERSION DEFINITION
# SHORTNAME is looked up by TaxID (from the input filename DB_TAXID.ext) in the
# taxids TSV (columns Short, Name, TaxID; TaxID is the last whitespace-separated
# token on the line, tolerating space- vs tab-separated rows and CRLF).
# VERSION falls back to ACCESSION (first token) then LOCUS name.
# Sequence is written uppercase on a single line.

import sys
import os
import argparse

def read_taxid_to_short(fn):
	d = {}
	with open(fn) as f:
		for line in f:
			line = line.rstrip("\r\n")
			if line.strip() == "" or line.startswith("Short\t"):
				continue
			short = line.split("\t")[0].strip()
			taxid = line.split()[-1]
			assert taxid.isdigit(), "bad taxid line: " + line
			d[taxid] = short
	return d

def iter_records(fn):
	lines = []
	with open(fn) as f:
		for line in f:
			line = line.rstrip("\r\n")
			if line.startswith("//"):
				if lines:
					yield lines
				lines = []
			else:
				lines.append(line)
	if any(l.strip() for l in lines):
		yield lines

def parse_record(lines):
	locus = acc = ver = None
	defn = []
	seq = []
	in_def = False
	in_seq = False
	for line in lines:
		if in_seq:
			seq.append("".join(line.split()[1:]))
			continue
		key = line[:12].strip()
		val = line[12:].strip()
		if key == "":
			if in_def:
				defn.append(val)
			continue
		in_def = False
		if key == "LOCUS":
			locus = val.split()[0] if val else None
		elif key == "DEFINITION":
			defn.append(val)
			in_def = True
		elif key == "ACCESSION":
			acc = val.split()[0] if val else None
		elif key == "VERSION":
			ver = val.split()[0] if val else None
		elif line.startswith("ORIGIN"):
			in_seq = True
	label = ver or acc or locus
	return label, " ".join(defn), "".join(seq).upper()

def main():
	ap = argparse.ArgumentParser()
	ap.add_argument("--taxids", required=True)
	ap.add_argument("--input", required=True, help="DB_TAXID.gb or .gp")
	ap.add_argument("--output", required=True)
	a = ap.parse_args()

	taxid_to_short = read_taxid_to_short(a.taxids)
	name = os.path.splitext(os.path.basename(a.input))[0]
	taxid = name.split("_")[-1]
	assert taxid in taxid_to_short, "taxid %s not in %s" % (taxid, a.taxids)
	short = taxid_to_short[taxid]

	n = nskip = 0
	with open(a.output, "w") as out:
		for lines in iter_records(a.input):
			label, defn, seq = parse_record(lines)
			if label is None or seq == "":
				nskip += 1
				sys.stderr.write("WARNING %s: skipping record %s (no %s)\n" %
					(a.input, label, "label" if label is None else "sequence"))
				continue
			out.write(">%s_%s %s\n%s\n" % (short, label, defn, seq))
			n += 1
	sys.stderr.write("%s: %d records -> %s, %d skipped\n" % (a.input, n, a.output, nskip))

if __name__ == "__main__":
	main()
