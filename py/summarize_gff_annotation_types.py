#!/usr/bin/env python3
# Summarize the annotation types in a GFF3 file. Writes two tab-separated
# tables to stdout, separated by a blank line:
#   (1) one row per type (column 3) and source (column 2)
#   (2) the most common names for each type and source
#
# Lines with the same sequence, source, type and ID are segments of one feature
# (e.g. spliced CDS, or a feature crossing the origin of a circle), so they are
# counted once and their lengths are added.
#
# Columns:
#   features   number of features
#   lines      number of GFF lines (> features if some have several segments)
#   seqs       number of sequences with at least one such feature
#   pct_seqs   seqs as a percentage of all sequences in the GFF
#   plus/minus/other  number of features by strand
#   min_len/med_len/max_len  feature length in nt
#
# Usage:
#   python summarize_gff_annotation_types.py ../deltavirus/Deltavirus.gff

import argparse
import statistics
import sys
from urllib.parse import unquote


class Feature:
	def __init__(self, seqid, strand, name):
		self.seqid = seqid
		self.strand = strand
		self.name = name
		self.lines = 0
		self.length = 0


def parse_attrs(s):
	attrs = {}
	for kv in s.split(";"):
		k, eq, v = kv.strip().partition("=")
		if eq:
			attrs[k] = unquote(v)
	return attrs


def read_gff(fn, name_attrs):
	seqids = set()
	groups = {}		# (type, source) -> {feature key -> Feature}
	with open(fn) as f:
		for line_nr, line in enumerate(f, 1):
			line = line.rstrip("\r\n")
			if line.startswith("##FASTA") or line.startswith(">"):
				break
			if line.startswith("##sequence-region"):
				fields = line.split()
				if len(fields) > 1:
					seqids.add(fields[1])
				continue
			if line == "" or line.startswith("#"):
				continue
			fields = line.split("\t")
			if len(fields) != 9:
				sys.exit("%s:%d: expected 9 fields, got %d" % (fn, line_nr, len(fields)))
			seqid, source, ftype, start, end, _, strand, _, attr_str = fields
			attrs = parse_attrs(attr_str)
			seqids.add(seqid)

			# Without an ID, every line is its own feature
			key = (seqid, attrs["ID"]) if "ID" in attrs else line_nr
			feats = groups.setdefault((ftype, source), {})
			feat = feats.get(key)
			if feat is None:
				name = next((attrs[a] for a in name_attrs if a in attrs), "(none)")
				feat = feats[key] = Feature(seqid, strand, name)
			feat.lines += 1
			feat.length += int(end) - int(start) + 1
	return seqids, groups


def stats(feats, nr_seqs):
	lengths = [x.length for x in feats]
	seqs = len(set(x.seqid for x in feats))
	plus = sum(x.strand == "+" for x in feats)
	minus = sum(x.strand == "-" for x in feats)
	return [len(feats), sum(x.lines for x in feats),
		seqs, "%.1f" % (100.0 * seqs / nr_seqs),
		plus, minus, len(feats) - plus - minus,
		min(lengths), "%.0f" % statistics.median(lengths), max(lengths)]


def write_row(fields):
	print("\t".join(str(x) for x in fields))


def main():
	ap = argparse.ArgumentParser(description="Summarize annotation types in a GFF3 file")
	ap.add_argument("gff")
	ap.add_argument("--top", type=int, default=10,
			help="max names to report per type and source, 0 for all (default %(default)s)")
	ap.add_argument("--name_attrs", default="Name,product,gene",
			help="attributes to use as the name, first one present wins (default %(default)s)")
	args = ap.parse_args()

	seqids, groups = read_gff(args.gff, args.name_attrs.split(","))
	ordered = sorted(groups.items(), key=lambda x: (-len(x[1]), x[0]))

	stat_hdr = ["features", "lines", "seqs", "pct_seqs", "plus", "minus", "other",
		    "min_len", "med_len", "max_len"]
	write_row(["type", "source"] + stat_hdr)
	for (ftype, source), feats in ordered:
		write_row([ftype, source] + stats(list(feats.values()), len(seqids)))

	print()
	write_row(["type", "source", "name"] + stat_hdr)
	for (ftype, source), feats in ordered:
		by_name = {}
		for feat in feats.values():
			by_name.setdefault(feat.name, []).append(feat)
		if list(by_name) == ["(none)"]:
			continue	# unnamed type, nothing to add to the first table
		names = sorted(by_name.items(), key=lambda x: (-len(x[1]), x[0]))
		top = names if args.top <= 0 else names[:args.top]
		for name, name_feats in top:
			write_row([ftype, source, name] + stats(name_feats, len(seqids)))
		rest = [x for _, name_feats in names[len(top):] for x in name_feats]
		if rest:
			write_row([ftype, source, "(%d other names)" % (len(names) - len(top))]
				  + stats(rest, len(seqids)))

	sys.stderr.write("%d seqs, %d features, %d types\n"
			 % (len(seqids), sum(len(x) for x in groups.values()),
			    len(set(ftype for ftype, _ in groups))))


main()
