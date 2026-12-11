#!/usr/bin/env python3
# Build a GFF3 for the Deltavirus complete genomes from
#   (a) features extracted from the GenBank records (CDS / mat_peptide / ribozyme)
#   (b) cmscan hits of ribozyme CMs on the doubled (seq+seq) sequences
#
# cmscan was run on seq+seq so that a ribozyme spanning the circular origin is
# found. Hits are kept if they start in the first copy; coordinates are mapped
# back with ((pos - 1) % L) + 1. A hit that wraps the origin is reported as two
# GFF lines sharing one ID (as GFF3 requires for a feature crossing the origin).
#
# Usage:
#   python deltavirus_make_gff.py FEATURES.tsv CMSCAN.tbl SEQS.fna OUT.gff

import re
import sys

SOURCE_GB = "GenBank"
SOURCE_CM = "cmscan"
MAX_EVALUE = 0.01

# CM name -> ribozyme class. All are self-cleaving (cleavage) ribozymes, but
# they are not all of the HDV type, so the class is spelled out in the GFF.
CM_CLASS = {
	"DVR4": "HDV-type",
	"dvr_rdva2": "HDV-type",
	"hhr_all_270322": "hammerhead",
	"Hammerhead_II": "hammerhead",
	"mini_newhhr_FINAL": "hammerhead",
	"newhhr2_b": "hammerhead",
	"fusarihhr1_NCBI_2_10": "hammerhead",
	"hairpin-meta": "hairpin",
	"Hatchet": "hatchet",
	"Pistol": "pistol",
	"twister-P1": "twister",
	"twister-P3": "twister",
	"Twister-P5": "twister",
	"Twister-sister": "twister-sister",
	"new_vs5": "varkud-satellite-like",
}


def esc(s):
	s = " ".join(s.split())
	for a, b in [("%", "%25"), (";", "%3B"), ("=", "%3D"), (",", "%2C"), ("&", "%26")]:
		s = s.replace(a, b)
	return s


def read_lengths(fn):
	lengths = {}
	acc = None
	n = 0
	for line in open(fn):
		if line.startswith(">"):
			if acc is not None:
				lengths[acc] = n
			acc = line[1:].split()[0]
			n = 0
		else:
			n += len(line.strip())
	if acc is not None:
		lengths[acc] = n
	return lengths


def read_features(fn):
	feats = {}
	first = True
	for line in open(fn):
		if first:
			first = False
			continue
		f = line.rstrip("\n").split("\t")
		if len(f) < 6:
			continue
		acc, key, strand, spans, name, extra = f[:6]
		feats.setdefault(acc, []).append((key, strand, spans, name, extra))
	return feats


def read_cmscan(fn, lengths):
	# --tblout format: target_name accession query_name accession mdl mdl_from
	# mdl_to seq_from seq_to strand trunc pass gc bias score E-value inc description
	hits = {}
	for line in open(fn):
		if line.startswith("#"):
			continue
		f = line.split()
		if len(f) < 17:
			continue
		model = f[0]
		acc = f[2]
		seq_from = int(f[7])
		seq_to = int(f[8])
		strand = f[9]
		score = float(f[14])
		evalue = float(f[15])
		if evalue > MAX_EVALUE:
			continue
		length = lengths.get(acc)
		if length is None:
			continue
		lo = min(seq_from, seq_to)
		if lo > length:		# starts in the second copy: duplicate of a kept hit
			continue
		hits.setdefault(acc, []).append((model, lo, max(seq_from, seq_to),
						 strand, score, evalue))
	return hits


def dedup_hits(hit_list, length):
	# Keep the best-scoring hit per (strand, overlapping region)
	kept = []
	for h in sorted(hit_list, key=lambda x: -x[4]):
		model, lo, hi, strand, score, evalue = h
		clash = False
		for k in kept:
			if k[3] != strand:
				continue
			klo = k[1] % length
			if max(lo % length, klo) <= min(hi % length, k[2] % length):
				clash = True
				break
			if max(lo, k[1]) <= min(hi, k[2]):
				clash = True
				break
		if not clash:
			kept.append(h)
	return sorted(kept, key=lambda x: x[1])


def main():
	fn_feat, fn_tbl, fn_fna, fn_gff = sys.argv[1:5]
	lengths = read_lengths(fn_fna)
	feats = read_features(fn_feat)
	hits = read_cmscan(fn_tbl, lengths)

	out = open(fn_gff, "w")
	out.write("##gff-version 3\n")
	out.write("# Deltavirus (NCBI TaxId 39759) complete genomes\n")
	out.write("# protein features from the GenBank records; ribozyme features from\n")
	out.write("# the records where annotated (source %s) and otherwise predicted by\n" % SOURCE_GB)
	out.write("# cmscan with data/small-2026-11-06.cm (source %s, E <= %g).\n" % (SOURCE_CM, MAX_EVALUE))
	out.write("# All ribozymes here are self-cleaving (cleaving=true). ribozyme_class\n")
	out.write("# gives the type (HDV-type for nearly all, hammerhead in one genome);\n")
	out.write("# ribozyme_type genomic = plus strand of the deposited sequence,\n")
	out.write("# antigenomic = minus strand.\n")

	nr_cds = 0
	nr_rz_gb = 0
	nr_rz_cm = 0
	for acc in sorted(lengths):
		length = lengths[acc]
		out.write("##sequence-region %s 1 %d\n" % (acc, length))
		out.write("\t".join([acc, SOURCE_GB, "region", "1", str(length), ".", "+", ".",
				     "ID=%s;Is_circular=true" % acc]) + "\n")
		n = 0
		for key, strand, spans, name, extra in feats.get(acc, []):
			n += 1
			fid = "%s_%s%d" % (acc, key, n)
			attrs = ["ID=" + fid]
			if name != "":
				attrs.append("Name=" + esc(name))
				attrs.append("product=" + esc(name))
			if key == "ribozyme":
				gff_type = "ribozyme"
				attrs.append("ribozyme_type=" + ("antigenomic" if strand == "-" else "genomic"))
				attrs.append("ribozyme_class=HDV-type")
				attrs.append("cleaving=true")
				attrs.append("so_term=SO:0000374")
				nr_rz_gb += 1
			else:
				gff_type = key
				nr_cds += 1
			for kv in extra.split("; "):
				if kv == "":
					continue
				k, _, v = kv.partition("=")
				attrs.append("%s=%s" % (k, esc(v)))
			phase = "0" if gff_type == "CDS" else "."
			for sp in spans.split(","):
				a, b = sp.split("-")
				out.write("\t".join([acc, SOURCE_GB, gff_type, a, b, ".",
						     strand, phase, ";".join(attrs)]) + "\n")
		m = 0
		for model, lo, hi, strand, score, evalue in dedup_hits(hits.get(acc, []), length):
			m += 1
			fid = "%s_rz%d" % (acc, m)
			rz_type = "antigenomic" if strand == "-" else "genomic"
			attrs = ["ID=" + fid,
				 "Name=%s_ribozyme" % rz_type,
				 "ribozyme_type=" + rz_type,
				 "ribozyme_class=" + CM_CLASS.get(model, "unknown"),
				 "cleaving=true",
				 "so_term=SO:0000374",
				 "model=" + esc(model),
				 "bit_score=%.1f" % score,
				 "evalue=%g" % evalue]
			a = ((lo - 1) % length) + 1
			b = ((hi - 1) % length) + 1
			nr_rz_cm += 1
			if a <= b:
				out.write("\t".join([acc, SOURCE_CM, "ribozyme", str(a), str(b),
						     "%.1f" % score, strand, ".", ";".join(attrs)]) + "\n")
			else:
				# wraps the circular origin: two lines, same ID
				wrap = ";".join(attrs + ["Note=spans circular origin"])
				out.write("\t".join([acc, SOURCE_CM, "ribozyme", str(a), str(length),
						     "%.1f" % score, strand, ".", wrap]) + "\n")
				out.write("\t".join([acc, SOURCE_CM, "ribozyme", "1", str(b),
						     "%.1f" % score, strand, ".", wrap]) + "\n")
	out.close()
	sys.stderr.write("%d seqs, %d protein features, %d GenBank ribozymes, "
			 "%d cmscan ribozymes\n"
			 % (len(lengths), nr_cds, nr_rz_gb, nr_rz_cm))


main()
