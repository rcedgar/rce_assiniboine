#!/usr/bin/env python3
# Extract complete-genome GenBank records for the genus Deltavirus (TaxId 39759)
# from a GenBank flat file, and write:
#   - a GenBank flat file with the selected records
#   - a FASTA file of their sequences
#   - a doubled-sequence FASTA (seq+seq) for circular ribozyme search
#   - a TSV of annotated features (CDS, protein, ribozyme-like) for GFF building
#
# Usage:
#   python deltavirus_extract_gb.py IN.gb OUT.gb OUT.fna OUT.x2.fna OUT_features.tsv

import re
import sys

LINEAGE_PAT = "Kolmioviridae; Deltavirus"
RIBOZYME_PAT = re.compile(r"ribozyme|autocleav|self.splic|self.cleav", re.IGNORECASE)
PROTEIN_KEYS = ("CDS", "mat_peptide")


def squash(s):
	return " ".join(s.split())


def get_section(record, tag):
	# Text of a top-level GenBank section, e.g. DEFINITION or ORGANISM
	m = re.search(r"\n%s(.*?)(?=\n[A-Z])" % tag, "\n" + record, re.DOTALL)
	return squash(m.group(1)) if m else ""


def get_lineage(record):
	m = re.search(r"\n  ORGANISM .*?\n(.*?)(?=\n\S)", record, re.DOTALL)
	return squash(m.group(1)) if m else ""


def get_locus(record):
	fields = record.split("\n")[0].split()
	length = int(fields[2]) if len(fields) > 3 else 0
	topology = "circular" if "circular" in record.split("\n")[0] else "linear"
	return fields[1], length, topology


def get_version(record):
	v = get_section(record, "VERSION")
	if v != "":
		return v.split()[0]
	a = get_section(record, "ACCESSION")
	return a.split()[0] if a != "" else get_locus(record)[0]


def get_sequence(record):
	m = re.search(r"\nORIGIN.*?\n(.*)$", record, re.DOTALL)
	if m is None:
		return ""
	seq = re.sub(r"[^A-Za-z]", "", m.group(1))
	return seq.upper()


def split_features(record):
	# Returns list of (key, location_string, {qualifier: value})
	m = re.search(r"\nFEATURES.*?\n(.*?)(?=\nORIGIN|\Z)", record, re.DOTALL)
	if m is None:
		return []
	feats = []
	for block in re.split(r"\n     (?=\S)", "\n" + m.group(1))[1:]:
		lines = [ln[21:] if len(ln) > 21 else "" for ln in block.split("\n")]
		head = squash(block.split("\n")[0])
		parts = head.split(None, 1)
		key = parts[0]
		loc = parts[1] if len(parts) > 1 else ""
		# Location can continue on following lines until the first qualifier
		quals = []
		for s in [ln.strip() for ln in lines[1:]]:
			if s == "":
				continue
			if s.startswith("/") or len(quals) > 0:
				if s.startswith("/"):
					if "=" in s:
						name, value = s[1:].split("=", 1)
					else:
						name, value = s[1:], ""
					quals.append([name, value])
				else:
					sep = "" if quals[-1][0] == "translation" else " "
					quals[-1][1] += sep + s
			else:
				loc += s
		d = {}
		for name, value in quals:
			if len(value) >= 2 and value[0] == '"' and value[-1] == '"':
				value = value[1:-1]
			if name not in d:
				d[name] = value
		feats.append((key, loc, d))
	return feats


def parse_location(loc):
	# Returns (strand, [(start, end), ...]) with 1-based inclusive coords.
	# Fuzzy markers < > are dropped; order= is treated like join=.
	strand = "-" if "complement" in loc else "+"
	spans = []
	for m in re.finditer(r"(\d+)\s*\.\.\s*>?<?(\d+)", loc.replace("<", "").replace(">", "")):
		spans.append((int(m.group(1)), int(m.group(2))))
	if len(spans) == 0:
		for m in re.finditer(r"\b(\d+)\b", loc):
			spans.append((int(m.group(1)), int(m.group(1))))
	return strand, spans


def is_complete_genome(record):
	d = get_section(record, "DEFINITION").lower()
	return "complete genome" in d


def main():
	fn_in, fn_gb, fn_fna, fn_x2, fn_tsv = sys.argv[1:6]
	text = open(fn_in).read()
	records = [r.lstrip("\n") for r in text.split("\n//\n") if r.strip() != ""]

	fh_gb = open(fn_gb, "w")
	fh_fna = open(fn_fna, "w")
	fh_x2 = open(fn_x2, "w")
	fh_tsv = open(fn_tsv, "w")
	fh_tsv.write("\t".join(["acc", "key", "strand", "spans", "name", "note"]) + "\n")

	nr_genus = 0
	nr_sel = 0
	nr_cds = 0
	nr_rz = 0
	for record in records:
		if LINEAGE_PAT not in get_lineage(record):
			continue
		nr_genus += 1
		if not is_complete_genome(record):
			continue
		acc = get_version(record)
		seq = get_sequence(record)
		if seq == "":
			continue
		nr_sel += 1
		_, length, topology = get_locus(record)
		defn = get_section(record, "DEFINITION")
		organism = get_section(record, "ORGANISM").split("\n")[0]
		fh_gb.write(record + "\n//\n")
		fh_fna.write(">%s %s\n%s\n" % (acc, defn, seq))
		fh_x2.write(">%s\n%s\n" % (acc, seq + seq))

		for key, loc, quals in split_features(record):
			if key == "source":
				continue
			note = quals.get("note", "")
			is_rz = RIBOZYME_PAT.search(note) is not None or \
				RIBOZYME_PAT.search(quals.get("product", "")) is not None or \
				RIBOZYME_PAT.search(quals.get("function", "")) is not None
			if key in PROTEIN_KEYS:
				out_key = key
				name = quals.get("product", "") or quals.get("gene", "")
			elif is_rz:
				out_key = "ribozyme"
				name = quals.get("product", "") or note
				nr_rz += 1
			else:
				continue
			if key == "CDS":
				nr_cds += 1
			strand, spans = parse_location(loc)
			if len(spans) == 0:
				continue
			sp = ",".join("%d-%d" % (a, b) for a, b in spans)
			extra = []
			for q in ("gene", "protein_id", "codon_start", "exception", "transl_except"):
				if q in quals:
					extra.append("%s=%s" % (q, squash(quals[q])))
			if note != "":
				extra.append("note=" + squash(note))
			fh_tsv.write("\t".join([acc, out_key, strand, sp, squash(name),
						"; ".join(extra)]) + "\n")

	for fh in (fh_gb, fh_fna, fh_x2, fh_tsv):
		fh.close()
	sys.stderr.write("%d genus Deltavirus records, %d complete genomes, "
			 "%d CDS, %d annotated ribozymes\n"
			 % (nr_genus, nr_sel, nr_cds, nr_rz))


main()
