#!/usr/bin/env python3
# Extract translated ORFs (CDS /translation) from a GenBank flat file.
# Usage: python py/gb_get_orfs.py file.gb > orfs.fa
# Label = VERSION (or ACCESSION) DEFINITION [/note="..."] [/protein_id="..."],
# or ... /rce_note="ORFn" if neither /note nor /protein_id.

import sys

def parse_qualifiers(lines):
	# lines: qualifier lines of one feature (column-21 text, already stripped)
	quals = []
	for s in lines:
		if s.startswith("/"):
			if "=" in s:
				name, value = s[1:].split("=", 1)
			else:
				name, value = s[1:], ""
			quals.append([name, value])
		elif len(quals) > 0:
			name = quals[-1][0]
			sep = "" if name == "translation" else " "
			quals[-1][1] += sep + s
	d = {}
	for name, value in quals:
		if len(value) >= 2 and value[0] == '"' and value[-1] == '"':
			value = value[1:-1]
		if name not in d:
			d[name] = value
	return d

def process_record(lines, out):
	definition = ""
	version = ""
	accession = ""
	features = []	# list of (key, [qualifier lines])
	section = None
	for line in lines:
		if line.startswith("DEFINITION"):
			definition = line[12:].strip()
			section = "DEFINITION"
			continue
		if line.startswith("VERSION"):
			f = line[12:].split()
			if len(f) > 0:
				version = f[0]
			section = None
			continue
		if line.startswith("ACCESSION"):
			f = line[12:].split()
			if len(f) > 0:
				accession = f[0]
			section = None
			continue
		if line.startswith("FEATURES"):
			section = "FEATURES"
			continue
		if len(line) > 0 and line[0] != " ":
			section = None
			continue
		if section == "DEFINITION":
			definition += " " + line.strip()
		elif section == "FEATURES":
			if len(line) > 5 and line[5] != " ":
				key = line[5:21].strip()
				features.append((key, []))
			elif len(features) > 0:
				features[-1][1].append(line.strip())

	orf_nr = 0
	for key, qlines in features:
		if key != "CDS":
			continue
		orf_nr += 1
		q = parse_qualifiers(qlines)
		seq = q.get("translation", "").replace(" ", "")
		if seq == "":
			continue
		acc = version if version != "" else accession
		label = definition if acc == "" else acc + " " + definition
		note = q.get("note", "")
		pid = q.get("protein_id", "")
		if note != "":
			label += ' /note="' + note + '"'
		if pid != "":
			label += ' /protein_id="' + pid + '"'
		if note == "" and pid == "":
			label += ' /rce_note="ORF%d"' % orf_nr
		out.write(">" + label + "\n" + seq + "\n")

def main():
	fn = sys.argv[1]
	out = sys.stdout
	lines = []
	with open(fn) as f:
		for line in f:
			line = line.rstrip("\r\n")
			if line.startswith("//"):
				process_record(lines, out)
				lines = []
			else:
				lines.append(line)
	if len(lines) > 0:
		process_record(lines, out)

main()
