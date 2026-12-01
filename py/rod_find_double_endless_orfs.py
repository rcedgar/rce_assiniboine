#!/usr/bin/env python3
"""
Find circular sequences with "endless" ORFs on BOTH strands.

The sequence is treated as circular and translated in all 6 frames using
genetic code 1 (standard). An endless ORF is a frame that never hits a STOP
codon (TAA, TAG, TGA) as it wraps around the circle.

  - If L % 3 == 0, each of the 3 frames on a strand is its own closed cycle
    of L/3 codons; each is tested independently.
  - If L % 3 != 0, the 3 frames on a strand are one single cycle of L codons
    (3 trips round the circle). Only frame 0 is reported for that strand
    because frames 1 and 2 are rotations of the same translation.

If both strands have at least one endless ORF, the translation of every
endless ORF of that sequence is written to stdout in FASTA format.
Codons containing non-ACGT letters translate to X and are not STOPs.

Usage:
  rod_find_double_endless_orfs.py input.fa > output.fa
"""

import re
import sys

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {}
i = 0
for b1 in BASES:
	for b2 in BASES:
		for b3 in BASES:
			CODON_TABLE[b1 + b2 + b3] = AAS[i]
			i += 1

COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")
STOP_RE = re.compile(r"(?=(?:TAA|TAG|TGA))")

def revcomp(s):
	return s.translate(COMP)[::-1]

def translate(s):
	return "".join(CODON_TABLE.get(s[k:k+3], "X") for k in range(0, len(s) - 2, 3))

def endless_frames(s):
	"""Return list of frame offsets (0..2) with no stop around the circle."""
	L = len(s)
	if L < 3:
		return []
	wrapped = s + s[:2]  # codons that span the origin
	seen = set()
	if L % 3 == 0:
		for m in STOP_RE.finditer(wrapped, 0, L + 2):
			p = m.start()
			if p >= L:
				break
			seen.add(p % 3)
			if len(seen) == 3:
				return []
		return [f for f in range(3) if f not in seen]
	else:
		# Single cycle covering all positions; any stop kills it.
		for m in STOP_RE.finditer(wrapped):
			if m.start() < L:
				return []
		return [0]

def circular_translation(s, f):
	L = len(s)
	rot = s[f:] + s[:f]
	if L % 3 == 0:
		return translate(rot)
	return translate(rot * 3)

def process(label, seq, out):
	s = seq.upper()
	plus = endless_frames(s)
	if not plus:
		return 0
	rc = revcomp(s)
	minus = endless_frames(rc)
	if not minus:
		return 0
	L = len(s)
	name = label.split()[0]
	for strand, ss, frames in (("+", s, plus), ("-", rc, minus)):
		for f in frames:
			aa = circular_translation(ss, f)
			out.write(">%s;strand=%s;frame=%d;nt=%d;aa=%d\n%s\n" %
					  (name, strand, f, L, len(aa), aa))
	return 1

def read_fasta(fn):
	label = None
	chunks = []
	with open(fn) as fh:
		for line in fh:
			if line.startswith(">"):
				if label is not None:
					yield label, "".join(chunks)
				label = line[1:].rstrip()
				chunks = []
			else:
				chunks.append(line.strip())
	if label is not None:
		yield label, "".join(chunks)

def main():
	if len(sys.argv) != 2:
		sys.stderr.write(__doc__)
		sys.exit(1)
	out = sys.stdout
	nseqs = 0
	nhits = 0
	for label, seq in read_fasta(sys.argv[1]):
		nseqs += 1
		nhits += process(label, seq, out)
		if nseqs % 1000000 == 0:
			sys.stderr.write("%d seqs, %d double-endless\n" % (nseqs, nhits))
	sys.stderr.write("Done. %d seqs, %d double-endless\n" % (nseqs, nhits))

if __name__ == "__main__":
	main()
