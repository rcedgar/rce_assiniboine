#!/usr/bin/env python3
# Compare E-values (field 5) per label (field 1) between two hmmsearch tsv files.
# Labels absent from a file are treated as not reported (E > reporting threshold),
# i.e. insignificant.
# Usage: compare_hmm_search_evalues.py A.tsv B.tsv [sig_E] [insig_E]

import sys

fnA, fnB = sys.argv[1], sys.argv[2]
SIG = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-6
INSIG = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-3

def read(fn):
	d = {}
	for line in open(fn):
		if line.startswith("#") or not line.strip():
			continue
		f = line.rstrip("\n").split("\t")
		label, E = f[0], float(f[4])
		if label not in d or E < d[label]:
			d[label] = E
	return d

def cls(E):
	if E is None or E > INSIG:
		return "insig"
	if E < SIG:
		return "sig"
	return "grey"

A, B = read(fnA), read(fnB)
labels = set(A) | set(B)

counts = {}
for label in labels:
	key = (cls(A.get(label)), cls(B.get(label)))
	counts[key] = counts.get(key, 0) + 1

both_sig = counts.get(("sig", "sig"), 0)
both_insig = counts.get(("insig", "insig"), 0)
ambig = len(labels) - both_sig - both_insig

print("A=%s (%d labels)" % (fnA, len(A)))
print("B=%s (%d labels)" % (fnB, len(B)))
print("Only in A %d, only in B %d (absent treated as insignificant)" %
	  (len(set(A) - set(B)), len(set(B) - set(A))))
print("Significant E<%g, insignificant E>%g" % (SIG, INSIG))
print()
print("Total labels    %d" % len(labels))
print("Both sig        %d" % both_sig)
print("Both insig      %d" % both_insig)
print("Ambiguous       %d" % ambig)
print()
print("Breakdown (A x B):")
for a in ("sig", "grey", "insig"):
	for b in ("sig", "grey", "insig"):
		print("  A=%-5s B=%-5s %d" % (a, b, counts.get((a, b), 0)))
