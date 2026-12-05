#!/usr/bin/env python3
"""
Resolve redundant hmmsearch --domtblout hits.

Usage: hmmsearch_domtbl_resolve_hits.py DOMTBL OUTPUT [--max_evalue E] [--repeat_max_evalue E]

The HMM library is highly redundant, so one domain on a target is typically
hit by many HMMs. Hit coordinates are the envelope (domtbl cols 20-21),
E-value is the domain i-Evalue (col 13). Hits with i-Evalue > 10
(--max_evalue) are discarded. Note hmmsearch -E / --domE thresholds apply to
the full-sequence and conditional E-values, not i-Evalue, so a domtbl made
with -E 10 contains many domains with i-Evalue > 10.

Repeat filter (per label and HMM): hits are sorted by E-value and the best
is kept. A further hit whose HMM range (cols 16-17) overlaps the HMM range of
an already-kept hit from the same model by >25% (of the shorter range) is
kept only if its E-value < 1e-6 (--repeat_max_evalue). dAg repeats are very
unlikely, so these are usually spurious repeat/low-complexity hits.

Then, for each target, a pair of hits which overlaps by >25% (of the shorter hit)
is merged into one hit with from=min(from), to=max(to), E-value=min(E-value),
hmm=HMM with lowest E-value. Merging is repeated until no pair overlaps >25%.

Output TSV with header, sorted by label then from:
  label  hmmname  from  to  evalue
"""

import sys
import argparse

MIN_OVERLAP = 0.25
REPEAT_MAX_EVALUE = 1e-6
MAX_EVALUE = 10.0

def read_domtbl(fn, max_evalue):
	hits = {}  # label -> list of [from, to, evalue, hmm]
	with open(fn) as f:
		for line in f:
			if line.startswith("#"):
				continue
			flds = line.split(None, 22)
			if len(flds) < 22:
				continue
			evalue = float(flds[12])
			if evalue > max_evalue:
				continue
			label = flds[0]
			hmm = flds[3]
			hmm_lo = int(flds[15])
			hmm_hi = int(flds[16])
			lo = int(flds[19])
			hi = int(flds[20])
			hits.setdefault(label, []).append([lo, hi, evalue, hmm, hmm_lo, hmm_hi])
	return hits

def overlaps(a, b):
	ov = min(a[1], b[1]) - max(a[0], b[0]) + 1
	if ov <= 0:
		return False
	shorter = min(a[1] - a[0] + 1, b[1] - b[0] + 1)
	return ov > MIN_OVERLAP*shorter

def hmm_overlaps(a, b):
	return overlaps([a[4], a[5]], [b[4], b[5]])

def filter_repeats(hits, repeat_max_evalue):
	by_hmm = {}
	for h in hits:
		by_hmm.setdefault(h[3], []).append(h)
	kept = []
	n_dropped = 0
	for hmm in by_hmm:
		hh = sorted(by_hmm[hmm], key=lambda h: (h[2], h[0]))
		kept_hmm = []
		for h in hh:
			if kept_hmm and h[2] >= repeat_max_evalue and \
			  any(hmm_overlaps(h, k) for k in kept_hmm):
				n_dropped += 1
				continue
			kept_hmm.append(h)
		kept += kept_hmm
	return kept, n_dropped

def merge(a, b):
	lo = min(a[0], b[0])
	hi = max(a[1], b[1])
	if b[2] < a[2]:
		return [lo, hi, b[2], b[3], b[4], b[5]]
	return [lo, hi, a[2], a[3], a[4], a[5]]

def resolve(hits):
	hits = list(hits)
	changed = True
	while changed:
		changed = False
		hits.sort(key=lambda h: (h[0], h[2], h[3]))
		out = []
		for h in hits:
			for i, m in enumerate(out):
				if overlaps(m, h):
					out[i] = merge(m, h)
					changed = True
					break
			else:
				out.append(h)
		hits = out
	hits.sort(key=lambda h: (h[0], h[1]))
	return hits

def main():
	ap = argparse.ArgumentParser(description="Resolve redundant hmmsearch domtbl hits")
	ap.add_argument("domtbl")
	ap.add_argument("output")
	ap.add_argument("--max_evalue", type=float, default=MAX_EVALUE,
		help="Ignore domain hits with i-Evalue > this (default 10)")
	ap.add_argument("--repeat_max_evalue", type=float, default=REPEAT_MAX_EVALUE,
		help="Extra hits from same HMM to overlapping HMM range kept only if E < this (default 1e-6)")
	args = ap.parse_args()

	hits = read_domtbl(args.domtbl, args.max_evalue)
	n_in = 0
	n_out = 0
	n_rep = 0
	with open(args.output, "w") as out:
		out.write("label\thmmname\tfrom\tto\tevalue\n")
		for label in sorted(hits):
			n_in += len(hits[label])
			kept, nd = filter_repeats(hits[label], args.repeat_max_evalue)
			n_rep += nd
			for lo, hi, evalue, hmm, _, _ in resolve(kept):
				out.write("%s\t%s\t%d\t%d\t%.3g\n" % (label, hmm, lo, hi, evalue))
				n_out += 1
	sys.stderr.write("%d labels, %d hits, %d repeat hits dropped, %d resolved\n"
		% (len(hits), n_in, n_rep, n_out))

if __name__ == "__main__":
	main()
