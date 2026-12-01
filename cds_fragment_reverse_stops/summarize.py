#!/usr/bin/env python3
"""Summarize fragment_experiment.py output. Usage: summarize.py exp_fragments.tsv"""
import sys, math, csv

def ci(k, n):
	p = k / n; h = 1.96 * math.sqrt(p * (1 - p) / n) if n else 0
	return "%.4f (+/-%.4f)" % (p, h)

rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
n = len(rows)
def frac(sel, key):
	sub = [r for r in rows if sel(r)]
	if not sub: return 0, "-", "-", "-", "-"
	m = len(sub)
	lin = sum(r["rev_lin_frames"] != "-" for r in sub)
	circ = sum(r["rev_circ_frames"] != "-" for r in sub)
	sh = sum(int(r["shuf_circ_any"]) for r in sub)
	mod = sum(float(r["model_circ"]) for r in sub) / m
	return m, ci(lin, m), ci(circ, m), ci(sh, m), "%.4f" % mod

print("Fragments: %d (L = 201..300, multiple of 3, frame 1 STOP-free)\n" % n)
print("Fraction with >=1 STOP-free reverse-strand frame:\n")
hdr = "%-14s %7s  %-20s %-20s %-20s %s" % ("subset", "n", "linear", "circular", "shuffled(circ)", "iid_model(circ)")
def table(title, groups):
	print("## " + title); print(hdr)
	for name, sel in groups:
		m, a, b, c, d = frac(sel, None)
		print("%-14s %7d  %-20s %-20s %-20s %s" % (name, m, a, b, c, d))
	print()
table("All", [("all", lambda r: True)])
gcb = [(0.0, 0.3)] + [(x / 10, x / 10 + 0.1) for x in range(3, 7)] + [(0.7, 1.01)]
table("By fragment GC", [("%.1f-%.1f" % (lo, hi), (lambda lo, hi: lambda r: lo <= float(r["gc"]) < hi)(lo, hi)) for lo, hi in gcb])
table("By length", [("%d-%d" % (lo, hi - 3), (lambda lo, hi: lambda r: lo <= int(r["L"]) < hi)(lo, hi)) for lo, hi in ((201, 234), (234, 267), (267, 303))])

print("## Which reverse frame is STOP-free (circular), per fragment")
print("rc frame 0 = codons are exact reverse complements of sense codons; 1,2 = shifted")
for f in "012":
	k = sum(f in r["rev_circ_frames"].split(",") for r in rows)
	print("rc frame %s: %s" % (f, ci(k, n)))
