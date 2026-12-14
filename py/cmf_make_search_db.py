#!/usr/bin/env python3
"""Search database equivalent to the doubled corpus at ~2/3 the size.

Each element s is written once as "s.o0". If L > 2*J it also gets a junction
piece "s.o<L-J>" = last J nt + first J nt, so any hit up to J nt spanning
the origin is found contiguously; shorter elements are written doubled
instead ("s.o0" = seq+seq). Hit coordinate x on entry "s.oK" maps to element
position (K + x - 1) mod L + 1. Hits found in both pieces collapse mod L.
Usage: cmf_make_search_db.py single.fa out.fa [--junction 250]
"""
import argparse
import cmf_lib

p = argparse.ArgumentParser()
p.add_argument("fa")
p.add_argument("out")
p.add_argument("--junction", type=int, default=250)
a = p.parse_args()
J = a.junction
o = open(a.out, "w")
n = 0
for sid, s in cmf_lib.read_fasta(a.fa).items():
	L = len(s)
	if L > 2 * J:
		o.write(">%s.o0\n%s\n" % (sid, s))
		o.write(">%s.o%d\n%s\n" % (sid, L - J, s[L - J:] + s[:J]))
	else:
		o.write(">%s.o0\n%s\n" % (sid, s + s))
	n += 1
o.close()
print("%d elements" % n)
