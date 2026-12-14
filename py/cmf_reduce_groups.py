#!/usr/bin/env python3
"""Cut locus-level redundancy among Stage 1 groups (claude_plans/cmfinder_denovo.md).

Jaccard dedup on member sets still leaves many groups covering the same loci,
which multiplies CMfinder and cmsearch cost without adding loci. Greedy, in
the existing group order (largest candidate set first):
  a member region is "covered" if it overlaps >= 50% (of the shorter) of at
  least K member regions on the same element in already-kept groups;
  a group is kept if at least --min_new of its members are not covered.
No annotation is used.

Usage: cmf_reduce_groups.py IN_PREFIX OUT_PREFIX index.tsv [-K 2] [--min_new 0.5]
Writes OUT_PREFIX.groups.tsv and OUT_PREFIX.members.tsv (same columns).
"""
import argparse

import cmf_lib

p = argparse.ArgumentParser()
p.add_argument("inp")
p.add_argument("out")
p.add_argument("index")
p.add_argument("-K", type=int, default=2)
p.add_argument("--min_new", type=float, default=0.5)
a = p.parse_args()

byid, _ = cmf_lib.read_index(a.index)
members = {}
f = open(a.inp + ".members.tsv")
mhead = f.readline()
for line in f:
	x = line.split("\t")
	members.setdefault(x[0], []).append((line, "s" + x[2], int(x[5]), int(x[6])))

kept_iv = {}   # sid -> list of (start, end)


def ncover(sid, s, e):
	L = byid[sid][1]
	n = e - s + 1
	c = 0
	for s2, e2 in kept_iv.get(sid, ()):
		if cmf_lib.circ_overlap(s, e, s2, e2, L) >= 0.5 * min(n, e2 - s2 + 1):
			c += 1
			if c >= a.K:
				break
	return c

fg = open(a.inp + ".groups.tsv")
ghead = fg.readline()
og = open(a.out + ".groups.tsv", "w")
om = open(a.out + ".members.tsv", "w")
og.write(ghead)
om.write(mhead)
n_in = n_out = 0
for line in fg:
	g = line.split("\t", 1)[0]
	n_in += 1
	mm = members[g]
	new = sum(ncover(sid, s, e) < a.K for _, sid, s, e in mm)
	if new < a.min_new * len(mm):
		continue
	n_out += 1
	og.write(line)
	for ml, sid, s, e in mm:
		om.write(ml)
		kept_iv.setdefault(sid, []).append((s, e))
og.close()
om.close()
print("groups: %d in, %d kept (K=%d, min_new=%.2f)" % (n_in, n_out, a.K,
	a.min_new))
