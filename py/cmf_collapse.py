#!/usr/bin/env python3
"""Collapse CMfinder motifs that sit on the same loci (claude_plans/cmfinder_denovo.md).

Overlapping groups and h1/h2 variants give many motifs on the same loci, and
each costs one cmsearch of the whole corpus. Greedy, in order of n_elem then
per-column CMfinder score (Score/Len), both CM-free:
  instance x matches rep r if some instance of r is on the same element and
  strand and overlaps >= 50% of the shorter;
  a motif is redundant with r if its matching instances >= --frac of
  min(n_inst(motif), n_inst(r)); else it becomes a new representative.

Usage: cmf_collapse.py PREFIX [--frac 0.5]
Reads PREFIX.motifs.tsv, PREFIX.instances.tsv (+ index for L).
Writes PREFIX.reps.tsv (rep, cluster_size, members) and PREFIX.motif2rep.tsv.
"""
import argparse

import cmf_lib

p = argparse.ArgumentParser()
p.add_argument("prefix")
p.add_argument("index")
p.add_argument("--frac", type=float, default=0.5)
a = p.parse_args()

byid, _ = cmf_lib.read_index(a.index)
motifs = {}
f = open(a.prefix + ".motifs.tsv")
head = f.readline().rstrip("\n").split("\t")
for line in f:
	x = dict(zip(head, line.rstrip("\n").split("\t")))
	try:
		pcs = float(x["Score"]) / float(x["Len"])
	except ValueError:
		pcs = 0.0
	motifs[x["motif"]] = (int(x["n_elem"]), pcs, int(x["n_inst"]))
inst = {}
f = open(a.prefix + ".instances.tsv")
f.readline()
for line in f:
	m, sid, s, e, st, _ = line.rstrip("\n").split("\t")
	inst.setdefault(m, []).append((sid, int(s), int(e), st))

order = sorted(motifs, key=lambda m: (-motifs[m][0], -motifs[m][1], m))
index = {}     # (sid, strand) -> [(rep, s, e)]
reps = []
members = {}
m2r = {}
for m in order:
	cnt = {}
	for sid, s, e, st in inst.get(m, ()):
		L = byid[sid][1]
		hit = set()
		for r, s2, e2 in index.get((sid, st), ()):
			if r in hit:
				continue
			if cmf_lib.circ_overlap(s, e, s2, e2, L) >= \
					0.5 * min(e - s + 1, e2 - s2 + 1):
				hit.add(r)
		for r in hit:
			cnt[r] = cnt.get(r, 0) + 1
	best = None
	for r, c in cnt.items():
		if c >= a.frac * min(motifs[m][2], motifs[r][2]):
			if best is None or c > cnt[best]:
				best = r
	if best is not None:
		members[best].append(m)
		m2r[m] = best
		continue
	reps.append(m)
	members[m] = [m]
	m2r[m] = m
	for sid, s, e, st in inst.get(m, ()):
		index.setdefault((sid, st), []).append((m, s, e))

o = open(a.prefix + ".reps.tsv", "w")
o.write("rep\tcluster_size\tn_elem\tper_col_score\tmembers\n")
for r in reps:
	o.write("%s\t%d\t%d\t%.3f\t%s\n" % (r, len(members[r]), motifs[r][0],
		motifs[r][1], ",".join(members[r])))
o.close()
o = open(a.prefix + ".motif2rep.tsv", "w")
o.write("motif\trep\n")
for m in order:
	o.write("%s\t%s\n" % (m, m2r[m]))
o.close()
print("motifs %d -> representatives %d" % (len(motifs), len(reps)))
