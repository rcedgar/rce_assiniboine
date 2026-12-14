#!/usr/bin/env python3
"""Stage 1 gate (claude_plans/cmfinder_denovo.md): did region grouping reach
the CM-positive elements that whole-element clustering discarded?

This opens the answer key, but only to measure the grouping; nothing here
feeds back into which groups or motifs are kept.

Discarded = nr97 elements with an inclusion-threshold CM hit in rbz.tbl that
are not members of any min_id60 cluster (10,907 in doc/cmfinder_plan.md).

Reports, per CM family and for discarded vs clustered:
  element-level: element appears in >= 1 group as any member
  locus-level:   some member region (without flank) covers >= 50% of a CM hit
Plus group-shape summaries and the fraction of corpus bases in member regions.

Usage: cmf_stage1_check.py PREFIX index.tsv rbz.tbl min_id60.members.tsv
"""
import statistics
import sys

import cmf_lib

prefix, index, rbz, old_members = sys.argv[1:5]
byid, bylabel = cmf_lib.read_index(index)
hits = cmf_lib.read_rbz_hits(rbz, bylabel, byid)
loci = cmf_lib.collapse_loci(hits)

old = set()
f = open(old_members)
f.readline()
for line in f:
	lab = line.split("\t")[1]
	if lab in bylabel:
		old.add(bylabel[lab])
discarded = set(hits) - old
print("CM-positive nr97 elements: %d; in old clusters: %d; discarded: %d"
	% (len(hits), len(set(hits) & old), len(discarded)))

# member regions per element
regions = {}
gsize, gid_obs, gfrac, glen = [], [], [], []
f = open(prefix + ".groups.tsv")
f.readline()
for line in f:
	x = line.rstrip("\n").split("\t")
	gsize.append(int(x[7]))
	gid_obs.append(float(x[8]))
	gfrac.append(float(x[9]))
	glen.append(float(x[10]))
f = open(prefix + ".members.tsv")
f.readline()
for line in f:
	x = line.split("\t")
	sid = "s" + x[2]
	regions.setdefault(sid, []).append((int(x[5]), int(x[6])))

def q(v):
	v = sorted(v)
	if not v:
		return "n/a"
	return "min %.0f  p10 %.0f  median %.0f  p90 %.0f  max %.0f" % (
		v[0], v[len(v) // 10], v[len(v) // 2], v[9 * len(v) // 10], v[-1])

print("\ngroups: %d" % len(gsize))
print("  members per group:      " + q(gsize))
print("  mean pairwise pctid:    " + q(gid_obs) + "  (observed pairs only)")
print("  frac pairs with an HSP: " + q([100 * v for v in gfrac]) + "  (%)")
print("  mean region length:     " + q(glen) + "  (before 2x50 flank)")
print("  groups with mean pctid >= 90: %d" % sum(v >= 90 for v in gid_obs))

# corpus coverage
tot = sum(n for _, n in byid.values())
cov = 0
for sid, rl in regions.items():
	L = byid[sid][1]
	mark = bytearray(L)
	for s, e in rl:
		for p in range(s, e + 1):
			mark[(p - 1) % L] = 1
	cov += sum(mark)
print("  elements in >= 1 group: %d of %d" % (len(regions), len(byid)))
print("  corpus bases inside member regions: %.1f%%" % (100.0 * cov / tot))

# recovery
def covered(sid, loc, offset=0):
	L = byid[sid][1]
	n = loc["end"] - loc["start"] + 1
	ls = (loc["start"] - 1 + offset) % L + 1
	for s, e in regions.get(sid, ()):
		if cmf_lib.circ_overlap(s, e, ls, ls + n - 1, L) >= 0.5 * n:
			return True
	return False

# Chance baseline: the same locus at a random offset on the same element,
# averaged over NREP placements. Member regions cover a large share of the
# corpus, so "covered" means little unless it beats this.
import random
rng = random.Random(1)
NREP = 10

rows = {}
for sid, ll in loci.items():
	cls = "discarded" if sid in discarded else "clustered"
	fams = set()
	for loc in ll:
		fam = loc["cm"]
		fams.add(fam)
		r = rows.setdefault((fam, cls), [0, 0, 0, 0, 0.0])
		r[2] += 1
		r[3] += covered(sid, loc)
		L = byid[sid][1]
		r[4] += sum(covered(sid, loc, rng.randrange(L))
			for _ in range(NREP)) / NREP
	for fam in fams:
		r = rows[(fam, cls)]
		r[0] += 1
		r[1] += sid in regions

print("\nrecovery by family (family = best-scoring CM at the locus)")
print("%-22s %-10s %8s %8s %6s %8s %8s %6s %7s" % ("family", "set", "elems",
	"in_grp", "pct", "loci", "covered", "pct", "chance"))
fams = sorted({k[0] for k in rows}, key=lambda fm: (fm in cmf_lib.HAMMERHEAD,
	-sum(rows.get((fm, c), [0])[0] for c in ("discarded", "clustered"))))
for fam in fams:
	for cls in ("discarded", "clustered"):
		r = rows.get((fam, cls))
		if not r:
			continue
		print("%-22s %-10s %8d %8d %5.1f%% %8d %8d %5.1f%% %6.1f%%" % (fam, cls,
			r[0], r[1], 100.0 * r[1] / r[0], r[2], r[3], 100.0 * r[3] / r[2],
			100.0 * r[4] / r[2]))

ne = len(discarded)
ng = len(discarded & set(regions))
print("\nGATE: discarded CM-positive elements in >= 1 group: %d of %d (%.1f%%)"
	% (ng, ne, 100.0 * ng / ne))
