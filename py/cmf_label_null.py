#!/usr/bin/env python3
"""Chance baseline for the known/mixed/novel labels (claude_plans/cmfinder_denovo.md).

A motif with wide reach can overlap some CM loci by chance and so be labelled
"mixed". To measure that, every instance of every real motif is moved to a
random offset on the same element (same strand, same length) and the motif is
re-labelled with the same rules as cmf_analysis.py. Reported overall and by
score decile, and as chance-corrected tail precision.

Usage: cmf_label_null.py OUT_DIR RBZ_TBL [--reps 3]
Writes OUT_DIR/analysis/label_null.tsv and prints a summary.
"""
import argparse
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cmf_lib

p = argparse.ArgumentParser()
p.add_argument("out_dir")
p.add_argument("rbz")
p.add_argument("--reps", type=int, default=3)
a = p.parse_args()
D = a.out_dir
byid, bylabel = cmf_lib.read_index(os.path.join(D, "corpus.index.tsv"))
loci = cmf_lib.collapse_loci(cmf_lib.read_rbz_hits(a.rbz, bylabel, byid))
loc_by = {}
for sid, ll in loci.items():
	for loc in ll:
		loc_by.setdefault(sid, []).append((loc["start"], loc["end"], loc["strand"]))

lab = {}
score = {}
f = open(os.path.join(D, "analysis", "motif_labels.tsv"))
head = f.readline().rstrip("\n").split("\t")
for line in f:
	x = dict(zip(head, line.rstrip("\n").split("\t")))
	if x["class"] != "real":
		continue
	lab[x["motif"]] = x["label"]
	score[x["motif"]] = float(x["score"])

inst = {m: [] for m in lab}
f = open(os.path.join(D, "m_w11.instances.tsv"))
f.readline()
for line in f:
	m, sid, s, e, st, _ = line.rstrip("\n").split("\t")
	name = "w11." + m
	if name in inst:
		inst[name].append((sid, int(s), int(e), st))
f = open(os.path.join(D, "s3_w11", "hits.tsv"))
f.readline()
for line in f:
	m, sid, s, e, st, _ = line.rstrip("\n").split("\t")
	if m in inst:
		inst[m].append((sid, int(s), int(e), st))


def overlaps(sid, s, e, st):
	"""1 sense, -1 antisense, 0 none (same rules as cmf_analysis.py)."""
	L = byid[sid][1]
	r = 0
	for s2, e2, st2 in loc_by.get(sid, ()):
		n = min(e - s + 1, e2 - s2 + 1)
		if cmf_lib.circ_overlap(s, e, s2, e2, L) >= 0.5 * n:
			if st2 == st:
				return 1
			r = -1
	return r


def label(n, ks, ka):
	if ks + ka == 0:
		return "novel"
	if ka > ks:
		return "antisense"
	return "known" if ks >= 0.9 * n else "mixed"

rng = random.Random(1)
null_lab = {m: [] for m in lab}
for m, il in inst.items():
	for _ in range(a.reps):
		ks = ka = 0
		for sid, s, e, st in il:
			L = byid[sid][1]
			off = rng.randrange(L)
			s2 = (s - 1 + off) % L + 1
			o = overlaps(sid, s2, s2 + (e - s), st)
			ks += o == 1
			ka += o == -1
		null_lab[m].append(label(len(il), ks, ka))

ranked = sorted(lab, key=lambda m: -score[m])
o = open(os.path.join(D, "analysis", "label_null.tsv"), "w")
o.write("N\tobs_known_or_mixed\tchance_known_or_mixed\tobs_known\tchance_known\n")
print("label rates, observed vs instances at random offsets (%d reps)" % a.reps)
for N in (10, 30, 100, 300, 1000, 3000, 10000, len(ranked)):
	top = ranked[:N]
	pos = ("known", "mixed")
	ok = sum(lab[m] in pos for m in top) / len(top)
	okk = sum(lab[m] == "known" for m in top) / len(top)
	ck = sum(sum(l in pos for l in null_lab[m]) / a.reps for m in top) / len(top)
	ckk = sum(sum(l == "known" for l in null_lab[m]) / a.reps for m in top) / len(top)
	o.write("%d\t%.4f\t%.4f\t%.4f\t%.4f\n" % (len(top), ok, ck, okk, ckk))
	print("  top %6d: known-or-mixed %5.1f%% (chance %5.1f%%); known %5.1f%% (chance %5.1f%%)"
		% (len(top), 100 * ok, 100 * ck, 100 * okk, 100 * ckk))
o.close()
