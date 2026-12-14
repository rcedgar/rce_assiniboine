#!/usr/bin/env python3
"""Stage 5 of claude_plans/cmfinder_denovo.md: open the answer key, once.

Inputs (OUT_DIR = cmfinder_denovo): s3_w11/features.tsv, s3_w11/hits.tsv,
m_w11*.instances.tsv, corpus.index.tsv, plus rbz.tbl and min_id60 members.
CM-positive = inclusion-threshold hit (reproduces doc counts 13,713/10,907).

Instances of a motif = its CMfinder instances plus its above-null corpus hits.
Labels: an instance is CM-overlapping if it overlaps a CM locus by >= 50% of
the shorter, on the same strand ("sense") or the opposite strand
("antisense"). Motif is
  novel      if no instance overlaps a CM locus on either strand,
  antisense  if antisense overlaps outnumber sense overlaps: the motif is the
             reverse complement of a known ribozyme (region groups take
             members in both orientations, and a ribozyme's antisense also
             folds), so it marks a known locus but is not a new ribozyme,
  known      if >= 90% of instances overlap in sense,
  mixed      otherwise (never counted as a false positive; its CM-negative
             instances are diverged-variant candidates).
Precision is reported strand-correct (known or mixed) and locus-level
(known, mixed or antisense).
A locus is recovered if one motif instance covers >= 50% of its columns.

Writes OUT_DIR/analysis/*.tsv and summary.txt. Plots: cmf_plots.py.
Usage: cmf_analysis.py OUT_DIR RBZ_TBL OLD_MEMBERS
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cmf_lib

D, RBZ, OLD = sys.argv[1:4]
A = os.path.join(D, "analysis")
os.makedirs(A, exist_ok=True)
byid, bylabel = cmf_lib.read_index(os.path.join(D, "corpus.index.tsv"))
loci = cmf_lib.collapse_loci(cmf_lib.read_rbz_hits(RBZ, bylabel, byid))
old = set()
f = open(OLD)
f.readline()
for line in f:
	lab = line.split("\t")[1]
	if lab in bylabel:
		old.add(bylabel[lab])
discarded = set(loci) - old
summary = open(os.path.join(A, "summary.txt"), "w")


def out(s=""):
	print(s)
	summary.write(s + "\n")

# ---------- features
feat = []
f = open(os.path.join(D, "s3_w11", "features.tsv"))
head = f.readline().rstrip("\n").split("\t")
for line in f:
	x = dict(zip(head, line.rstrip("\n").split("\t")))
	if x["searched"] != "1":
		continue
	for k in ("score", "score_ambi", "score_mirror", "ambi_frac", "ambi_mirror",
			"per_col_score", "span",
			"group_pctid", "null_max", "best_real", "pairs_per_col", "ali_covar"):
		x[k] = float(x[k])
	x["breadth"] = int(x["breadth"])
	feat.append(x)
byname = {x["motif"]: x for x in feat}

# ---------- instances
inst = {x["motif"]: [] for x in feat}
for tag in ("w11", "w11_null"):
	f = open(os.path.join(D, "m_%s.instances.tsv" % tag))
	f.readline()
	for line in f:
		m, sid, s, e, st, _ = line.rstrip("\n").split("\t")
		name = tag + "." + m
		if name in inst:
			inst[name].append((sid, int(s), int(e), st))
f = open(os.path.join(D, "s3_w11", "hits.tsv"))
f.readline()
for line in f:
	m, sid, s, e, st, _ = line.rstrip("\n").split("\t")
	if m in inst:
		inst[m].append((sid, int(s), int(e), st))


def locus_hit(sid, s, e, st):
	"""(CM locus, sense?) for an instance; sense preferred; or (None, None)."""
	L = byid[sid][1]
	anti = None
	for loc in loci.get(sid, ()):
		n = min(e - s + 1, loc["end"] - loc["start"] + 1)
		if cmf_lib.circ_overlap(s, e, loc["start"], loc["end"], L) >= 0.5 * n:
			if loc["strand"] == st:
				return loc, True
			anti = anti or loc
	return (anti, False) if anti else (None, None)


def motif_label(n, k_sense, k_anti):
	if k_sense + k_anti == 0:
		return "novel"
	if k_anti > k_sense:
		return "antisense"
	return "known" if k_sense >= 0.9 * n else "mixed"

for x in feat:
	il = inst[x["motif"]]
	fams = {}
	ks = ka = 0
	for sid, s, e, st in il:
		loc, sense = locus_hit(sid, s, e, st)
		if loc is None:
			continue
		if sense:
			ks += 1
		else:
			ka += 1
		fams[loc["cm"]] = fams.get(loc["cm"], 0) + 1
	n = len(il)
	x["n_instances"] = n
	x["n_cm_overlap"] = ks
	x["n_cm_antisense"] = ka
	x["cm_family"] = max(fams, key=fams.get) if fams else "."
	if x["class"] == "shuffled_group":
		x["label"] = "shuffled"
	else:
		x["label"] = motif_label(n, ks, ka)

real = [x for x in feat if x["class"] == "real"]
shuf = [x for x in feat if x["class"] == "shuffled_group"]
lab_counts = {}
for x in real:
	lab_counts[x["label"]] = lab_counts.get(x["label"], 0) + 1
out("representative motifs searched: real %d, shuffled-group null %d" % (len(real), len(shuf)))
out("labels (real): " + ", ".join("%s %d" % kv for kv in sorted(lab_counts.items())))

# ---------- coverage inflation
def coverage(motif_set):
	marks = {}
	for x in motif_set:
		for sid, s, e, st in inst[x["motif"]]:
			L = byid[sid][1]
			mk = marks.setdefault(sid, bytearray(L))
			for p in range(s, e + 1):
				mk[(p - 1) % L] = 1
	tot = sum(v[1] for v in byid.values())
	return 100.0 * sum(sum(v) for v in marks.values()) / tot

# ---------- Q1 recovery per family, for all real motifs and top-N subsets
def recovery(motif_set):
	ivs = {}
	for x in motif_set:
		for sid, s, e, st in inst[x["motif"]]:
			ivs.setdefault((sid, st), []).append((s, e))
	rng = random.Random(1)
	rows = {}
	for sid, ll in loci.items():
		cls = "discarded" if sid in discarded else "clustered"
		L = byid[sid][1]
		for loc in ll:
			n = loc["end"] - loc["start"] + 1
			def cov(off):
				ls = (loc["start"] - 1 + off) % L + 1
				for s, e in ivs.get((sid, loc["strand"]), ()):
					if cmf_lib.circ_overlap(s, e, ls, ls + n - 1, L) >= 0.5 * n:
						return 1
				return 0
			r = rows.setdefault((loc["cm"], cls), [0, 0, 0.0])
			r[0] += 1
			r[1] += cov(0)
			r[2] += sum(cov(rng.randrange(L)) for _ in range(5)) / 5.0
	return rows

ranked = sorted(real, key=lambda x: -x["score"])
subsets = [("all", ranked)] + [("top%d" % n, ranked[:n]) for n in (100, 1000, 5000)
	if n < len(ranked)]
fo = open(os.path.join(A, "recovery_by_family.tsv"), "w")
fo.write("motif_set\tfamily\thammerhead\tset\tloci\trecovered\tpct\tchance_pct"
	"\tcorpus_cov_pct\n")
for sname, sset in subsets:
	cv = coverage(sset)
	rows = recovery(sset)
	out("\n[%s: %d motifs; instances cover %.1f%% of corpus columns]" % (sname,
		len(sset), cv))
	out("%-22s %-10s %7s %9s %6s %7s" % ("family", "set", "loci", "recovered",
		"pct", "chance"))
	fams = sorted({k[0] for k in rows}, key=lambda fm: (fm in cmf_lib.HAMMERHEAD,
		-sum(rows.get((fm, c), [0])[0] for c in ("discarded", "clustered"))))
	for fam in fams:
		for cls in ("discarded", "clustered"):
			r = rows.get((fam, cls))
			if not r:
				continue
			out("%-22s %-10s %7d %9d %5.1f%% %6.1f%%" % (fam, cls, r[0], r[1],
				100.0 * r[1] / r[0], 100.0 * r[2] / r[0]))
			fo.write("%s\t%s\t%d\t%s\t%d\t%d\t%.2f\t%.2f\t%.2f\n" % (sname, fam,
				fam in cmf_lib.HAMMERHEAD, cls, r[0], r[1], 100.0 * r[1] / r[0],
				100.0 * r[2] / r[0], cv))
fo.close()

# ---------- tail precision
fo = open(os.path.join(A, "tail_precision.tsv"), "w")
fo.write("score\tN\tprecision_known_or_mixed\tprecision_known\tbase_rate"
	"\tbase_rate_known\tlift\tprecision_locus\tbase_rate_locus\n")
for sc in ("score", "score_ambi", "score_mirror"):
	rk = sorted(real, key=lambda x: -x[sc])
	pos = lambda x: x["label"] in ("known", "mixed")
	loc = lambda x: x["label"] in ("known", "mixed", "antisense")
	base = sum(pos(x) for x in rk) / len(rk)
	base_k = sum(x["label"] == "known" for x in rk) / len(rk)
	base_l = sum(loc(x) for x in rk) / len(rk)
	out("\ntail precision, %s; n=%d; base rates: known or mixed %.1f%%, known only"
		" %.1f%%, locus-level (incl. antisense) %.1f%%" % (sc, len(rk), 100 * base,
		100 * base_k, 100 * base_l))
	grid = set()
	N = 10
	while N < len(rk):
		grid.add(N)
		N = int(N * 1.25) + 1
	marks = {10, 30, 100, 300, 1000, 3000, 10000}
	grid |= {m for m in marks if m < len(rk)}
	grid.add(len(rk))
	for n in sorted(grid):
		pk = sum(pos(x) for x in rk[:n]) / n
		pkk = sum(x["label"] == "known" for x in rk[:n]) / n
		pl = sum(loc(x) for x in rk[:n]) / n
		fo.write("%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.3f\t%.4f\t%.4f\n" % (sc, n,
			pk, pkk, base, base_k, pk / base if base else 0, pl, base_l))
		if n in marks or n == len(rk):
			out("  top %6d: known or mixed %5.1f%% (lift %.2f); known only %5.1f%%;"
				" locus-level %5.1f%%" % (n, 100 * pk, pk / base if base else 0,
				100 * pkk, 100 * pl))
fo.close()

# ---------- Q2 tables
def examples(x, k=3):
	seen = []
	for sid, s, e, st in inst[x["motif"]]:
		if sid not in seen:
			seen.append(sid)
		if len(seen) == k:
			break
	return ",".join(byid[s][0] for s in seen)

cols = ["motif", "label", "score", "score_ambi", "score_mirror", "breadth",
	"ambi_frac", "ambi_mirror", "mirror_pairfrac", "ambi_dist", "span", "group_pctid", "per_col_score", "pairs_per_col",
	"ali_covar", "null_max", "best_real", "n_instances", "n_cm_overlap",
	"n_cm_antisense", "cm_family", "ss_cons"]
for lab in ("novel", "mixed", "known", "antisense"):
	fo = open(os.path.join(A, "top_%s.tsv" % lab), "w")
	fo.write("\t".join(cols + ["examples"]) + "\n")
	for x in [y for y in ranked if y["label"] == lab][:50]:
		fo.write("\t".join(str(x[c]) for c in cols) + "\t" + examples(x) + "\n")
	fo.close()

fo = open(os.path.join(A, "motif_labels.tsv"), "w")
fo.write("\t".join(cols + ["class"]) + "\n")
for x in sorted(feat, key=lambda x: -x["score"]):
	fo.write("\t".join(str(x[c]) for c in cols) + "\t" + x["class"] + "\n")
fo.close()
out("\nwrote %s" % A)
