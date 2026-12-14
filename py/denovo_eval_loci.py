#!/usr/bin/env python3
"""Rough sanity check: does the de novo pipeline find the same loci as the CMs?

De novo loci: instances (CMfinder members + above-null corpus hits) of the top
N real motifs by CM-free score, merged where they overlap on the same element
and strand. CM loci: inclusion-threshold hits of data/small-2026-11-06.cm
(rbz.tbl), merged per element and strand, family = best-scoring CM.

Match = overlap >= 50% of the shorter interval.
  CM side:      found (sense), antisense only, missed.
  de novo side: on a CM locus (sense), on a CM locus (antisense only), on an
                element with a CM hit elsewhere, on an element with no CM hit.
Chance: every de novo locus moved to a random offset on its element (3 reps).
Coverage: fraction of all corpus columns inside de novo loci.

Usage: denovo_eval_loci.py CMF_DIR RBZ_TBL OLD_MEMBERS OUT_DIR
Writes OUT_DIR/*.tsv. Plots and summary: denovo_eval_plots.py.
"""
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cmf_lib

CMF, RBZ, OLD, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
NS = [30, 100, 300, 1000, 3000, 10000, 29017]
REPS = 3
SCORE_BINS = [(0, 30), (30, 50), (50, 80), (80, 1e9)]
rng = random.Random(1)

byid, bylabel = cmf_lib.read_index(os.path.join(CMF, "corpus.index.tsv"))
TOTAL = sum(v[1] for v in byid.values())
fam_of = lambda sid: byid[sid][0].split("_")[0]
loci = cmf_lib.collapse_loci(cmf_lib.read_rbz_hits(RBZ, bylabel, byid))
old = set()
f = open(OLD)
f.readline()
for line in f:
	lab = line.split("\t")[1]
	if lab in bylabel:
		old.add(bylabel[lab])
cm_loci = []   # (sid, start, end, strand, cm, score, discarded?)
for sid, ll in loci.items():
	for l in ll:
		cm_loci.append((sid, l["start"], l["end"], l["strand"], l["cm"],
			l["score"], sid not in old))
cm_by = {}
for i, (sid, s, e, st, cm, sc, d) in enumerate(cm_loci):
	cm_by.setdefault(sid, []).append(i)

# rank real motifs by CM-free score
rank = {}
f = open(os.path.join(CMF, "s3_w11", "features.tsv"))
head = f.readline().rstrip("\n").split("\t")
rows = []
for line in f:
	x = dict(zip(head, line.rstrip("\n").split("\t")))
	if x["class"] == "real" and x["searched"] == "1":
		rows.append((-float(x["score"]), x["motif"]))
rows.sort()
for i, (_, m) in enumerate(rows):
	rank[m] = i
NS = [n for n in NS if n < len(rank)] + [len(rank)]
sys.stderr.write("real motifs ranked: %d\n" % len(rank))

# instances, keyed by (sid, strand): [(start, end, best rank)]
iv = {}
f = open(os.path.join(CMF, "m_w11.instances.tsv"))
f.readline()
for line in f:
	m, sid, s, e, st, _ = line.rstrip("\n").split("\t")
	r = rank.get("w11." + m)
	if r is not None:
		iv.setdefault((sid, st), []).append((int(s), int(e), r))
f = open(os.path.join(CMF, "s3_w11", "hits.tsv"))
f.readline()
for line in f:
	m, sid, s, e, st, _ = line.rstrip("\n").split("\t")
	r = rank.get(m)
	if r is not None:
		iv.setdefault((sid, st), []).append((int(s), int(e), r))
for k in iv:
	iv[k].sort()
sys.stderr.write("instances loaded\n")


def denovo_loci(N):
	"""Merged intervals [(sid, strand, start, end)] for motifs ranked < N."""
	out = []
	for (sid, st), lst in iv.items():
		cur = None
		for s, e, r in lst:
			if r >= N:
				continue
			if cur and s <= cur[1]:
				cur[1] = max(cur[1], e)
			else:
				if cur:
					out.append((sid, st, cur[0], cur[1]))
				cur = [s, e]
		if cur:
			out.append((sid, st, cur[0], cur[1]))
	# merging is linear; a locus spanning the origin may appear as two pieces
	return out


def ov_ok(s, e, s2, e2, L):
	n = min(e - s + 1, e2 - s2 + 1)
	return cmf_lib.circ_overlap(s, e, s2, e2, L) >= 0.5 * n


def evaluate(dl):
	"""CM-side status per CM locus, and de novo-side category counts."""
	by = {}
	for sid, st, s, e in dl:
		by.setdefault(sid, []).append((st, s, e))
	cm_status = [0] * len(cm_loci)   # 2 sense, 1 antisense only, 0 missed
	cats = {"sense": 0, "antisense": 0, "cm_element_elsewhere": 0,
		"no_cm_on_element": 0}
	for sid, lst in by.items():
		L = byid[sid][1]
		idx = cm_by.get(sid, [])
		for st, s, e in lst:
			best = None
			for i in idx:
				_, s2, e2, st2, _, _, _ = cm_loci[i]
				if ov_ok(s, e, s2, e2, L):
					if st2 == st:
						best = "sense"
						cm_status[i] = 2
					else:
						if best is None:
							best = "antisense"
						if cm_status[i] == 0:
							cm_status[i] = 1
			if best is None:
				best = "cm_element_elsewhere" if idx else "no_cm_on_element"
			cats[best] += 1
	return cm_status, cats


def rotate(dl):
	out = []
	for sid, st, s, e in dl:
		L = byid[sid][1]
		off = rng.randrange(L)
		s2 = (s - 1 + off) % L + 1
		out.append((sid, st, s2, s2 + (e - s)))
	return out


def coverage(dl):
	marks = {}
	for sid, st, s, e in dl:
		L = byid[sid][1]
		mk = marks.setdefault(sid, bytearray(L))
		for p in range(s, e + 1):
			mk[(p - 1) % L] = 1
	return sum(sum(v) for v in marks.values()) / TOTAL

fams = sorted({c[4] for c in cm_loci}, key=lambda fm: -sum(c[4] == fm for c in cm_loci))
USE = [fm for fm in fams if sum(c[4] == fm for c in cm_loci) >= 20]

f_rec = open(os.path.join(OUT, "recall_by_family.tsv"), "w")
f_rec.write("N\tcoverage_pct\tfamily\thammerhead\tsubset\tloci\tfound_sense\t"
	"recall_pct\tantisense_only_pct\tchance_recall_pct\n")
f_side = open(os.path.join(OUT, "denovo_loci_breakdown.tsv"), "w")
f_side.write("N\tcoverage_pct\tdenovo_loci\tmedian_len\tsense_pct\tantisense_pct"
	"\tcm_element_elsewhere_pct\tno_cm_on_element_pct\tchance_sense_pct"
	"\tchance_antisense_pct\n")
f_sc = open(os.path.join(OUT, "recall_by_cm_score.tsv"), "w")
f_sc.write("N\tfamily\tscore_bin\tloci\trecall_pct\tchance_recall_pct\n")
f_ef = open(os.path.join(OUT, "denovo_loci_by_element_family.tsv"), "w")
f_ef.write("N\telement_family\tdenovo_loci\tsense_pct\tantisense_pct\tno_cm_pct\n")

results = {}
for N in NS:
	dl = denovo_loci(N)
	cov = coverage(dl)
	st, cats = evaluate(dl)
	ch_st = [0.0] * len(cm_loci)
	ch_cats = {k: 0.0 for k in cats}
	for _ in range(REPS):
		s2, c2 = evaluate(rotate(dl))
		for i, v in enumerate(s2):
			ch_st[i] += (v == 2) / REPS
		for k in c2:
			ch_cats[k] += c2[k] / REPS
	results[N] = (dl, cov, st, cats, ch_st, ch_cats)
	nd = len(dl)
	lens = sorted(e - s + 1 for _, _, s, e in dl)
	f_side.write("%d\t%.2f\t%d\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\n" % (N,
		100 * cov, nd, lens[len(lens) // 2] if lens else 0,
		100 * cats["sense"] / nd, 100 * cats["antisense"] / nd,
		100 * cats["cm_element_elsewhere"] / nd, 100 * cats["no_cm_on_element"] / nd,
		100 * ch_cats["sense"] / nd, 100 * ch_cats["antisense"] / nd))
	for fm in USE:
		for sub in ("all", "discarded"):
			ii = [i for i, c in enumerate(cm_loci) if c[4] == fm and
				(sub == "all" or c[6])]
			if not ii:
				continue
			fs = sum(st[i] == 2 for i in ii)
			fa = sum(st[i] == 1 for i in ii)
			ch = sum(ch_st[i] for i in ii)
			f_rec.write("%d\t%.2f\t%s\t%d\t%s\t%d\t%d\t%.2f\t%.2f\t%.2f\n" % (N,
				100 * cov, fm, fm in cmf_lib.HAMMERHEAD, sub, len(ii), fs,
				100 * fs / len(ii), 100 * fa / len(ii), 100 * ch / len(ii)))
		for lo, hi in SCORE_BINS:
			ii = [i for i, c in enumerate(cm_loci) if c[4] == fm and lo <= c[5] < hi]
			if ii:
				f_sc.write("%d\t%s\t%s\t%d\t%.2f\t%.2f\n" % (N, fm,
					("%d-%d" % (lo, hi)) if hi < 1e8 else (">=%d" % lo), len(ii),
					100 * sum(st[i] == 2 for i in ii) / len(ii),
					100 * sum(ch_st[i] for i in ii) / len(ii)))
	# de novo loci by element family
	ef = {}
	by = {}
	for sid, stn, s, e in dl:
		by.setdefault(fam_of(sid), []).append((sid, stn, s, e))
	for efm, lst in sorted(by.items(), key=lambda kv: -len(kv[1])):
		_, c = evaluate(lst)
		n = len(lst)
		f_ef.write("%d\t%s\t%d\t%.2f\t%.2f\t%.2f\n" % (N, efm, n,
			100 * c["sense"] / n, 100 * c["antisense"] / n,
			100 * c["no_cm_on_element"] / n))
	sys.stderr.write("N=%d done: %d de novo loci, coverage %.1f%%\n" % (N, nd, 100 * cov))
for fh in (f_rec, f_side, f_sc, f_ef):
	fh.close()
print("wrote", OUT)
