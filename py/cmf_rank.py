#!/usr/bin/env python3
"""Stage 4 of claude_plans/cmfinder_denovo.md: CM-free motif features and score.

One row per representative motif (real groups, and the shuffled-group null
class). No ribozyme CM or annotation is read.

Reach (from Stage 3 tblouts, real db and shuffled db searched identically):
  null_max   best score of the motif's CM in the shuffled corpus (-T 10 floor)
  hits above null_max, mapped mod L, overlapping same-strand hits merged:
  breadth    distinct elements hit
  n_loci     loci hit
  ambi_frac  fraction of hit elements with hits on both strands (the
             existing project definition, dv_find_ambisense_rbzs.py)
  ambi_dist  median circular distance / L between best + and best - hits
Intrinsic:
  per_col_score  CMfinder Score / Len (--summarize)
  MI, Seq_id     CMfinder --summarize
  ali_pairs, ali_energy, ali_covar   RNAalifold on the motif alignment
  pairs_per_col  ali_pairs / alignment columns
  span           CMfinder mean instance length; compact = 30 <= span <= 120
  group_pctid    mean pairwise identity of the source group

  ambi_mirror  fraction of hit elements whose best + and best - hits sit on
             opposite arms of the element's rod: the + hit pairs into the
             - hit in the circular MFE fold (rotation-invariant; MIRROR_*)
  mirror_pairfrac  median over two-strand elements of that pairing fraction

Score = mean percentile rank of: per_col_score, pairs_per_col, -ali_covar,
log breadth, compact; score_ambi adds ambi_frac, score_mirror adds
ambi_mirror. No weights, nothing tuned.

Usage: cmf_rank.py OUT_DIR [--threads 32]   (OUT_DIR = cmfinder_denovo)
Writes OUT_DIR/s3_w11/features.tsv and hits.tsv (above-threshold hits).
"""
import argparse
import glob
import gzip
import math
import multiprocessing as mp
import os
import re
import statistics
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cmf_lib

RNAALIFOLD = os.path.expanduser("~/.conda/envs/std/bin/RNAalifold")
RNAFOLD = os.path.expanduser("~/.conda/envs/std/bin/RNAfold")
T_FLOOR = 10.0
# Mirror (rod-opposite) test for a + / - hit pair on one element: in the
# element's circular MFE fold, the fraction of the + hit's positions that
# pair into the - hit's interval widened by MIRROR_PAD nt. Rotation-invariant
# by construction (a circular fold is unchanged by rotation and pairing is
# compared position to position), and local, so the drift of the pairing
# constant along a rod with asymmetric loops does not matter. A pair is a
# mirror pair if that fraction >= MIRROR_MIN_FRAC.
MIRROR_PAD = 20
MIRROR_MIN_FRAC = 0.25


def fold_db(args):
	sid, seq = args
	out = subprocess.run([RNAFOLD, "--circ", "--noPS", "--jobs=1"],
		input=">%s\n%s\n" % (sid, seq), capture_output=True,
		text=True).stdout.split("\n")
	db = out[2].split(" ")[0] if len(out) > 2 else ""
	return sid, db


def partners(db):
	"""1-based partner array, 0 = unpaired."""
	pt = [0] * (len(db) + 1)
	stack = []
	for i, ch in enumerate(db, 1):
		if ch == "(":
			stack.append(i)
		elif ch == ")":
			j = stack.pop()
			pt[i] = j
			pt[j] = i
	return pt


def mirror_frac(pt, L, plus, minus):
	"""Fraction of + hit positions paired into the (padded) - hit interval."""
	lo, hi = minus[1] - MIRROR_PAD, minus[2] + MIRROR_PAD
	n = 0
	k = 0
	for p in range(plus[1], plus[2] + 1):
		q = pt[(p - 1) % L + 1]
		n += 1
		if q and any(lo <= q + sh <= hi for sh in (-L, 0, L)):
			k += 1
	return k / n if n else 0.0


def rod_folds(D, sids, threads):
	"""{sid: dot-bracket of circular MFE fold}, cached in s3_w11/rod_folds.tsv."""
	path = os.path.join(D, "s3_w11", "rod_folds.tsv")
	have = {}
	if os.path.exists(path):
		for line in open(path):
			sid, db = line.split()
			have[sid] = db
	todo = [s for s in sids if s not in have]
	if todo:
		seqs = cmf_lib.read_fasta(os.path.join(D, "corpus.single.fa"))
		todo.sort(key=lambda s: -len(seqs[s]))
		o = open(path, "a")
		with mp.Pool(threads) as pool:
			for sid, db in pool.imap_unordered(fold_db,
					[(s, seqs[s]) for s in todo]):
				have[sid] = db
				o.write("%s\t%s\n" % (sid, db))
				o.flush()
		o.close()
	return have


def alifold(path):
	out = subprocess.run([RNAALIFOLD, "--noPS", "-q", path],
		capture_output=True, text=True).stdout.strip().split("\n")
	for line in reversed(out):
		m = re.match(r"^([().,]+)\s+\(\s*(-?[\d.]+)\s*=\s*(-?[\d.]+)\s*\+\s*(-?[\d.]+)\)", line)
		if m:
			ss = m.group(1)
			return path, ss.count("("), len(ss), float(m.group(3)), \
				float(m.group(4)), ss
	return path, 0, 0, 0.0, 0.0, ""


def read_tbl(path, byid, offsets):
	"""{motif: [(sid, lo, hi, strand, score)]}, mod L.

	Reads a cmsearch tblout, or the compact real.tsv.gz written by
	cmfinder_denovo_3_reach.bash (entry motif from to strand score)."""
	out = {}
	compact = path.endswith(".tsv.gz")
	if not os.path.exists(path):
		return out
	fh = gzip.open(path, "rt") if compact else open(path)
	for line in fh:
		if line[0] == "#":
			continue
		f = line.split()
		if compact:
			f = [f[0], "-", f[1], "", "", "", "", f[2], f[3], f[4], "", "",
				"", "", f[5]]
		name = f[0]
		if offsets:
			sid, o = name.split(".o")
			o = int(o)
		else:
			sid, o = name, 0
		L = byid[sid][1]
		a, b = int(f[7]), int(f[8])
		lo, hi = cmf_lib.mod_interval(min(a, b) + o, max(a, b) + o, L)
		out.setdefault(f[2], []).append((sid, lo, hi, f[9], float(f[14])))
	return out


def merge_hits(hits, byid):
	"""Merge overlapping same-strand hits on an element; keep best score."""
	by = {}
	for h in sorted(hits, key=lambda h: -h[4]):
		sid, lo, hi, st, sc = h
		L = byid[sid][1]
		kept = by.setdefault((sid, st), [])
		if any(cmf_lib.circ_overlap(lo, hi, k[1], k[2], L) > 0 for k in kept):
			continue
		kept.append(h)
	return [h for v in by.values() for h in v]


def pct_rank(vals):
	"""Average-rank percentiles in [0, 1]."""
	order = sorted(range(len(vals)), key=lambda i: vals[i])
	r = [0.0] * len(vals)
	i = 0
	while i < len(order):
		j = i
		while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
			j += 1
		avg = (i + j) / 2.0
		for k in range(i, j + 1):
			r[order[k]] = avg / max(1, len(vals) - 1)
		i = j + 1
	return r


def main():
	p = argparse.ArgumentParser()
	p.add_argument("out_dir")
	p.add_argument("--threads", type=int, default=32)
	a = p.parse_args()
	D = a.out_dir
	byid, _ = cmf_lib.read_index(os.path.join(D, "corpus.index.tsv"))

	gpct = {}
	f = open(os.path.join(D, "w11.groups.tsv"))
	f.readline()
	for line in f:
		x = line.split("\t")
		gpct[x[0]] = float(x[8])

	motifs = {}
	for tag in ("w11", "w11_null"):
		f = open(os.path.join(D, "m_%s.motifs.tsv" % tag))
		head = f.readline().rstrip("\n").split("\t")
		rows = {}
		for line in f:
			x = dict(zip(head, line.rstrip("\n").split("\t")))
			rows[x["motif"]] = x
		f = open(os.path.join(D, "m_%s.reps.tsv" % tag))
		f.readline()
		for line in f:
			rep, csize = line.split("\t")[:2]
			x = rows[rep]
			x["tag"] = tag
			x["cluster_size"] = csize
			motifs[tag + "." + rep] = x
	sys.stderr.write("representatives: %d\n" % len(motifs))

	with mp.Pool(a.threads) as pool:
		ali = {r[0]: r for r in pool.imap_unordered(alifold,
			[m["path"] for m in motifs.values()], chunksize=16)}
	sys.stderr.write("RNAalifold done\n")

	real, null = {}, {}
	for wd in glob.glob(os.path.join(D, "s3_w11", "work", "b*")):
		if not os.path.exists(os.path.join(wd, "done")):
			continue
		rp = os.path.join(wd, "real.tsv.gz")
		if not os.path.exists(rp):
			rp = os.path.join(wd, "real.tbl")
		for k, v in read_tbl(rp, byid, True).items():
			real.setdefault(k, []).extend(v)
		for k, v in read_tbl(os.path.join(wd, "null.tbl"), byid, False).items():
			null.setdefault(k, []).extend(v)

	# pass 1: above-null hits per motif; elements with hits on both strands
	above = {}
	nmaxes = {}
	both_elems = set()
	oh = open(os.path.join(D, "s3_w11", "hits.tsv"), "w")
	oh.write("motif\telement\tstart\tend\tstrand\tscore\n")
	for name in motifs:
		nmax = max([h[4] for h in null.get(name, [])] + [T_FLOOR])
		hits = [h for h in merge_hits(real.get(name, []), byid) if h[4] > nmax]
		for h in hits:
			oh.write("%s\t%s\t%d\t%d\t%s\t%.1f\n" % ((name,) + h))
		nmaxes[name] = nmax
		above[name] = hits
		strands = {}
		for h in hits:
			strands.setdefault(h[0], set()).add(h[3])
		both_elems.update(sid for sid, st in strands.items() if len(st) == 2)
	oh.close()

	# circular MFE fold of every element with hits on both strands (cached)
	folds = rod_folds(D, both_elems, a.threads)
	sys.stderr.write("folded %d elements with two-strand hits\n"
		% len(both_elems))

	feats = []
	for name, m in motifs.items():
		searched = name in real or name in null
		nmax = nmaxes[name]
		hits = above[name]
		elems = {}
		for h in hits:
			elems.setdefault(h[0], []).append(h)
		both = 0
		mirror = 0
		dists = []
		kdev = []
		for sid, hl in elems.items():
			pl = [h for h in hl if h[3] == "+"]
			mi = [h for h in hl if h[3] == "-"]
			if pl and mi:
				both += 1
				L = byid[sid][1]
				bp = max(pl, key=lambda h: h[4])
				bm = max(mi, key=lambda h: h[4])
				c1 = (bp[1] + bp[2]) / 2.0
				c2 = (bm[1] + bm[2]) / 2.0
				d = abs(c1 - c2) % L
				dists.append(min(d, L - d) / L)
				pt = partners(folds[sid])
				mf = mirror_frac(pt, L, bp, bm)
				kdev.append(mf)
				if mf >= MIRROR_MIN_FRAC:
					mirror += 1
		_, npairs, ncols, energy, covar, ss = ali[m["path"]]
		try:
			pcs = float(m["Score"]) / float(m["Len"])
			span = float(m["Len"])
		except ValueError:
			pcs, span = 0.0, 0.0
		feats.append({
			"motif": name, "class": "shuffled_group" if m["tag"] == "w11_null"
				else "real", "group": m["group"],
			"searched": int(searched),
			"cluster_size": int(m["cluster_size"]), "n_inst": int(m["n_inst"]),
			"n_elem_group": int(m["n_elem"]),
			"group_pctid": gpct.get(m["group"], float("nan")),
			"per_col_score": pcs, "MI": m["MI"], "Seq_id": m["Seq_id"],
			"span": span, "compact": int(30 <= span <= 120),
			"ali_pairs": npairs, "ali_cols": ncols,
			"pairs_per_col": npairs / ncols if ncols else 0.0,
			"ali_energy": energy, "ali_covar": covar,
			"null_max": nmax,
			"best_real": max([h[4] for h in hits], default=0.0),
			"breadth": len(elems), "n_loci": len(hits),
			"ambi_frac": both / len(elems) if elems else 0.0,
			"ambi_dist": statistics.median(dists) if dists else float("nan"),
			"ambi_mirror": mirror / len(elems) if elems else 0.0,
			"mirror_pairfrac": statistics.median(kdev) if kdev else float("nan"),
			"ss_cons": ss,
		})

	# score; only motifs whose search finished
	F = [x for x in feats if x["searched"]]
	cols = [
		pct_rank([x["per_col_score"] for x in F]),
		pct_rank([x["pairs_per_col"] for x in F]),
		pct_rank([-x["ali_covar"] for x in F]),
		pct_rank([math.log1p(x["breadth"]) for x in F]),
		pct_rank([x["compact"] for x in F]),
	]
	amb = pct_rank([x["ambi_frac"] for x in F])
	mir = pct_rank([x["ambi_mirror"] for x in F])
	for i, x in enumerate(F):
		v = [c[i] for c in cols]
		x["score"] = sum(v) / len(v)
		x["score_ambi"] = (sum(v) + amb[i]) / (len(v) + 1)
		x["score_mirror"] = (sum(v) + mir[i]) / (len(v) + 1)
	for x in feats:
		for k in ("score", "score_ambi", "score_mirror"):
			x.setdefault(k, float("nan"))

	keys = ["motif", "class", "group", "searched", "score", "score_ambi",
		"score_mirror", "breadth", "n_loci", "ambi_frac", "ambi_dist",
		"ambi_mirror", "mirror_pairfrac", "per_col_score",
		"pairs_per_col", "ali_pairs", "ali_cols", "ali_energy", "ali_covar",
		"MI", "Seq_id", "span", "compact", "group_pctid", "null_max",
		"best_real", "cluster_size", "n_inst", "n_elem_group", "ss_cons"]
	o = open(os.path.join(D, "s3_w11", "features.tsv"), "w")
	o.write("\t".join(keys) + "\n")
	for x in sorted(feats, key=lambda x: -x["score"] if x["score"] == x["score"] else 1):
		o.write("\t".join(("%.4g" % x[k]) if isinstance(x[k], float) else str(x[k])
			for k in keys) + "\n")
	o.close()
	sys.stderr.write("searched %d of %d; features written\n" % (len(F), len(feats)))


if __name__ == "__main__":
	main()
