#!/usr/bin/env python3
"""Stage 1 of claude_plans/cmfinder_denovo.md: region-level star groups.

Input: blastn HSPs of the single-copy corpus (query) against the doubled corpus
(subject), self hits removed, length >= 40, pident >= 55. Columns:
qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen

Coordinates are 1-based inclusive on the circle. An interval is (start, end)
with 1 <= start <= L and end < start + L, so end > L means it wraps the origin.

Method
  1. Subject coordinates are mapped mod L, which collapses the duplicate hit
     that the doubling creates. Exact duplicates are removed.
  2. Element-pair identity = pident of the highest-bitscore HSP between the
     two elements, over HSPs of any length. Used only for diversity and for
     reporting group identity. Missing pair = below search, so most distant.
  3. Region HSPs are those with aligned length --min_len..--max_len. Both ends
     of each region HSP give an interval on its element.
  4. Region nodes, per element: intervals in order of decreasing length; an
     interval joins the seed it overlaps best if reciprocal overlap (overlap /
     longer length) >= --node_overlap, else it becomes a new seed. Seeds do not
     chain, so a node cannot grow around the circle.
  5. Star group of node N on element A: every region HSP whose A-side interval
     overlaps N's seed by >= --star_overlap of the shorter length. The other
     end is a member; one member per element, best bitscore. The center itself
     (N's seed interval on A, + strand) is member 0. Member strand is relative
     to the center.
  6. Groups with < --min_elements distinct elements are dropped. Duplicates are
     removed greedily, largest first, at Jaccard > --max_jaccard over member
     node ids.
  7. Cap at --max_members, farthest-first from the center on element-pair
     identity (as pick_members in msa_diverse_clusters.py, without the
     redundancy cutoff).

No ribozyme CM or annotation is used.

Outputs (PREFIX.): members.tsv, groups.tsv, nodes.tsv, log on stderr.
Needs numpy and pandas (conda env std).
"""

import argparse
import multiprocessing as mp
import sys
import time

import numpy as np
import pandas as pd

T0 = time.time()


def log(msg):
	sys.stderr.write("[%6.0fs] %s\n" % (time.time() - T0, msg))
	sys.stderr.flush()


def parse_args():
	p = argparse.ArgumentParser(description=__doc__,
		formatter_class=argparse.RawDescriptionHelpFormatter)
	p.add_argument("--hsps", required=True)
	p.add_argument("--index", required=True, help="id, label, length")
	p.add_argument("--prefix", required=True)
	p.add_argument("--min_len", type=int, default=40)
	p.add_argument("--max_len", type=int, default=300)
	p.add_argument("--min_pctid", type=float, default=55.0)
	p.add_argument("--node_overlap", type=float, default=0.5)
	p.add_argument("--star_overlap", type=float, default=0.5)
	p.add_argument("--min_elements", type=int, default=5)
	p.add_argument("--max_members", type=int, default=40)
	p.add_argument("--max_jaccard", type=float, default=0.8)
	p.add_argument("--threads", type=int, default=64)
	return p.parse_args()


def circ_overlap(s1, e1, s2, e2, L):
	"""Overlap length of circular intervals; vectorised over (s2, e2)."""
	best = np.zeros(np.broadcast(s1, s2).shape, dtype=np.int64)
	for sh in (-L, 0, L):
		ov = np.minimum(e1, e2 + sh) - np.maximum(s1, s2 + sh) + 1
		best = np.maximum(best, ov)
	return best


# ---------- globals shared with forked workers ----------
G = {}


def nodes_for_seq(args):
	"""For one element: primary node per interval, and star-node lists."""
	seq, rows = args
	L = int(G["L"][seq])
	starts = G["iv_start"][rows]
	ends = G["iv_end"][rows]
	lens = ends - starts + 1
	order = np.argsort(-lens, kind="stable")
	seed_s, seed_e, seed_l = [], [], []
	primary = np.empty(len(rows), dtype=np.int64)
	for k in order:
		s, e, n = starts[k], ends[k], lens[k]
		if seed_s:
			ss = np.asarray(seed_s)
			se = np.asarray(seed_e)
			sl = np.asarray(seed_l)
			ov = circ_overlap(s, e, ss, se, L)
			recip = ov / np.maximum(n, sl)
			j = int(np.argmax(recip))
			if recip[j] >= G["node_overlap"]:
				primary[k] = j
				continue
		primary[k] = len(seed_s)
		seed_s.append(s)
		seed_e.append(e)
		seed_l.append(n)
	ss = np.asarray(seed_s)
	se = np.asarray(seed_e)
	sl = np.asarray(seed_l)
	# star membership: overlap >= star_overlap of the shorter
	star_rows, star_nodes = [], []
	for k in range(len(rows)):
		ov = circ_overlap(starts[k], ends[k], ss, se, L)
		frac = ov / np.minimum(lens[k], sl)
		hit = np.nonzero(frac >= G["star_overlap"])[0]
		star_rows.append(np.full(len(hit), k, dtype=np.int64))
		star_nodes.append(hit)
	return (seq, rows, primary, ss, se,
		np.concatenate(star_rows), np.concatenate(star_nodes))


def farthest_first(args):
	"""Cap one group: (gid, ordered member list, nearest identities)."""
	gid, elems = args
	pair = G["pair"]
	n = len(elems)
	center = elems[0]
	cap = G["max_members"]
	nearest = np.array([pair.get((min(center, x), max(center, x)), 0.0)
		for x in elems])
	nearest[0] = 101.0
	picked = [0]
	near_at_pick = [0.0]
	while len(picked) < min(cap, n):
		k = int(np.argmin(nearest))
		picked.append(k)
		near_at_pick.append(float(nearest[k]))
		nearest[k] = 101.0
		xk = elems[k]
		for j in range(n):
			if nearest[j] > 100.0:
				continue
			x = elems[j]
			v = pair.get((min(xk, x), max(xk, x)), 0.0)
			if v > nearest[j]:
				nearest[j] = v
	# identity summary over picked members
	sel = [elems[i] for i in picked]
	tot, nobs, npairs = 0.0, 0, 0
	for a in range(len(sel)):
		for b in range(a + 1, len(sel)):
			npairs += 1
			v = pair.get((min(sel[a], sel[b]), max(sel[a], sel[b])))
			if v is not None:
				tot += v
				nobs += 1
	return gid, picked, near_at_pick, (tot / nobs if nobs else 0.0), \
		(nobs / npairs if npairs else 0.0)


def main():
	a = parse_args()

	idx = pd.read_csv(a.index, sep="\t")
	ids = idx["id"].str.slice(1).astype(np.int64).to_numpy()
	assert (ids == np.arange(len(ids))).all()
	L = idx["length"].to_numpy(dtype=np.int64)
	labels = idx["label"].tolist()
	G["L"] = L

	cols = ["q", "s", "pid", "alen", "qs", "qe", "ss", "se", "ev", "bits",
		"qlen", "slen"]
	h = pd.read_csv(a.hsps, sep="\t", names=cols, header=None,
		usecols=["q", "s", "pid", "alen", "qs", "qe", "ss", "se", "bits"])
	h["q"] = h["q"].str.slice(1).astype(np.int64)
	h["s"] = h["s"].str.slice(1).astype(np.int64)
	h = h[(h["pid"] >= a.min_pctid) & (h["q"] != h["s"])]
	log("HSPs read: %d" % len(h))

	# subject: strand, then mod L
	Ls = L[h["s"].to_numpy()]
	ss = h["ss"].to_numpy()
	se = h["se"].to_numpy()
	plus = ss <= se
	lo = np.minimum(ss, se)
	hi = np.maximum(ss, se)
	shift = ((lo - 1) // Ls) * Ls
	lo = lo - shift
	hi = hi - shift
	h["slo"] = lo
	h["shi"] = hi
	h["strand"] = np.where(plus, 1, -1)
	h = h.drop(columns=["ss", "se"])
	h = h.drop_duplicates(subset=["q", "s", "qs", "qe", "slo", "shi", "strand"])
	h = h.reset_index(drop=True)
	log("HSPs after mod-L dedup: %d" % len(h))

	# element-pair identity: pident of best-bitscore HSP, any length
	a_ = np.minimum(h["q"].to_numpy(), h["s"].to_numpy())
	b_ = np.maximum(h["q"].to_numpy(), h["s"].to_numpy())
	pp = pd.DataFrame({"a": a_, "b": b_, "bits": h["bits"], "pid": h["pid"]})
	pp = pp.sort_values("bits", ascending=False).drop_duplicates(["a", "b"])
	G["pair"] = dict(zip(zip(pp["a"].tolist(), pp["b"].tolist()),
		pp["pid"].tolist()))
	log("element pairs with an HSP: %d" % len(G["pair"]))
	del pp, a_, b_

	# region HSPs
	r = h[(h["alen"] >= a.min_len) & (h["alen"] <= a.max_len)].reset_index(drop=True)
	del h
	nr = len(r)
	log("region HSPs (%d..%d nt): %d" % (a.min_len, a.max_len, nr))

	# intervals: row 2e = query side of HSP e, row 2e+1 = subject side
	iv_seq = np.empty(2 * nr, dtype=np.int64)
	iv_start = np.empty(2 * nr, dtype=np.int64)
	iv_end = np.empty(2 * nr, dtype=np.int64)
	iv_seq[0::2] = r["q"].to_numpy()
	iv_seq[1::2] = r["s"].to_numpy()
	iv_start[0::2] = r["qs"].to_numpy()
	iv_end[0::2] = r["qe"].to_numpy()
	iv_start[1::2] = r["slo"].to_numpy()
	iv_end[1::2] = r["shi"].to_numpy()
	G["iv_start"] = iv_start
	G["iv_end"] = iv_end
	G["node_overlap"] = a.node_overlap
	G["star_overlap"] = a.star_overlap

	order = np.argsort(iv_seq, kind="stable")
	bounds = np.flatnonzero(np.diff(iv_seq[order])) + 1
	chunks = np.split(order, bounds)
	tasks = [(int(iv_seq[c[0]]), c) for c in chunks]
	tasks.sort(key=lambda t: -len(t[1]))
	log("elements with region intervals: %d" % len(tasks))

	primary = np.empty(2 * nr, dtype=np.int64)
	node_seq, node_s, node_e = [], [], []
	star_iv, star_node = [], []
	with mp.Pool(a.threads) as pool:
		for seq, rows, prim, ss_, se_, srows, snodes in pool.imap_unordered(
				nodes_for_seq, tasks, chunksize=4):
			base = len(node_seq)
			primary[rows] = prim + base
			node_seq.extend([seq] * len(ss_))
			node_s.extend(ss_.tolist())
			node_e.extend(se_.tolist())
			star_iv.append(rows[srows])
			star_node.append(snodes + base)
	node_seq = np.asarray(node_seq)
	node_s = np.asarray(node_s)
	node_e = np.asarray(node_e)
	star_iv = np.concatenate(star_iv)
	star_node = np.concatenate(star_node)
	nn = len(node_seq)
	log("region nodes: %d; star memberships: %d" % (nn, len(star_iv)))

	pd.DataFrame({"node": np.arange(nn), "element": node_seq,
		"start": node_s, "end": node_e}).to_csv(a.prefix + ".nodes.tsv",
		sep="\t", index=False)

	# star groups: for membership (interval iv in node N), the member is the
	# other end of HSP iv//2.
	other = star_iv ^ 1
	e = star_iv // 2
	st = pd.DataFrame({
		"node": star_node,
		"elem": iv_seq[other],
		"start": iv_start[other],
		"end": iv_end[other],
		"strand": r["strand"].to_numpy()[e],
		"pid": r["pid"].to_numpy()[e],
		"bits": r["bits"].to_numpy()[e],
		"mnode": primary[other],
	})
	del other, e, star_iv
	st = st[st["elem"] != node_seq[st["node"].to_numpy()]]
	st = st.sort_values(["node", "bits"], ascending=[True, False])
	st = st.drop_duplicates(["node", "elem"])
	cnt = st.groupby("node").size()
	keep = cnt.index[cnt >= a.min_elements - 1]
	st = st[st["node"].isin(keep)]
	log("star groups with >= %d elements: %d" % (a.min_elements, len(keep)))

	# dedup by Jaccard over member node ids (center node included)
	groups = {}
	for nd, sub in st.groupby("node", sort=False):
		groups[nd] = sub
	order_g = sorted(groups, key=lambda nd: (-len(groups[nd]), nd))
	postings = {}
	kept = []
	for nd in order_g:
		mset = set(groups[nd]["mnode"].tolist())
		mset.add(nd)
		n = len(mset)
		inter = {}
		for m in mset:
			for g in postings.get(m, ()):
				inter[g] = inter.get(g, 0) + 1
		dup = False
		for g, c in inter.items():
			if c / (n + kept[g][1] - c) > a.max_jaccard:
				dup = True
				break
		if dup:
			continue
		gi = len(kept)
		kept.append((nd, n))
		for m in mset:
			postings.setdefault(m, []).append(gi)
	log("groups after Jaccard <= %.2f dedup: %d" % (a.max_jaccard, len(kept)))

	# farthest-first cap
	G["max_members"] = a.max_members
	tasks = []
	for gi, (nd, _) in enumerate(kept):
		sub = groups[nd]
		elems = [int(node_seq[nd])] + sub["elem"].tolist()
		tasks.append((gi, elems))
	results = [None] * len(kept)
	with mp.Pool(a.threads) as pool:
		for res in pool.imap_unordered(farthest_first, tasks, chunksize=16):
			results[res[0]] = res
	log("farthest-first cap done")

	fm = open(a.prefix + ".members.tsv", "w")
	fm.write("group\trank\telement\tlabel\tlength\tstart\tend\tstrand"
		"\tpctid_center\tnearest_pctid\n")
	fg = open(a.prefix + ".groups.tsv", "w")
	fg.write("group\tcenter_node\tcenter_element\tcenter_label\tcenter_start"
		"\tcenter_end\tcandidates\tmembers\tmean_pairwise_pctid_obs"
		"\tfrac_pairs_with_hsp\tmean_region_len\n")
	for gi, (nd, _) in enumerate(kept):
		_, picked, near, mean_id, frac = results[gi]
		sub = groups[nd]
		c = int(node_seq[nd])
		rows = [(c, int(node_s[nd]), int(node_e[nd]), 1, 100.0)]
		for el, s_, e_, sd, pid in zip(sub["elem"].tolist(),
				sub["start"].tolist(), sub["end"].tolist(),
				sub["strand"].tolist(), sub["pid"].tolist()):
			rows.append((el, s_, e_, sd, pid))
		name = "g%06d" % gi
		tlen = 0
		for rank, (k, nearest) in enumerate(zip(picked, near)):
			el, s_, e_, sd, pid = rows[k]
			tlen += e_ - s_ + 1
			fm.write("%s\t%d\t%d\t%s\t%d\t%d\t%d\t%s\t%.1f\t%.1f\n" % (
				name, rank, el, labels[el], L[el], s_, e_,
				"+" if sd > 0 else "-", pid, nearest))
		fg.write("%s\t%d\t%d\t%s\t%d\t%d\t%d\t%d\t%.1f\t%.3f\t%.0f\n" % (
			name, nd, c, labels[c], node_s[nd], node_e[nd], len(rows),
			len(picked), mean_id, frac, tlen / len(picked)))
	fm.close()
	fg.close()
	log("wrote %d groups" % len(kept))


if __name__ == "__main__":
	main()
