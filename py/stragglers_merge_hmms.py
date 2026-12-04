#!/usr/bin/env python3
"""Cluster stragglers by jackhmmer HMM -> straggler hits and merge per cluster.

Edge i-j if query i's final jackhmmer search hits straggler j with
full-sequence E <= --evalue. Clusters are connected components.
For clusters with >1 member, sequences from all members' final jackhmmer
alignments are pooled (deduplicated by name), aligned with hmmalign to the
representative HMM (member with the largest final alignment), and a merged
HMM is built with hmmbuild. Singletons keep their own last-iteration HMM.
"""

import argparse
import glob
import os
import re
import subprocess
import sys


def read_label(fn):
	with open(fn) as f:
		return f.readline()[1:].split()[0]


def last_iter(jdir, i):
	best = None
	for fn in glob.glob("%s/chk/%d-*.hmm" % (jdir, i)):
		m = re.search(r"-(\d+)\.hmm$", fn)
		it = int(m.group(1))
		if os.path.exists("%s/chk/%d-%d.sto" % (jdir, i, it)):
			if best is None or it > best:
				best = it
	return best


def read_sto(fn):
	"""Return list of (name, ungapped_seq) in order."""
	seqs = {}
	order = []
	with open(fn) as f:
		for line in f:
			if line.startswith("#") or line.startswith("//") or not line.strip():
				continue
			fields = line.split()
			if len(fields) != 2:
				continue
			name, s = fields
			if name not in seqs:
				seqs[name] = []
				order.append(name)
			seqs[name].append(s)
	out = []
	for name in order:
		s = "".join(seqs[name])
		s = re.sub(r"[.\-]", "", s).upper()
		out.append((name, s))
	return out


def find(parent, x):
	while parent[x] != x:
		parent[x] = parent[parent[x]]
		x = parent[x]
	return x


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument("--stragglers", required=True)
	ap.add_argument("--jdir", required=True)
	ap.add_argument("--evalue", type=float, default=1e-5)
	ap.add_argument("--outdir", required=True)
	ap.add_argument("--clusters", required=True)
	ap.add_argument("--merged_hmm", required=True)
	args = ap.parse_args()

	qfiles = glob.glob("%s/queries/*.fa" % args.jdir)
	idxs = sorted(int(os.path.basename(f)[:-3]) for f in qfiles)
	label = {i: read_label("%s/queries/%d.fa" % (args.jdir, i)) for i in idxs}
	label2idx = {}
	for i in idxs:
		label2idx.setdefault(label[i], i)

	it = {}
	for i in idxs:
		li = last_iter(args.jdir, i)
		if li is None:
			sys.stderr.write("WARNING no HMM/alignment for query %d %s\n" % (i, label[i]))
		else:
			it[i] = li
	good = [i for i in idxs if i in it]

	parent = {i: i for i in good}
	nedges = 0
	for i in good:
		tbl = "%s/tbl/%d.tbl" % (args.jdir, i)
		if not os.path.exists(tbl):
			continue
		with open(tbl) as f:
			for line in f:
				if line.startswith("#"):
					continue
				fields = line.split()
				target = fields[0]
				evalue = float(fields[4])
				if evalue > args.evalue:
					continue
				j = label2idx.get(target)
				if j is None or j == i or j not in parent:
					continue
				nedges += 1
				ri, rj = find(parent, i), find(parent, j)
				if ri != rj:
					parent[ri] = rj

	comps = {}
	for i in good:
		comps.setdefault(find(parent, i), []).append(i)

	alisize = {}
	for i in good:
		alisize[i] = len(read_sto("%s/chk/%d-%d.sto" % (args.jdir, i, it[i])))

	clusters = sorted(comps.values(), key=lambda c: (-len(c), min(c)))
	os.makedirs(args.outdir, exist_ok=True)
	ftsv = open(args.clusters, "w")
	ftsv.write("query_index\tquery_label\tcluster\tcluster_size\trep\tali_nseqs\tmerged_nseqs\n")
	fhmm = open(args.merged_hmm, "w")
	nmerged = 0
	for k, members in enumerate(clusters, 1):
		members.sort()
		rep = max(members, key=lambda i: (alisize[i], -i))
		rep_hmm = "%s/chk/%d-%d.hmm" % (args.jdir, rep, it[rep])
		if len(members) == 1:
			with open(rep_hmm) as f:
				fhmm.write(f.read())
			merged_n = alisize[rep]
		else:
			nmerged += 1
			name = "cl%d_%s" % (k, label[rep])
			pooled = {}
			for i in [rep] + [m for m in members if m != rep]:
				for n, s in read_sto("%s/chk/%d-%d.sto" % (args.jdir, i, it[i])):
					if n not in pooled and s:
						pooled[n] = s
			fa = "%s/cl%d.fa" % (args.outdir, k)
			with open(fa, "w") as f:
				for n, s in pooled.items():
					f.write(">%s\n%s\n" % (n, s))
			sto = "%s/cl%d.sto" % (args.outdir, k)
			hmm = "%s/cl%d.hmm" % (args.outdir, k)
			subprocess.run(["hmmalign", "-o", sto, rep_hmm, fa], check=True)
			subprocess.run(["hmmbuild", "-n", name, "-o", os.devnull, hmm, sto], check=True)
			with open(hmm) as f:
				fhmm.write(f.read())
			merged_n = len(pooled)
		for i in members:
			ftsv.write("%d\t%s\tcl%d\t%d\t%s\t%d\t%d\n" % (
				i, label[i], k, len(members), label[rep], alisize[i], merged_n))
	ftsv.close()
	fhmm.close()
	sys.stderr.write("%d queries with HMMs, %d edges, %d clusters (%d merged, %d singletons)\n" % (
		len(good), nedges, len(clusters), nmerged, len(clusters) - nmerged))


if __name__ == "__main__":
	main()
