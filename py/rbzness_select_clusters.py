#!/usr/bin/python3

'''
Pick the largest clusters from a circuclust -rotated FASTA (labels end in
"centroidK;" or "memberK;rotated=...;strand=...;pctid=...;"; if a label has
several tags, the last one is used) and write one
FASTA per cluster, rotated to its centroid.

At most MAX members per cluster: the centroid plus an evenly spaced subset
of the members in file order (deterministic). Clusters with fewer than MIN
members are ignored. Sequences longer than MAXLEN are dropped.

Usage:
  python3 rbzness_select_clusters.py ROTATED.fna PREFIX OUTDIR MIN MAX TOPK MAXLEN

Writes OUTDIR/PREFIX_cK.fna and prints "PREFIX_cK<TAB>path<TAB>n" per cluster.
'''

import sys
import os
import re

def ReadFasta(FN):
	Recs = []
	for Line in open(FN):
		Line = Line.rstrip('\n')
		if Line.startswith('>'):
			Recs.append([Line[1:], []])
		elif len(Recs) > 0:
			Recs[-1][1].append(Line.strip())
	return [(l, "".join(s)) for l, s in Recs]

def Main():
	if len(sys.argv) != 8:
		sys.stderr.write(__doc__)
		sys.exit(1)
	FN, Prefix, OutDir = sys.argv[1:4]
	Min, Max, TopK, MaxLen = [int(x) for x in sys.argv[4:8]]
	Clusters = {}
	for Label, Seq in ReadFasta(FN):
		# Last tag: input labels may carry tags from an earlier clustering
		Tags = re.findall(r'(centroid|member)(\d+);', Label)
		assert len(Tags) > 0, "No centroid/member tag: %s" % Label
		m = Tags[-1]
		if len(Seq) > MaxLen:
			continue
		K = int(m[1])
		C = Clusters.setdefault(K, {"centroid": None, "members": []})
		if m[0] == "centroid":
			C["centroid"] = (Label, Seq)
		else:
			C["members"].append((Label, Seq))
	Sized = []
	for K, C in Clusters.items():
		if C["centroid"] is None:
			continue
		n = 1 + len(C["members"])
		if n >= Min:
			Sized.append((n, K))
	Sized.sort(key = lambda x: (-x[0], x[1]))
	os.makedirs(OutDir, exist_ok = True)
	for n, K in Sized[:TopK]:
		C = Clusters[K]
		Mem = C["members"]
		if 1 + len(Mem) > Max:
			Step = len(Mem)/(Max - 1)
			Mem = [Mem[int(i*Step)] for i in range(Max - 1)]
		Name = "%s_c%d" % (Prefix, K)
		Path = os.path.join(OutDir, Name + ".fna")
		f = open(Path, "w")
		for Label, Seq in [C["centroid"]] + Mem:
			f.write(">%s\n%s\n" % (Label, Seq))
		f.close()
		print("%s\t%s\t%d\t%d" % (Name, Path, 1 + len(Mem), n))

if __name__ == "__main__":
	Main()
