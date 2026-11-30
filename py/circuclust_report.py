#!/usr/bin/env python3
# Usage: circuclust_report.py clusters.fa [top_n]
#
# Summarize circuclust FASTA output. Labels look like:
#   ROD|SRR17778068_21997_circle_21997 centroid1636;
#   ROD|SRR7524631_13362_circle_13362 member479969;rotated=194;strand=+;
#   humancirc_gb260921|hsa-NOLC1_0001 centroid479979;
# Clusters are classified as ROD-only, ROD+control (mixed), control-only.

import sys
import re
import statistics
from collections import defaultdict, Counter

FAMILY_CLASS = {
	"ambivirus_SerratusID90": "VLE",
	"ambivirus_gb260921": "VLE",
	"anellovirus_gb260921": "DECOY",
	"avsunviroid_gb260921": "VLE",
	"circovirus_gb260921": "DECOY",
	"geminivirus_gb260921": "DECOY",
	"genomovirus_gb260921": "DECOY",
	"hepadnavirus_gb260921": "DECOY",
	"humancirc_gb260921": "DECOY",
	"nanovirus_gb260921": "DECOY",
	"obelisk_zheludev": "VLE",
	"papillomavirus_gb260921": "DECOY",
	"plasmidsub7000_gb260921": "DECOY",
	"polyomavirus_gb260921": "DECOY",
	"pospiviroid_gb260921": "VLE",
	"ribozyvirus_gb260921": "VLE",
	"satellite_gb260921": "DECOY",
	"zetavirus_gb260921": "VLE",
}

CATS = ["ROD-only", "ROD+control", "control-only"]

fn = sys.argv[1]
top_n = int(sys.argv[2]) if len(sys.argv) > 2 else 10

rx = re.compile(r"\b(centroid|member)(\d+);")

# cluster -> Counter(family)
clusters = defaultdict(Counter)
centroid_fam = {}
nr_seqs = 0
with open(fn) as f:
	for line in f:
		if line[0] != ">":
			continue
		fam = line[1:].split("|", 1)[0]
		m = rx.search(line)
		if m is None:
			sys.exit("No centroidN/memberN in label: " + line.strip())
		cl = int(m.group(2))
		clusters[cl][fam] += 1
		if m.group(1) == "centroid":
			centroid_fam[cl] = fam
		nr_seqs += 1

def catof(c):
	nrod = c.get("ROD", 0)
	n = sum(c.values())
	if nrod == n:
		return "ROD-only"
	if nrod == 0:
		return "control-only"
	return "ROD+control"

def classof(fam):
	return FAMILY_CLASS.get(fam, "OTHER")

def pct(x, y):
	return "%.1f%%" % (100.0*x/y) if y > 0 else "-"

def size_stats(sizes):
	if not sizes:
		return "-", "-", "-", "-"
	return ("%d" % sum(1 for s in sizes if s == 1),
		"%.2f" % statistics.mean(sizes),
		"%g" % statistics.median(sizes),
		"%d" % max(sizes))

# Per-category stats
cat_sizes = defaultdict(list)
cat_rod = Counter()
cat_ctl = Counter()
mixed_centroid_rod = 0
for cl, c in clusters.items():
	cat = catof(c)
	n = sum(c.values())
	cat_sizes[cat].append(n)
	cat_rod[cat] += c.get("ROD", 0)
	cat_ctl[cat] += n - c.get("ROD", 0)
	if cat == "ROD+control" and centroid_fam.get(cl) == "ROD":
		mixed_centroid_rod += 1

nr_clusters = len(clusters)
print("File      %s" % fn)
print("Seqs      %d" % nr_seqs)
print("Clusters  %d" % nr_clusters)
print()
print("=== Cluster categories ===")
hdr = "%-13s %9s %7s %10s %10s %10s %9s %7s %7s" % (
	"Category", "Clusters", "%clust", "Seqs", "ROD_seqs", "Ctl_seqs",
	"Singletn", "Mean", "Max")
print(hdr)
for cat in CATS:
	sizes = cat_sizes[cat]
	sing, mean, med, mx = size_stats(sizes)
	print("%-13s %9d %7s %10d %10d %10d %9s %7s %7s" % (
		cat, len(sizes), pct(len(sizes), nr_clusters), sum(sizes),
		cat_rod[cat], cat_ctl[cat], sing, mean, mx))
nmix = len(cat_sizes["ROD+control"])
if nmix > 0:
	print("ROD+control clusters with ROD centroid: %d (%s)" % (
		mixed_centroid_rod, pct(mixed_centroid_rod, nmix)))

# Per-family stats. For each control family:
#   seqs, clusters containing family, clusters/seqs in mixed vs control-only,
#   ROD seqs co-clustered with this family, other families co-clustered.
fam_seqs = Counter()
fam_cl = defaultdict(Counter)       # fam -> cat -> nr clusters
fam_cat_seqs = defaultdict(Counter) # fam -> cat -> nr seqs of fam
fam_corod = Counter()               # ROD seqs in mixed clusters with fam
fam_pure = Counter()                # clusters containing only this family
fam_cofam = defaultdict(Counter)    # clusters shared with other control family
for cl, c in clusters.items():
	cat = catof(c)
	ctlfams = [x for x in c if x != "ROD"]
	for fam in ctlfams:
		fam_seqs[fam] += c[fam]
		fam_cl[fam][cat] += 1
		fam_cat_seqs[fam][cat] += c[fam]
		if cat == "ROD+control":
			fam_corod[fam] += c["ROD"]
		if len(c) == 1:
			fam_pure[fam] += 1
		for f2 in ctlfams:
			if f2 != fam:
				fam_cofam[fam][f2] += 1

def fam_row(name, fams):
	seqs = sum(fam_seqs[f] for f in fams)
	ncl = sum(sum(fam_cl[f].values()) for f in fams)
	mcl = sum(fam_cl[f]["ROD+control"] for f in fams)
	ccl = sum(fam_cl[f]["control-only"] for f in fams)
	mseq = sum(fam_cat_seqs[f]["ROD+control"] for f in fams)
	corod = sum(fam_corod[f] for f in fams)
	pure = sum(fam_pure[f] for f in fams)
	return "%-26s %8d %8d %8d %7s %8d %8d %7s %8d %8d" % (
		name, seqs, ncl, mcl, pct(mcl, ncl), ccl, mseq, pct(mseq, seqs),
		corod, pure)

print()
print("=== Control families ===")
print("Clust=clusters containing family; Mix=ROD+control clusters; CtlOnly=control-only clusters")
print("MixSeq=family seqs in Mix clusters; CoROD=ROD seqs in those Mix clusters; Pure=clusters of only this family")
print("(family-level cluster counts can sum to more than total when a cluster holds >1 family)")
print("%-26s %8s %8s %8s %7s %8s %8s %7s %8s %8s" % (
	"Family", "Seqs", "Clust", "Mix", "%Mix", "CtlOnly", "MixSeq", "%MixSq",
	"CoROD", "Pure"))
allfams = sorted(fam_seqs, key=lambda f: (classof(f), f))
for cls in ["VLE", "DECOY", "OTHER"]:
	fams = [f for f in allfams if classof(f) == cls]
	missing = [f for f, k in FAMILY_CLASS.items() if k == cls and f not in fam_seqs]
	if not fams and not missing:
		continue
	print("--- %s ---" % cls)
	for f in fams:
		print(fam_row(f, [f]))
	if missing:
		print("  (absent: %s)" % ", ".join(sorted(missing)))

# Class totals computed on distinct clusters (no double-counting)
print()
print("=== Control class totals (distinct clusters) ===")
print("%-10s %8s %8s %8s %7s %8s %8s" % (
	"Class", "Seqs", "Clust", "Mix", "%Mix", "CtlOnly", "CoROD"))
def class_row(name, pred):
	seqs = 0; ncl = 0; mcl = 0; ccl = 0; corod = 0
	for cl, c in clusters.items():
		k = sum(n for f, n in c.items() if f != "ROD" and pred(f))
		if k == 0:
			continue
		seqs += k
		ncl += 1
		cat = catof(c)
		if cat == "ROD+control":
			mcl += 1
			corod += c["ROD"]
		else:
			ccl += 1
	print("%-10s %8d %8d %8d %7s %8d %8d" % (
		name, seqs, ncl, mcl, pct(mcl, ncl), ccl, corod))
class_row("VLE", lambda f: classof(f) == "VLE")
class_row("DECOY", lambda f: classof(f) == "DECOY")
if any(classof(f) == "OTHER" for f in fam_seqs):
	class_row("OTHER", lambda f: classof(f) == "OTHER")
class_row("ALL", lambda f: True)

# Cross-family co-clustering among controls
pairs = Counter()
for cl, c in clusters.items():
	ctlfams = sorted(x for x in c if x != "ROD")
	for i in range(len(ctlfams)):
		for j in range(i+1, len(ctlfams)):
			pairs[(ctlfams[i], ctlfams[j])] += 1
if pairs:
	print()
	print("=== Control family pairs sharing clusters ===")
	for (a, b), n in pairs.most_common():
		print("%6d  %s + %s" % (n, a, b))

# Largest mixed clusters
mixed = [(sum(c.values()), cl) for cl, c in clusters.items()
	 if catof(c) == "ROD+control"]
mixed.sort(reverse=True)
if mixed:
	print()
	print("=== Top %d largest ROD+control clusters ===" % top_n)
	print("%8s %6s %6s  %-26s  %s" % ("Cluster", "Size", "ROD", "Centroid", "Controls"))
	for n, cl in mixed[:top_n]:
		c = clusters[cl]
		ctl = ", ".join("%s=%d" % (f, k) for f, k in c.most_common() if f != "ROD")
		print("%8d %6d %6d  %-26s  %s" % (cl, n, c["ROD"],
			centroid_fam.get(cl, "?"), ctl))
