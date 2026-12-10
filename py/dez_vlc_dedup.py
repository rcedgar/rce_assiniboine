#!/usr/bin/env python3
# Merge the per-ribozyme-pair FASTA files in dez/virioid-like_circles/ into a
# single FASTA with duplicates removed. Duplicates are sequences that are
# identical as circles: same sequence up to rotation and/or reverse complement.
#
# Inputs (in Dir):
#   circles3.tsv   one row per contig: Rbz+/Rbz- calls (the source of truth
#                  for the per-pair filenames, e.g. DVR4+hhr_all_270322.fa)
#   *.fa           excluding *.id90.fa (those are per-file circuclust centroids)
#
# Outputs:
#   deduped.fa           one representative per distinct circle, fev-style
#                        defline: label<TAB>name=value...
#   deduped_members.tsv  rep_label, member_label, rbz_pair (one row per input)
#
# Representative = member with highest assembly coverage (cov_ in label), then
# label. Its sequence is written unrotated so circles3.tsv coordinates still
# apply.

import sys
import glob
import os
import re
import collections

Dir = sys.argv[1]
OutFa = sys.argv[2]
OutTsv = sys.argv[3]

# CM name -> (short family code, description)
Fam = {
	"hhr_all_270322": "HH",   # hammerhead, type III
	"Hammerhead_II":  "HH",   # hammerhead, type II (RF02276)
	"new_hhr7":       "HH",   # double hammerhead (pskn_hhr)
	"hairpin-meta":   "HP",   # hairpin ribozyme, metatranscriptome model
	"twister-P1":     "TW",   # twister type P1 (RF03160)
	"new_vs5":        "VS",   # assumed Varkud-satellite-like
	"DVR4":           "DV",   # assumed deltavirus (HDV-like) ribozyme
	}

def ReadFasta(FileName):
	Seqs = {}
	Label = None
	Parts = []
	for Line in open(FileName):
		Line = Line.strip()
		if Line.startswith(">"):
			if Label is not None:
				Seqs[Label] = "".join(Parts)
			Label = Line[1:]
			Parts = []
		elif Line:
			Parts.append(Line.upper())
	if Label is not None:
		Seqs[Label] = "".join(Parts)
	return Seqs

Comp = str.maketrans("ACGTUN", "TGCAAN")

def MinRotation(s):
	d = s + s
	n = len(s)
	return min(d[i:i+n] for i in range(n))

def CanonCircle(s):
	s = s.replace("U", "T")
	rc = s.translate(Comp)[::-1]
	return min(MinRotation(s), MinRotation(rc))

def GetCov(Label):
	M = re.search(r"_cov_([0-9.]+)", Label)
	return float(M.group(1)) if M else 0.0

# circles3.tsv: Contig Length Rbz+ Start+ End+ Evalue+ Rbz- Start- End- Evalue-
Info = {}
f = open(Dir + "/circles3.tsv")
Hdr = f.readline()
for Line in f:
	t = Line.rstrip("\n").split("\t")
	Info[t[0]] = t
f.close()

Seqs = {}
for FileName in sorted(glob.glob(Dir + "/*.fa")):
	Base = os.path.basename(FileName)
	if ".id90." in Base or Base == os.path.basename(OutFa):
		continue
	for Label, Seq in ReadFasta(FileName).items():
		assert Label not in Seqs, "dup label " + Label
		assert Label in Info, "not in circles3.tsv " + Label
		Seqs[Label] = Seq

Groups = collections.defaultdict(list)
for Label, Seq in Seqs.items():
	Groups[CanonCircle(Seq)].append(Label)

def RbzPair(Label):
	t = Info[Label]
	return "+".join(sorted(set([t[2], t[6]])))

def FamPair(Label):
	t = Info[Label]
	return "+".join(sorted([Fam[t[2]], Fam[t[6]]]))

Reps = []
for Canon, Labels in Groups.items():
	Labels.sort(key=lambda L: (-GetCov(L), L))
	Reps.append((Labels[0], Labels))

# Sort output by family pair, then length descending
Reps.sort(key=lambda x: (FamPair(x[0]), -len(Seqs[x[0]]), x[0]))

fa = open(OutFa, "w")
ft = open(OutTsv, "w")
ft.write("rep\tmember\trbz_pair\n")
PairCounts = collections.Counter()
for Rep, Labels in Reps:
	t = Info[Rep]
	Pairs = sorted(set(RbzPair(L) for L in Labels))
	Fields = [
		("fam", FamPair(Rep)),
		("rbz_pair", RbzPair(Rep)),
		("rbz_plus", "%s:%s-%s" % (t[2], t[3], t[4])),
		("rbz_minus", "%s:%s-%s" % (t[6], t[7], t[8])),
		("len", str(len(Seqs[Rep]))),
		("ndup", str(len(Labels))),
		]
	if len(Pairs) > 1:
		Fields.append(("rbz_pair_conflict", ",".join(Pairs)))
	fa.write(">" + Rep + "".join("\t%s=%s" % nv for nv in Fields) + "\n")
	Seq = Seqs[Rep]
	for i in range(0, len(Seq), 80):
		fa.write(Seq[i:i+80] + "\n")
	for L in Labels:
		ft.write("%s\t%s\t%s\n" % (Rep, L, RbzPair(L)))
	PairCounts[FamPair(Rep)] += 1
fa.close()
ft.close()

sys.stderr.write("%d input seqs, %d distinct circles\n" % (len(Seqs), len(Reps)))
for Pair, n in PairCounts.most_common():
	sys.stderr.write("  %-8s %6d\n" % (Pair, n))
