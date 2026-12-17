#!/usr/bin/env python3

'''
Per-sequence held-out rbzness for every member of every cluster.

The rbzness of a cluster is the leave-one-family-out model (noDV, z; same
as rbzness_all_families_plot.py) evaluated on the cluster consensus, one
value per REP position. Each member gets the value of the REP position its
own base is aligned to (base -> MSA column -> nearest REP letter -> REP
position), so every base has a value.

Output TSV, no header: label, sequence (ungapped MSA row, i.e. the
rotated/oriented circle the analysis used), rbzness as two hex digits per
base = round(100*rbzness) (100% = "64").

Usage:
  python3 rbzness_seqs_and_graphs.py OUT.tsv CLUSTER_SPEC ...
CLUSTER_SPEC = NAME,MSA.afa,POLECUT.fna,FEATURES.tsv[,LABELS.tsv]
LABELS.tsv (short label <tab> original label) is used to restore original
labels; without it the MSA label is written.
'''

import sys
import os
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rnafold_cluster_melt_corona_plot as cp
import rnafold_melt_corona_plot as mc
import rbzness_cross_family as cf
import rbzness_all_families_plot as af

def Main():
	if len(sys.argv) < 3:
		sys.stderr.write(__doc__)
		sys.exit(1)
	Out = sys.argv[1]
	Specs = []
	Clusters = []
	for Arg in sys.argv[2:]:
		f = Arg.split(",")
		Name, MSA, PoleCut, Feat = f[:4]
		LabFN = f[4] if len(f) > 4 else None
		C = cf.ReadFeatures(Feat)
		C["x"] = af.ReadExtra(Feat)[0]
		assert C["name"] == Name, "%s != %s" % (C["name"], Name)
		Clusters.append(C)
		Specs.append((Name, MSA, PoleCut, LabFN))

	# Held-out rbzness per cluster (by REP centred x)
	R = {}
	for Fam in sorted(set(C["family"] for C in Clusters)):
		Train = [C for C in Clusters if C["family"] not in (Fam, "Deltavirus")]
		A, W, Sub, Model = af.BestModel(Train)
		for C in Clusters:
			if C["family"] == Fam:
				r = cf.Score(C, Model, Sub, W, af.SCALE)
				R[C["name"]] = dict(zip(C["x"].tolist(), r.tolist()))
				sys.stderr.write("%s: W=%d %s AUC %.3f\n" % (C["name"], W,
				  ",".join(Sub), cp.AUC(r, C["y"])))

	fo = open(Out, "w")
	nTot = 0
	for Name, MSA, PoleCut, LabFN in Specs:
		Orig = {}
		if LabFN is not None:
			for Line in open(LabFN):
				a, b = Line.rstrip("\n").split("\t", 1)
				Orig[a] = b
		Labels, Rows = cp.ReadFasta(MSA)
		Accs = [l.split()[0].split('.')[0] for l in Labels]
		RepIdx = cp.ChooseRep(Rows)[0]
		Maps = [cp.MakeMaps(Row) for Row in Rows]
		RepPosToCol, RepNearest = Maps[RepIdx]
		LRep = len(RepPosToCol)
		o_rep = mc.ReadPoleCut(PoleCut, Accs[RepIdx])["NS"][0] - 1
		Rx = R[Name]
		assert len(Rx) == LRep, "%s: %d values, L_rep %d" % (Name, len(Rx), LRep)
		for k in range(len(Rows)):
			PosToCol = Maps[k][0]
			Seq = "".join(c for c in Rows[k] if cp.IsLetter(c)).upper()
			Hex = []
			for p in range(len(Seq)):
				r0 = RepNearest[PosToCol[p]]
				x = mc.CenteredX((r0 - o_rep) % LRep + 1, LRep)
				v = int(round(100*Rx[x]))
				Hex.append("%02X" % min(100, max(0, v)))
			Lab = Orig.get(Labels[k].split()[0], Labels[k])
			fo.write("%s\t%s\t%s\n" % (Lab, Seq, "".join(Hex)))
			nTot += 1
		sys.stderr.write("%s: %d sequences\n" % (Name, len(Rows)))
	fo.close()
	sys.stderr.write("%d sequences -> %s\n" % (nTot, Out))

if __name__ == "__main__":
	Main()
