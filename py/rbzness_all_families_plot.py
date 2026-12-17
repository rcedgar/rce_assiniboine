#!/usr/bin/env python3

'''
One figure with the held-out rbzness graph of every cluster, grouped by
family. For each family the model is chosen and fitted on the other
families (Deltavirus never used for training, features z-scored within each
cluster), exactly as in rbzness_cross_family.py section 3 (noDV, z), then
applied unchanged to the held-out family's clusters.

Usage:
  python3 rbzness_all_families_plot.py OUT.png FEATURES.tsv ...
'''

import sys
import os
import itertools
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rnafold_cluster_melt_corona_plot as cp
import rbzness_cross_family as cf

RBZ_COLORS = {"+": "magenta", "-": "limegreen"}
SCALE = "z"
FAMILY_ORDER = ["Deltavirus", "avsun", "dez", "obelisk", "ambi"]

def ReadExtra(FN):
	X = []
	Hdr = {}
	Header = None
	for Line in open(FN):
		if Line.startswith("#"):
			for x in Line[1:].split():
				if "=" in x:
					k, v = x.split("=", 1)
					Hdr[k] = v
			continue
		if Header is None:
			Header = Line
			continue
		X.append(int(Line.split("\t", 1)[0]))
	Strands = []
	Names = []
	for s in Hdr.get("rbz", "").split(","):
		if s:
			Strands.append(s[0])
			Names.append(s[1:].split(":")[0])
	return np.array(X), Hdr, Strands, Names

def BestModel(Train):
	Best = None
	for W in cf.WINDOWS:
		for k in range(1, len(cf.FEATURES) + 1):
			for Sub in itertools.combinations(cf.FEATURES, k):
				Model = cf.PooledFit(Train, Sub, W, SCALE)
				A = np.mean([cp.AUC(cf.Score(C, Model, Sub, W, SCALE), C["y"])
				  for C in Train])
				if Best is None or A > Best[0]:
					Best = (A, W, Sub, Model)
	return Best

def NullP(C, r, TA, Rng, Reps = cf.LOFO_NULL_REPS):
	NullA = []
	for k in range(Reps):
		yr = cf.RandomIndicator(C, Rng)
		if yr is not None:
			NullA.append(cp.AUC(r, yr))
	NullA = np.array(NullA)
	return (1 + np.sum(NullA >= TA))/(1 + len(NullA))

def Main():
	if len(sys.argv) < 3:
		sys.stderr.write(__doc__)
		sys.exit(1)
	Out = sys.argv[1]
	Clusters = []
	for FN in sys.argv[2:]:
		C = cf.ReadFeatures(FN)
		C["x"], C["hdr"], C["strands"], C["rbz_names"] = ReadExtra(FN)
		Clusters.append(C)
	Fams = [f for f in FAMILY_ORDER if any(C["family"] == f for C in Clusters)]
	Fams += sorted(set(C["family"] for C in Clusters) - set(Fams))
	Rng = np.random.default_rng(cf.SEED + 1)

	Panels = []
	for Fam in Fams:
		Train = [C for C in Clusters if C["family"] not in (Fam, "Deltavirus")]
		TrainFams = sorted(set(C["family"] for C in Train))
		A, W, Sub, Model = BestModel(Train)
		Mu, Sd, b0, b = Model
		Test = sorted([C for C in Clusters if C["family"] == Fam],
		  key = lambda C: C["name"])
		for C in Test:
			r = cf.Score(C, Model, Sub, W, SCALE)
			TA = cp.AUC(r, C["y"])
			pv = NullP(C, r, TA, Rng)
			Panels.append((C, Fam, TrainFams, W, Sub, b, r, TA, pv))
			sys.stderr.write("%s held out, AUC %.3f p %.3g\n" %
			  (C["name"], TA, pv))

	n = len(Panels)
	NCol = 2
	NRow = (n + NCol - 1)//NCol
	Fig, Axes = plt.subplots(NRow, NCol, figsize = (18, 3.0*NRow + 1.2),
	  squeeze = False)
	for k, (C, Fam, TrainFams, W, Sub, b, r, TA, pv) in enumerate(Panels):
		Ax = Axes[k//NCol][k % NCol]
		x = C["x"]
		for h, Idx in enumerate(C["spans"]):
			st = C["strands"][h] if h < len(C["strands"]) else "+"
			xs = np.sort(x[Idx])
			# a span may wrap around the circle: draw contiguous runs
			Breaks = np.where(np.diff(xs) > 1)[0]
			Starts = np.concatenate(([0], Breaks + 1))
			Ends = np.concatenate((Breaks, [len(xs) - 1]))
			for s, e in zip(Starts, Ends):
				Ax.axvspan(xs[s] - 0.5, xs[e] + 0.5, color = RBZ_COLORS[st],
				  alpha = 0.35, lw = 0)
		Ax.plot(x, r, color = "black", lw = 0.8)
		Ax.set_xlim(x.min(), x.max())
		Ax.set_ylim(0, max(1e-3, r.max())*1.08)
		Ax.set_ylabel("rbzness")
		Ax.tick_params(labelsize = 8)
		Terms = "%.2f " % b0 + " ".join("%+.2f<%s>" % (c, nm) for c, nm in zip(b, Sub))
		RbzTxt = ", ".join(sorted(set(C["rbz_names"])))
		if Fam == "Deltavirus":
			Hold = "held out: Deltavirus"
		else:
			Hold = "held out: %s family" % Fam
		Title = ("%s  [%s; N=%s, L=%s nt; %s]   test AUC %.2f, p=%.2g\n"
		  "%s; trained on %s (Deltavirus never in training)\n"
		  "model: z-scored features, W=%d nt, z = %s" % (C["name"], Fam, C["hdr"].get("N", "?"),
		  C["hdr"].get("L_rep", "?"), RbzTxt, TA, pv, Hold,
		  " + ".join(TrainFams), W, Terms))
		Ax.set_title(Title, fontsize = 8.5, loc = "left")
	for k in range(n, NRow*NCol):
		Axes[k//NCol][k % NCol].axis("off")
	for Ax in Axes[-1]:
		Ax.set_xlabel("position in REP, centred on north pole (nt)",
		  fontsize = 9)
	Fig.suptitle("Held-out rbzness, leave-one-family-out: for each family, "
	  "feature subset + window chosen and logistic model fitted on the other "
	  "families' clusters only,\nthen applied unchanged to the held-out "
	  "family. Features smoothed over W nt and z-scored within each cluster; "
	  "coefficients on standardized features. p = vs %d random placements "
	  "of the ribozyme blocks." % cf.LOFO_NULL_REPS, fontsize = 10.5)
	Fig.legend(handles = [Patch(color = RBZ_COLORS["+"], alpha = 0.35,
	  label = "+ ribozyme (consensus)"), Patch(color = RBZ_COLORS["-"],
	  alpha = 0.35, label = "- ribozyme (consensus)")], loc = "upper center",
	  fontsize = 9, ncol = 2, bbox_to_anchor = (0.5, 0.962))
	Fig.tight_layout(rect = (0, 0, 1, 0.945))
	Fig.savefig(Out, dpi = 110)

if __name__ == "__main__":
	Main()
