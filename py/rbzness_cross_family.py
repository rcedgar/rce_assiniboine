#!/usr/bin/env python3

'''
Cross-family tests of rbzness, from per-cluster feature tables written by
rnafold_cluster_melt_corona_plot.py --features_out (one row per REP
position: x, rbz (0/1), rbz_id, Top_freq, Entropy, Bulge, M, S, MS).

Family of a cluster = name up to the last "_c" (e.g. avsun_c3 -> avsun);
MG711750_cluster -> Deltavirus (the genus is one family for hold-out
testing: its ribozymes are highly conserved at the nt level and it would
otherwise dominate training).

1. Single features: per-cluster AUC of each feature averaged over a centred
   W nt window (W = SINGLE_W), oriented so that AUC > 0.5 means "higher in
   ribozymes". Shows which features carry signal in which families.

2. Null for the in-family fit: the in-family search (all feature subsets x
   windows, best Pearson r with the indicator) is repeated with the
   ribozyme spans moved to random non-overlapping circular positions (same
   lengths), NULL_REPS times. p = (1 + #null >= real)/(1 + NULL_REPS).
   Tells whether in-family fits beat chance given the search size.

3. Leave-one-family-out (LOFO): for each held-out family, choose the
   feature subset and window that maximize the mean per-cluster AUC on the
   other families' clusters (pooled logistic fit on them), then score the
   held-out clusters with that pooled model (no refit). Two feature
   scalings: raw, and z (each smoothed feature z-scored within its
   cluster, which removes cluster-level shifts such as overall diversity).
   Two training sets: "all" = every other family; "noDV" = every other
   family except Deltavirus (Deltavirus never used for training).

4. Null for the LOFO test AUC: the held-out score (fixed model, no refit)
   is evaluated against LOFO_NULL_REPS random placements of the ribozyme
   spans in the held-out cluster. p = (1 + #null AUC >= real)/(1 + reps).
   Needed because smoothed features and contiguous ribozyme blocks make
   chance AUCs far from 0.5 in individual clusters.

Set RBZNESS_SKIP_NULL=1 to skip section 2 (slow).

Usage:
  python3 rbzness_cross_family.py OUT_PREFIX FEATURES.tsv ...
Writes OUT_PREFIX_report.txt, OUT_PREFIX_single.tsv, OUT_PREFIX_null.tsv,
OUT_PREFIX_lofo.tsv.
'''

import sys
import os
import itertools
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rnafold_cluster_melt_corona_plot as cp

FEATURES = ["Top_freq", "Entropy", "Bulge", "M", "S", "MS"]
WINDOWS = [11, 21, 41, 61, 85]
SINGLE_W = 41
NULL_REPS = 50
LOFO_NULL_REPS = 500
SEED = 1

def Family(Name):
	if Name.startswith("MG711750"):
		return "Deltavirus"
	k = Name.rfind("_c")
	return Name[:k] if k > 0 else Name

def ReadFeatures(FN):
	Name = None
	Rows = []
	Header = None
	for Line in open(FN):
		if Line.startswith("#"):
			for x in Line[1:].split():
				if x.startswith("name="):
					Name = x[5:]
			continue
		f = Line.rstrip("\n").split("\t")
		if Header is None:
			Header = f
			continue
		Rows.append(f)
	Col = {h: k for k, h in enumerate(Header)}
	y = np.array([int(r[Col["rbz"]]) for r in Rows])
	RbzId = np.array([int(r[Col["rbz_id"]]) for r in Rows])
	F = {nm: np.array([float(r[Col[nm]]) for r in Rows]) for nm in FEATURES}
	Spans = [list(np.where(RbzId == h)[0]) for h in sorted(set(RbzId)) if h >= 0]
	return {"name": Name, "family": Family(Name), "y": y, "F": F,
	  "spans": Spans, "n": len(y)}

def Smoothed(C, W, Scale):
	Key = (W, Scale)
	Cache = C.setdefault("cache", {})
	if Key not in Cache:
		M = {}
		for nm in FEATURES:
			v = cp.CircMean(C["F"][nm], W)
			if Scale == "z":
				sd = v.std()
				v = (v - v.mean())/(sd if sd > 0 else 1.0)
			M[nm] = v
		Cache[Key] = M
	return Cache[Key]

def BestInFamily(C, y):
	Best = -2.0
	for W in WINDOWS:
		S = Smoothed(C, W, "raw")
		for k in range(1, len(FEATURES) + 1):
			for Sub in itertools.combinations(FEATURES, k):
				X = np.column_stack([S[nm] for nm in Sub])
				Mu = X.mean(axis = 0)
				Sd = X.std(axis = 0)
				Sd[Sd == 0] = 1
				b0, b = cp.FitLogistic((X - Mu)/Sd, y)
				r = 1/(1 + np.exp(-(b0 + ((X - Mu)/Sd) @ b)))
				Best = max(Best, cp.Pearson(r, y))
	return Best

def RandomIndicator(C, Rng):
	n = C["n"]
	Lens = [len(s) for s in C["spans"]]
	for Try in range(1000):
		y = np.zeros(n, dtype = int)
		Ok = True
		for Len in Lens:
			s = Rng.integers(0, n)
			Idx = [(s + i) % n for i in range(Len)]
			if y[Idx].any():
				Ok = False
				break
			y[Idx] = 1
		if Ok:
			return y
	return None

def PooledFit(Train, Sub, W, Scale):
	X = np.vstack([np.column_stack([Smoothed(C, W, Scale)[nm] for nm in Sub])
	  for C in Train])
	y = np.concatenate([C["y"] for C in Train])
	# weight clusters equally: replicate-free weighting via per-row weights
	Mu = X.mean(axis = 0)
	Sd = X.std(axis = 0)
	Sd[Sd == 0] = 1
	b0, b = cp.FitLogistic((X - Mu)/Sd, y)
	return Mu, Sd, b0, b

def Score(C, Model, Sub, W, Scale):
	Mu, Sd, b0, b = Model
	X = np.column_stack([Smoothed(C, W, Scale)[nm] for nm in Sub])
	return 1/(1 + np.exp(-(b0 + ((X - Mu)/Sd) @ b)))

def Main():
	if len(sys.argv) < 3:
		sys.stderr.write(__doc__)
		sys.exit(1)
	Prefix = sys.argv[1]
	Clusters = [ReadFeatures(FN) for FN in sys.argv[2:]]
	Families = sorted(set(C["family"] for C in Clusters))
	Rep = open(Prefix + "_report.txt", "w")
	def P(s = ""):
		Rep.write(s + "\n")
		sys.stderr.write(s + "\n")
	P("Clusters: %d, families: %s" % (len(Clusters), ", ".join(
	  "%s(%d)" % (f, sum(1 for C in Clusters if C["family"] == f))
	  for f in Families)))
	P()

	# 1. Single features
	f = open(Prefix + "_single.tsv", "w")
	f.write("cluster\tfamily\t" + "\t".join(FEATURES) + "\n")
	P("1. Single-feature AUC (feature averaged over %d nt; > 0.5 = higher in "
	  "ribozymes)" % SINGLE_W)
	P("%-16s %-8s " % ("cluster", "family") + " ".join("%8s" % nm for nm in FEATURES))
	for C in Clusters:
		S = Smoothed(C, SINGLE_W, "raw")
		A = [cp.AUC(S[nm], C["y"]) for nm in FEATURES]
		f.write("%s\t%s\t" % (C["name"], C["family"]) +
		  "\t".join("%.3f" % a for a in A) + "\n")
		P("%-16s %-8s " % (C["name"], C["family"]) + " ".join("%8.3f" % a for a in A))
	f.close()
	P()

	# 2. Null for in-family fit
	Rng = np.random.default_rng(SEED)
	SkipNull = os.environ.get("RBZNESS_SKIP_NULL", "") == "1"
	if SkipNull:
		P("2. (skipped, RBZNESS_SKIP_NULL=1)")
		P()
	f = open(Prefix + "_null.tsv", "w")
	f.write("cluster\tfamily\treal_best_r\tnull_mean\tnull_95pct\tnull_max\tp\n")
	P("2. In-family best-fit Pearson r vs %d random placements of the "
	  "ribozyme spans (same search: %d subsets x %d windows)" % (NULL_REPS,
	  2**len(FEATURES) - 1, len(WINDOWS)))
	P("%-16s %-8s %7s %9s %9s %9s %7s" % ("cluster", "family", "real",
	  "null_mean", "null_95", "null_max", "p"))
	for C in ([] if SkipNull else Clusters):
		Real = BestInFamily(C, C["y"])
		Null = []
		for k in range(NULL_REPS):
			yr = RandomIndicator(C, Rng)
			if yr is not None:
				Null.append(BestInFamily(C, yr))
		Null = np.array(Null)
		p = (1 + np.sum(Null >= Real))/(1 + len(Null))
		f.write("%s\t%s\t%.3f\t%.3f\t%.3f\t%.3f\t%.3g\n" % (C["name"],
		  C["family"], Real, Null.mean(), np.percentile(Null, 95), Null.max(), p))
		P("%-16s %-8s %7.3f %9.3f %9.3f %9.3f %7.3g" % (C["name"], C["family"],
		  Real, Null.mean(), np.percentile(Null, 95), Null.max(), p))
	f.close()
	P()

	# 3. Leave-one-family-out
	f = open(Prefix + "_lofo.tsv", "w")
	f.write("training\theld_out_family\tscale\tW\tfeatures\ttrain_mean_auc\t"
	  "cluster\ttest_auc\ttest_pearson\trbz_window_pctiles\tnull_auc_mean\t"
	  "null_auc_95\tp\n")
	NullRng = np.random.default_rng(SEED + 1)
	Summary = {}
	P("3. Leave-one-family-out: model chosen and fitted on the other families, "
	  "applied unchanged to the held-out family")
	for Training, Scale in (("all", "raw"), ("all", "z"), ("noDV", "raw"),
	  ("noDV", "z")):
		P("  training = %s, scaling = %s" % (Training, Scale))
		for Fam in Families:
			Train = [C for C in Clusters if C["family"] != Fam and
			  (Training == "all" or C["family"] != "Deltavirus")]
			if Training == "noDV" and Fam != "Deltavirus" and \
			  all(C["family"] in (Fam, "Deltavirus") for C in Clusters):
				continue
			Test = [C for C in Clusters if C["family"] == Fam]
			Best = None
			for W in WINDOWS:
				for k in range(1, len(FEATURES) + 1):
					for Sub in itertools.combinations(FEATURES, k):
						Model = PooledFit(Train, Sub, W, Scale)
						A = np.mean([cp.AUC(Score(C, Model, Sub, W, Scale),
						  C["y"]) for C in Train])
						if Best is None or A > Best[0]:
							Best = (A, W, Sub, Model)
			A, W, Sub, Model = Best
			for C in Test:
				r = Score(C, Model, Sub, W, Scale)
				TA = cp.AUC(r, C["y"])
				TP = cp.Pearson(r, C["y"])
				Pct = cp.SpanPercentiles(r, C["spans"])
				NullA = []
				for k in range(LOFO_NULL_REPS):
					yr = RandomIndicator(C, NullRng)
					if yr is not None:
						NullA.append(cp.AUC(r, yr))
				NullA = np.array(NullA)
				pv = (1 + np.sum(NullA >= TA))/(1 + len(NullA))
				Summary.setdefault((Training, Scale), []).append(
				  (C["name"], C["family"], TA, pv))
				f.write("%s\t%s\t%s\t%d\t%s\t%.3f\t%s\t%.3f\t%.3f\t%s\t"
				  "%.3f\t%.3f\t%.3g\n" % (
				  Training, Fam, Scale, W, ",".join(Sub), A, C["name"], TA, TP,
				  ",".join("%.1f" % (100*q) for m, q in Pct), NullA.mean(),
				  np.percentile(NullA, 95), pv))
				P("    held out %-8s W=%-3d %-28s train AUC %.3f | %-16s "
				  "test AUC %.3f (null mean %.2f, 95%% %.2f, p %.3f) r %.3f "
				  "rbz pctiles %s" % (Fam, W, ",".join(Sub), A, C["name"], TA,
				  NullA.mean(), np.percentile(NullA, 95), pv, TP,
				  ",".join("%.0f" % (100*q) for m, q in Pct)))
	f.close()
	P()
	P("4. LOFO summary per configuration: median test AUC over clusters, "
	  "clusters with p < 0.05 vs random ribozyme placement, and Fisher's "
	  "combined p over clusters")
	import math
	for (Training, Scale), Rows in Summary.items():
		Med = float(np.median([x[2] for x in Rows]))
		nSig = sum(1 for x in Rows if x[3] < 0.05)
		Chi = -2*sum(math.log(x[3]) for x in Rows)
		# chi-square survival with 2k dof (k = len(Rows)), series form
		k = len(Rows)
		Term = math.exp(-Chi/2)
		Sum = Term
		for i in range(1, k):
			Term *= (Chi/2)/i
			Sum += Term
		P("  training=%-4s scale=%-3s median AUC %.3f, p<0.05 in %d/%d "
		  "clusters, Fisher combined p %.2g" % (Training, Scale, Med, nSig,
		  len(Rows), Sum))
	Rep.close()

if __name__ == "__main__":
	Main()
