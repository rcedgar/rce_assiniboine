#!/usr/bin/env python3

'''
Cluster consensus of the per-base melting measures (Bulge_pct, M, S, MS of
rnafold_melt_corona_plot.py) using an MSA, plus ribozyme positions.

Representative REP: the sequence that minimizes the number of columns
where REP has a gap and a majority (> N/2) of the other sequences has a
letter (ties: fewer columns where REP has a letter and a majority has a
gap, then label order).

Coordinates are REP coordinates, numbered as in the single-sequence plot:
position 1 = REP's consensus north pole (start of its NS pole-cut segment),
x axis centred on position 1. Every other sequence is projected onto REP
through the MSA: REP position -> MSA column -> that sequence's letter in
the column, or if it has a gap there, its letter in the nearest column that
has one (so a base may appear at two REP positions).

Bands (rows): per-REP-position median over sequences of M, S, MS.
Conservation graphs, from the MSA column of each REP position (all N
sequences): Top_freq = count of the most common of A, C, G, T(U) / N (gaps
and ambiguity codes count against it); Entropy = Shannon entropy in bits
of the A, C, G, T(U) counts in the column (gaps and ambiguity codes
ignored), 0 = invariant, 2 = uniform.
Graphs: median (line) and inter-quartile range (shaded) of Bulge_pct, M,
S, MS.

Ribozymes come from the GFF (record coordinates); the MSA label field
rotated=K maps them to the MSA sequence, then to REP as above (REP gap
columns -> nearest REP letter). Consensus ribozyme per strand: median
projected start and median projected end over all ribozymes of that strand.

The projected MSA is drawn as a rectangle at 1 nt = 0.25 pixel and one
sequence = 0.25 pixel, very light grey background, rows sorted by the start
of each sequence's first (leftmost) ribozyme.

rbzness (last graph): a logistic formula in 0..1 fitted to the
consensus ribozyme indicator (1 inside a consensus ribozyme, 0 elsewhere).
Candidate features are the graphed per-REP-position values Top_freq,
Entropy and the medians of Bulge_pct, M, S, MS, each averaged over a
centred circular window of W nt. Every non-empty feature subset and every
W in RBZ_WINDOWS is fitted by L2-regularized logistic regression on
standardized features (Newton's method); the score is the Pearson
correlation of rbzness with the indicator. The chosen model is the one
with fewest features whose correlation is within RBZ_TOL of the best
(ties: higher correlation). Check: leave-one-ribozyme-out, i.e. refit the
chosen subset and W with one ribozyme's positions removed, and report the
held-out ribozyme's mean rbzness and its rank among all windows of the
same length. With only two ribozymes this is an exploratory fit, not a
validated predictor. --rbzness_report writes all fits.

Requires numpy + matplotlib (conda env std).

Usage:
  python3 rnafold_cluster_melt_corona_plot.py
      --msa MSA.afa
      --circle_pp CIRCLE_DIR_FMT     ({T} = temperature)
      --cut_pp CUT_DIR_FMT           ({T} = temperature)
      --polecut POLECUT.fna
      --gff Deltavirus.gff
      --name NAME                    (figure title)
      --out OUT.png
'''

import sys
import os
import argparse
import statistics

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rnafold_melt_corona_plot as mc

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import cm, colors
from matplotlib.patches import Polygon, Patch

DPI = 120
PX_PER_NT = 0.25
PX_PER_SEQ = 0.25
MSA_BG = (0.95, 0.95, 0.95)

def ReadFasta(FN):
	Labels = []
	Seqs = []
	for Line in open(FN):
		Line = Line.strip()
		if len(Line) == 0:
			continue
		if Line[0] == '>':
			Labels.append(Line[1:])
			Seqs.append("")
		else:
			Seqs[-1] += Line
	return Labels, Seqs

def IsLetter(c):
	return c != '-' and c != '.'

def MakeMaps(Row):
	# PosToCol: ungapped 0-based pos -> column
	# NearestPos: column -> ungapped pos of nearest column with a letter
	n = len(Row)
	PosToCol = [c for c in range(n) if IsLetter(Row[c])]
	assert len(PosToCol) > 0
	NearestPos = [None]*n
	ColToPos = [None]*n
	for p, c in enumerate(PosToCol):
		ColToPos[c] = p
	Prev = [None]*n
	Last = None
	for c in range(n):
		if ColToPos[c] is not None:
			Last = c
		Prev[c] = Last
	Next = [None]*n
	Last = None
	for c in range(n - 1, -1, -1):
		if ColToPos[c] is not None:
			Last = c
		Next[c] = Last
	for c in range(n):
		p = Prev[c]
		q = Next[c]
		if p is None:
			b = q
		elif q is None:
			b = p
		else:
			b = p if c - p <= q - c else q
		NearestPos[c] = ColToPos[b]
	return PosToCol, NearestPos

def ChooseRep(Rows):
	N = len(Rows)
	nCols = len(Rows[0])
	LetterCount = [0]*nCols
	for Row in Rows:
		for c in range(nCols):
			if IsLetter(Row[c]):
				LetterCount[c] += 1
	Best = None
	for k, Row in enumerate(Rows):
		GapVsMaj = 0
		LetVsMaj = 0
		for c in range(nCols):
			if IsLetter(Row[c]):
				Others = LetterCount[c] - 1
				if N - 1 - Others > (N - 1)/2:
					LetVsMaj += 1
			else:
				if LetterCount[c] > (N - 1)/2:
					GapVsMaj += 1
		Key = (GapVsMaj, LetVsMaj, k)
		if Best is None or Key < Best:
			Best = Key
	return Best[2], Best[0], Best[1]

def Quantiles(v):
	v = sorted(v)
	n = len(v)
	def Q(f):
		x = f*(n - 1)
		i = int(x)
		j = min(i + 1, n - 1)
		return v[i] + (v[j] - v[i])*(x - i)
	return Q(0.25), Q(0.5), Q(0.75)

def Main():
	AP = argparse.ArgumentParser(description = __doc__,
	  formatter_class = argparse.RawDescriptionHelpFormatter)
	AP.add_argument("--msa", required = True)
	AP.add_argument("--circle_pp", required = True)
	AP.add_argument("--cut_pp", required = True)
	AP.add_argument("--polecut", required = True)
	AP.add_argument("--gff", required = True)
	AP.add_argument("--name", required = True)
	AP.add_argument("--out", required = True)
	AP.add_argument("--rbzness_report", help = "Write all rbzness fits here")
	AP.add_argument("--model_out", help = "Write the fitted rbzness model (JSON)")
	AP.add_argument("--model_in", help = "Apply this frozen rbzness model "
	  "(JSON from --model_out) and plot it; the in-family fit is also shown")
	AP.add_argument("--summary_out", help = "Write one-line TSV summary")
	AP.add_argument("--features_out", help = "Write per-REP-position features "
	  "and ribozyme indicator (TSV) for cross-cluster analysis")
	AP.add_argument("--no_plot", action = "store_true",
	  help = "Stop after writing --features_out / summaries")
	AP.add_argument("--fit_max_window", type = int, default = None,
	  help = "Only consider windows <= this in the in-family fit")
	AP.add_argument("--extra_models", default = None, help = "Comma-separated "
	  "frozen model JSONs, evaluated in the summary only")
	Args = AP.parse_args()

	Labels, Rows = ReadFasta(Args.msa)
	N = len(Rows)
	nCols = len(Rows[0])
	for Row in Rows:
		assert len(Row) == nCols, "MSA rows differ in length"
	Accs = [l.split()[0].split('.')[0] for l in Labels]

	RepIdx, RepGapMaj, RepLetMaj = ChooseRep(Rows)
	Rep = Accs[RepIdx]
	sys.stderr.write("REP=%s gap_vs_majority_letter=%d letter_vs_majority_gap=%d\n"
	  % (Rep, RepGapMaj, RepLetMaj))

	Maps = [MakeMaps(Row) for Row in Rows]
	RepPosToCol, RepNearest = Maps[RepIdx]
	LRep = len(RepPosToCol)

	# Per sequence: rotation origin (NS start in MSA ungapped coords),
	# per-base values in its own rotated coordinates, ribozymes.
	Origin0 = [None]*N
	Vals = [None]*N
	Rbz = [None]*N		# list (x_start, x_end, strand) in REP centred x
	RbzNames = [None]*N
	for k in range(N):
		Acc = Accs[k]
		Segs = mc.ReadPoleCut(Args.polecut, Acc)
		NSStart, NSLen, L, NSSeq = Segs["NS"]
		SNStart, SNLen, L2, SNSeq = Segs["SN"]
		PosToCol, Nearest = Maps[k]
		assert L == len(PosToCol), "%s length mismatch MSA vs polecut" % Acc
		Ungapped = "".join(c for c in Rows[k] if IsLetter(c))
		o = NSStart - 1
		assert mc.Norm(Ungapped[o:] + Ungapped[:o]) == mc.Norm(NSSeq + SNSeq), \
		  "%s polecut does not match MSA" % Acc
		Origin0[k] = o

		Circle = {}
		Cut = {}
		for T in mc.RING_TEMPS:
			FN = os.path.join(Args.circle_pp.format(T = T), Acc + ".txt")
			Seq, Pairs = mc.ReadPairProbs(FN)
			assert mc.Norm(Seq) == mc.Norm(Ungapped), "%s seq mismatch" % FN
			Circle[T] = [((i - o) % L + 1, (j - o) % L + 1, p)
			  for i, j, p in Pairs]
			Cut[T] = []
			for Name, Off, SegSeq in (("NS", 0, NSSeq), ("SN", NSLen, SNSeq)):
				FN = os.path.join(Args.cut_pp.format(T = T),
				  "%s_%s.txt" % (Acc, Name))
				Seq, Pairs = mc.ReadPairProbs(FN)
				assert mc.Norm(Seq) == mc.Norm(SegSeq), "%s mismatch" % FN
				Cut[T] += [(Off + i + 1, Off + j + 1, p) for i, j, p in Pairs]
		Vals[k] = mc.Bands(L, Circle, Cut)

		# Ribozymes: record -> MSA ungapped -> column -> REP pos -> REP x
		K = mc.ReadMSARotation(Args.msa, Acc)
		Raw, RecL = mc.ReadRibozymes(Args.gff, Acc)
		assert RecL == L, "%s GFF length %s != %d" % (Acc, RecL, L)
		# (REP origin not known yet: keep REP ungapped 0-based positions)
		def ToRep0(p):
			return RepNearest[PosToCol[(p - 1 - K) % L]]
		Rbz[k] = [(ToRep0(Start), ToRep0(End), Strand)
		  for Start, End, Strand, Name in Raw]
		RbzNames[k] = [Name for Start, End, Strand, Name in Raw]
		if (k + 1) % 20 == 0:
			sys.stderr.write("%d/%d\n" % (k + 1, N))

	o_rep = Origin0[RepIdx]
	def RepRot(r0):
		return (r0 - o_rep) % LRep + 1
	def RepX(r0):
		return mc.CenteredX(RepRot(r0), LRep)
	Rbz = [[(RepX(a), RepX(b), st) for a, b, st in R] for R in Rbz]

	# Projection: REP rotated pos q -> each sequence's rotated pos
	Order = sorted(range(1, LRep + 1), key = lambda q: mc.CenteredX(q, LRep))
	X = [mc.CenteredX(q, LRep) for q in Order]
	Proj = {Name: [] for Name in mc.GRAPH_NAMES}	# [q index][seq]
	for q in Order:
		r0 = (q - 1 + o_rep) % LRep
		Col = RepPosToCol[r0]
		Per = {Name: [] for Name in mc.GRAPH_NAMES}
		for k in range(N):
			s0 = Maps[k][1][Col]
			L = len(Maps[k][0])
			sq = (s0 - Origin0[k]) % L + 1
			for Name in mc.GRAPH_NAMES:
				Per[Name].append(Vals[k][Name][sq])
		for Name in mc.GRAPH_NAMES:
			Proj[Name].append(Quantiles(Per[Name]))

	# Consensus ribozymes per strand
	# Group projected hits per strand by start position (gap > CONS_GAP
	# starts a new group); keep groups found in >= CONS_MIN_FRAC of seqs.
	Cons = []
	ConsNames = []
	for st in ('+', '-'):
		Hits = sorted((a, b, RbzNames[k][h]) for k in range(N)
		  for h, (a, b, s) in enumerate(Rbz[k]) if s == st)
		Groups = []
		for a, b, nm in Hits:
			if len(Groups) > 0 and a - Groups[-1][-1][0] <= CONS_GAP:
				Groups[-1].append((a, b, nm))
			else:
				Groups.append([(a, b, nm)])
		for G in Groups:
			if len(G) < max(2, CONS_MIN_FRAC*N):
				sys.stderr.write("minor %s ribozyme group: x %d..%d, n=%d "
				  "(below %.0f%% of sequences, not used)\n" % (st, G[0][0],
				  G[-1][0], len(G), 100*CONS_MIN_FRAC))
				continue
			Starts = [g[0] for g in G]
			Ends = [g[1] for g in G]
			cs = int(round(statistics.median(Starts)))
			ce = int(round(statistics.median(Ends)))
			if ce < cs:
				ce = cs + int(round(statistics.median(
				  [(g[1] - g[0]) % LRep for g in G])))
			q1, q2, q3 = Quantiles(Starts)
			Nm = statistics.mode([g[2] for g in G])
			sys.stderr.write("consensus %s ribozyme %s: x %d..%d (REP pos "
			  "%d..%d), n=%d, start IQR %.0f..%.0f, range %d..%d\n" % (st, Nm,
			  cs, ce, (cs % LRep) + 1, (ce % LRep) + 1, len(Starts), q1, q3,
			  min(Starts), max(Starts)))
			Cons.append((cs, ce, st, len(Starts)))
			ConsNames.append(Nm)
	for Name in mc.GRAPH_NAMES:
		Med = [x[1] for x in Proj[Name]]
		Line = "%s REP-median genome_mean=%.3f" % (Name, sum(Med)/len(Med))
		for cs, ce, st, n in Cons:
			Idx = [i for i in range(len(X)) if (X[i] - cs) % LRep <= (ce - cs) % LRep]
			Line += " rbz%s=%.3f" % (st, sum(Med[i] for i in Idx)/len(Idx))
		sys.stderr.write(Line + "\n")

	# Conservation per REP position, from REP's MSA column
	import math
	TopFreq = []
	Entropy = []
	for q in Order:
		Col = RepPosToCol[(q - 1 + o_rep) % LRep]
		Counts = {'A': 0, 'C': 0, 'G': 0, 'T': 0}
		for Row in Rows:
			c = Row[Col].upper()
			if c == 'U':
				c = 'T'
			if c in Counts:
				Counts[c] += 1
		TopFreq.append(max(Counts.values())/N)
		n = sum(Counts.values())
		H = 0.0
		for v in Counts.values():
			if v > 0:
				H -= (v/n)*math.log2(v/n)
		Entropy.append(H)
	for Name, v in (("Top_freq", TopFreq), ("Entropy", Entropy)):
		Line = "%s genome_mean=%.3f" % (Name, sum(v)/len(v))
		for cs, ce, st, n in Cons:
			Idx = [i for i in range(len(X)) if (X[i] - cs) % LRep <= (ce - cs) % LRep]
			Line += " rbz%s=%.3f" % (st, sum(v[i] for i in Idx)/len(Idx))
		sys.stderr.write(Line + "\n")

	# rbzness
	F = {"Top_freq": TopFreq, "Entropy": Entropy}
	for Name in mc.GRAPH_NAMES:
		F[Name] = [x[1] for x in Proj[Name]]
	y = np.zeros(len(X))
	Spans = []
	for cs, ce, st, n in Cons:
		Idx = [i for i in range(len(X)) if (X[i] - cs) % LRep <= (ce - cs) % LRep]
		y[Idx] = 1
		Spans.append(Idx)
	import json
	if Args.features_out is not None:
		f = open(Args.features_out, "w")
		Names = list(F.keys())
		f.write("# name=%s N=%d L_rep=%d rbz=%s\n" % (Args.name, N, LRep,
		  ",".join("%s%s:%d-%d" % (Cons[h][2], ConsNames[h], Cons[h][0],
		  Cons[h][1]) for h in range(len(Cons)))))
		f.write("x\trbz\trbz_id\t" + "\t".join(Names) + "\n")
		RbzId = [-1]*len(X)
		for h, Idx in enumerate(Spans):
			for i in Idx:
				RbzId[i] = h
		for i in range(len(X)):
			f.write("%d\t%d\t%d\t" % (X[i], int(y[i]), RbzId[i]) +
			  "\t".join("%.5g" % F[nm][i] for nm in Names) + "\n")
		f.close()
	assert len(Cons) > 0, "no consensus ribozymes: rbzness not evaluated"
	global RBZ_WINDOWS
	if Args.fit_max_window is not None:
		RBZ_WINDOWS = [w for w in RBZ_WINDOWS if w <= Args.fit_max_window]
	Chosen, BestRho, Checks = OptimizeRbzness(F, y, Spans,
	  Args.rbzness_report)
	RRho, RnF, RW, RSub, Rb0, Rb, Rbzness = Chosen
	Formula = FormulaText(Rb0, Rb, RW)
	FitModel = {"W": RW, "b0": Rb0, "b": {k: float(v) for k, v in Rb.items()},
	  "source": Args.name, "pearson": RRho}
	if Args.model_out is not None:
		json.dump(FitModel, open(Args.model_out, "w"), indent = 1)
	Frozen = None
	if Args.model_in is not None:
		Frozen = json.load(open(Args.model_in))
		FrozenR = ApplyModel(F, Frozen)
		FrozenRho = Pearson(FrozenR, y)
		FrozenAUC = AUC(FrozenR, y)
		FrozenSpans = SpanPercentiles(FrozenR, Spans)
		sys.stderr.write("frozen model from %s: pearson=%.3f AUC=%.3f %s\n" % (
		  Frozen.get("source", "?"), FrozenRho, FrozenAUC, " ".join(
		  "rbz%d(%s%s)=%.2f/pct%.1f" % (h, Cons[h][2], ConsNames[h], m, 100*q)
		  for h, (m, q) in enumerate(FrozenSpans))))
	FitAUC = AUC(Rbzness, y)
	Extra = "."
	if Args.extra_models is not None:
		Parts = []
		for FN in Args.extra_models.split(','):
			Mo = json.load(open(FN))
			r = ApplyModel(F, Mo)
			Parts.append("%s:W%d:r=%.3f:auc=%.3f:pct=%s" % (
			  os.path.basename(FN), int(Mo["W"]), Pearson(r, y), AUC(r, y),
			  "/".join("%.1f" % (100*q) for m, q in SpanPercentiles(r, Spans))))
		Extra = ";".join(Parts)
		sys.stderr.write("extra models: %s\n" % Extra)
	if Args.summary_out is not None:
		f = open(Args.summary_out, "w")
		f.write("name\tN\tL_rep\tn_cons_rbz\tcons_rbz\tfrozen_source\t"
		  "frozen_pearson\tfrozen_auc\tfrozen_rbz_pctiles\tfit_pearson\t"
		  "fit_auc\tfit_W\tfit_features\tloo_pctiles\textra_models\n")
		Desc = ",".join("%s%s:%d-%d:n%d" % (Cons[h][2], ConsNames[h],
		  RepPos(Cons[h][0], LRep), RepPos(Cons[h][1], LRep), Cons[h][3])
		  for h in range(len(Cons)))
		if Frozen is not None:
			FrozenCols = [Frozen.get("source", "?"), "%.3f" % FrozenRho,
			  "%.3f" % FrozenAUC, ",".join("%.1f" % (100*q)
			  for m, q in FrozenSpans)]
		else:
			FrozenCols = [".", ".", ".", "."]
		f.write("\t".join([Args.name, str(N), str(LRep), str(len(Cons)),
		  Desc] + FrozenCols + ["%.3f" % RRho, "%.3f" % FitAUC, str(RW),
		  ",".join(RSub), ",".join("%.1f" % (100*q) for h, m, q in Checks),
		  Extra]) + "\n")
		f.close()
	sys.stderr.write("rbzness: pearson=%.3f (best any model %.3f) W=%d "
	  "features=%s\n%s\n" % (RRho, BestRho, RW, ",".join(RSub), Formula))
	for h, Held, Rank in Checks:
		sys.stderr.write("  leave-out %s ribozyme: mean rbzness %.3f, "
		  "percentile among windows %.1f\n" % (Cons[h][2], Held, 100*Rank))

	if Args.no_plot:
		return

	# ---- Figure ----
	FigW = 19.0
	fig = plt.figure(figsize = (FigW, 18.0))
	gs = fig.add_gridspec(10, 1,
	  height_ratios = [1.3, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 0.45, 0.75],
	  left = 0.095, right = 0.98, top = 0.92, bottom = 0.045, hspace = 0.4)
	XMin = -(LRep//2) - 0.5
	XMax = LRep - LRep//2 - 0.5
	TickPos = [1] + [p for p in range(100, LRep + 1, 100)]
	TickX = [mc.CenteredX(p, LRep) for p in TickPos]
	TickLab = [str(p) for p in TickPos]
	RepLabel = Labels[RepIdx].split()[0]
	fig.suptitle("%s: consensus of per-base melting measures over %d sequences, "
	  "REP = %s coordinates (1 = REP north pole, original position %d)"
	  % (Args.name, N, RepLabel, o_rep + 1), x = 0.095, y = 0.985,
	  ha = "left", fontsize = 13)

	def DrawConsArrows(ax, y0, y1):
		for cs, ce, st, n in Cons:
			x0 = cs - 0.5
			x1 = ce + 0.5
			Head = min(0.3*(x1 - x0), 25.0)
			ym = (y0 + y1)/2
			b0 = y0 + 0.3*(y1 - y0)
			b1 = y0 + 0.7*(y1 - y0)
			if st == '-':
				Pts = [(x1, b0), (x0 + Head, b0), (x0 + Head, y0), (x0, ym),
				  (x0 + Head, y1), (x0 + Head, b1), (x1, b1)]
			else:
				Pts = [(x0, b0), (x1 - Head, b0), (x1 - Head, y0), (x1, ym),
				  (x1 - Head, y1), (x1 - Head, b1), (x0, b1)]
			ax.add_patch(Polygon(Pts, closed = True,
			  fc = mc.RBZ_COLORS[st], ec = "#222222", lw = 0.4, clip_on = False))

	axr = fig.add_subplot(gs[0])
	Img = np.array([[x[1] for x in Proj[n]] for n in mc.BAND_NAMES])
	axr.imshow(Img, aspect = "auto", cmap = mc.CMAP, norm = mc.NORM,
	  interpolation = "nearest", extent = (XMin, XMax, 3, 0))
	DrawConsArrows(axr, -0.05, -0.8)
	axr.set_ylim(3, -0.9)
	axr.set_xlim(XMin, XMax)
	axr.set_yticks([0.5, 1.5, 2.5])
	axr.set_yticklabels(["median " + mc.BAND_LABELS[n] for n in mc.BAND_NAMES],
	  fontsize = 8)
	axr.set_xticks(TickX)
	axr.set_xticklabels(TickLab, fontsize = 8)
	axr.axvline(0, color = "#404040", lw = 0.6, ls = "--")
	for sp in ("top", "right"):
		axr.spines[sp].set_visible(False)
	axr.set_title("Rows: median over sequences. Arrows: consensus ribozymes "
	  "(median projected start..end)", loc = "left", fontsize = 10)
	cax = axr.inset_axes([0.80, 1.18, 0.2, 0.12])
	cb = fig.colorbar(cm.ScalarMappable(norm = mc.NORM, cmap = mc.CMAP),
	  cax = cax, orientation = "horizontal")
	cb.ax.tick_params(labelsize = 7)
	cb.set_label("M, S, MS (0..1)", fontsize = 8)

	CAxs = []
	for k, (Name, v, YMax, YLab) in enumerate((
	  ("Top_freq", TopFreq, 1.0, "Top_freq\n(most common\nletter / N)"),
	  ("Entropy", Entropy, 2.0, "Entropy\n(bits, ACGT)"))):
		ax = fig.add_subplot(gs[1 + k], sharex = axr)
		for cs, ce, st, n in Cons:
			ax.axvspan(cs - 0.5, ce + 0.5, color = mc.RBZ_COLORS[st],
			  alpha = 0.25, lw = 0)
		ax.plot(X, v, color = "#08519c", lw = 0.6, drawstyle = "steps-mid")
		ax.axvline(0, color = "#404040", lw = 0.6, ls = "--")
		ax.set_ylim(0, YMax)
		ax.set_yticks([0, YMax/2, YMax])
		ax.set_ylabel(YLab, fontsize = 8)
		ax.grid(axis = "y", color = "#dddddd", lw = 0.5)
		for sp in ("top", "right"):
			ax.spines[sp].set_visible(False)
		ax.tick_params(labelbottom = False, labelsize = 8)
		CAxs.append(ax)
	CAxs[0].set_title("Nucleotide conservation of the MSA column at each REP "
	  "position (all %d sequences)" % N, loc = "left", fontsize = 10)

	Axs = []
	for k, Name in enumerate(mc.GRAPH_NAMES):
		ax = fig.add_subplot(gs[3 + k], sharex = axr)
		YMax = 100 if Name == "Bulge" else 1
		for cs, ce, st, n in Cons:
			ax.axvspan(cs - 0.5, ce + 0.5, color = mc.RBZ_COLORS[st],
			  alpha = 0.25, lw = 0)
		Lo = [x[0] for x in Proj[Name]]
		Med = [x[1] for x in Proj[Name]]
		Hi = [x[2] for x in Proj[Name]]
		ax.fill_between(X, Lo, Hi, color = "#9ecae1", lw = 0, step = "mid")
		ax.plot(X, Med, color = "#222222", lw = 0.6, drawstyle = "steps-mid")
		ax.axvline(0, color = "#404040", lw = 0.6, ls = "--")
		ax.set_ylim(0, YMax)
		ax.set_yticks([0, YMax/2, YMax])
		ax.set_ylabel(mc.BAND_LABELS[Name], fontsize = 8)
		ax.grid(axis = "y", color = "#dddddd", lw = 0.5)
		for sp in ("top", "right"):
			ax.spines[sp].set_visible(False)
		ax.tick_params(labelbottom = False, labelsize = 8)
		Axs.append(ax)
	Axs[0].set_title("Line: median over sequences; shaded blue: "
	  "inter-quartile range", loc = "left", fontsize = 10)

	ax = fig.add_subplot(gs[7], sharex = axr)
	for cs, ce, st, n in Cons:
		ax.axvspan(cs - 0.5, ce + 0.5, color = mc.RBZ_COLORS[st],
		  alpha = 0.25, lw = 0)
	if Frozen is not None:
		ax.plot(X, Rbzness, color = "#999999", lw = 0.7,
		  label = "in-family fit (r=%.2f)" % RRho)
		ax.plot(X, FrozenR, color = "#a50f15", lw = 0.9,
		  label = "frozen model from %s (r=%.2f)" % (Frozen.get("source", "?"),
		  FrozenRho))
		ax.legend(loc = "upper right", fontsize = 8, frameon = False)
	else:
		ax.plot(X, Rbzness, color = "#a50f15", lw = 0.9)
	ax.axvline(0, color = "#404040", lw = 0.6, ls = "--")
	ax.set_ylim(0, 1)
	ax.set_yticks([0, 0.5, 1])
	ax.set_ylabel("rbzness", fontsize = 9)
	ax.grid(axis = "y", color = "#dddddd", lw = 0.5)
	for sp in ("top", "right"):
		ax.spines[sp].set_visible(False)
	ax.tick_params(labelsize = 8)
	ax.set_title("rbzness: logistic fit to consensus ribozyme positions, "
	  "Pearson r = %.3f with the ribozyme indicator (best of %d feature "
	  "subsets x %d windows: %.3f)" % (RRho, 2**len(F) - 1,
	  len(RBZ_WINDOWS), BestRho), loc = "left", fontsize = 10)
	ax.set_xticks(TickX)
	ax.set_xticklabels(TickLab, fontsize = 8)
	ax.set_xlabel("position (nt, REP coordinates; 1 = REP north pole)")
	Check = "; ".join("left-out %s ribozyme: mean %.2f, %.1f percentile of "
	  "windows" % (Cons[h][2], Held, 100*Rank) for h, Held, Rank in Checks)
	Txt = ("In-family fit: " + Formula + "\nLeave-one-ribozyme-out check: " +
	  Check + ". Few ribozymes: exploratory fit.")
	if Frozen is not None:
		Txt = ("Frozen model (%s): " % Frozen.get("source", "?") + FormulaText(
		  Frozen["b0"], Frozen["b"], int(Frozen["W"])) +
		  "\n  applied here: Pearson r=%.3f, AUC=%.3f; ribozyme window "
		  "percentiles: %s\n" % (FrozenRho, FrozenAUC, ", ".join("%.1f" %
		  (100*q) for m, q in FrozenSpans)) + Txt)
	ax.text(0.0, -0.42, Txt,
	  transform = ax.transAxes, ha = "left", va = "top", fontsize = 9,
	  family = "monospace")
	axr.tick_params(labelbottom = True)

	# Projected MSA rectangle, 1 nt = 0.25 px, 1 seq = 0.25 px
	def FirstStart(k):
		if len(Rbz[k]) == 0:
			return 10**9
		return min(a for a, b, s in Rbz[k])
	SeqOrder = sorted(range(N), key = lambda k: (FirstStart(k), Accs[k]))
	Rect = np.zeros((N, LRep, 3))
	Rect[:, :] = MSA_BG
	RGB = {st: colors.to_rgb(c) for st, c in mc.RBZ_COLORS.items()}
	x0Img = -(LRep//2)
	for Row, k in enumerate(SeqOrder):
		for a, b, st in Rbz[k]:
			if a <= b:
				Rect[Row, a - x0Img:b - x0Img + 1] = RGB[st]
			else:
				Rect[Row, a - x0Img:] = RGB[st]
				Rect[Row, :b - x0Img + 1] = RGB[st]
	FigWpx = FigW*DPI
	FigHpx = fig.get_figheight()*DPI
	Box = gs[9].get_position(fig)
	wFrac = LRep*PX_PER_NT/FigWpx
	hFrac = N*PX_PER_SEQ/FigHpx
	axm = fig.add_axes([Box.x0, Box.y1 - hFrac, wFrac, hFrac])
	axm.imshow(Rect, aspect = "auto", interpolation = "antialiased",
	  extent = (XMin, XMax, N, 0))
	axm.set_xticks([])
	axm.set_yticks([])
	for sp in axm.spines.values():
		sp.set_linewidth(0.4)
		sp.set_color("#888888")
	fig.text(Box.x0 + wFrac + 0.01, Box.y1,
	  "Projected MSA (%d sequences x %d REP positions; 1 nt = %.2f px, "
	  "1 sequence = %.2f px).\n"
	  "Same x range as above, centred on REP position 1. Rows sorted by "
	  "start of first ribozyme.\n"
	  "Magenta: + strand ribozyme. Lime green: - strand ribozyme."
	  % (N, LRep, PX_PER_NT, PX_PER_SEQ),
	  ha = "left", va = "top", fontsize = 9)
	Handles = [Patch(fc = mc.RBZ_COLORS[st], ec = "#222222",
	  label = "%s (%s strand), consensus %d..%d, n=%d" %
	  (ConsNames[h], st, RepPos(cs, LRep), RepPos(ce, LRep), n))
	  for h, (cs, ce, st, n) in enumerate(Cons)]
	fig.legend(handles = Handles, loc = "upper left",
	  bbox_to_anchor = (Box.x0 + wFrac + 0.005, Box.y1 - 0.045),
	  frameon = False, fontsize = 9,
	  handlelength = 3.0,
	  handler_map = {h: HandlerArrow(c[2]) for h, c in zip(Handles, Cons)})

	fig.savefig(Args.out, dpi = DPI)
	sys.stderr.write("-> %s\n" % Args.out)

RBZ_WINDOWS = [1, 11, 21, 41, 61, 85]
CONS_GAP = 60
CONS_MIN_FRAC = 0.25
RBZ_TOL = 0.01
RBZ_L2 = 1e-2
FEATURE_LABELS = {"Top_freq": "TopFreq", "Entropy": "Entropy",
  "Bulge": "Bulge_pct", "M": "M", "S": "S", "MS": "MS"}

def CircMean(v, W):
	# Centred circular running mean over W positions
	v = np.asarray(v, dtype = float)
	if W <= 1:
		return v.copy()
	n = len(v)
	h = W//2
	Ext = np.concatenate([v[-h:], v, v[:W - h - 1]]) if h > 0 else v
	c = np.concatenate([[0.0], np.cumsum(Ext)])
	return (c[W:W + n] - c[0:n])/W

def FitLogistic(Xs, y, L2 = RBZ_L2, Iters = 50):
	# Xs: n x k standardized; returns (b0, b) by Newton's method
	n, k = Xs.shape
	A = np.hstack([np.ones((n, 1)), Xs])
	w = np.zeros(k + 1)
	Reg = L2*n*np.eye(k + 1)
	Reg[0, 0] = 0.0
	for it in range(Iters):
		z = A @ w
		p = 1.0/(1.0 + np.exp(-z))
		g = A.T @ (p - y) + Reg @ w
		H = (A.T*(p*(1 - p))) @ A + Reg + 1e-9*np.eye(k + 1)
		Step = np.linalg.solve(H, g)
		w -= Step
		if np.max(np.abs(Step)) < 1e-8:
			break
	return w[0], w[1:]

def Pearson(a, b):
	a = np.asarray(a, dtype = float)
	b = np.asarray(b, dtype = float)
	if a.std() == 0 or b.std() == 0:
		return 0.0
	return float(np.corrcoef(a, b)[0, 1])

def RawModel(F, Names, y, W, Mask = None):
	# Fit on smoothed features; returns raw-scale (b0, {name: b}), rbzness
	Xr = np.column_stack([CircMean(F[nm], W) for nm in Names])
	Fit = np.ones(len(y), dtype = bool) if Mask is None else Mask
	Mu = Xr[Fit].mean(axis = 0)
	Sd = Xr[Fit].std(axis = 0)
	Sd[Sd == 0] = 1.0
	b0s, bs = FitLogistic((Xr[Fit] - Mu)/Sd, y[Fit])
	b = bs/Sd
	b0 = b0s - float(np.sum(bs*Mu/Sd))
	r = 1.0/(1.0 + np.exp(-(b0 + Xr @ b)))
	return b0, dict(zip(Names, b)), r

def OptimizeRbzness(F, y, Spans, ReportFN = None):
	# F: {name: array over REP positions in plot order}; y: 0/1 array
	# Spans: list of index lists, one per ribozyme
	import itertools
	Names = list(F.keys())
	Fits = []
	for W in RBZ_WINDOWS:
		for k in range(1, len(Names) + 1):
			for Sub in itertools.combinations(Names, k):
				b0, b, r = RawModel(F, list(Sub), y, W)
				Fits.append((Pearson(r, y), len(Sub), W, Sub, b0, b, r))
	Best = max(f[0] for f in Fits)
	Ok = [f for f in Fits if f[0] >= Best - RBZ_TOL]
	Chosen = min(Ok, key = lambda f: (f[1], -f[0]))
	rho, nf, W, Sub, b0, b, r = Chosen

	# Leave-one-ribozyme-out
	Checks = []
	n = len(y)
	for h, Idx in enumerate(Spans):
		Mask = np.ones(n, dtype = bool)
		Mask[Idx] = False
		hb0, hb, hr = RawModel(F, list(Sub), y, W, Mask)
		Len = len(Idx)
		Csum = np.concatenate([[0.0], np.cumsum(np.concatenate([hr, hr[:Len]]))])
		WinMeans = (Csum[Len:Len + n] - Csum[0:n])/Len
		Held = float(hr[Idx].mean())
		Rank = float(np.mean(WinMeans < Held))
		Checks.append((h, Held, Rank))

	if ReportFN is not None:
		f = open(ReportFN, "w")
		f.write("# rbzness fits: pearson\tn_features\twindow\tfeatures\n")
		for x in sorted(Fits, key = lambda f: -f[0]):
			f.write("%.4f\t%d\t%d\t%s\n" % (x[0], x[1], x[2], ",".join(x[3])))
		f.write("# chosen: pearson=%.4f window=%d features=%s\n"
		  % (rho, W, ",".join(Sub)))
		f.write("# b0=%.6g %s\n" % (b0, " ".join("%s=%.6g" % (k, v)
		  for k, v in b.items())))
		for h, Held, Rank in Checks:
			f.write("# leave-out ribozyme %d: mean rbzness %.3f, "
			  "window percentile %.1f\n" % (h, Held, 100*Rank))
		f.close()
	return Chosen, Best, Checks

def ApplyModel(F, Model):
	z = np.full(len(next(iter(F.values()))), float(Model["b0"]))
	for nm, v in Model["b"].items():
		z = z + float(v)*CircMean(F[nm], int(Model["W"]))
	return 1.0/(1.0 + np.exp(-z))

def AUC(r, y):
	# Mann-Whitney AUC of score r for labels y (ties count half)
	r = np.asarray(r, dtype = float)
	y = np.asarray(y) > 0.5
	nPos = int(y.sum())
	nNeg = len(y) - nPos
	if nPos == 0 or nNeg == 0:
		return float("nan")
	Order = np.argsort(r, kind = "mergesort")
	Ranks = np.empty(len(r))
	rs = r[Order]
	i = 0
	while i < len(rs):
		j = i
		while j + 1 < len(rs) and rs[j + 1] == rs[i]:
			j += 1
		Ranks[Order[i:j + 1]] = (i + j)/2.0 + 1
		i = j + 1
	return float((Ranks[y].sum() - nPos*(nPos + 1)/2.0)/(nPos*nNeg))

def SpanPercentiles(r, Spans):
	# Mean score in each span and its percentile among all circular
	# windows of the same length
	r = np.asarray(r, dtype = float)
	n = len(r)
	Out = []
	for Idx in Spans:
		Len = len(Idx)
		C = np.concatenate([[0.0], np.cumsum(np.concatenate([r, r[:Len]]))])
		Win = (C[Len:Len + n] - C[0:n])/Len
		m = float(r[Idx].mean())
		Out.append((m, float(np.mean(Win < m))))
	return Out

def FormulaText(b0, b, W):
	Terms = ["%+.3g" % b0]
	for nm, v in b.items():
		Terms.append("%s %.3g*<%s>" % ("+" if v >= 0 else "-", abs(v),
		  FEATURE_LABELS[nm]))
	return ("rbzness = 1 / (1 + exp(-z)),   z = " + " ".join(Terms) +
	  ",   <f> = mean of f over a centred %d nt window" % W)

def RepPos(x, L):
	# centred x -> REP rotated 1-based position
	return x % L + 1

from matplotlib.legend_handler import HandlerPatch
class HandlerArrow(HandlerPatch):
	# Legend key drawn as a block arrow, right for +, left for -
	def __init__(self, Strand):
		HandlerPatch.__init__(self)
		self.Strand = Strand
	def create_artists(self, legend, orig_handle, xdescent, ydescent,
	  width, height, fontsize, trans):
		w = width
		h = height
		Head = 0.35*w
		Pts = [(0, 0.3*h), (w - Head, 0.3*h), (w - Head, 0), (w, 0.5*h),
		  (w - Head, h), (w - Head, 0.7*h), (0, 0.7*h)]
		if self.Strand == '-':
			Pts = [(w - x, y) for x, y in Pts]
		Pts = [(x - xdescent, y - ydescent) for x, y in Pts]
		return [Polygon(Pts, closed = True, fc = orig_handle.get_facecolor(),
		  ec = orig_handle.get_edgecolor(), lw = 0.6, transform = trans)]

if __name__ == "__main__":
	Main()
