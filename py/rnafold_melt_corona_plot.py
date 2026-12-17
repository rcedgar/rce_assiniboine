#!/usr/bin/env python3

'''
"Jupiter plot with melt corona", following the method of the foldviewR
notebook (/mnt/c/misc/foldviewR/notebooks/foldviewR.Rmd, chunks
jupiter-melting and hemispheres).

Two panels:
  Left:  the circle. Arcs = base pairs of the circular fold at --arc_temp,
         coloured by pair probability. Corona = 11 rings, the circular fold
         at 0 C (innermost) .. 100 C (outermost); a base is coloured by the
         probability of its pair at that temperature, grey if unpaired.
  Right: the two pole-cut segments (NS, SN) each folded linearly. Arcs =
         segment pairs at --arc_temp, corona = segment melting. The dashed
         line joins the two cuts (the consensus poles).

Bases are placed clockwise from the top. Position 1 is the start of the NS
segment, i.e. the consensus north pole cut (as foldviewR numbers from the
terminal hairpin); the original sequence coordinate of position 1 is in
the caption.

Inputs are pair files (first line sequence, then TSV i, j, prob, X, Y,
positions 0-based). Use rnafold_mfe_pairprobs.py output (foldviewR method:
MFE pairs at each temperature with their ensemble probability); the
older rnafold_pairprobs.py output (reciprocal best partner, P >= 0.5) has
the same format.

Requires numpy + matplotlib (conda env std).

Usage:
  python3 rnafold_melt_corona_plot.py --acc ACC
      --circle_pp CIRCLE_DIR_FMT    e.g. big_rnafold/MG711750_cluster_pairprobs_T{T}
      --cut_pp CUT_DIR_FMT          e.g. big_rnafold/MG711750_polecut_pairprobs_T{T}
      --polecut POLECUT.fna         from rnafold_msa_consensus_equator_pole.py --polecut
      --out OUT.png
      [--arc_temp 40]
      [--gff Deltavirus.gff --msa MSA.afa]

With --gff and --msa, ribozymes (GFF type "ribozyme") are drawn as block
arrows between the circle and the corona, pointing in the direction of
their strand (+ clockwise, - anticlockwise). GFF coordinates are in the
deposited GenBank record; the MSA label field rotated=K (0 if absent) gives
the rotation used for the folded sequence, MSA_seq = record[K:] + record[:K].

Below the circles: three horizontal rows (same data for both panels),
per base, scale 0..1, same palette as the probabilities, x axis in the
circle coordinates centred on position 1 (north pole). Below the rows,
line graphs: Bulge_pct (percent of bases unpaired in the circle MFE at
0 C, centred 5 nt window), then the same three values. p_T(b) = probability of the pair of
base b at temperature T (0 if unpaired in the MFE structure at T). Low temperatures are weighted most:
w_T = (100 - T) / sum, T = 0, 10 .. 100.
  M  melt first (rod state), circle folds:
       M(b) = sum_T w_T (1 - p_T(b)) for bases paired at T=0;
       bases unpaired at T=0 take the mean of M at the nearest paired
       base on each side (circular).
  S  stabilize first (unwound state, pole-cut halves folded apart):
       S(b) = sum_T w_T p_T(b)
  MS melt first AND stabilize first = sqrt(M * S) (geometric mean:
       0 if either is 0, 1 only if both are 1).
'''

import sys
import os
import argparse
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib import cm, colors

RING_TEMPS = list(range(0, 101, 10))
# Ribozyme arrows: body and head radii, between circle (1.0) and corona
ARROW_BODY = (1.035, 1.065)
ARROW_HEAD = (1.018, 1.082)
RBZ_COLORS = {"+": "magenta", "-": "limegreen"}
BAND_NAMES = ["M", "S", "MS"]
GRAPH_NAMES = ["Bulge", "M", "S", "MS"]
BULGE_WINDOW = 5
BAND_LABELS = {
  "Bulge": "Bulge_pct\n(unpaired at 0 C,\n%d nt window)" % BULGE_WINDOW,
  "M": "M  melt first\n(rod state)",
  "S": "S  stabilize first\n(unwound, pole cuts)",
  "MS": "MS  melt first AND\nstabilize first"}
RING_INNER = [1.10 + 0.052*k for k in range(len(RING_TEMPS))]
RING_OUTER = [r + 0.045 for r in RING_INNER]
OUTSIDE = max(RING_OUTER)
CMAP = plt.get_cmap("plasma")
NORM = colors.Normalize(vmin = 0, vmax = 1)
UNPAIRED = "#e5e5e5"	# grey90
GREY40 = "#666666"

def Norm(s):
	return s.upper().replace('U', 'T')

def ReadPairProbs(FN):
	assert os.path.exists(FN), "Missing %s" % FN
	f = open(FN)
	Seq = f.readline().strip()
	Pairs = []
	for Line in f:
		Line = Line.strip()
		if len(Line) == 0:
			continue
		Fields = Line.split('\t')
		assert len(Fields) == 5, "Bad line %s: %s" % (FN, Line)
		i = int(Fields[0])
		j = int(Fields[1])
		Prob = float(Fields[2])
		assert 0 <= i < len(Seq) and 0 <= j < len(Seq)
		assert Seq[i].upper() == Fields[3].upper()
		assert Seq[j].upper() == Fields[4].upper()
		Pairs.append((i, j, Prob))
	return Seq, Pairs

def ReadPoleCut(FN, Acc):
	# Returns {"NS": (start1, len, L, seq), "SN": ...}
	Segs = {}
	Label = None
	Seq = ""
	def Flush():
		if Label is None:
			return
		Fields = Label.split(';')
		if Fields[0] != Acc:
			return
		d = {}
		for x in Fields[1:]:
			if '=' in x:
				k, v = x.split('=', 1)
				d[k] = v
		Segs[d["seg"]] = (int(d["start"]), int(d["len"]), int(d["L"]), Seq)
	for Line in open(FN):
		Line = Line.strip()
		if Line.startswith('>'):
			Flush()
			Label = Line[1:]
			Seq = ""
		else:
			Seq += Line
	Flush()
	assert "NS" in Segs and "SN" in Segs, "%s not found in %s" % (Acc, FN)
	return Segs

def Angle(Pos, L):
	# Pos is 1-based rotated position, clockwise from the top
	return math.pi/2 - 2*math.pi*(Pos - 0.5)/L

def ArcPoints(i, j, L, NPoints = 40):
	# Arc of the circle orthogonal to the unit circle through the two bases
	a = Angle(i, L)
	b = Angle(j, L)
	Half = (a - b)/2
	Mid = (a + b)/2
	if abs(math.cos(Half)) < 1e-9:
		return [(math.cos(a), math.sin(a)), (math.cos(b), math.sin(b))]
	cx = math.cos(Mid)/math.cos(Half)
	cy = math.sin(Mid)/math.cos(Half)
	R = abs(math.tan(Half))
	From = math.atan2(math.sin(a) - cy, math.cos(a) - cx)
	To = math.atan2(math.sin(b) - cy, math.cos(b) - cx)
	Turn = (To - From + math.pi) % (2*math.pi) - math.pi
	Pts = []
	for k in range(NPoints):
		t = From + Turn*k/(NPoints - 1)
		Pts.append((cx + R*math.cos(t), cy + R*math.sin(t)))
	return Pts

def Ticks(L):
	# Like R pretty(c(1, L), 8)
	Raw = L/8.0
	Mag = 10**math.floor(math.log10(Raw))
	Step = Mag
	for m in (1, 2, 5, 10):
		if m*Mag >= Raw:
			Step = m*Mag
			break
	T = [1] + [k for k in range(Step, L, Step)]
	return [t for t in T if t < L - 10]

def ReadMSARotation(FN, Acc):
	for Line in open(FN):
		if not Line.startswith('>'):
			continue
		Label = Line[1:].strip()
		if Label.split()[0].split('.')[0] != Acc:
			continue
		for x in Label.split(';'):
			x = x.strip()
			if x.startswith("rotated="):
				return int(x[len("rotated="):])
		return 0
	assert False, "%s not found in %s" % (Acc, FN)

def ReadRibozymes(FN, Acc):
	# Returns list (start1, end1, strand, name, L_record) in record coords
	Rbzs = []
	RecL = None
	for Line in open(FN):
		if Line.startswith('#'):
			continue
		Fields = Line.rstrip('\n').split('\t')
		if len(Fields) < 9 or Fields[0].split('.')[0] != Acc:
			continue
		if Fields[2] == "region":
			RecL = int(Fields[4])
		if Fields[2] != "ribozyme":
			continue
		Attrs = {}
		for x in Fields[8].split(';'):
			if '=' in x:
				k, v = x.split('=', 1)
				Attrs[k] = v
		Name = Attrs.get("Name", "ribozyme")
		Rbzs.append((int(Fields[3]), int(Fields[4]), Fields[6], Name))
	return Rbzs, RecL

def ArrowPolygon(First, Last, Strand, L):
	# First..Last: 1-based rotated positions, Last may be < First (wrap)
	# Arrow covers the bases (half a base each side), head at the 3' end
	Len = (Last - First) % L + 1
	HeadLen = min(0.3*Len, 25.0)
	a0 = First - 0.5
	a1 = a0 + Len
	if Strand == '-':
		a0, a1 = a1, a0
	Dir = 1 if a1 > a0 else -1
	h = a1 - Dir*HeadLen
	def P(Pos, R):
		a = Angle(Pos, L)
		return (R*math.cos(a), R*math.sin(a))
	n = max(int(abs(h - a0)), 2)
	Inner = [P(a0 + (h - a0)*k/n, ARROW_BODY[0]) for k in range(n + 1)]
	Outer = [P(a0 + (h - a0)*k/n, ARROW_BODY[1]) for k in range(n + 1)]
	Tip = P(a1, (ARROW_BODY[0] + ARROW_BODY[1])/2)
	return Inner + [P(h, ARROW_HEAD[0]), Tip, P(h, ARROW_HEAD[1])] + Outer[::-1]

def DrawRibozymes(ax, L, Rbzs):
	from matplotlib.patches import Polygon
	for First, Last, Strand, Name in Rbzs:
		ax.add_patch(Polygon(ArrowPolygon(First, Last, Strand, L),
		  closed = True, fc = RBZ_COLORS.get(Strand, "black"),
		  ec = "#222222", lw = 0.4, zorder = 5))

def PairProbVec(Pairs, L):
	# Pairs 1-based; returns list index 1..L of pair prob (0 = unpaired)
	v = [0.0]*(L + 1)
	for i, j, p in Pairs:
		v[i] = p
		v[j] = p
	return v

def Bands(L, Circle, Cut):
	W = [100.0 - T for T in RING_TEMPS]
	SW = sum(W)
	W = [w/SW for w in W]
	PC = [PairProbVec(Circle[T], L) for T in RING_TEMPS]
	PU = [PairProbVec(Cut[T], L) for T in RING_TEMPS]
	M = [0.0]*(L + 1)
	S = [0.0]*(L + 1)
	MS = [0.0]*(L + 1)
	Paired0 = [b for b in range(1, L + 1) if PC[0][b] > 0]
	assert len(Paired0) > 0, "no paired bases at T=0"
	for b in Paired0:
		M[b] = sum(W[k]*(1.0 - PC[k][b]) for k in range(len(W)))
	IsPaired0 = [False]*(L + 1)
	for b in Paired0:
		IsPaired0[b] = True
	for b in range(1, L + 1):
		if IsPaired0[b]:
			continue
		Left = b
		while not IsPaired0[Left]:
			Left = (Left - 2) % L + 1
		Right = b
		while not IsPaired0[Right]:
			Right = Right % L + 1
		M[b] = (M[Left] + M[Right])/2
	for b in range(1, L + 1):
		S[b] = sum(W[k]*PU[k][b] for k in range(len(W)))
		MS[b] = math.sqrt(M[b]*S[b])
	# Bulge_pct: percent of bases unpaired in the circle at T=0, centred
	# window of BULGE_WINDOW nt (circular)
	Half = BULGE_WINDOW//2
	Bulge = [0.0]*(L + 1)
	for b in range(1, L + 1):
		n = 0
		for d in range(-Half, BULGE_WINDOW - Half):
			if not IsPaired0[(b - 1 + d) % L + 1]:
				n += 1
		Bulge[b] = 100.0*n/BULGE_WINDOW
	return {"M": M, "S": S, "MS": MS, "Bulge": Bulge}

def CenteredX(Pos, L):
	# 1-based circle position -> x offset from position 1, in [-L//2, L-L//2-1]
	return (Pos - 1 + L//2) % L - L//2

def RbzSpans(L, First, Last):
	# Ribozyme as x intervals (split if it wraps across the plot edge)
	x0 = CenteredX(First, L) - 0.5
	x1 = CenteredX(Last, L) + 0.5
	if x0 < x1:
		return [(x0, x1)]
	return [(x0, L - L//2 - 0.5), (-L//2 - 0.5, x1)]

def DrawRowsAndGraphs(fig, gs_rows, gs_graphs, L, BandVals, Rbzs):
	from matplotlib.patches import Polygon
	XMin = -(L//2) - 0.5
	XMax = L - L//2 - 0.5
	Order = sorted(range(1, L + 1), key = lambda p: CenteredX(p, L))
	X = [CenteredX(p, L) for p in Order]
	TickPos = [1] + [p for p in range(100, L + 1, 100)]
	TickX = [CenteredX(p, L) for p in TickPos]
	TickLab = [str(p) for p in TickPos]

	axr = fig.add_subplot(gs_rows)
	Img = np.array([[BandVals[n][p] for p in Order] for n in BAND_NAMES])
	axr.imshow(Img, aspect = "auto", cmap = CMAP, norm = NORM,
	  interpolation = "nearest", extent = (XMin, XMax, 3, 0))
	# Ribozyme block arrows above the rows
	for First, Last, Strand, Name in Rbzs:
		for x0, x1 in RbzSpans(L, First, Last):
			Len = x1 - x0
			Head = min(0.3*Len, 25.0)
			if Strand == '-':
				Pts = [(x1, -0.55), (x0 + Head, -0.55), (x0 + Head, -0.8),
				  (x0, -0.4), (x0 + Head, 0.0), (x0 + Head, -0.25), (x1, -0.25)]
			else:
				Pts = [(x0, -0.55), (x1 - Head, -0.55), (x1 - Head, -0.8),
				  (x1, -0.4), (x1 - Head, 0.0), (x1 - Head, -0.25), (x0, -0.25)]
			axr.add_patch(Polygon(Pts, closed = True,
			  fc = RBZ_COLORS.get(Strand, "black"), ec = "#222222", lw = 0.4,
			  clip_on = False))
	axr.set_ylim(3, -0.9)
	axr.set_xlim(XMin, XMax)
	axr.set_yticks([0.5, 1.5, 2.5])
	axr.set_yticklabels([BAND_LABELS[n] for n in BAND_NAMES], fontsize = 8)
	axr.set_xticks(TickX)
	axr.set_xticklabels(TickLab, fontsize = 8)
	axr.axvline(0, color = "#404040", lw = 0.6, ls = "--")
	for sp in ("top", "right"):
		axr.spines[sp].set_visible(False)
	axr.set_title("Per-base melting measures, centred on position 1 "
	  "(north pole); same coordinates as the circles",
	  loc = "left", fontsize = 10)

	Axs = []
	for k, Name in enumerate(GRAPH_NAMES):
		ax = fig.add_subplot(gs_graphs[k], sharex = axr)
		YMax = 100 if Name == "Bulge" else 1
		for First, Last, Strand, RName in Rbzs:
			for x0, x1 in RbzSpans(L, First, Last):
				ax.axvspan(x0, x1, color = RBZ_COLORS.get(Strand, "black"),
				  alpha = 0.25, lw = 0)
		v = [BandVals[Name][p] for p in Order]
		ax.plot(X, v, color = "#333333", lw = 0.6)
		ax.axvline(0, color = "#404040", lw = 0.6, ls = "--")
		ax.set_ylim(0, YMax)
		ax.set_yticks([0, YMax/2, YMax])
		ax.set_ylabel(BAND_LABELS[Name], fontsize = 8)
		ax.grid(axis = "y", color = "#dddddd", lw = 0.5)
		for sp in ("top", "right"):
			ax.spines[sp].set_visible(False)
		ax.tick_params(labelbottom = (k == len(GRAPH_NAMES) - 1),
		  labelsize = 8)
		Axs.append(ax)
	Axs[-1].set_xticks(TickX)
	Axs[-1].set_xticklabels(TickLab, fontsize = 8)
	Axs[-1].set_xlabel("position (nt, circle coordinates; 1 = north pole)")
	axr.tick_params(labelbottom = True)

def DrawPanel(ax, L, ArcPairs, Melt, Title, Caption, CutAfter = None,
  Rbzs = []):
	# ArcPairs: list (i, j, prob) 1-based rotated
	# Melt: {temp: list (i, j, prob) 1-based rotated}
	HalfBase = math.pi/L
	Polys = []
	Cols = []
	for r, T in enumerate(RING_TEMPS):
		Prob = [None]*(L + 1)
		for i, j, p in Melt[T]:
			Prob[i] = p
			Prob[j] = p
		r0 = RING_INNER[r]
		r1 = RING_OUTER[r]
		for Pos in range(1, L + 1):
			a = Angle(Pos, L)
			a0 = a + HalfBase
			a1 = a - HalfBase
			Polys.append([
				(r0*math.cos(a0), r0*math.sin(a0)),
				(r0*math.cos(a1), r0*math.sin(a1)),
				(r1*math.cos(a1), r1*math.sin(a1)),
				(r1*math.cos(a0), r1*math.sin(a0))])
			p = Prob[Pos]
			Cols.append(UNPAIRED if p is None else CMAP(NORM(p)))
	ax.add_collection(PolyCollection(Polys, facecolors = Cols,
	  edgecolors = "none", antialiased = False))

	# Low probability first so confident pairs are on top
	Segs = []
	SegCols = []
	for i, j, p in sorted(ArcPairs, key = lambda x: x[2]):
		Segs.append(ArcPoints(i, j, L))
		SegCols.append(CMAP(NORM(p)))
	ax.add_collection(LineCollection(Segs, colors = SegCols, linewidths = 0.4))

	DrawRibozymes(ax, L, Rbzs)

	th = np.linspace(0, 2*math.pi, 721)
	ax.plot(np.cos(th), np.sin(th), color = GREY40, lw = 0.9)

	for t in Ticks(L):
		a = Angle(t, L)
		ax.plot([OUTSIDE*math.cos(a), (OUTSIDE + 0.04)*math.cos(a)],
		  [OUTSIDE*math.sin(a), (OUTSIDE + 0.04)*math.sin(a)],
		  color = GREY40, lw = 0.8)
		ax.text((OUTSIDE + 0.12)*math.cos(a), (OUTSIDE + 0.12)*math.sin(a),
		  str(t), color = GREY40, fontsize = 9, ha = "center", va = "center")

	for r, T in enumerate(RING_TEMPS):
		if T % 50 != 0:
			continue
		Rad = (RING_INNER[r] + RING_OUTER[r])/2
		ax.text(-Rad, 0, "%d C" % T, fontsize = 7, color = "#333333",
		  ha = "center", va = "center",
		  bbox = dict(boxstyle = "square,pad=0.1", fc = "white", ec = "none"))

	if CutAfter is not None:
		a = [Angle(c + 0.5, L) for c in CutAfter]
		ax.plot([OUTSIDE*math.cos(a[0]), OUTSIDE*math.cos(a[1])],
		  [OUTSIDE*math.sin(a[0]), OUTSIDE*math.sin(a[1])],
		  ls = "--", color = "#404040", lw = 0.9)

	Lim = OUTSIDE + 0.25
	ax.set_xlim(-Lim, Lim)
	ax.set_ylim(-Lim, Lim)
	ax.set_aspect("equal")
	ax.axis("off")
	ax.set_title(Title, loc = "left", fontsize = 13)
	ax.text(1.0, -0.01, Caption, transform = ax.transAxes, ha = "right",
	  va = "top", fontsize = 8, wrap = True)

def Main():
	AP = argparse.ArgumentParser(description = "Jupiter plot with melt corona")
	AP.add_argument("--acc", required = True)
	AP.add_argument("--circle_pp", required = True,
	  help = "Circle pairprobs directory, {T} = temperature")
	AP.add_argument("--cut_pp", required = True,
	  help = "Pole-cut pairprobs directory, {T} = temperature")
	AP.add_argument("--polecut", required = True, help = "Pole-cut FASTA")
	AP.add_argument("--out", required = True, help = "Output PNG")
	AP.add_argument("--arc_temp", type = int, default = 40)
	AP.add_argument("--gff", help = "GFF with ribozyme features")
	AP.add_argument("--msa", help = "MSA with rotated=K in labels (needed with --gff)")
	Args = AP.parse_args()

	Temps = sorted(set(RING_TEMPS + [Args.arc_temp]))
	Segs = ReadPoleCut(Args.polecut, Args.acc)
	NSStart, NSLen, L, NSSeq = Segs["NS"]
	SNStart, SNLen, L2, SNSeq = Segs["SN"]
	assert L == L2 and NSLen + SNLen == L
	Rotated = Norm(NSSeq + SNSeq)
	Origin0 = NSStart - 1		# original 0-based coord of rotated pos 1

	# Ribozymes: record 1-based -> MSA 0-based -> plot 1-based
	Rbzs = []
	if Args.gff is not None:
		assert Args.msa is not None, "--gff needs --msa"
		K = ReadMSARotation(Args.msa, Args.acc)
		Raw, RecL = ReadRibozymes(Args.gff, Args.acc)
		assert RecL == L, "GFF region length %s != %d" % (RecL, L)
		def RecToPlot(p):
			return ((p - 1 - K) % L - Origin0) % L + 1
		for Start, End, Strand, Name in Raw:
			Rbzs.append((RecToPlot(Start), RecToPlot(End), Strand, Name))
			sys.stderr.write("%s %s %s record %d-%d plot %d-%d\n" % (
			  Args.acc, Name, Strand, Start, End,
			  RecToPlot(Start), RecToPlot(End)))

	# Circle pairs, rotated so position 1 = NS start (1-based)
	def Rot(k):
		return (k - Origin0) % L + 1
	Circle = {}
	for T in Temps:
		FN = os.path.join(Args.circle_pp.format(T = T), Args.acc + ".txt")
		Seq, Pairs = ReadPairProbs(FN)
		assert len(Seq) == L, "%s length %d != %d" % (FN, len(Seq), L)
		assert Norm(Seq[Origin0:] + Seq[:Origin0]) == Rotated, \
		  "%s does not match pole-cut segments" % FN
		Circle[T] = [(Rot(i), Rot(j), p) for i, j, p in Pairs]

	# Segment pairs: NS k -> k+1, SN k -> NSLen+k+1
	Cut = {}
	for T in Temps:
		Cut[T] = []
		for Name, Off, SegSeq in (("NS", 0, NSSeq), ("SN", NSLen, SNSeq)):
			FN = os.path.join(Args.cut_pp.format(T = T),
			  "%s_%s.txt" % (Args.acc, Name))
			Seq, Pairs = ReadPairProbs(FN)
			assert Norm(Seq) == Norm(SegSeq), "%s sequence mismatch" % FN
			Cut[T] += [(Off + i + 1, Off + j + 1, p) for i, j, p in Pairs]

	BandVals = Bands(L, Circle, Cut)
	def RangeMean(v, First, Last):
		Pos = [(First - 1 + k) % L + 1 for k in range((Last - First) % L + 1)]
		return sum(v[p] for p in Pos)/len(Pos)
	for Name in GRAPH_NAMES:
		Line = "%s genome_mean=%.3f" % (Name, RangeMean(BandVals[Name], 1, L))
		for First, Last, Strand, RName in Rbzs:
			Line += " %s=%.3f" % (RName, RangeMean(BandVals[Name], First, Last))
		sys.stderr.write(Line + "\n")

	fig = plt.figure(figsize = (19, 20.5))
	gs = fig.add_gridspec(7, 2, height_ratios = [10, 0.9, 1.3, 1.1, 1.1, 1.1, 1.1],
	  left = 0.08, right = 0.98, top = 0.97, bottom = 0.04,
	  wspace = 0.05, hspace = 0.35)
	axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
	nArc = len(Circle[Args.arc_temp])
	DrawPanel(axs[0], L, Circle[Args.arc_temp], Circle,
	  "%s, circle graph with melting corona" % Args.acc,
	  "Arcs: base pairs of the circular fold at %d C (%d pairs, %.0f%% of bases paired).\n"
	  "Rings: circular fold at 0 C (innermost) to 100 C (outermost), steps of 10; grey = unpaired.\n"
	  "L=%d. Position 1 = consensus north pole (original position %d)."
	  % (Args.arc_temp, nArc, 200.0*nArc/L, L, NSStart),
	  Rbzs = Rbzs)
	nCut = len(Cut[Args.arc_temp])
	DrawPanel(axs[1], L, Cut[Args.arc_temp], Cut,
	  "%s, the two pole-cut halves folded apart" % Args.acc,
	  "Dashed: cuts at the consensus poles (NS = 1..%d, SN = %d..%d), each half folded linearly.\n"
	  "Arcs: base pairs of each half at %d C (%d pairs). "
	  "Rings: 0 C (innermost) to 100 C (outermost); grey = unpaired."
	  % (NSLen, NSLen + 1, L, Args.arc_temp, nCut),
	  CutAfter = [L, NSLen], Rbzs = Rbzs)
	DrawRowsAndGraphs(fig, gs[2, :], [gs[3, :], gs[4, :], gs[5, :], gs[6, :]], L,
	  BandVals, Rbzs)

	# Key row: ribozyme legend | colorbar | formulas
	gk = gs[1, :].subgridspec(2, 3, width_ratios = [1, 1, 1],
	  height_ratios = [1, 3])
	for g in (gk[:, 0], gk[:, 2]):
		a = fig.add_subplot(g)
		a.axis("off")
	axk_leg = fig.axes[-2]
	axk_txt = fig.axes[-1]
	sm = cm.ScalarMappable(norm = NORM, cmap = CMAP)
	cax = fig.add_subplot(gk[0, 1])
	cb = fig.colorbar(sm, cax = cax, orientation = "horizontal")
	cb.set_label("probability of the pair; M, S, MS (0..1)")
	axk_txt.text(1.0, 0.5,
	  "w_T = (100-T)/sum, T = 0..100 step 10; p_T = prob of the base's pair (0 if unpaired)\n"
	  "M  = sum w_T (1 - p_T), circle fold, bases paired at 0 C\n"
	  "     (others: mean of nearest paired base each side)\n"
	  "S  = sum w_T p_T, halves folded apart\n"
	  "MS = sqrt(M S)",
	  ha = "right", va = "center", fontsize = 8, family = "monospace",
	  multialignment = "left", transform = axk_txt.transAxes)
	if len(Rbzs) > 0:
		from matplotlib.patches import Patch
		Names = {}
		for First, Last, Strand, Name in Rbzs:
			Names[Strand] = Name
		Handles = [Patch(fc = RBZ_COLORS.get(st, "black"), ec = "#222222",
		  label = "%s (%s strand)" % (Names[st], st)) for st in sorted(Names)]
		from matplotlib.legend_handler import HandlerPatch
		class HandlerArrow(HandlerPatch):
			def __init__(self, Strand):
				HandlerPatch.__init__(self)
				self.Strand = Strand
			def create_artists(self, legend, orig_handle, xdescent, ydescent,
			  width, height, fontsize, trans):
				x0 = -xdescent
				y0 = -ydescent
				h = height
				w = width
				Head = 0.35*w
				Pts = [(0, 0.3*h), (w - Head, 0.3*h), (w - Head, 0),
				  (w, 0.5*h), (w - Head, h), (w - Head, 0.7*h), (0, 0.7*h)]
				if self.Strand == '-':
					Pts = [(w - x, y) for x, y in Pts]
				Pts = [(x0 + x, y0 + y) for x, y in Pts]
				p = Polygon(Pts, closed = True,
				  fc = orig_handle.get_facecolor(),
				  ec = orig_handle.get_edgecolor(), lw = 0.6,
				  transform = trans)
				return [p]
		from matplotlib.patches import Polygon
		Strands = sorted(Names)
		axk_leg.legend(handles = Handles, loc = "center left",
		  frameon = False, fontsize = 10, handlelength = 3.0,
		  handler_map = {Handles[k]: HandlerArrow(Strands[k])
		    for k in range(len(Handles))},
		  title = "ribozymes (arrow = 5'->3')")
	fig.savefig(Args.out, dpi = 120)

	sys.stderr.write("L=%d arcs circle=%d cut=%d -> %s\n"
	  % (L, nArc, nCut, Args.out))

if __name__ == "__main__":
	Main()
