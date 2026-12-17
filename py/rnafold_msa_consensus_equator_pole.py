#!/usr/bin/python3

'''
Consensus equator poles of circular RNAs projected onto an MSA.

For each sequence, read RNAfold pair probabilities (output of
rnafold_pairprobs.py: first line is the sequence, then TSV rows
i, j, prob, X, Y with 0-based positions, no header).

  Equator     = most distant pair by circular distance,
                argmax min(|i-j|, L-|i-j|) (ties: higher prob).
  North pole  NP = (i+j)//2
  South pole  SP = (NP + L//2) % L

Positions are 0-based internally (as in the pairprobs files, X/Y letters
are checked); the report converts all positions and columns to 1-based.

Poles are projected onto MSA columns. Consensus NP/SP column = median
column. Spread is measured in the ungapped sequence: the consensus column
is mapped back to each sequence (nearest residue if gapped) and the
circular distance to that sequence's pole is the offset.

A sequence is inverted if its NP is closer to consensus SP than to
consensus NP (and SP to NP). Inverted sequences have NP/SP swapped and
consensus is recomputed, iterating until no more inversions.

With --polecut FILE, each circle is cut at its consensus poles (consensus
NP/SP columns mapped to the sequence, cNP_pos/cSP_pos in the report) and
the two segments are written to FILE in FASTA format, original strand,
letters as in the MSA:
  seg=NS  cNP .. cSP-1  (forward from north pole to south pole)
  seg=SN  cSP .. cNP-1  (forward from south pole to north pole, wraps)
Coordinates in labels are 1-based inclusive; end < start means the
segment wraps through the origin.

Usage:
  python3 rnafold_msa_consensus_equator_pole.py MSA.afa PAIRPROBS_DIR REPORT.txt
      [--polecut SEGMENTS.fna]
'''

import sys
import os
import statistics

MAX_ITERS = 10

def ReadFasta(FileName):
	Labels = []
	Seqs = []
	Seq = None
	for Line in open(FileName):
		Line = Line.strip()
		if len(Line) == 0:
			continue
		if Line[0] == '>':
			if Seq is not None:
				Seqs.append(Seq)
			Labels.append(Line[1:])
			Seq = ""
		else:
			Seq += Line.replace(" ", "")
	if Seq is not None:
		Seqs.append(Seq)
	assert len(Labels) == len(Seqs)
	return Labels, Seqs

def LabelToAcc(Label):
	return Label.split()[0].split('.')[0]

def Norm(s):
	return s.upper().replace('U', 'T')

def ReadPairProbs(FileName, ExpectedSeq):
	f = open(FileName)
	Seq = f.readline().strip()
	assert Norm(Seq) == Norm(ExpectedSeq), \
		"Sequence mismatch MSA vs. %s" % FileName
	L = len(Seq)
	Pairs = []
	for Line in f:
		Line = Line.strip()
		if len(Line) == 0:
			continue
		Fields = Line.split('\t')
		assert len(Fields) == 5, "Bad line in %s: %s" % (FileName, Line)
		i = int(Fields[0])
		j = int(Fields[1])
		Prob = float(Fields[2])
		X = Fields[3]
		Y = Fields[4]
		assert 0 <= i < L and 0 <= j < L, "Pos out of range %s" % Line
		assert Seq[i].upper() == X.upper(), \
			"%s: Seq[%d]=%s X=%s" % (FileName, i, Seq[i], X)
		assert Seq[j].upper() == Y.upper(), \
			"%s: Seq[%d]=%s Y=%s" % (FileName, j, Seq[j], Y)
		if i > j:
			i, j = j, i
		Pairs.append((i, j, Prob))
	return Seq, Pairs

def GetEquator(Pairs, L):
	assert len(Pairs) > 0
	Best = None
	for i, j, Prob in Pairs:
		Key = (CircDist(i, j, L), Prob)
		if Best is None or Key > Best[0]:
			Best = (Key, i, j, Prob)
	return Best[1], Best[2], Best[3]

def CircDist(a, b, L):
	d = abs(a - b) % L
	return min(d, L - d)

class Rec:
	pass

def MakeMaps(Row):
	ColLen = len(Row)
	PosToCol = []
	ColToPos = ColLen*[None]
	for Col in range(ColLen):
		if Row[Col] != '-' and Row[Col] != '.':
			ColToPos[Col] = len(PosToCol)
			PosToCol.append(Col)
	assert len(PosToCol) > 0
	# Gapped column -> nearest residue by column distance
	Prev = [None]*ColLen
	Last = None
	for Col in range(ColLen):
		if ColToPos[Col] is not None:
			Last = Col
		Prev[Col] = Last
	Next = [None]*ColLen
	Last = None
	for Col in range(ColLen-1, -1, -1):
		if ColToPos[Col] is not None:
			Last = Col
		Next[Col] = Last
	Nearest = ColLen*[None]
	for Col in range(ColLen):
		p = Prev[Col]
		n = Next[Col]
		if p is None:
			c = n
		elif n is None:
			c = p
		else:
			c = p if Col - p <= n - Col else n
		Nearest[Col] = ColToPos[c]
	return PosToCol, Nearest

def Consensus(Recs):
	NPCol = statistics.median_low([r.NPCol for r in Recs])
	SPCol = statistics.median_low([r.SPCol for r in Recs])
	return NPCol, SPCol

def SetOffsets(Recs, NPCol, SPCol):
	for r in Recs:
		r.cNP = r.ColToNearestPos[NPCol]
		r.cSP = r.ColToNearestPos[SPCol]
		r.NPOff = CircDist(r.NP, r.cNP, r.L)
		r.SPOff = CircDist(r.SP, r.cSP, r.L)

def Stats(Offs):
	return max(Offs), statistics.mean(Offs), statistics.median(Offs)

def ColStats(Cols, Median):
	Devs = [abs(c - Median) for c in Cols]
	return max(Devs), statistics.mean(Devs), statistics.pstdev(Cols)

def CircSeg(Seq, Start, End):
	# Start inclusive, End exclusive, 0-based, may wrap
	if Start < End:
		return Seq[Start:End]
	return Seq[Start:] + Seq[:End]

def WriteFastaSeq(f, Label, Seq, Width = 80):
	f.write(">" + Label + "\n")
	for k in range(0, len(Seq), Width):
		f.write(Seq[k:k+Width] + "\n")

def WritePoleCut(Recs, FN):
	f = open(FN, "w")
	for r in Recs:
		L = r.L
		a = r.cNP
		b = r.cSP
		assert a != b, "%s: consensus poles map to same position" % r.Acc
		for Name, Start, End in (("NS", a, b), ("SN", b, a)):
			Seg = CircSeg(r.Seq, Start, End)
			assert len(Seg) == (End - Start) % L
			Label = "%s;seg=%s;start=%d;end=%d;len=%d;L=%d;" % \
			  (r.Acc, Name, Start+1, (End - 1) % L + 1, len(Seg), L)
			WriteFastaSeq(f, Label, Seg)
	f.close()

def Main():
	Args = sys.argv[1:]
	PoleCutFN = None
	if "--polecut" in Args:
		k = Args.index("--polecut")
		if k + 1 >= len(Args):
			sys.stderr.write(__doc__)
			sys.exit(1)
		PoleCutFN = Args[k+1]
		del Args[k:k+2]
	if len(Args) != 3:
		sys.stderr.write(__doc__)
		sys.exit(1)
	MSAFN, PPDir, ReportFN = Args

	Labels, Rows = ReadFasta(MSAFN)
	assert len(Rows) > 0
	ColCount = len(Rows[0])
	for Row in Rows:
		assert len(Row) == ColCount, "MSA rows differ in length"

	Recs = []
	for Label, Row in zip(Labels, Rows):
		r = Rec()
		r.Label = Label
		r.Acc = LabelToAcc(Label)
		Ungapped = Row.replace('-', '').replace('.', '')
		FN = os.path.join(PPDir, r.Acc + ".txt")
		assert os.path.exists(FN), "Missing pairprobs file %s" % FN
		Seq, Pairs = ReadPairProbs(FN, Ungapped)
		r.Seq = Ungapped
		r.L = len(Seq)
		r.i, r.j, r.Prob = GetEquator(Pairs, r.L)
		# 0-based
		r.NP = (r.i + r.j)//2
		r.SP = (r.NP + r.L//2) % r.L
		r.PosToCol, r.ColToNearestPos = MakeMaps(Row)
		r.Inverted = False
		r.NPCol = r.PosToCol[r.NP]
		r.SPCol = r.PosToCol[r.SP]
		Recs.append(r)

	N = len(Recs)
	History = []
	NPCol, SPCol = Consensus(Recs)
	History.append((0, NPCol, SPCol, 0))
	for Iter in range(1, MAX_ITERS+1):
		SetOffsets(Recs, NPCol, SPCol)
		Flipped = 0
		for r in Recs:
			# Distance of this seq's NP/SP to opposite consensus pole
			dNP_cSP = CircDist(r.NP, r.cSP, r.L)
			dSP_cNP = CircDist(r.SP, r.cNP, r.L)
			if dNP_cSP < r.NPOff and dSP_cNP < r.SPOff:
				r.NP, r.SP = r.SP, r.NP
				r.NPCol, r.SPCol = r.SPCol, r.NPCol
				r.Inverted = not r.Inverted
				Flipped += 1
		if Flipped == 0:
			break
		NPCol, SPCol = Consensus(Recs)
		History.append((Iter, NPCol, SPCol, Flipped))
	SetOffsets(Recs, NPCol, SPCol)

	NInv = sum(1 for r in Recs if r.Inverted)
	Out = open(ReportFN, "w")
	def P(s = ""):
		Out.write(s + "\n")

	P("# rnafold_msa_consensus_equator_pole.py")
	P("# MSA        %s" % MSAFN)
	P("# PairProbs  %s" % PPDir)
	P("# Seqs       %d" % N)
	P("# Columns    %d" % ColCount)
	P("# Positions and columns are 1-based.")
	P("# Equator = argmax min(|i-j|, L-|i-j|) pair, NP = (i+j)//2, SP = (NP + L//2) % L")
	P()
	P("Consensus iterations (iter, NP col, SP col, n flipped this iter):")
	for It, a, b, f in History:
		P("  iter=%d  NP_col=%d  SP_col=%d  flipped=%d" % (It, a+1, b+1, f))
	P()
	P("Inverted poles (NP<->SP swapped): %d / %d" % (NInv, N))
	if NInv > 0:
		P("  " + " ".join(r.Acc for r in Recs if r.Inverted))
	P()
	P("Final consensus")
	for Name, Col, Cols, Offs in (
		("NP", NPCol, [r.NPCol for r in Recs], [r.NPOff for r in Recs]),
		("SP", SPCol, [r.SPCol for r in Recs], [r.SPOff for r in Recs])):
		cmax, cmean, csd = ColStats(Cols, Col)
		omax, omean, omed = Stats(Offs)
		P("  %s  median_col=%d" % (Name, Col+1))
		P("      column offset: max=%d mean=%.1f stddev=%.1f"
		  % (cmax, cmean, csd))
		P("      ungapped seq offset: max=%d mean=%.1f median=%.1f"
		  % (omax, omean, omed))
		for Thr in (0, 5, 10, 25, 50):
			n = sum(1 for o in Offs if o <= Thr)
			P("      offset<=%-3d %d (%.1f%%)" % (Thr, n, 100.0*n/N))
	P()
	P("Per-sequence (sorted by max(NP_off, SP_off) descending)")
	Hdr = ["acc", "L", "eq_i", "eq_j", "eq_prob", "eq_span",
	       "NP", "SP", "NP_col", "SP_col", "cNP_pos", "cSP_pos",
	       "NP_off", "SP_off", "inverted", "label"]
	P("\t".join(Hdr))
	for r in sorted(Recs, key = lambda r: (-max(r.NPOff, r.SPOff), r.Acc)):
		P("\t".join(str(x) for x in (
			r.Acc, r.L, r.i+1, r.j+1, "%.4f" % r.Prob, CircDist(r.i, r.j, r.L),
			r.NP+1, r.SP+1, r.NPCol+1, r.SPCol+1, r.cNP+1, r.cSP+1,
			r.NPOff, r.SPOff, "yes" if r.Inverted else "no", r.Label)))
	Out.close()

	if PoleCutFN is not None:
		WritePoleCut(Recs, PoleCutFN)
		sys.stderr.write("%d segments -> %s\n" % (2*N, PoleCutFN))

	sys.stderr.write("NP_col=%d SP_col=%d inverted=%d/%d -> %s\n"
	  % (NPCol+1, SPCol+1, NInv, N, ReportFN))

Main()
