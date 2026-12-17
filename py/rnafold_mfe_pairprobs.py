#!/usr/bin/python3

'''
Base pairs of the MFE structure with their ensemble probabilities, following
foldviewR (fold_rna(probs = TRUE) / dot_plot_probs in
/mnt/c/misc/foldviewR/R/rnafold.R):

  pairs = the pairs of the MFE dot-bracket structure written by RNAfold -p
  prob  = p(i,j) from the dot plot (lines "i j sqrt(p) ubox", squared,
          capped at 1); 0 if the pair is not in the dot plot (p < 1e-5)

No probability cutoff. Bases unpaired in the MFE structure are unpaired.
Contrast rnafold_pairprobs.py: reciprocal most probable partner, P >= 0.5,
independent of the MFE structure.

Output has the same format as rnafold_pairprobs.py, one file per sequence:
first line the sequence, then TSV i, j, prob, X, Y (0-based, i < j).

Usage:
  python3 rnafold_mfe_pairprobs.py RNAfold_stdout.txt DP_PS_DIR OUT_DIR

RNAfold_stdout.txt is the stdout of RNAfold -p on a FASTA file (label,
sequence, MFE structure line, ...). The dot plot of record ">NAME ..." is
DP_PS_DIR/NAME_dp.ps.
'''

import sys
import os

def ReadRNAfoldStdout(FN):
	# Yields (Name, Seq, MFEStructure)
	Lines = [l.rstrip('\n') for l in open(FN)]
	k = 0
	while k < len(Lines):
		Line = Lines[k]
		if not Line.startswith('>'):
			k += 1
			continue
		Name = Line[1:].split()[0]
		assert k + 2 < len(Lines), "Truncated record %s" % Name
		Seq = Lines[k+1].strip()
		Struct = Lines[k+2].split()[0]
		assert len(Struct) == len(Seq), \
		  "%s: structure length %d != seq length %d" % \
		  (Name, len(Struct), len(Seq))
		yield Name, Seq, Struct
		k += 3

def DotBracketPairs(Struct):
	Stack = []
	Pairs = []
	for Pos, c in enumerate(Struct):
		if c == '(':
			Stack.append(Pos)
		elif c == ')':
			assert len(Stack) > 0, "Unbalanced structure"
			Pairs.append((Stack.pop(), Pos))
		else:
			assert c == '.', "Unexpected structure char %c" % c
	assert len(Stack) == 0, "Unbalanced structure"
	Pairs.sort()
	return Pairs

def ReadDotPlot(FN, L):
	# Returns dict (i, j) 0-based -> p
	Probs = {}
	for Line in open(FN):
		Fields = Line.split()
		if len(Fields) != 4 or Fields[3] != "ubox":
			continue
		if not (Fields[0].isdigit() and Fields[1].isdigit()):
			continue
		i = int(Fields[0]) - 1
		j = int(Fields[1]) - 1
		assert 0 <= i < L and 0 <= j < L, "%s: pair out of range" % FN
		r = float(Fields[2])
		Probs[(min(i, j), max(i, j))] = min(1.0, r*r)
	return Probs

def Main():
	if len(sys.argv) != 4:
		sys.stderr.write(__doc__)
		sys.exit(1)
	StdoutFN, PSDir, OutDir = sys.argv[1:4]
	assert os.path.isdir(OutDir), "Not a directory %s" % OutDir
	n = 0
	for Name, Seq, Struct in ReadRNAfoldStdout(StdoutFN):
		L = len(Seq)
		PSFN = os.path.join(PSDir, Name + "_dp.ps")
		assert os.path.exists(PSFN), "Missing %s" % PSFN
		Probs = ReadDotPlot(PSFN, L)
		Pairs = DotBracketPairs(Struct)
		f = open(os.path.join(OutDir, Name + ".txt"), "w")
		f.write(Seq + "\n")
		for i, j in Pairs:
			p = Probs.get((i, j), 0.0)
			f.write("%d\t%d\t%.4f\t%c\t%c\n" % (i, j, p, Seq[i], Seq[j]))
		f.close()
		n += 1
	sys.stderr.write("%d sequences -> %s\n" % (n, OutDir))

Main()
