#!/usr/bin/env python3
# Convert HMM hit coordinates on reorf ORFs (aa, 1-based from/to) to nt
# coordinates on the ROD contig.
#
# Each ORF is located on its contig by 6-frame translation of the circular
# contig (ORF labels carry no coordinates). The ORF may wrap the origin,
# possibly more than once.
#
# Output TSV: contig_label dAg_hmm_name dAg_hmm_evalue dAg_hmm_hit_strand dAg_lo dAg_hi
#   lo, hi = 0-based inclusive nt coordinates relative to position 0 =
#   first base of the given strand (for '-', first base of the reverse
#   complement of the contig). lo is always < contig length; hi >= contig
#   length means the hit wraps the circle origin (wrapped pos = hi % length).
#   One row per hit, same order as the input hits TSV.
#
# Verification: segment lo..hi of the strand is written to NT_FNA and its
# translation to XLAT_FAA. Translation is compared with the ORF aa
# sub-sequence from..to (first residue of the ORF may differ: alt start).
# FASTA labels are ORFLABEL:from-to.
#
# Usage: orf_hmm_hits_to_nt_coords.py [hits.tsv] [orfs.faa] [ROD.fa]
#            [out.tsv] [nt.fna] [xlat.faa]

import sys
import os

Args = sys.argv[1:]
def Arg(i, Default):
	return Args[i] if len(Args) > i else Default

HitsFN = Arg(0, "../kitchen_sink_dAg/kitchen_sink_orf_dAg_resolved.tsv")
FaaFN = Arg(1, "../big_output/ROD_v1.1_all_reorf_fixed_labels.faa")
FaFN = Arg(2, os.path.expanduser("~/assiniboine/rod/ROD_v1.1.fa"))
OutFN = Arg(3, "../kitchen_sink_dAg/kitchen_dAg_strand_lo_hi.tsv")
NtFN = Arg(4, "../kitchen_sink_dAg/kitchen_dAg_nt_hits.fna")
XlatFN = Arg(5, "../kitchen_sink_dAg/kitchen_dAg_nt_hits_xlat.faa")

Bases = "TCAG"
AAs = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CodonTable = {}
i = 0
for b1 in Bases:
	for b2 in Bases:
		for b3 in Bases:
			CodonTable[b1 + b2 + b3] = AAs[i]
			i += 1

CompTable = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")

def RevComp(s):
	return s.translate(CompTable)[::-1]

def Translate(s):
	n = len(s) - len(s)%3
	return "".join(CodonTable.get(s[i:i+3], "X") for i in range(0, n, 3))

def OrfLabelToContig(Label):
	# DRR000836_66877_orf1 -> DRR000836_66877
	k = Label.rfind("_orf")
	if k > 0 and Label[k+4:].isdigit():
		return Label[:k]
	return Label

def FaLabelToContig(Label):
	# DRR000836_16226_circle_16226 ka:f:2.016 ... -> DRR000836_16226
	Label = Label.split()[0]
	k = Label.find("_circle_")
	if k > 0:
		return Label[:k]
	return Label

def FindAll(Hay, Needle):
	Hits = []
	k = Hay.find(Needle)
	while k >= 0:
		Hits.append(k)
		k = Hay.find(Needle, k + 1)
	return Hits

# Locate ORF on circular contig; returns sorted list of (strand, lo) with
# lo = 0-based start of ORF codon 1 on strand, 0 <= lo < L.
def SearchOrf(NtSeq, AASeq):
	L = len(NtSeq)
	NtLen = 3*len(AASeq)
	Copies = 2 + NtLen//L
	for Query, Offset in [ (AASeq, 0), (AASeq[1:], 1) ]:
		if len(Query) == 0:
			continue
		Hits = []
		for Strand, S in [ ("+", NtSeq*Copies), ("-", RevComp(NtSeq)*Copies) ]:
			for Frame in range(3):
				Tr = Translate(S[Frame:])
				for k in FindAll(Tr, Query):
					lo = Frame + 3*(k - Offset)
					if lo < 0 or lo >= L:
						continue
					Hits.append((Strand, lo))
		if len(Hits) > 0:
			return sorted(set(Hits))
	return []

def CircSeg(S, lo, hi):
	L = len(S)
	Copies = 1 + (hi + 1 + L - 1)//L
	return (S*Copies)[lo:hi+1]

def WriteFasta(f, Label, Seq):
	f.write(">" + Label + "\n")
	for i in range(0, len(Seq), 80):
		f.write(Seq[i:i+80] + "\n")

# Read hits
Hits = []
Hdr = None
for Line in open(HitsFN):
	Fields = Line.rstrip("\n").split("\t")
	if Hdr is None:
		Hdr = Fields
		continue
	Label, HmmName, From, To, Evalue = Fields[:5]
	Hits.append((Label, HmmName, int(From), int(To), Evalue))
NeededOrfs = set(h[0] for h in Hits)
NeededContigs = set(OrfLabelToContig(l) for l in NeededOrfs)
sys.stderr.write("%d hits, %d ORFs, %d contigs\n" % \
  (len(Hits), len(NeededOrfs), len(NeededContigs)))

# Scan FASTA keeping only needed records; KeyFunc maps header -> key
def ScanFasta(FN, KeyFunc, Needed, What):
	Seqs = {}
	CurKey = None
	CurLines = []
	N = 0
	with open(FN) as f:
		for Line in f:
			if Line.startswith(">"):
				if CurKey is not None:
					Seqs[CurKey] = "".join(CurLines).upper()
				CurKey = None
				CurLines = []
				N += 1
				if N % 2000000 == 0:
					sys.stderr.write("%s: %d scanned, %d/%d found\n" % \
					  (What, N, len(Seqs), len(Needed)))
				Key = KeyFunc(Line[1:].rstrip())
				if Key in Needed and Key not in Seqs:
					CurKey = Key
			elif CurKey is not None:
				CurLines.append(Line.strip())
	if CurKey is not None:
		Seqs[CurKey] = "".join(CurLines).upper()
	sys.stderr.write("%s: %d scanned, %d/%d found\n" % \
	  (What, N, len(Seqs), len(Needed)))
	return Seqs

OrfSeqs = ScanFasta(FaaFN, lambda h: h.split()[0], NeededOrfs, "ORFs")
ContigSeqs = ScanFasta(FaFN, FaLabelToContig, NeededContigs, "contigs")

# Locate each ORF once
OrfLoc = {}
NrOrfMulti = 0
for Orf in sorted(NeededOrfs):
	Contig = OrfLabelToContig(Orf)
	if Orf not in OrfSeqs or Contig not in ContigSeqs:
		continue
	Locs = SearchOrf(ContigSeqs[Contig], OrfSeqs[Orf].rstrip("*"))
	if len(Locs) > 0:
		OrfLoc[Orf] = Locs[0]
		if len(Locs) > 1:
			NrOrfMulti += 1

Out = open(OutFN, "w")
NtOut = open(NtFN, "w")
XlatOut = open(XlatFN, "w")
Out.write("contig_label\tdAg_hmm_name\tdAg_hmm_evalue\tdAg_hmm_hit_strand\tdAg_lo\tdAg_hi\n")
NrOk = 0
NrAltStart = 0
NrWrap = 0
Bad = []
for Label, HmmName, From, To, Evalue in Hits:
	Contig = OrfLabelToContig(Label)
	if Label not in OrfLoc:
		Bad.append((Label, From, To, "ORF not located"))
		continue
	Strand, OrfLo = OrfLoc[Label]
	NtSeq = ContigSeqs[Contig]
	L = len(NtSeq)
	lo = OrfLo + 3*(From - 1)
	hi = OrfLo + 3*To - 1
	Shift = (lo//L)*L
	lo -= Shift
	hi -= Shift
	if hi >= L:
		NrWrap += 1
	S = NtSeq if Strand == "+" else RevComp(NtSeq)
	Seg = CircSeg(S, lo, hi)
	Xlat = Translate(Seg)
	Expected = OrfSeqs[Label][From-1:To]
	FaLabel = "%s:%d-%d" % (Label, From, To)
	if Xlat == Expected:
		NrOk += 1
	elif From == 1 and Xlat[1:] == Expected[1:]:
		NrOk += 1
		NrAltStart += 1
	else:
		Bad.append((Label, From, To, "xlat mismatch %s %s" % (Xlat, Expected)))
	Out.write("%s\t%s\t%s\t%s\t%d\t%d\n" % (Contig, HmmName, Evalue, Strand, lo, hi))
	WriteFasta(NtOut, FaLabel, Seg)
	WriteFasta(XlatOut, FaLabel, Xlat)
Out.close()
NtOut.close()
XlatOut.close()

sys.stderr.write("%d/%d hits verified (%d alt start), %d wrap origin, "
  "%d ORFs with multiple locations (first used)\n" % \
  (NrOk, len(Hits), NrAltStart, NrWrap, NrOrfMulti))
for b in Bad:
	sys.stderr.write("BAD %s %d-%d %s\n" % b)
