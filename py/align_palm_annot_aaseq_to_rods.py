#!/usr/bin/env python3
# Locate each palm_annot.tsv aaseq (field 12) on its ROD contig by
# 6-frame translation. Contigs are circular, so a hit may wrap the origin.
#
# Output columns appended: strand, lo, hi
#   lo, hi = 0-based inclusive nt coordinates of the aaseq codons,
#   relative to position 0 = first base of the given strand (for '-',
#   first base of the reverse complement). lo is always < contig length;
#   hi >= contig length means the ORF wraps the circle origin
#   (wrapped position = hi % length).
#
# Usage: align_palm_annot_aaseq_to_rods.py [palm_annot.tsv] [ROD.fa] [out.tsv] [report.txt]

import sys
import os

DEFAULT_TSV = "../rdrp/palm_annot.tsv"
DEFAULT_FA = os.path.expanduser("~/assiniboine/rod/ROD_v1.1.fa")
DEFAULT_OUT = "../rdrp/palm_annot_with_nt_coordinates.tsv"
DEFAULT_REPORT = "../rdrp/align_palm_annot_aaseq_to_rods_report.txt"

AASEQ_FIELD = 11  # field 12, 0-based

Args = sys.argv[1:]
TsvFN = Args[0] if len(Args) > 0 else DEFAULT_TSV
FaFN = Args[1] if len(Args) > 1 else DEFAULT_FA
OutFN = Args[2] if len(Args) > 2 else DEFAULT_OUT
ReportFN = Args[3] if len(Args) > 3 else DEFAULT_REPORT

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

# Search circular contig; returns (list of (strand, lo, hi), method)
def Search(NtSeq, AASeq):
	L = len(NtSeq)
	NtLen = 3*len(AASeq)
	Copies = 2 + NtLen//L
	Strands = [ ("+", (NtSeq*Copies)), ("-", (RevComp(NtSeq)*Copies)) ]
	for Method, Query, Offset in [ ("exact", AASeq, 0), ("exact_but_first", AASeq[1:], 1) ]:
		if len(Query) == 0:
			continue
		Hits = []
		for Strand, S in Strands:
			for Frame in range(3):
				Tr = Translate(S[Frame:])
				for k in FindAll(Tr, Query):
					lo = Frame + 3*(k - Offset)
					if lo < 0 or lo >= L:
						continue
					hi = lo + NtLen - 1
					Hits.append((Strand, lo, hi))
		if len(Hits) > 0:
			return sorted(set(Hits)), Method
	return [], None

# Read TSV
Hdr = None
Recs = []
for Line in open(TsvFN):
	Fields = Line.rstrip("\n").split("\t")
	if Hdr is None:
		Hdr = Fields
		continue
	Recs.append(Fields)

Needed = set(OrfLabelToContig(r[0]) for r in Recs)
sys.stderr.write("%d records, %d contigs needed\n" % (len(Recs), len(Needed)))

# Scan FASTA, keep only needed contigs (handles multi-line sequences)
ContigToSeq = {}
ContigToFaLabel = {}
CurKey = None
CurLines = []
NrScanned = 0
with open(FaFN) as f:
	for Line in f:
		if Line.startswith(">"):
			if CurKey is not None:
				ContigToSeq[CurKey] = "".join(CurLines).upper()
			CurKey = None
			CurLines = []
			NrScanned += 1
			if NrScanned % 1000000 == 0:
				sys.stderr.write("%d contigs scanned, %d/%d found\n" % \
				  (NrScanned, len(ContigToSeq), len(Needed)))
			FaLabel = Line[1:].rstrip()
			Key = FaLabelToContig(FaLabel)
			if Key in Needed and Key not in ContigToSeq:
				CurKey = Key
				ContigToFaLabel[Key] = FaLabel
		elif CurKey is not None:
			CurLines.append(Line.strip())
if CurKey is not None:
	ContigToSeq[CurKey] = "".join(CurLines).upper()
sys.stderr.write("%d contigs scanned, %d/%d found\n" % \
  (NrScanned, len(ContigToSeq), len(Needed)))

# Align
NrOk = 0
NrWrap = 0
NrMulti = 0
NrPlus = 0
NrMinus = 0
MethodCounts = {}
NoContig = []
NoAASeq = []
NotFound = []
Multi = []

Out = open(OutFN, "w")
Out.write("\t".join(Hdr + ["rdrp_aaseq_strand", "rdrp_aaseq_ntlo", "rdrp_aaseq_nthi"]) + "\n")
for r in Recs:
	Label = r[0]
	Contig = OrfLabelToContig(Label)
	AASeq = r[AASEQ_FIELD].strip().upper().rstrip("*") if len(r) > AASEQ_FIELD else ""
	Strand, lo, hi = "", "", ""
	if AASeq == "":
		NoAASeq.append(Label)
	elif Contig not in ContigToSeq:
		NoContig.append(Label)
	else:
		Hits, Method = Search(ContigToSeq[Contig], AASeq)
		if len(Hits) == 0:
			NotFound.append((Label, Contig, AASeq))
		else:
			NrOk += 1
			MethodCounts[Method] = MethodCounts.get(Method, 0) + 1
			Strand, lo, hi = Hits[0]
			if Strand == "+":
				NrPlus += 1
			else:
				NrMinus += 1
			if hi >= len(ContigToSeq[Contig]):
				NrWrap += 1
			if len(Hits) > 1:
				NrMulti += 1
				Multi.append((Label, Hits))
	Out.write("\t".join(r + [Strand, str(lo), str(hi)]) + "\n")
Out.close()

# Report
Rep = open(ReportFN, "w")
N = len(Recs)
def Pct(n):
	return "%.1f%%" % (100.0*n/N if N > 0 else 0.0)
Rep.write("Input TSV      %s\n" % TsvFN)
Rep.write("Input FASTA    %s\n" % FaFN)
Rep.write("Output TSV     %s\n" % OutFN)
Rep.write("\n")
Rep.write("Records        %d\n" % N)
Rep.write("Contigs needed %d, found %d\n" % (len(Needed), len(ContigToSeq)))
Rep.write("Aligned        %d (%s)\n" % (NrOk, Pct(NrOk)))
for Method in sorted(MethodCounts):
	Rep.write("  %-16s %d\n" % (Method, MethodCounts[Method]))
Rep.write("  strand +       %d\n" % NrPlus)
Rep.write("  strand -       %d\n" % NrMinus)
Rep.write("  wraps origin   %d\n" % NrWrap)
Rep.write("  multiple hits  %d (first reported)\n" % NrMulti)
Rep.write("No aaseq       %d\n" % len(NoAASeq))
Rep.write("No contig      %d\n" % len(NoContig))
Rep.write("Not found      %d (%s)\n" % (len(NotFound), Pct(len(NotFound))))
Rep.write("\n")
Rep.write("Method exact_but_first: first residue mismatched (e.g. alt start codon read as M).\n")
Rep.write("Coordinates: 0-based inclusive; hi >= contig length means ORF wraps origin.\n")

if len(NoAASeq) > 0:
	Rep.write("\n==== No aaseq ====\n")
	for Label in NoAASeq:
		Rep.write(Label + "\n")

if len(NoContig) > 0:
	Rep.write("\n==== Contig not found in FASTA ====\n")
	for Label in NoContig:
		Rep.write(Label + "\n")

if len(Multi) > 0:
	Rep.write("\n==== Multiple hits ====\n")
	for Label, Hits in Multi:
		Rep.write(Label + "\t" + " ".join("%s:%d-%d" % h for h in Hits) + "\n")

if len(NotFound) > 0:
	Rep.write("\n==== aaseq not found ====\n")
	for Label, Contig, AASeq in NotFound:
		NtSeq = ContigToSeq[Contig]
		Rep.write("\n>%s\n" % Label)
		Rep.write("contig\t%s\n" % ContigToFaLabel[Contig])
		Rep.write("contig_length\t%d\n" % len(NtSeq))
		Rep.write("aaseq\t%s\n" % AASeq)
		RC = RevComp(NtSeq)
		for Strand, S in [ ("+", NtSeq), ("-", RC) ]:
			for Frame in range(3):
				Rep.write("frame%s%d\t%s\n" % (Strand, Frame, Translate(S[Frame:])))
Rep.close()

sys.stderr.write("%d/%d aligned, %d not found, %d no contig, %d no aaseq\n" % \
  (NrOk, N, len(NotFound), len(NoContig), len(NoAASeq)))
