#!/usr/bin/env python3

'''
GFF of cmscan ribozyme hits on circular sequences, for
rnafold_cluster_melt_corona_plot.py.

cmscan must have been run on the doubled sequences (seq+seq, same labels)
so that hits across the origin are found. Hits starting in the second copy
are duplicates and are dropped; overlapping hits on the same strand keep the
best score. Coordinates are 1-based on the (undoubled) input sequence; a hit
that wraps the origin has end < start (one line, not split).

Name attribute = ribozyme class (hammerhead, HDV-type, ...) from the model.

Usage:
  python3 rbzness_cmscan_gff.py SEQS.fna CMSCAN.tbl MAX_EVALUE > OUT.gff
'''

import sys

CM_CLASS = {
	"DVR4": "HDV-type",
	"dvr_rdva2": "HDV-type",
	"hhr_all_270322": "hammerhead",
	"Hammerhead_II": "hammerhead",
	"mini_newhhr_FINAL": "hammerhead",
	"newhhr2_b": "hammerhead",
	"fusarihhr1_NCBI_2_10": "hammerhead",
	"hairpin-meta": "hairpin",
	"Hatchet": "hatchet",
	"Pistol": "pistol",
	"twister-P1": "twister",
	"twister-P3": "twister",
	"Twister-P5": "twister",
	"Twister-sister": "twister-sister",
	"new_vs5": "VS-like",
}

def ReadLengths(FN):
	Lengths = {}
	Order = []
	Name = None
	for Line in open(FN):
		Line = Line.strip()
		if Line.startswith('>'):
			Name = Line[1:].split()[0]
			Lengths[Name] = 0
			Order.append(Name)
		elif Name is not None:
			Lengths[Name] += len(Line)
	return Lengths, Order

def Main():
	if len(sys.argv) != 4:
		sys.stderr.write(__doc__)
		sys.exit(1)
	SeqFN, TblFN, MaxE = sys.argv[1], sys.argv[2], float(sys.argv[3])
	Lengths, Order = ReadLengths(SeqFN)
	Hits = {}
	for Line in open(TblFN):
		if Line.startswith('#'):
			continue
		f = Line.split()
		if len(f) < 17:
			continue
		Model = f[0]
		Seq = f[2]
		a = int(f[7])
		b = int(f[8])
		Strand = f[9]
		Score = float(f[14])
		E = float(f[15])
		if E > MaxE or Seq not in Lengths:
			continue
		L = Lengths[Seq]
		Lo = min(a, b)
		Hi = max(a, b)
		if Lo > L:
			continue
		Hits.setdefault(Seq, []).append((Score, Lo, Hi, Strand, Model, E))
	print("##gff-version 3")
	print("# cmscan ribozyme hits, E <= %g, coordinates on the circle; "
	  "end < start means the hit wraps the origin" % MaxE)
	nHits = 0
	for Seq in Order:
		L = Lengths[Seq]
		print("%s\tcircle\tregion\t1\t%d\t.\t+\t.\tID=%s;Is_circular=true"
		  % (Seq, L, Seq))
		Kept = []
		for h in sorted(Hits.get(Seq, []), key = lambda x: -x[0]):
			Score, Lo, Hi, Strand, Model, E = h
			Clash = False
			for k in Kept:
				if k[3] != Strand:
					continue
				# overlap on the circle
				for Shift in (0, L, -L):
					if max(Lo, k[1] + Shift) <= min(Hi, k[2] + Shift):
						Clash = True
			if not Clash:
				Kept.append(h)
		for k, (Score, Lo, Hi, Strand, Model, E) in enumerate(
		  sorted(Kept, key = lambda x: x[1])):
			Start = (Lo - 1) % L + 1
			End = (Hi - 1) % L + 1
			Cls = CM_CLASS.get(Model, Model)
			print("%s\tcmscan\tribozyme\t%d\t%d\t%.1f\t%s\t.\t"
			  "ID=%s_rz%d;Name=%s;model=%s;evalue=%g"
			  % (Seq, Start, End, Score, Strand, Seq, k + 1, Cls, Model, E))
			nHits += 1
	sys.stderr.write("%d sequences, %d ribozyme hits\n" % (len(Order), nHits))

if __name__ == "__main__":
	Main()
