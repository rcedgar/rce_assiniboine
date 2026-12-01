#!/usr/bin/env python3
"""
Generate fragments from CDSs and measure how often the reverse strand has a
STOP-free frame.

Fragments: pick a CDS uniformly at random, a length L uniformly from
{201, 204, ..., 300}, and a codon-aligned start uniformly such that the fragment
lies within the CDS and excludes the terminal stop. Frame 1 = CDS reading frame,
so frame 1 has no STOP (verified). STOPs = TAA TAG TGA (NCBI code 1).

For each fragment, the reverse complement is tested in 3 frames:
  linear   : only complete codons inside the fragment
  circular : fragment treated as a circle (L%3==0 so each frame is a closed
             cycle of L/3 codons, including the codons that span the origin);
             this matches rod_find_double_endless_orfs.py
Controls: the same fragment with nucleotides shuffled (composition preserved),
and an iid-base model prediction using the fragment's own base composition.

Usage: fragment_experiment.py cds.fa n_fragments seed out_prefix
"""
import random, sys, math

STOPS = ("TAA", "TAG", "TGA")
COMP = str.maketrans("ACGT", "TGCA")

def revcomp(s):
	return s.translate(COMP)[::-1]

def read_fasta(fn):
	label, seq = None, []
	for line in open(fn):
		if line.startswith(">"):
			if label is not None:
				yield label, "".join(seq)
			label, seq = line[1:].split()[0], []
		else:
			seq.append(line.strip())
	if label is not None:
		yield label, "".join(seq)

def frame_has_stop(s, f, circular):
	t = s + s[:2] if circular else s
	n = len(s) if circular else len(s) - 2
	return any(t[i:i+3] in STOPS for i in range(f, n, 3))

def stopfree_frames(s, circular):
	return [f for f in range(3) if not frame_has_stop(s, f, circular)]

def model_prob(s, circular):
	"""P(at least one stop-free reverse frame) under iid bases, own composition.
	Reverse-strand stops read on the forward strand are TTA, CTA, TCA."""
	L = len(s)
	pa, pc, pg, pt = (s.count(b) / L for b in "ACGT")
	p = pt*pt*pa + pc*pt*pa + pt*pc*pa
	tot = 1.0
	for f in range(3):
		n = L // 3 if circular else (L - f) // 3
		tot *= 1 - (1 - p) ** n
	return 1 - tot

def main():
	cds_fn, nfrag, seed, prefix = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
	rng = random.Random(seed)
	cds = [(l, s) for l, s in read_fasta(cds_fn)]
	lengths = list(range(201, 301, 3))
	ffa = open(prefix + "_fragments.fa", "w")
	ftsv = open(prefix + "_fragments.tsv", "w")
	ftsv.write("frag\tcds\tstart\tL\tgc\trev_lin_frames\trev_circ_frames\tshuf_lin_any\tshuf_circ_any\tmodel_lin\tmodel_circ\n")
	k = 0
	while k < nfrag:
		label, s = rng.choice(cds)
		L = rng.choice(lengths)
		ncod = len(s) // 3 - 1  # exclude terminal stop
		if ncod * 3 < L:
			continue
		c0 = rng.randrange(0, ncod - L // 3 + 1)
		frag = s[3*c0: 3*c0 + L]
		assert not frame_has_stop(frag, 0, circular=True)
		rc = revcomp(frag)
		lin = stopfree_frames(rc, False)
		circ = stopfree_frames(rc, True)
		sh = list(frag); rng.shuffle(sh); sh = revcomp("".join(sh))
		k += 1
		name = "frag%06d" % k
		gc = (frag.count("G") + frag.count("C")) / L
		ffa.write(">%s cds=%s start=%d L=%d\n%s\n" % (name, label, 3*c0 + 1, L, frag))
		ftsv.write("%s\t%s\t%d\t%d\t%.4f\t%s\t%s\t%d\t%d\t%.5g\t%.5g\n" % (
			name, label, 3*c0 + 1, L, gc,
			",".join(map(str, lin)) or "-", ",".join(map(str, circ)) or "-",
			int(bool(stopfree_frames(sh, False))), int(bool(stopfree_frames(sh, True))),
			model_prob(frag, False), model_prob(frag, True)))
	ffa.close(); ftsv.close()

if __name__ == "__main__":
	main()
