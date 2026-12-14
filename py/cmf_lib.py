"""Shared helpers for the cmfinder_denovo pipeline (claude_plans/cmfinder_denovo.md).

Circular intervals are 1-based inclusive (start, end) with 1 <= start <= L and
end < start + L; end > L means the interval wraps the origin.
"""

COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")

HAMMERHEAD = {"hhr_all_270322", "newhhr2_b", "fusarihhr1_NCBI_2_10",
	"Hammerhead_II"}


def revcomp(s):
	return s.translate(COMP)[::-1]


def read_index(path):
	"""id -> (label, length), label -> id."""
	byid, bylabel = {}, {}
	f = open(path)
	f.readline()
	for line in f:
		sid, label, n = line.rstrip("\n").split("\t")
		byid[sid] = (label, int(n))
		bylabel[label] = sid
	return byid, bylabel


def read_fasta(path):
	seqs = {}
	label, parts = None, []
	for line in open(path):
		line = line.strip()
		if not line:
			continue
		if line[0] == ">":
			if label is not None:
				seqs[label] = "".join(parts)
			label = line[1:].split()[0]
			parts = []
		else:
			parts.append(line)
	if label is not None:
		seqs[label] = "".join(parts)
	return seqs


def mod_interval(lo, hi, L):
	"""Map an interval on a doubled sequence to the circle."""
	shift = ((lo - 1) // L) * L
	return lo - shift, hi - shift


def circ_overlap(s1, e1, s2, e2, L):
	best = 0
	for sh in (-L, 0, L):
		ov = min(e1, e2 + sh) - max(s1, s2 + sh) + 1
		if ov > best:
			best = ov
	return best


def circ_extract(seq, start, end, flank):
	"""Circular slice start-flank..end+flank (1-based), at most len(seq)."""
	L = len(seq)
	s = start - flank
	e = end + flank
	if e - s + 1 > L:
		mid = (start + end) // 2
		s = mid - L // 2
		e = s + L - 1
	dd = seq * 3
	return dd[s - 1 + L:e + L]


def read_rbz_hits(path, bylabel, byid, inclusion_only=True):
	"""Answer key. {sid: [(cm, start, end, strand, score)]}, mod L, deduped.

	CM-positive = inclusion threshold ('!'); this reproduces the 13,713 /
	10,907 counts in doc/cmfinder_plan.md.
	"""
	hits = {}
	seen = set()
	for line in open(path):
		if line[0] == "#":
			continue
		f = line.split()
		sid = bylabel.get(f[0])
		if sid is None:
			continue
		if inclusion_only and f[16] != "!":
			continue
		L = byid[sid][1]
		a, b = int(f[7]), int(f[8])
		lo, hi = min(a, b), max(a, b)
		lo, hi = mod_interval(lo, hi, L)
		key = (sid, f[2], lo, hi, f[9])
		if key in seen:
			continue
		seen.add(key)
		hits.setdefault(sid, []).append((f[2], lo, hi, f[9], float(f[14])))
	return hits


def collapse_loci(hits):
	"""Merge overlapping hits on one element into loci; family = best score.

	Overlapping hits from different CMs (e.g. two hammerhead CMs) become one
	locus. Strand is kept separate, since ambisense pairs are distinct loci.
	"""
	loci = {}
	for sid, hl in hits.items():
		L = None
		out = []
		for cm, lo, hi, strand, score in sorted(hl, key=lambda x: -x[4]):
			merged = False
			for loc in out:
				if loc["strand"] == strand and \
						min(hi, loc["end"]) - max(lo, loc["start"]) + 1 > 0:
					merged = True
					break
			if not merged:
				out.append({"cm": cm, "start": lo, "end": hi,
					"strand": strand, "score": score})
		loci[sid] = out
	return loci


def circ_extract_start(L, start, end, flank):
	"""(fragment start, fragment length) used by circ_extract, 1-based,
	start may be <= 0 or > L (take mod L)."""
	s = start - flank
	e = end + flank
	if e - s + 1 > L:
		mid = (start + end) // 2
		s = mid - L // 2
		e = s + L - 1
	return s, e - s + 1


def fragment_to_element(L, mstart, mend, mstrand, flank, a, b):
	"""Map fragment positions a..b (1-based) of a member extracted from
	element region mstart..mend on strand mstrand to an element interval
	(start in 1..L, end < start + L, strand)."""
	fs, fl = circ_extract_start(L, mstart, mend, flank)
	if mstrand == "+":
		lo = fs + a - 1
		hi = fs + b - 1
	else:
		lo = fs + fl - b
		hi = fs + fl - a
	shift = ((lo - 1) // L) * L
	return lo - shift, hi - shift, mstrand
