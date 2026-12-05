#!/usr/bin/env python3
"""Random sample of N contigs per class (circle/invrep/star) with sequence + dot-bracket.

Usage: label_circle_sequence_dotbracket_sample.py LABEL_CIRCLE_TSV ROTATED_FA DOTBRACKET_TSV N SEED > out.tsv

Sequences in ROTATED_FA carry rotated=K;strand=S; (see rotate_circuclust_dotbracket.py);
they are un-rotated back to the original orientation so they match DOTBRACKET_TSV.
"""
import random, re, sys

lab_fn, fa_fn, db_fn, N, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")

by_class = {}
with open(lab_fn) as f:
    for line in f:
        lab, cls = line.rstrip("\n").split("\t")[:2]
        by_class.setdefault(cls, []).append(lab)
rng = random.Random(seed)
want = {}  # short label -> class
for cls in ("circle", "invrep", "star"):
    for lab in rng.sample(sorted(by_class[cls]), N):
        want[lab] = cls
del by_class

def short(full):  # SRRx_N_circle_N -> SRRx_N
    a = full.split("_")
    return a[0] + "_" + a[1]

seqs = {}
def store(hdr, chunks):
    toks = hdr.split()
    s = short(toks[0])
    if s not in want:
        return
    seq = "".join(chunks)
    n = len(seq)
    ann = toks[-1]
    K = int(re.search(r"rotated=(\d+)", ann).group(1))
    m = re.search(r"strand=([+-])", ann)
    strand = m.group(1) if m else "+"
    if strand == "-":
        seq = seq.translate(COMP)[::-1]
        K = (K + 1) % n
    else:
        K = K % n
    orig = seq[n - K:] + seq[:n - K]
    seqs[s] = (toks[0], orig)

hdr, chunks = None, []
with open(fa_fn) as f:
    for line in f:
        if line.startswith(">"):
            if hdr is not None:
                store(hdr, chunks)
            hdr, chunks = line[1:].rstrip("\n"), []
        else:
            chunks.append(line.strip())
if hdr is not None:
    store(hdr, chunks)

dbs = {}
with open(db_fn) as f:
    next(f)
    for line in f:
        name, _ = line.split("\t", 1)
        s = short(name)
        if s in want:
            dbs[s] = line.rstrip("\n").split("\t")[3]

out = sys.stdout
out.write("label\tclass\tsequence\tdotbracket\n")
nbad = 0
for cls in ("circle", "invrep", "star"):
    for s in sorted(k for k, c in want.items() if c == cls):
        if s not in seqs or s not in dbs:
            sys.stderr.write("missing %s seq=%s db=%s\n" % (s, s in seqs, s in dbs)); nbad += 1; continue
        full, seq = seqs[s]
        db = dbs[s]
        if len(seq) != len(db):
            sys.stderr.write("length mismatch %s %d %d\n" % (s, len(seq), len(db))); nbad += 1; continue
        out.write("%s\t%s\t%s\t%s\n" % (full, cls, seq, db))
sys.stderr.write("done, %d problems\n" % nbad)
