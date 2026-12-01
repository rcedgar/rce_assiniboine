#!/usr/bin/env python3
"""Canonical rotation of circular dot-brackets for circular (chord) plots.

See doc/dotbracket_rotate_claude_plan.txt for the convention.

Usage:
  rotate_centroid_dotbracket.py DOTBRACKET_TSV CENTROID_LABELS [--phi0 15] [--threads N]
      [--with_dotbracket] > out.tsv
  rotate_centroid_dotbracket.py --self_test DOTBRACKET_TSV

Output TSV: contig_label, rotation  (rotated[k] = original[(k + rotation) mod n]).
"""

import argparse
import math
import random
import sys
from multiprocessing import Pool

import numpy as np

OPEN_TO_CLOSE = {"(": ")", "[": "]", "{": "}", "<": ">"}
CLOSE_TO_OPEN = {v: k for k, v in OPEN_TO_CLOSE.items()}


def parse_pairs(db):
    """Return (I, J) numpy arrays of 1-based paired positions, I < J."""
    stacks = {c: [] for c in OPEN_TO_CLOSE}
    I = []
    J = []
    for k, c in enumerate(db, start=1):
        if c in OPEN_TO_CLOSE:
            stacks[c].append(k)
        elif c in CLOSE_TO_OPEN:
            st = stacks[CLOSE_TO_OPEN[c]]
            if not st:
                raise ValueError("unbalanced dot-bracket: extra '%s' at %d" % (c, k))
            I.append(st.pop())
            J.append(k)
    for c, st in stacks.items():
        if st:
            raise ValueError("unbalanced dot-bracket: unclosed '%s'" % c)
    return np.array(I, dtype=np.int64), np.array(J, dtype=np.int64)


def wrap(d, n):
    """Map integer array d (already mod n, in [0,n)) into (-n/2, n/2]."""
    return np.where(2 * d > n, d - n, d)


def canonical_rotation(db, phi0=15.0):
    n = len(db)
    if n == 0:
        return 0
    I, J = parse_pairs(db)
    if len(I) == 0:
        return 0

    # Pairs grouped by sum class s = (i+j) mod n
    s = (I + J) % n
    w = np.bincount(s, minlength=n)
    S = np.nonzero(w)[0]
    W = w[S].astype(np.float64)

    r = np.arange(n, dtype=np.int64)
    d = wrap((S[None, :] - 2 - 2 * r[:, None]) % n, n)  # n x H
    phi = 180.0 * d / n
    absphi = np.abs(phi)
    score = (W * np.maximum(0.0, 1.0 - absphi / phi0)).sum(axis=1)
    smooth = (W * np.cos(np.radians(phi)) ** 2).sum(axis=1)

    best = score.max()
    cand = np.nonzero(np.isclose(score, best, rtol=1e-9, atol=1e-9))[0]
    if len(cand) > 1:
        sm = smooth[cand]
        cand = cand[np.isclose(sm, sm.max(), rtol=1e-9, atol=1e-9)]

    if len(cand) > 1:
        # Right side up: mean height of near-horizontal pairs positive
        heights = []
        for rr in cand:
            dp = wrap((I + J - 2 - 2 * rr) % n, n)
            m = np.abs(180.0 * dp / n) <= phi0
            if not m.any():
                heights.append(0.0)
                continue
            ti = 2 * np.pi * ((I[m] - 1 - rr) % n) / n
            tj = 2 * np.pi * ((J[m] - 1 - rr) % n) / n
            heights.append(float(np.cos(ti).sum() + np.cos(tj).sum()))
        heights = np.array(heights)
        pos = heights > 1e-9
        if pos.any():
            cand = cand[pos]

    if len(cand) > 1:
        cand = sorted(cand, key=lambda rr: db[rr:] + db[:rr])
    return int(cand[0])


def rotate(db, r):
    return db[r:] + db[:r]


def _work(item):
    label, db, phi0 = item
    return label, canonical_rotation(db, phi0)


def read_centroid_labels(fn):
    labels = set()
    with open(fn) as f:
        for line in f:
            if line.startswith(">"):
                labels.add(line[1:].split(None, 1)[0].strip())
    return labels


def iter_dotbrackets(fn, wanted, found, phi0):
    with open(fn) as f:
        f.readline()  # header
        for line in f:
            flds = line.rstrip("\n").split("\t")
            label = flds[0]
            if label in wanted:
                found.add(label)
                yield label, flds[3], phi0


# ---------------- self test ----------------

def brute_score(db, r, phi0):
    n = len(db)
    I, J = parse_pairs(db)
    sc = 0.0
    for i, j in zip(I.tolist(), J.tolist()):
        d = (i + j - 2 - 2 * r) % n
        if 2 * d > n:
            d -= n
        phi = 180.0 * d / n
        sc += max(0.0, 1.0 - abs(phi) / phi0)
    return sc


def brute_best(db, phi0):
    return max(brute_score(db, r, phi0) for r in range(len(db)))


def self_test(tsv, phi0):
    # Rod: chords horizontal and stem in northern half.
    base = "((((....))))" + "." * 20
    for k in range(len(base)):
        db = rotate(base, k)
        try:
            parse_pairs(db)
        except ValueError:
            continue
        r = canonical_rotation(db, phi0)
        rot = rotate(db, r)
        assert rotate(rot, (len(db) - r) % len(db)) == db
        # Rotated string may not be linearly balanced; remap original pairs.
        n = len(rot)
        I0, J0 = parse_pairs(db)
        I = ((I0 - 1 - r) % n) + 1
        J = ((J0 - 1 - r) % n) + 1
        assert all(abs(int(wrap(np.array([(i + j - 2) % n]), n)[0])) <= 1 for i, j in zip(I, J)), (k, rot)
        h = sum(math.cos(2 * math.pi * (p - 1) / n) for p in list(I) + list(J))
        assert h > 0, (k, rot, h)
    print("rod tests OK", file=sys.stderr)

    # Real dot-brackets: vectorized score matches brute-force max.
    random.seed(1)
    sample = []
    with open(tsv) as f:
        f.readline()
        for idx, line in enumerate(f):
            if idx >= 200000:
                break
            flds = line.rstrip("\n").split("\t")
            if int(flds[1]) <= 600 and random.random() < 0.002:
                sample.append(flds[3])
    for db in sample[:200]:
        r = canonical_rotation(db, phi0)
        a = brute_score(db, r, phi0)
        b = brute_best(db, phi0)
        assert abs(a - b) < 1e-6, (db, r, a, b)
    print("brute-force comparison OK on %d structures" % min(200, len(sample)), file=sys.stderr)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dotbracket_tsv")
    ap.add_argument("centroid_labels", nargs="?")
    ap.add_argument("--phi0", type=float, default=15.0)
    ap.add_argument("--threads", type=int, default=64)
    ap.add_argument("--with_dotbracket", action="store_true")
    ap.add_argument("--self_test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        self_test(args.dotbracket_tsv, args.phi0)
        return
    if args.centroid_labels is None:
        ap.error("centroid_labels required")

    wanted = read_centroid_labels(args.centroid_labels)
    print("%d centroid labels" % len(wanted), file=sys.stderr)
    found = set()
    dbs = {} if args.with_dotbracket else None

    out = sys.stdout
    out.write("contig_label\trotation" + ("\trotated_dotbracket" if args.with_dotbracket else "") + "\n")

    def items():
        for label, db, phi0 in iter_dotbrackets(args.dotbracket_tsv, wanted, found, args.phi0):
            if dbs is not None:
                dbs[label] = db
            yield label, db, phi0

    nout = 0
    with Pool(args.threads) as pool:
        for label, r in pool.imap(_work, items(), chunksize=256):
            if dbs is not None:
                out.write("%s\t%d\t%s\n" % (label, r, rotate(dbs.pop(label), r)))
            else:
                out.write("%s\t%d\n" % (label, r))
            nout += 1
            if nout % 500000 == 0:
                print("%d done" % nout, file=sys.stderr)

    missing = wanted - found
    print("%d written, %d labels not found in TSV" % (nout, len(missing)), file=sys.stderr)
    for lab in list(missing)[:20]:
        print("missing: %s" % lab, file=sys.stderr)


if __name__ == "__main__":
    main()
