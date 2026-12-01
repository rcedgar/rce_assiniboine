#!/usr/bin/env python3
"""Apply centroid dot-bracket rotations to circuclust clusters.

Usage:
  rotate_circuclust_dotbracket.py CIRCUCLUST_FA CENTROID_ROTATE_TSV > OUT_FA

CENTROID_ROTATE_TSV is the output of rotate_centroid_dotbracket.py
(contig_label<TAB>rotation, header line). Rotation R means
rotated[k] = seq[(k + R) mod n].

Input label annotations (last space-separated field):
  centroidC;
  memberC;rotated=K;strand=S;pctid=P;
rotated=K is the 0-based start of the stored sequence in the original:
  strand +: stored = orig[K:] + orig[:K]
  strand -: stored = revcomp(orig[K+1:] + orig[:K+1])   (stored[0] = comp(orig[K]))

Each cluster's sequences are rotated by the centroid's R (mod each sequence's
own length). Members' rotated= becomes (K + R) mod n for strand +, (K - R) mod n
for strand -. Centroids get rotated=R;cluster_size=N. Output sorted by cluster
number, centroid first, members in input order.
"""

import re
import sys

LINE = 80


def read_fasta(fn):
    lab = None
    seq = []
    with open(fn) as f:
        for line in f:
            if line.startswith(">"):
                if lab is not None:
                    yield lab, "".join(seq)
                lab = line[1:].rstrip("\n")
                seq = []
            else:
                seq.append(line.strip())
    if lab is not None:
        yield lab, "".join(seq)


def read_rotations(fn):
    rot = {}
    with open(fn) as f:
        f.readline()
        for line in f:
            label, r = line.rstrip("\n").split("\t")[:2]
            rot[label] = int(r)
    return rot


ANN_RE = re.compile(r"^(centroid|member)(\d+);")


def main():
    fa_fn, rot_fn = sys.argv[1], sys.argv[2]
    rotations = read_rotations(rot_fn)
    print("%d centroid rotations" % len(rotations), file=sys.stderr)

    centroids = {}  # cluster -> (prefix, ann, seq)
    members = {}  # cluster -> list of (prefix, ann, seq)
    nrec = 0
    for lab, seq in read_fasta(fa_fn):
        nrec += 1
        prefix, ann = lab.rsplit(" ", 1)
        m = ANN_RE.match(ann)
        if m is None:
            sys.exit("bad annotation: %s" % lab)
        c = int(m.group(2))
        if m.group(1) == "centroid":
            if c in centroids:
                sys.exit("duplicate centroid %d" % c)
            centroids[c] = (prefix, ann, seq)
        else:
            members.setdefault(c, []).append((prefix, ann, seq))
        if nrec % 1000000 == 0:
            print("%d records read" % nrec, file=sys.stderr)
    print("%d records, %d clusters" % (nrec, len(centroids)), file=sys.stderr)

    orphan = set(members) - set(centroids)
    if orphan:
        sys.exit("%d member clusters without centroid, e.g. %d" % (len(orphan), min(orphan)))

    out = sys.stdout
    nout = 0

    def emit(label, seq):
        out.write(">" + label + "\n")
        for i in range(0, len(seq), LINE):
            out.write(seq[i:i + LINE] + "\n")

    for c in sorted(centroids):
        prefix, ann, seq = centroids[c]
        contig = prefix.split(" ", 1)[0]
        if contig not in rotations:
            sys.exit("no rotation for centroid %s (cluster %d)" % (contig, c))
        R = rotations[contig] % len(seq)
        mlist = members.pop(c, [])
        emit("%s %srotated=%d;cluster_size=%d;" % (prefix, ann, R, 1 + len(mlist)),
             seq[R:] + seq[:R])
        nout += 1
        for mprefix, mann, mseq in mlist:
            n = len(mseq)
            r = R % n
            fields = mann.rstrip(";").split(";")
            new = []
            seen = False
            strand = None
            for fld in fields:
                if fld.startswith("strand="):
                    strand = fld[7:]
            for fld in fields:
                if fld.startswith("rotated="):
                    k = int(fld[8:])
                    if strand == "-":
                        k2 = (k - r) % n
                    else:
                        k2 = (k + r) % n
                    fld = "rotated=%d" % k2
                    seen = True
                new.append(fld)
            if not seen or strand not in ("+", "-"):
                sys.exit("member missing rotated=/strand=: %s %s" % (mprefix, mann))
            emit("%s %s;" % (mprefix, ";".join(new)), mseq[r:] + mseq[:r])
            nout += 1
        centroids[c] = None

    print("%d records written" % nout, file=sys.stderr)
    if nout != nrec:
        sys.exit("record count mismatch: read %d wrote %d" % (nrec, nout))


if __name__ == "__main__":
    main()
