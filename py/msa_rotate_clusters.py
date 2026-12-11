#!/usr/bin/env python3
"""Write one rotated FASTA per cluster found by msa_diverse_clusters.py.

Circular sequences must start at the same place before they are aligned. The
members of each cluster are rotated, and reverse-complemented if needed, to match
the centroid of that cluster, which is left as it is in the input. Clusters are
independent, so different clusters may start at different places.

Rotation is by circuclust -search -rotated, without -id so that every member is
aligned.

Outputs, in OUTDIR:
  clusterN.fa    rotated members: centroid first, then in rank order
                 (redundant sequences are left out)
  rotate.tsv     one record per sequence. start is the 0-based position in the
                 input sequence (reverse-complemented if strand is -).

    python msa_rotate_clusters.py seqs.fa CLUSTERS_PREFIX OUTDIR
"""

import argparse
import csv
import os
import subprocess
import sys
import tempfile

COMP = str.maketrans("ACGTURYKMBDHVacgturykmbdhv", "TGCAAYRMKVHDBtgcaayrmkvhdb")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("fasta")
    p.add_argument("prefix", help="output prefix given to msa_diverse_clusters.py")
    p.add_argument("outdir")
    p.add_argument("--circuclust", default="circuclust", help="circuclust binary")
    p.add_argument("--warn_id", type=float, default=70,
                   help="warn if a member is less identical to its centroid "
                        "(default 70)")
    return p.parse_args()


def read_fasta(path):
    """acc -> (label, seq)"""
    seqs = {}
    label = None
    parts = []

    def add():
        if label is not None:
            acc = label.split()[0]
            assert acc not in seqs, f"{path}: duplicate {acc}"
            seqs[acc] = (label, "".join(parts))

    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                add()
                label = line[1:].strip()
                parts = []
            else:
                parts.append(line.strip())
    add()
    return seqs


def write_fasta(path, records):
    with open(path, "w") as f:
        for label, seq in records:
            print(f">{label}", file=f)
            for i in range(0, len(seq), 80):
                print(seq[i:i + 80], file=f)


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def rotate(binary, queries, target):
    """Rotate (label, seq) queries to target: acc -> (label, seq, pctid, start, strand)."""
    with tempfile.TemporaryDirectory() as tmp:
        q, db, tsv, rot = (os.path.join(tmp, x)
                           for x in ("q.fa", "db.fa", "hits.tsv", "rot.fa"))
        write_fasta(q, queries)
        write_fasta(db, [target])
        cmd = [binary, "-search", q, "-db", db, "-tsvout", tsv, "-rotated", rot]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            sys.exit(f"{' '.join(cmd)}\n{result.stdout}{result.stderr}")
        rotated = read_fasta(rot)
        out = {}
        with open(tsv) as f:
            for line in f:
                kind, label, _, pctid, start, strand = line.rstrip("\n").split("\t")
                assert kind == "H", f"not aligned: {label}"
                acc = label.split()[0]
                out[acc] = (label, rotated[acc][1], float(pctid), int(start), strand)

    # Check that each result is the input rotated by start
    for label, seq in queries:
        acc = label.split()[0]
        assert acc in out, f"missing from circuclust output: {acc}"
        _, rot_seq, _, start, strand = out[acc]
        if strand == "-":
            seq = seq.translate(COMP)[::-1]
        expected = seq[start:] + seq[:start]
        assert rot_seq.upper() == expected.upper(), f"bad rotation: {acc}"
    return out


def main():
    args = parse_args()
    seqs = read_fasta(args.fasta)
    clusters = read_tsv(args.prefix + ".clusters.tsv")
    if not clusters:
        sys.exit("no clusters")
    members = {c["cluster"]: [] for c in clusters}
    for row in read_tsv(args.prefix + ".members.tsv"):
        if row["role"] != "redundant":
            members[row["cluster"]].append(row["acc"])

    os.makedirs(args.outdir, exist_ok=True)
    n_low = 0
    with open(os.path.join(args.outdir, "rotate.tsv"), "w") as f:
        print("cluster", "acc", "centroid", "pctid", "start", "strand",
              sep="\t", file=f)
        for c in clusters:
            cluster, cen = c["cluster"], c["centroid"]
            accs = [cen] + [a for a in members[cluster] if a != cen]
            hits = rotate(args.circuclust, [seqs[a] for a in accs], seqs[cen])
            assert hits[cen][1].upper() == seqs[cen][1].upper(), f"centroid moved: {cen}"
            for a in accs:
                _, _, pctid, start, strand = hits[a]
                print(cluster, a, cen, f"{pctid:.1f}", start, strand,
                      sep="\t", file=f)
            lowest = min(hits[a][2] for a in accs)
            low = sum(hits[a][2] < args.warn_id for a in accs)
            n_low += low
            minus = sum(hits[a][4] == "-" for a in accs)
            write_fasta(os.path.join(args.outdir, f"cluster{cluster}.fa"),
                        [hits[a][:2] for a in accs])
            print(f"cluster {cluster}: {len(accs)} seqs, centroid {cen}, "
                  f"min pctid {lowest:.1f}, {minus} minus strand")
    if n_low:
        print(f"WARNING: {n_low} members < {args.warn_id:g}% identical to their "
              "centroid, check their rotation", file=sys.stderr)


if __name__ == "__main__":
    main()
