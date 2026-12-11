#!/usr/bin/env python3
"""Convert a reorf -getorfs amino acid FASTA to GFF3.

reorf labels are <input label> orfN codeC start-end/len(+frame), where start and
end are 1-based plus-strand positions of the first and last base of the ORF, not
counting the stop codon, and start > end on a minus frame. An ORF that crosses the
origin of a circular sequence wraps, i.e. its end has passed the origin; it is
written as two GFF lines with one ID, as GFF3 requires.

Every ORF is written as a CDS, so that the GFF can be used by scripts that expect
CDS features, with orf_length in codons and frame as attributes.

    python reorf_faa_to_gff.py cluster1.reorf.faa out.gff [--source reorf]
"""

import argparse
import re
import sys

LABEL = re.compile(r"^(\S+).* orf(\d+) code(\d+) (\d+)-(\d+)/(\d+)\(([-+][123])\)(\S*)$")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("faa", help="reorf -output amino acid FASTA")
    p.add_argument("gff")
    p.add_argument("--source", default="reorf", help="GFF source column (default reorf)")
    p.add_argument("--min_codons", type=int, default=0,
                   help="leave out ORFs shorter than this (default 0, keep all)")
    return p.parse_args()


def read_labels(path):
    """[(label, amino acid length)] in file order"""
    labels = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                labels.append([line[1:], 0])
            elif line:
                if not labels:
                    sys.exit(f"{path}: sequence before the first label")
                labels[-1][1] += len(line)
    return labels


def main():
    args = parse_args()
    out = open(args.gff, "w")
    out.write("##gff-version 3\n")
    out.write(f"# ORFs of {args.faa}, from reorf -getorfs, as CDS features.\n")
    out.write("# The terminal stop codon is not included. An ORF that crosses the\n")
    out.write("# origin of a circular sequence is two lines with one ID.\n")

    lengths = {}
    n_orfs = n_wrapped = n_short = 0
    for label, n_aa in read_labels(args.faa):
        m = LABEL.match(label)
        if m is None:
            sys.exit(f"{args.faa}: cannot parse label '{label}'")
        acc, orf_nr, code, start, end, length, frame, flags = m.groups()
        start, end, length = int(start), int(end), int(length)
        strand = frame[0]
        if strand == "-":
            start, end = end, start
        if lengths.setdefault(acc, length) != length:
            sys.exit(f"{args.faa}: {acc} has two lengths, {lengths[acc]} and {length}")
        if n_aa < args.min_codons:
            n_short += 1
            continue
        n_orfs += 1
        attrs = (f"ID={acc}_orf{orf_nr};Name=orf{orf_nr};orf_length={n_aa};"
                 f"frame={frame};genetic_code={code}")
        if flags:
            attrs += f";reorf_flags={flags}"
        if start <= end:
            rows = [(start, end, attrs)]
        else:                   # wraps the origin
            n_wrapped += 1
            wrap = attrs + ";Note=spans circular origin"
            rows = [(start, length, wrap), (1, end, wrap)]
        for a, b, text in rows:
            out.write("\t".join([acc, args.source, "CDS", str(a), str(b), ".",
                                 strand, "0", text]) + "\n")

    header = []
    for acc, length in sorted(lengths.items()):
        header.append(f"##sequence-region {acc} 1 {length}\n")
    out.close()

    # sequence-region lines must come before the features
    with open(args.gff) as f:
        text = f.read()
    i = text.index("\n", text.rindex("# "))
    with open(args.gff, "w") as f:
        f.write(text[:i + 1] + "".join(header) + text[i + 1:])

    sys.stderr.write(f"{len(lengths)} seqs, {n_orfs} ORFs, {n_wrapped} crossing the "
                     f"origin, {n_short} shorter than {args.min_codons} codons\n")


main()
