#!/usr/bin/env python3
"""Assign a family to each FASTA record from BLAST best hits.

Family = prefix of the subject id before the first '_' (e.g. pospi_KM403386.1 -> pospi).
Nucleotide hit (blastn) takes priority; protein hit (blastp of ORFs) is the backup;
otherwise the default family (uncvir).

Writes FASTA with header '>FAMILY_<original header>' and a TSV summary.
"""
import argparse
import sys


def best_hits(fn):
    """BLAST outfmt 6: qseqid sseqid pident length evalue bitscore -> {qid: (bits, sid, pident, evalue)}"""
    best = {}
    if fn is None:
        return best
    with open(fn) as f:
        for line in f:
            flds = line.rstrip("\n").split("\t")
            if len(flds) < 6:
                continue
            q, s, pid, alen, ev, bits = flds[:6]
            b = float(bits)
            if q not in best or b > best[q][0]:
                best[q] = (b, s, pid, ev)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fna", required=True)
    ap.add_argument("--blastn", required=True)
    ap.add_argument("--blastp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--default", default="uncvir")
    a = ap.parse_args()

    nt = best_hits(a.blastn)
    aa = best_hits(a.blastp)  # query ids are ORF labels; first word == nucleotide seq id
    counts = {}
    fout = open(a.out, "w")
    ftsv = open(a.tsv, "w")
    ftsv.write("seqid\tfamily\tmethod\tsubject\tpident\tevalue\tbits\n")
    with open(a.fna) as f:
        for line in f:
            if line.startswith(">"):
                hdr = line[1:].rstrip("\n")
                sid = hdr.split()[0]
                if sid in nt:
                    method, h = "blastn", nt[sid]
                elif sid in aa:
                    method, h = "blastp", aa[sid]
                else:
                    method, h = "none", None
                fam = h[1].split("_")[0] if h else a.default
                key = (fam, method)
                counts[key] = counts.get(key, 0) + 1
                if h:
                    ftsv.write(f"{sid}\t{fam}\t{method}\t{h[1]}\t{h[2]}\t{h[3]}\t{h[0]}\n")
                else:
                    ftsv.write(f"{sid}\t{fam}\t{method}\t.\t.\t.\t.\n")
                fout.write(f">{fam}_{hdr}\n")
            else:
                fout.write(line)
    fout.close()
    ftsv.close()
    for (fam, method), n in sorted(counts.items()):
        sys.stderr.write(f"{fam}\t{method}\t{n}\n")


if __name__ == "__main__":
    main()
