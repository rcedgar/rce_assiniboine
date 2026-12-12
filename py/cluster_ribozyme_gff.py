#!/usr/bin/env python3
"""Ribozyme CM hits of the MSA cluster sequences, as one GFF per cluster.

The cluster sequences are circular and were rotated to their centroid, so a
ribozyme can straddle the origin and be missed by a linear search. Each sequence
is therefore searched doubled (seq + seq), and only hits that start in the first
copy are kept, so every hit is found exactly once wherever the origin falls. A
hit that runs past the end of the first copy wraps, and is written as two GFF
lines with one ID, as GFF3 requires.

Two modes:

  --doubled OUT.fa    write the doubled FASTA of every CLUSTERS_DIR/clusterN.fna,
                      to search with cmsearch
  --tbl HITS.tbl      convert cmsearch --tblout of that FASTA into
                      CLUSTERS_DIR/clusterN.rbz.gff (written for every cluster,
                      empty ones included) and a summary TSV

Several CMs in one file can describe the same ribozyme class, so one site is
often found by more than one model: in the dez clusters every fusarihhr1 hit is a
weaker call on a hammerhead that hhr_all_270322 already found. Hits on one strand
of one circle that overlap by more than --max_overlap of the shorter are therefore
resolved to the one with the lowest E-value. Overlap is measured on the circle, so
a hit that crosses the origin is compared correctly. Strands are resolved
separately, because a ribozyme on each strand of the same site is two ribozymes.

Features have type `ribozyme`, the CM name in Name= and the E-value in evalue=,
so that visualize_msa_and_gff.py can draw them with --colors ribozyme=magenta.

    python3 cluster_ribozyme_gff.py CLUSTERS_DIR --doubled all.fa
    python3 cluster_ribozyme_gff.py CLUSTERS_DIR --tbl all.tbl --max_evalue 1e-3
"""

import argparse
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fasta import ReadSeqsDict, WriteSeq

SOURCE = "cmsearch"
TYPE = "ribozyme"


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("clusters_dir")
    p.add_argument("--doubled", metavar="FASTA", help="write the doubled FASTA")
    p.add_argument("--tbl", metavar="TBLOUT", help="cmsearch --tblout to convert")
    p.add_argument("--max_evalue", type=float, default=1e-3,
                   help="keep hits with E-value at most this (default 1e-3)")
    p.add_argument("--max_overlap", type=float, default=0.5,
                   help="two hits on one strand overlapping by more than this "
                        "fraction of the shorter are one site, and only the "
                        "lowest E-value one is kept (default 0.5, 1 to keep all)")
    p.add_argument("--summary", metavar="TSV",
                   help="summary of the kept hits (default CLUSTERS_DIR/../ribozymes.tsv)")
    args = p.parse_args()
    if bool(args.doubled) == bool(args.tbl):
        p.error("give exactly one of --doubled and --tbl")
    return args


def read_clusters(clusters_dir):
    """acc -> (cluster, length, label), and the cluster numbers found"""
    seqs = {}
    clusters = []
    for path in glob.glob(os.path.join(clusters_dir, "cluster*.fna")):
        m = re.fullmatch(r"cluster(\d+)\.fna", os.path.basename(path))
        if not m:
            continue
        cluster = int(m.group(1))
        clusters.append(cluster)
        for label, seq in ReadSeqsDict(path).items():
            acc = label.split()[0]
            if acc in seqs:
                sys.exit(f"{acc} is in cluster {seqs[acc][0]} and {cluster}")
            seqs[acc] = (cluster, len(seq), label, seq)
    if not clusters:
        sys.exit(f"no cluster*.fna in {clusters_dir}")
    return seqs, sorted(clusters)


def write_doubled(seqs, path):
    with open(path, "w") as f:
        for acc, (_, _, label, seq) in seqs.items():
            WriteSeq(f, seq + seq, acc)
    print(f"{path}: {len(seqs)} sequences, doubled")


def circle_positions(lo, hi, length):
    """0-based positions of a hit of the doubled sequence, on the circle"""
    return {p % length for p in range(lo, hi + 1)}


def resolve_overlaps(hits, lengths, max_overlap):
    """Keep, for each strand of each circle, the lowest E-value hit of each site.
    hits are (cluster, acc, cm, lo, hi, strand, score, evalue); returns the kept
    hits and a count of the dropped ones per CM."""
    if max_overlap >= 1:
        return hits, {}
    by_strand = {}
    for hit in hits:
        by_strand.setdefault((hit[1], hit[5]), []).append(hit)
    kept, dropped = [], {}
    for (acc, _), group in by_strand.items():
        length = lengths[acc]
        chosen = []
        for hit in sorted(group, key=lambda h: (h[7], -h[6])):
            pos = circle_positions(hit[3], hit[4], length)
            if any(len(pos & other) / min(len(pos), len(other)) > max_overlap
                   for other in chosen):
                dropped[hit[2]] = dropped.get(hit[2], 0) + 1
            else:
                chosen.append(pos)
                kept.append(hit)
    return kept, dropped


def read_hits(tbl, seqs, max_evalue, max_overlap=1.0):
    """[(cluster, acc, cm, lo0, hi0, strand, score, evalue)] with 0-based lo <= hi
    in the doubled sequence, keeping only hits that start in the first copy."""
    hits = []
    n_lines = n_eval = n_second = n_long = 0
    seen = set()
    with open(tbl) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 16:
                continue
            n_lines += 1
            acc, cm, strand = fields[0], fields[2], fields[9]
            seq_from, seq_to = int(fields[7]), int(fields[8])
            score, evalue = float(fields[14]), float(fields[15])
            if evalue > max_evalue:
                n_eval += 1
                continue
            if acc not in seqs:
                sys.exit(f"{tbl}: {acc} is not in any cluster")
            cluster, length = seqs[acc][:2]
            lo, hi = sorted((seq_from, seq_to))   # 1-based, - strand has from > to
            if lo > length:         # starts in the second copy: already found
                n_second += 1
                continue
            if hi - lo + 1 > length:
                n_long += 1
                continue
            key = (acc, cm, strand, lo - 1, hi - 1)
            if key in seen:
                continue
            seen.add(key)
            hits.append((cluster, acc, cm, lo - 1, hi - 1, strand, score, evalue))
    n_found = len(hits)
    hits, dropped = resolve_overlaps(hits, {a: v[1] for a, v in seqs.items()},
                                     max_overlap)
    print(f"{tbl}: {n_lines} hits, {n_eval} over E {max_evalue:g}, {n_second} "
          f"starting in the second copy, {n_long} longer than the circle, "
          f"{n_found - len(hits)} resolved to a better model, {len(hits)} kept")
    for cm, n in sorted(dropped.items(), key=lambda x: -x[1]):
        print(f"  {cm}\t{n} hits dropped for a lower E-value model at the same site")
    return hits


def write_gffs(hits, seqs, clusters, clusters_dir, summary_path):
    by_cluster = {c: [] for c in clusters}
    for hit in hits:
        by_cluster[hit[0]].append(hit)

    n_wrap = 0
    for cluster in clusters:
        path = os.path.join(clusters_dir, f"cluster{cluster}.rbz.gff")
        with open(path, "w") as f:
            print("##gff-version 3", file=f)
            print(f"# ribozyme CM hits of cluster{cluster}.fna, from cmsearch of the "
                  "doubled\n# sequences. A hit crossing the origin is two lines with "
                  "one ID.", file=f)
            for i, (_, acc, cm, lo, hi, strand, score, evalue) in enumerate(
                    sorted(by_cluster[cluster], key=lambda h: (h[1], h[3])), 1):
                length = seqs[acc][1]
                feat_id = f"{acc}_rbz{i}"
                attrs = f"ID={feat_id};Name={cm};evalue={evalue:g}"
                segments = [(lo, hi)]
                if hi >= length:                    # wraps the origin
                    segments = [(lo, length - 1), (0, hi - length)]
                    n_wrap += 1
                for first, last in segments:
                    print(acc, SOURCE, TYPE, first + 1, last + 1, f"{score:g}",
                          strand, ".", attrs, sep="\t", file=f)

    with open(summary_path, "w") as f:
        print("cluster", "acc", "cm", "start", "end", "strand", "score", "evalue",
              "wraps_origin", sep="\t", file=f)
        for cluster, acc, cm, lo, hi, strand, score, evalue in sorted(hits):
            length = seqs[acc][1]
            print(cluster, acc, cm, lo + 1, hi % length + 1, strand, f"{score:g}",
                  f"{evalue:g}", "yes" if hi >= length else "no", sep="\t", file=f)

    n_clusters = sum(1 for c in clusters if by_cluster[c])
    cms = {}
    for hit in hits:
        cms[hit[2]] = cms.get(hit[2], 0) + 1
    print(f"{len(hits)} ribozyme hits in {n_clusters} of {len(clusters)} clusters, "
          f"{n_wrap} crossing the origin")
    for cm, n in sorted(cms.items(), key=lambda x: -x[1]):
        n_cl = len({h[0] for h in hits if h[2] == cm})
        print(f"  {cm}\t{n} hits in {n_cl} clusters")
    print(f"{summary_path}")


def main():
    args = parse_args()
    seqs, clusters = read_clusters(args.clusters_dir)
    if args.doubled:
        write_doubled(seqs, args.doubled)
        return
    hits = read_hits(args.tbl, seqs, args.max_evalue, args.max_overlap)
    summary = args.summary or os.path.join(args.clusters_dir, os.pardir,
                                           "ribozymes.tsv")
    write_gffs(hits, seqs, clusters, args.clusters_dir, summary)


if __name__ == "__main__":
    main()
