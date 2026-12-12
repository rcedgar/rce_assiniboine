#!/usr/bin/env python3
"""Do the superclusters split families? Count neighbours of MSA cluster centers
that circuclust -cluster put in a different supercluster.

Inputs: the circuclust -cluster -tsvout that defined the superclusters, the
clusters.tsv from collect_msa_clusters.py (columns cluster, sc, center), and
circuclust -search -tsvout of the centers against all clustered sequences.
A hit is a neighbour; it is outside if its supercluster centroid differs from the
center's. Self hits are ignored.

    python3 check_supercluster_boundaries.py sc.tsv clusters.tsv centers_vs_all.tsv
"""

import csv
import sys


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    sc_tsv, clusters_tsv, hits_tsv = sys.argv[1:]
    centroid_of = {}
    with open(sc_tsv) as f:
        for line in f:
            fields = line.rstrip("\r\n").split("\t")
            acc = fields[1].split()[0]
            centroid_of[acc] = acc if fields[0] == "C" else fields[2].split()[0]

    with open(clusters_tsv) as f:
        centers = {row["center"]: row["cluster"]
                   for row in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)}

    n_hits = n_out = 0
    clusters_with_out = set()
    with open(hits_tsv) as f:
        for line in f:
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] != "H":
                continue
            q, t = fields[1].split()[0], fields[2].split()[0]
            if q == t or q not in centers:
                continue
            n_hits += 1
            if centroid_of[q] != centroid_of[t]:
                n_out += 1
                clusters_with_out.add(centers[q])
    print(f"{len(centers)} centers, {n_hits} neighbours, {n_out} "
          f"({100 * n_out / max(1, n_hits):.1f}%) in a different supercluster, "
          f"{len(clusters_with_out)} clusters "
          f"({100 * len(clusters_with_out) / max(1, len(centers)):.1f}%) affected")


if __name__ == "__main__":
    main()
