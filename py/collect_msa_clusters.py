#!/usr/bin/env python3
"""Collect the MSA clusters of every supercluster and number them globally.

For each SUPERDIR/scN.clusters.tsv from msa_diverse_clusters.py, with rotated
FASTAs in SUPERDIR/scN_rotated/ from msa_rotate_clusters.py, all clusters are
sorted by eff_size (descending, then members, then supercluster and local id) and
copied to OUTDIR/clusterM.fna, M = 1, 2, ... in that order.

Outputs:
  OUTDIR/clusterM.fna   rotated members, as in scN_rotated/clusterK.fa
  CLUSTERS_TSV          cluster (global id), sc, local, then the columns of
                        scN.clusters.tsv except cluster
  ROTATE_TSV            the rotate.tsv files merged, cluster renumbered globally,
                        with sc and local columns added

    python3 collect_msa_clusters.py SUPERDIR OUTDIR CLUSTERS_TSV ROTATE_TSV
"""

import argparse
import csv
import glob
import os
import re
import shutil
import sys


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("superdir")
    p.add_argument("outdir")
    p.add_argument("clusters_tsv")
    p.add_argument("rotate_tsv")
    return p.parse_args()


def read_tsv(path):
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        return reader.fieldnames, list(reader)


def main():
    args = parse_args()
    paths = glob.glob(os.path.join(args.superdir, "sc*.clusters.tsv"))
    if not paths:
        sys.exit(f"no sc*.clusters.tsv in {args.superdir}")

    clusters = []
    columns = None
    for path in paths:
        sc = int(re.fullmatch(r"sc(\d+)\.clusters\.tsv", os.path.basename(path)).group(1))
        fields, rows = read_tsv(path)
        if columns is None:
            columns = [c for c in fields if c != "cluster"]
        for row in rows:
            clusters.append((sc, int(row["cluster"]), row))
    clusters.sort(key=lambda c: (-float(c[2]["eff_size"]), -int(c[2]["members"]),
                                 c[0], c[1]))

    os.makedirs(args.outdir, exist_ok=True)
    global_id = {}
    with open(args.clusters_tsv, "w") as f:
        print("cluster", "sc", "local", *columns, sep="\t", file=f)
        for m, (sc, k, row) in enumerate(clusters, 1):
            global_id[sc, k] = m
            src = os.path.join(args.superdir, f"sc{sc}_rotated", f"cluster{k}.fa")
            if not os.path.exists(src):
                sys.exit(f"missing {src}")
            shutil.copyfile(src, os.path.join(args.outdir, f"cluster{m}.fna"))
            print(m, sc, k, *(row[c] for c in columns), sep="\t", file=f)

    rot_rows = []
    rot_columns = None
    for sc in sorted({sc for sc, _, _ in clusters}):
        fields, rows = read_tsv(os.path.join(args.superdir, f"sc{sc}_rotated",
                                             "rotate.tsv"))
        rot_columns = [c for c in fields if c != "cluster"]
        for row in rows:
            rot_rows.append((global_id[sc, int(row["cluster"])], sc, row))
    rot_rows.sort(key=lambda r: r[0])    # stable: rank order within a cluster
    with open(args.rotate_tsv, "w") as f:
        print("cluster", "sc", "local", *rot_columns, sep="\t", file=f)
        for m, sc, row in rot_rows:
            print(m, sc, row["cluster"], *(row[c] for c in rot_columns),
                  sep="\t", file=f)

    n_members = sum(int(row["members"]) for _, _, row in clusters)
    print(f"{len(clusters)} clusters from {len(paths)} superclusters, "
          f"{n_members} members")


if __name__ == "__main__":
    main()
