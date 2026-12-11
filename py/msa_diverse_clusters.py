#!/usr/bin/env python3
"""Greedily extract diverse clusters for multiple alignment from all-vs-all identities.

Input is circuclust -search -tsvout: H, query, target, pctid, offset, strand.
It must be a true all-vs-all; a missing pair is taken to be below the search
threshold. Needs numpy (conda env std).

Method
  1. The neighborhood of a center c is every remaining sequence with
     identity >= --min_id to c.
  2. Members are picked from the neighborhood farthest-first, starting at c:
     the next member is the one whose nearest already-picked member has the
     lowest identity. Picking stops when every sequence left is > --max_id to
     some member; those are "redundant". So any prefix of the member list
     (column rank) is itself a diverse subset.
  3. Each member has weight 1 if its nearest earlier member is <= --full_id,
     falling linearly to 0 at --max_id. Effective size = sum of weights.
  4. The center with the largest effective size wins. Its members and redundant
     sequences are eliminated, and the process repeats. Centers with fewer
     than --min_size members are not eligible.

The center is chosen for diversity and is often peripheral. The centroid is the
member to align or rotate the others to: fewest missing identities to the other
members, then highest mean identity. Redundant sequences are not counted.

Overlap: a sequence >= --min_id to the center of a cluster, but eliminated by
an earlier cluster.

Outputs: PREFIX.clusters.tsv, PREFIX.members.tsv, PREFIX.overlaps.tsv
"""

import argparse
import sys

import numpy as np

BINS = [0, 50, 60, 70, 80, 85, 90, 95, 97, 100.01]
BIN_NAMES = ["lt50", "50-60", "60-70", "70-80", "80-85", "85-90", "90-95",
             "95-97", "ge97"]


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tsv")
    p.add_argument("prefix", help="output filename prefix")
    p.add_argument("--min_id", type=float, default=80,
                   help="min %% identity of a member to the center (default 80)")
    p.add_argument("--full_id", type=float, default=90,
                   help="members this far from all others get full weight (default 90)")
    p.add_argument("--max_id", type=float, default=97,
                   help="above this a sequence is redundant (default 97)")
    p.add_argument("--min_size", type=int, default=4,
                   help="min number of non-redundant members (default 4)")
    args = p.parse_args()
    if not 0 < args.min_id <= args.full_id < args.max_id <= 100:
        p.error("need 0 < min_id <= full_id < max_id <= 100")
    if args.min_size < 1:
        p.error("need min_size >= 1")
    return args


def read_matrix(path):
    """Accessions, descriptions, symmetric identity matrix (0 = no hit), strands."""
    index = {}
    descs = []
    hits = []

    def get_index(label):
        acc, _, desc = label.partition(" ")
        if acc not in index:
            index[acc] = len(index)
            descs.append(desc)
        return index[acc]

    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if fields[0] != "H":
                continue
            hits.append((get_index(fields[1]), get_index(fields[2]),
                         float(fields[3]), fields[5]))
    n = len(index)
    ids = np.zeros((n, n))
    minus = np.zeros((n, n), dtype=bool)
    for q, t, pctid, strand in hits:
        if pctid > ids[q, t]:
            ids[q, t] = pctid
            minus[q, t] = strand == "-"

    # A hit cap (-maxaccepts) leaves many pairs reported in one direction only.
    found = ids > 0
    one_way = np.count_nonzero(found & ~found.T)
    pairs = np.count_nonzero(np.triu(found | found.T, 1))
    if pairs and one_way / pairs > 0.05:
        print(f"WARNING: {one_way} of {pairs} pairs were reported in one direction "
              "only. The search probably hit -maxaccepts, so missing pairs are "
              "not low identity and the clusters will be wrong.", file=sys.stderr)

    use_t = ids.T > ids
    ids = np.where(use_t, ids.T, ids)
    minus = np.where(use_t, minus.T, minus)
    np.fill_diagonal(ids, 100)
    np.fill_diagonal(minus, False)
    return list(index), descs, ids, minus


def pick_members(ids, center, hood, args):
    """Farthest-first members of hood: [(seq, nearest identity, weight)]."""
    members = [(center, 0.0, 1.0)]
    nearest = ids[center, hood].copy()
    nearest[hood == center] = 101
    while True:
        k = int(np.argmin(nearest))
        pctid = float(nearest[k])
        if pctid > args.max_id:
            return members
        weight = (args.max_id - pctid) / (args.max_id - args.full_id)
        members.append((int(hood[k]), pctid, min(1.0, weight)))
        np.maximum(nearest, ids[hood[k], hood], out=nearest)
        nearest[k] = 101


def best_cluster(ids, alive, args):
    """(center, hood, members) with largest effective size, or None."""
    best = None
    best_key = None
    for center in np.flatnonzero(alive):
        hood = np.flatnonzero(alive & (ids[center] >= args.min_id))
        if len(hood) < args.min_size:
            continue
        # Effective size cannot exceed len(hood)
        if best_key is not None and len(hood) < best_key[0]:
            continue
        members = pick_members(ids, center, hood, args)
        if len(members) < args.min_size:
            continue
        # Ties: more members, then the more central center
        key = (round(sum(m[2] for m in members), 6), len(members),
               float(ids[center, hood].mean()))
        if best_key is None or key > best_key:
            best_key = key
            best = (int(center), hood, members)
    return best


def pick_centroid(ids, picked):
    """(seq, missing, mean, min) over identities to the other members found."""
    best = None
    for s in picked:
        row = ids[s, picked[picked != s]]
        found = row[row > 0]
        if len(found) == 0:
            continue
        key = (-(len(row) - len(found)), float(found.mean()))
        if best is None or key > best[0]:
            best = (key, int(s), float(found.min()))
    if best is None:  # single member
        return int(picked[0]), 0, 100.0, 100.0
    (neg_missing, mean), s, lowest = best
    return s, -neg_missing, mean, lowest


def main():
    args = parse_args()
    accs, descs, ids, minus = read_matrix(args.tsv)
    n = len(accs)
    alive = np.ones(n, dtype=bool)
    owner = np.zeros(n, dtype=int)   # cluster number, 0 = none
    center_of = {}
    role = [""] * n
    n_overlaps = 0

    with open(args.prefix + ".clusters.tsv", "w") as fc, \
         open(args.prefix + ".members.tsv", "w") as fm, \
         open(args.prefix + ".overlaps.tsv", "w") as fo:
        print("cluster", "eff_size", "members", "redundant", "overlaps",
              "overlaps_novel", "center", "centroid", "centroid_missing",
              "centroid_mean_pctid", "centroid_min_pctid", "min_pctid", "median_pctid",
              *("pairs_" + b for b in BIN_NAMES), "center_desc", sep="\t", file=fc)
        print("cluster", "acc", "role", "rank", "weight", "pctid_center",
              "nearest_acc", "nearest_pctid", "strand", "desc", sep="\t", file=fm)
        print("cluster", "center", "acc", "pctid_center", "nearest_member_pctid",
              "novel", "owner_cluster", "owner_role", "owner_center",
              "pctid_owner_center", "desc", sep="\t", file=fo)

        cluster = 0
        while True:
            found = best_cluster(ids, alive, args)
            if found is None:
                break
            center, hood, members = found
            cluster += 1
            center_of[cluster] = center
            picked = np.array([m[0] for m in members])
            redundant = np.setdiff1d(hood, picked)
            redundant = redundant[np.argsort(-ids[center, redundant], kind="stable")]

            # Overlaps, before this cluster's own sequences are eliminated
            over = np.flatnonzero(~alive & (ids[center] >= args.min_id))
            over = over[np.argsort(-ids[center, over], kind="stable")]
            novel = 0
            for s in over:
                near = ids[s, picked].max()
                is_novel = near <= args.max_id
                novel += is_novel
                own = center_of[owner[s]]
                print(cluster, accs[center], accs[s], f"{ids[center, s]:.1f}",
                      f"{near:.1f}", "yes" if is_novel else "no", owner[s], role[s],
                      accs[own], f"{ids[own, s]:.1f}", descs[s], sep="\t", file=fo)
            n_overlaps += len(over)

            for rank, (s, pctid, weight) in enumerate(members, 1):
                role[s] = "center" if rank == 1 else "member"
                near_acc, near_id = ".", "."
                if rank > 1:
                    earlier = picked[:rank - 1]
                    near_acc = accs[earlier[np.argmax(ids[s, earlier])]]
                    near_id = f"{pctid:.1f}"
                print(cluster, accs[s], role[s], rank, f"{weight:.3f}",
                      f"{ids[center, s]:.1f}", near_acc, near_id,
                      "-" if minus[center, s] else "+", descs[s], sep="\t", file=fm)
            for s in redundant:
                role[s] = "redundant"
                k = np.argmax(ids[s, picked])
                print(cluster, accs[s], role[s], ".", "0.000",
                      f"{ids[center, s]:.1f}", accs[picked[k]],
                      f"{ids[s, picked[k]]:.1f}",
                      "-" if minus[center, s] else "+", descs[s], sep="\t", file=fm)

            sub = ids[np.ix_(picked, picked)][np.triu_indices(len(picked), 1)]
            hist = np.histogram(sub, bins=BINS)[0]
            # 0 means no hit, i.e. below the search threshold
            min_id = f"{sub.min():.1f}" if len(sub) and sub.min() > 0 else "lt_search"
            med_id = f"{np.median(sub):.1f}" if len(sub) else "."
            eff = sum(m[2] for m in members)
            cen, cen_missing, cen_mean, cen_min = pick_centroid(ids, picked)
            print(cluster, f"{eff:.1f}", len(members), len(redundant), len(over),
                  novel, accs[center], accs[cen], cen_missing, f"{cen_mean:.1f}",
                  f"{cen_min:.1f}", min_id, med_id, *hist, descs[center],
                  sep="\t", file=fc)

            alive[hood] = False
            owner[hood] = cluster

    print(f"min_id {args.min_id:g}: {cluster} clusters, "
          f"{sum(r in ('center', 'member') for r in role)} members, "
          f"{role.count('redundant')} redundant, "
          f"{np.count_nonzero(alive)} of {n} sequences unassigned, "
          f"{n_overlaps} overlaps")


if __name__ == "__main__":
    main()
