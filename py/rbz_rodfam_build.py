#!/usr/bin/env python3
"""Build diverse background families from rod-like ROD cluster members.

Members of a ROD 70% cluster all sit >= 70% identical to their centroid, so
eleven members taken as they come reproduce the first background's failure: a
near-identical family finds consensus structure everywhere and is harder to
beat for reasons that have nothing to do with ribozymes.

dez's families are not thresholded, they are farthest-first diverse selections,
which is why they have a median of 11 members. This builds the background the
same way, reusing pick_members from msa_diverse_clusters so the construction is
identical rather than merely similar. Its docstring guarantees the part that
matters here: any prefix of the farthest-first list is itself a diverse subset,
so the first K are the K most spread-out members available.

The 70% recruitment floor means identity cannot reach dez's 0.689. Roughly 0.75
to 0.80 is the floor, about where the current background sits at 0.762.
"""

import argparse
import os
import subprocess
import sys
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from msa_diverse_clusters import read_matrix, pick_members   # noqa: E402


class Sel:
    """The few fields pick_members reads off an argparse namespace."""
    def __init__(self, full_id, max_id):
        self.full_id = full_id
        self.max_id = max_id


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--members-fa", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--members", type=int, default=11,
                   help="members per family (dez median)")
    p.add_argument("--search-id", type=float, default=0.6)
    p.add_argument("--full-id", type=float, default=90.0)
    p.add_argument("--max-id", type=float, default=97.0)
    p.add_argument("--jobs", type=int, default=16)
    return p.parse_args()


def build_one(job):
    cl, recs, args = job
    d = os.path.join(args.outdir, "work")
    fa = os.path.join(d, f"c{cl}.fa")
    with open(fa, "w") as fh:
        for lab, seq in recs:
            print(f">{lab}\n{seq}", file=fh)

    tsv = os.path.join(d, f"c{cl}.tsv")
    r = subprocess.run(
        ["circuclust", "-search", fa, "-db", fa, "-id", str(args.search_id),
         "-maxaccepts", "100000", "-maxrejects", "100000", "-threads", "1",
         "-tsvout", tsv], capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(tsv):
        return (cl, None, "search failed")

    index, descs, ids, minus = read_matrix(tsv)
    if len(index) < args.members:
        return (cl, None, f"only {len(index)} in the matrix")

    # Centre on the most central member, then spread out from it.
    center = int(np.argmax(ids.mean(axis=1)))
    hood = np.arange(len(index))
    members = pick_members(ids, center, hood, Sel(args.full_id, args.max_id))
    if len(members) < args.members:
        return (cl, None, f"only {len(members)} diverse of {len(index)}")

    picked = [m[0] for m in members[:args.members]]
    by_lab = dict(recs)
    sub = ids[np.ix_(picked, picked)]
    iu = np.triu_indices(len(picked), 1)
    mean_id = float(sub[iu].mean())

    out = os.path.join(args.outdir, f"cluster{cl}.fna")
    with open(out, "w") as fh:
        for i in picked:
            lab = index[i]
            print(f">{lab}\n{by_lab[lab]}", file=fh)
    return (cl, mean_id, None)


def main():
    args = parse_args()
    os.makedirs(os.path.join(args.outdir, "work"), exist_ok=True)

    byc, lab, seq = {}, None, []
    with open(args.members_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                if lab:
                    byc.setdefault(lab.split("|")[0], []).append(
                        (lab.split("|", 1)[1], "".join(seq)))
                lab = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip())
    if lab:
        byc.setdefault(lab.split("|")[0], []).append(
            (lab.split("|", 1)[1], "".join(seq)))
    print(f"{len(byc):,} clusters, {sum(len(v) for v in byc.values()):,} members",
          flush=True)

    jobs = [(c, v, args) for c, v in byc.items() if len(v) >= args.members]
    print(f"{len(jobs):,} with >= {args.members} members", flush=True)

    ok, fail, idents = 0, {}, []
    with Pool(args.jobs) as pool:
        for cl, mean_id, why in pool.imap_unordered(build_one, jobs, chunksize=4):
            if why:
                fail[why.split(" of ")[0].rsplit(" ", 1)[0]] = \
                    fail.get(why.split(" of ")[0].rsplit(" ", 1)[0], 0) + 1
            else:
                ok += 1
                idents.append(mean_id)
    print(f"built {ok:,} families of {args.members}")
    if fail:
        print("  not built:")
        for k, v in sorted(fail.items(), key=lambda kv: -kv[1]):
            print(f"    {k}: {v}")
    if idents:
        idents.sort()
        n = len(idents)
        print(f"  within-family identity: q1 {idents[n//4]:.1f}  "
              f"median {idents[n//2]:.1f}  q3 {idents[3*n//4]:.1f}"
              f"   (dez 68.9, current background 76.2)")


if __name__ == "__main__":
    main()
