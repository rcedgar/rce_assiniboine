#!/usr/bin/env python3
"""An objective metric on clusters: how much independent evidence does each carry?

The question. msa_diverse_clusters.py costs a full all-vs-all; circuclust
-cluster does not. Is the extra cost buying anything? Pairwise identity
histograms do not settle it: the two methods' top clusters have nearly the same
identity spread. We need a metric that is external to both methods and that is
tied to what the clusters are actually used for.

The metric. Every cluster alignment in this pipeline is turned into a profile
HMM, and HMMER reports eff_nseq for each: the effective number of sequences
remaining after redundant ones are downweighted, obtained by entropy-weighting
the alignment to a target information content per position. It answers "how many
independent observations of this family do I really have", which is exactly what
sets the power to detect a conserved structure. Twenty near-identical sequences
are close to one observation; twenty divergent ones are close to twenty.

Two circularities are avoided deliberately:

  - Not eff_size. That is the objective msa_diverse_clusters maximises, so
    scoring with it would be rigged. eff_nseq is computed by HMMER along a
    different route and knows nothing about how the cluster was built.
  - Not a count of clusters, nor "is a family intact". A family is whatever the
    clustering says it is, so those are definitions, not measurements.

What is compared. Every cluster with at least 8 members from each method, built
from the same 10,944 dereplicated circles at the same 60% threshold, rotated and
aligned the same way. Totals matter more than any single cluster: the question
is how much independent evidence the whole dataset yields under each method.
"""

import argparse
import csv
import os
import re
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

GAPS = set("-.~")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--nr97", default="dez_denovo/dez.nr97.fa")
    p.add_argument("--uclust", default="dez_cluster_quality/uclust60.tsv")
    p.add_argument("--members", default="dez_denovo/min_id60/dez.members.tsv")
    p.add_argument("--afa-dir", default="dez_denovo/min_id60/clusters")
    p.add_argument("--circuclust", default="circuclust")
    p.add_argument("--muscle", default="muscle3")
    p.add_argument("--hmmbuild", default=os.path.expanduser(
        "~/miniconda3/envs/std/bin/hmmbuild"))
    p.add_argument("--min-size", type=int, default=8)
    p.add_argument("--jobs", type=int, default=16)
    p.add_argument("--outdir", default="dez_cluster_quality")
    return p.parse_args()


def read_fasta(path):
    names, seqs, cur = [], [], []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            names.append(line[1:].split()[0])
            cur = []
        elif line:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return names, seqs


def eff_nseq(afa, hmmbuild, workdir, tag):
    """Build a profile HMM and return HMMER's effective sequence count."""
    hmm = os.path.join(workdir, f"{tag}.hmm")
    log = os.path.join(workdir, f"{tag}.build.log")
    r = subprocess.run([hmmbuild, "--dna", "-o", log, hmm, afa],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if r.returncode != 0:
        return None, None, None
    for line in open(log):
        f = line.split()
        # For a DNA model the columns are:
        #   idx name nseq alen mlen W eff_nseq re/pos description
        # Note the W (window length) column, which protein models lack; reading
        # field 5 gets W, not eff_nseq, and W runs into the thousands.
        if len(f) >= 8 and f[0].isdigit():
            try:
                return int(f[2]), int(f[4]), float(f[6])
            except ValueError:
                continue
    return None, None, None


def build_one(job):
    """Rotate a UCLUST cluster to its centroid and align it, as the pipeline does."""
    tag, centroid, members, fa_in, args_d = job
    d = args_d["workdir"]
    afa = os.path.join(d, f"{tag}.afa")
    if os.path.exists(afa) and os.path.getsize(afa) > 0:
        return tag, afa
    q = os.path.join(d, f"{tag}.q.fa")
    db = os.path.join(d, f"{tag}.db.fa")
    rot = os.path.join(d, f"{tag}.rot.fa")
    tsv = os.path.join(d, f"{tag}.tsv")
    seqs = fa_in
    with open(db, "w") as f:
        f.write(f">{centroid}\n{seqs[centroid]}\n")
    with open(q, "w") as f:
        for m in members:
            if m != centroid:
                f.write(f">{m}\n{seqs[m]}\n")
    try:
        subprocess.run([args_d["circuclust"], "-search", q, "-db", db,
                        "-tsvout", tsv, "-rotated", rot], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        rn, rs = read_fasta(rot)
        with open(q, "w") as f:
            f.write(f">{centroid}\n{seqs[centroid]}\n")
            for nm, sq in zip(rn, rs):
                f.write(f">{nm}\n{sq}\n")
        subprocess.run([args_d["muscle"], "-in", q, "-out", afa,
                        "-maxiters", "2", "-quiet"], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except subprocess.CalledProcessError:
        return tag, None
    return tag, afa


def main():
    args = parse_args()
    work = os.path.join(args.outdir, "effn")
    os.makedirs(work, exist_ok=True)

    names, s = read_fasta(args.nr97)
    seqs = dict(zip(names, s))

    uc = defaultdict(list)
    for line in open(args.uclust):
        f = line.rstrip("\n").split("\t")
        if not f:
            continue
        if f[0] == "C":
            uc[f[1]].append(f[1])
        elif f[0] == "H" and len(f) >= 3:
            uc[f[2]].append(f[1])
    uc = {c: m for c, m in uc.items() if len(m) >= args.min_size}
    print(f"uclust clusters with >= {args.min_size} members: {len(uc)}")

    jobs = []
    ad = dict(workdir=work, circuclust=args.circuclust, muscle=args.muscle)
    for i, (cen, mem) in enumerate(sorted(uc.items(), key=lambda kv: -len(kv[1])), 1):
        jobs.append((f"uc{i:04d}", cen, mem, seqs, ad))
    built = {}
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        for n, (tag, afa) in enumerate(ex.map(build_one, jobs), 1):
            built[tag] = afa
            if n % 20 == 0:
                print(f"  built {n}/{len(jobs)}")

    rows = []
    for tag, cen, mem, _, _ in jobs:
        afa = built.get(tag)
        if not afa:
            continue
        n, mlen, eff = eff_nseq(afa, args.hmmbuild, work, tag)
        if eff is not None:
            rows.append(dict(method="uclust", cluster=tag, n=n, mlen=mlen, eff=eff))

    dv = defaultdict(list)
    for r in csv.DictReader(open(args.members), delimiter="\t"):
        if r["role"] != "redundant":
            dv[r["cluster"]].append(r["acc"])
    print(f"diverse clusters: {len(dv)}")
    for c in sorted(dv, key=lambda k: int(k)):
        afa = os.path.join(args.afa_dir, f"cluster{c}.afa")
        if not os.path.exists(afa):
            continue
        n, mlen, eff = eff_nseq(afa, args.hmmbuild, work, f"dv{int(c):04d}")
        if eff is not None:
            rows.append(dict(method="diverse", cluster=c, n=n, mlen=mlen, eff=eff))

    out = os.path.join(args.outdir, "eff_nseq.tsv")
    with open(out, "w") as f:
        print("method\tcluster\tn_seqs\tmodel_len\teff_nseq", file=f)
        for r in rows:
            print(f"{r['method']}\t{r['cluster']}\t{r['n']}\t{r['mlen']}\t"
                  f"{r['eff']:.3f}", file=f)
    print(f"\nwrote {out}")

    print(f"\n{'method':<9}{'clusters':>9}{'sequences':>11}{'total eff_nseq':>16}"
          f"{'mean eff':>10}{'best eff':>10}{'eff/seq':>9}")
    for m in ("uclust", "diverse"):
        g = [r for r in rows if r["method"] == m]
        if not g:
            continue
        tot = sum(r["eff"] for r in g)
        nseq = sum(r["n"] for r in g)
        print(f"{m:<9}{len(g):>9}{nseq:>11}{tot:>16.1f}"
              f"{tot / len(g):>10.2f}{max(r['eff'] for r in g):>10.2f}"
              f"{tot / nseq:>9.3f}")

    print("\ntop 8 clusters by eff_nseq:")
    print(f"  {'method':<9}{'cluster':>9}{'n_seqs':>8}{'eff_nseq':>10}")
    for r in sorted(rows, key=lambda r: -r["eff"])[:8]:
        print(f"  {r['method']:<9}{r['cluster']:>9}{r['n']:>8}{r['eff']:>10.2f}")


if __name__ == "__main__":
    main()
