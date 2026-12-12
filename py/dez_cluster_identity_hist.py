#!/usr/bin/env python3
"""Why the all-vs-all cluster construction is needed: identity spread and family coherence.

An alignment is useful for measuring conservation only if it is large, diverse
AND alignable, and those goals pull against each other. Pile up near-identical
sequences and everything looks conserved; spread too far and nucleotide
similarity cannot align them at all.

Compares each method's own top five clusters, from the same 10,944 dereplicated
circles at the same 60% threshold:

  left   circuclust -cluster -id 0.6, ranked by member count. UCLUST-style:
         a sequence joins the first centroid it matches, so the centroid is
         whatever input order supplied.
  right  msa_diverse_clusters.py --min_id 60, ranked by eff_size. Every
         surviving sequence is tried as a center and the one whose ball carries
         the most diversity-weighted mass wins.

Identities are measured from the multiple alignments, not from the all-vs-all
table. This matters: the all-vs-all was run at -id 0.6, so it cannot resolve
anything below 60%, which is where most member pairs of a large cluster sit.
Each UCLUST cluster is rotated to its centroid and aligned with muscle3 here,
exactly as bash/dez_denovo.bash does for the diverse clusters, so the two sides
differ only in how their membership was chosen.

Pairwise identity is computed over columns where both sequences are ungapped.
"""

import argparse
import csv
import math
import os
import subprocess
import sys
from collections import defaultdict

BIN_EDGES = [50, 55, 60, 65, 70, 75, 80, 85, 90]
BIN_NAMES = ["<50", "50-55", "55-60", "60-65", "65-70", "70-75", "75-80",
             "80-85", "85-90", ">=90"]
GAPS = set("-.~")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--nr97", default="dez_denovo/dez.nr97.fa")
    p.add_argument("--uclust", default="dez_cluster_quality/uclust60.tsv")
    p.add_argument("--members", default="dez_denovo/min_id60/dez.members.tsv")
    p.add_argument("--clusters", default="dez_denovo/min_id60/dez.clusters.tsv")
    p.add_argument("--afa-dir", default="dez_denovo/min_id60/clusters")
    p.add_argument("--circuclust", default="circuclust")
    p.add_argument("--muscle", default="muscle3")
    p.add_argument("--top", type=int, default=5)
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


def read_uclust(path):
    """centroid -> [members]. -cluster rows are H query target strand pctid offset."""
    cl = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if not f:
            continue
        if f[0] == "C":
            cl[f[1]].append(f[1])
        elif f[0] == "H" and len(f) >= 3:
            cl[f[2]].append(f[1])
    return cl


def build_uclust_msa(centroid, members, seqs, args, tag):
    """Rotate members to the centroid with circuclust, then align with muscle3."""
    d = os.path.join(args.outdir, "uclust_msa")
    os.makedirs(d, exist_ok=True)
    afa = os.path.join(d, f"{tag}.afa")
    if os.path.exists(afa) and os.path.getsize(afa) > 0:
        return afa
    q = os.path.join(d, f"{tag}.q.fa")
    db = os.path.join(d, f"{tag}.db.fa")
    rot = os.path.join(d, f"{tag}.rot.fa")
    tsv = os.path.join(d, f"{tag}.tsv")
    with open(db, "w") as f:
        f.write(f">{centroid}\n{seqs[centroid]}\n")
    with open(q, "w") as f:
        for m in members:
            if m != centroid:
                f.write(f">{m}\n{seqs[m]}\n")
    subprocess.run([args.circuclust, "-search", q, "-db", db, "-tsvout", tsv,
                    "-rotated", rot], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    rn, rs = read_fasta(rot)
    with open(q, "w") as f:                      # reuse as the muscle input
        f.write(f">{centroid}\n{seqs[centroid]}\n")
        for nm, sq in zip(rn, rs):
            f.write(f">{nm}\n{sq}\n")
    subprocess.run([args.muscle, "-in", q, "-out", afa, "-maxiters", "2",
                    "-quiet"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return afa


def pair_identities(names, seqs):
    """% identity over columns where both sequences are ungapped"""
    out = []
    n = len(seqs)
    for i in range(n):
        a = seqs[i]
        for j in range(i + 1, n):
            b = seqs[j]
            same = cols = 0
            for x, y in zip(a, b):
                if x in GAPS or y in GAPS:
                    continue
                cols += 1
                if x.upper() == y.upper():
                    same += 1
            out.append(100.0 * same / cols if cols else 0.0)
    return out


def histogram(vals):
    counts = [0] * len(BIN_NAMES)
    for v in vals:
        slot = len(BIN_EDGES)
        for e, edge in enumerate(BIN_EDGES):
            if v < edge:
                slot = e
                break
        counts[slot] += 1
    n = len(vals) or 1
    return [c / n for c in counts]


def balance(frac):
    h = -sum(p * math.log(p) for p in frac if p > 0)
    return h / math.log(len(frac))


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    names, s = read_fasta(args.nr97)
    seqs = dict(zip(names, s))

    uc = read_uclust(args.uclust)
    uc_top = sorted(uc.items(), key=lambda kv: -len(kv[1]))[:args.top]

    mem = defaultdict(list)
    for r in csv.DictReader(open(args.members), delimiter="\t"):
        if r["role"] != "redundant":
            mem[r["cluster"]].append(r["acc"])
    order = [r["cluster"] for r in
             csv.DictReader(open(args.clusters), delimiter="\t")]

    rows = []
    for i, (cen, members) in enumerate(uc_top, 1):
        afa = build_uclust_msa(cen, members, seqs, args, f"uc{i}")
        nm, sq = read_fasta(afa)
        vals = pair_identities(nm, sq)
        rows.append(dict(method="uclust", label=f"UCLUST #{i}", n=len(nm),
                         frac=histogram(vals), vals=vals))
        print(f"  uclust #{i}: {len(nm)} members, {len(vals)} pairs")

    for i, c in enumerate(order[:args.top], 1):
        afa = os.path.join(args.afa_dir, f"cluster{c}.afa")
        nm, sq = read_fasta(afa)
        vals = pair_identities(nm, sq)
        rows.append(dict(method="diverse", label=f"diverse #{i}", n=len(nm),
                         frac=histogram(vals), vals=vals))
        print(f"  diverse #{i} (cluster {c}): {len(nm)} members, {len(vals)} pairs")

    tsv = os.path.join(args.outdir, "identity_hist_msa.tsv")
    with open(tsv, "w") as f:
        print("method\tlabel\tn_members\tn_pairs\tmedian_pctid\tbalance\t"
              + "\t".join(BIN_NAMES), file=f)
        for r in rows:
            v = sorted(r["vals"])
            med = v[len(v) // 2] if v else 0.0
            print(f"{r['method']}\t{r['label']}\t{r['n']}\t{len(r['vals'])}\t"
                  f"{med:.1f}\t{balance(r['frac']):.4f}\t"
                  + "\t".join(f"{x:.4f}" for x in r["frac"]), file=f)
    print(f"wrote {tsv}")
    plot(rows, args)


def plot(rows, args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import statistics

    uc = [r for r in rows if r["method"] == "uclust"]
    dv = [r for r in rows if r["method"] == "diverse"]
    nrow = max(len(uc), len(dv))
    fig, ax = plt.subplots(nrow, 2, figsize=(11.5, 2.05 * nrow),
                           sharex=True, sharey=True)
    x = range(len(BIN_NAMES))
    titles = ("circuclust -cluster -id 0.6\n(centroid = input order)",
              "msa_diverse_clusters.py --min_id 60\n(center = max diversity-weighted mass)")
    colors = ("#b5651d", "#1f6f8b")
    for col, (grp, colour) in enumerate(zip((uc, dv), colors)):
        for row in range(nrow):
            a = ax[row][col]
            if row >= len(grp):
                a.axis("off")
                continue
            r = grp[row]
            a.bar(x, [100 * v for v in r["frac"]], color=colour, width=0.78)
            a.axhline(100.0 / len(BIN_NAMES), ls="--", lw=0.9, color="0.45")
            a.axvline(2.5, ls=":", lw=1.0, color="0.25")
            a.set_ylabel("% of pairs", fontsize=8)
            med = statistics.median(r["vals"]) if r["vals"] else 0
            a.text(0.985, 0.93,
                   f"{r['label']}   n={r['n']}   median id={med:.0f}%   "
                   f"balance={balance(r['frac']):.2f}",
                   transform=a.transAxes, ha="right", va="top", fontsize=7.5,
                   color="0.15")
            a.tick_params(labelsize=7.5)
            if row == 0:
                a.set_title(titles[col], fontsize=9.5)
    for c in range(2):
        ax[nrow - 1][c].set_xticks(list(x))
        ax[nrow - 1][c].set_xticklabels(BIN_NAMES, fontsize=7.5)
        ax[nrow - 1][c].set_xlabel("pairwise identity of cluster members (%), "
                                   "measured in the MSA", fontsize=8.5)
    fig.suptitle("Cluster quality: pairwise identity spread of the top 5 clusters\n"
                 "same 10,944 circles, same 60% threshold; only the choice of "
                 "center differs", fontsize=11)
    fig.text(0.5, 0.004,
             "dashed = uniform across bins; dotted = the 60% clustering threshold. "
             "Identities are measured in each\ncluster's own muscle3 alignment, so "
             "values below 60% are resolved rather than censored.",
             ha="center", fontsize=7.5, color="0.3")
    fig.tight_layout(rect=(0, 0.035, 1, 0.935))
    png = os.path.join(args.outdir, "identity_hist_msa.png")
    fig.savefig(png, dpi=165)
    print(f"wrote {png}")


if __name__ == "__main__":
    main()
