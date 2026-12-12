#!/usr/bin/env python3
"""Score round 1 of the de novo cascade: which window statistic finds ribozymes?

Each window of each cluster MSA was built as a profile HMM and searched against
all cluster circles. Own-cluster hits are discarded, since a window trivially
matches the sequences it was built from. What remains is cross-cluster evidence,
and the candidate statistics are:

  n_other_clusters   distinct other clusters hit
  n_other_seqs       distinct other circles hit
  n_both_strand      distinct other circles hit on both strands (ambisense)
  best_bits          best bit score of any cross-cluster hit
  outlier            (n_other_clusters + 1) / (median of the same cluster and
                     window size + 1). The ratio matters because when every
                     window of a cluster hits many others, which is what global
                     homology looks like, nothing stands out and the cluster is
                     suppressed; a window hitting far above its neighbours is a
                     localised conserved element.

Accounting is at column level. Counting predicted *loci* is degenerate: flag
every window and the merged intervals become one per cluster, which covers every
known locus and so reports perfect sensitivity with no false positives. What
round 1 exists to do is shrink the search space, so the measures that mean
something are how many columns it keeps, how enriched those columns are in known
ribozyme, and how many of the 280 known loci survive.
"""

import argparse
import os
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--manifest", required=True)
    p.add_argument("--hits", required=True, help="concatenated nhmmer tblout")
    p.add_argument("--loci", required=True, help="rbz_loci.tsv")
    p.add_argument("--clusters", required=True,
                   help="cluster directory, for alignment lengths")
    p.add_argument("--outdir", required=True)
    p.add_argument("--max-evalue", type=float, default=0.01)
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--min-found", type=float, default=0.5,
                   help="fraction of a known locus that must be kept for the "
                        "locus to count as found (default 0.5)")
    p.add_argument("--shuffled", help="optional nhmmer tblout against the "
                                      "dinucleotide-shuffled circles")
    return p.parse_args()


def read_tsv(path):
    rows, header = [], None
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if header is None:
            header = f
            continue
        rows.append(dict(zip(header, f)))
    return rows


def read_hits(path, max_evalue):
    cl = defaultdict(set)
    sq = defaultdict(set)
    strand = defaultdict(lambda: defaultdict(set))
    bits = defaultdict(float)
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) < 14:
            continue
        target, model = f[0], f[2]
        try:
            ev, sc = float(f[12]), float(f[13])
        except ValueError:
            continue
        if ev > max_evalue:
            continue
        tc = target.split("|")[0][1:]
        own = model.split("_")[0][1:]
        if tc == own:
            continue
        cl[model].add(tc)
        sq[model].add(target)
        strand[model][target].add(f[11])
        bits[model] = max(bits[model], sc)
    return cl, sq, strand, bits


def merge(intervals, gap):
    out = []
    for lo, hi in sorted(intervals):
        if out and lo - out[-1][1] - 1 <= gap:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return out


def evaluate(flagged, rbz_cols, alen, gap, min_found, loci_by_cluster):
    """(found, total_loci, kept_columns, column_precision, coverage)"""
    found = 0
    n_loci = sum(len(v) for v in loci_by_cluster.values())
    kept = on_rbz = 0
    for cn, n in alen.items():
        cols = set()
        for lo, hi in merge(flagged.get(cn, []), gap):
            cols.update(range(lo, hi + 1))
        kept += len(cols)
        on_rbz += len(cols & rbz_cols.get(cn, set()))
        for l in loci_by_cluster.get(cn, []):
            span = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
            if len(span & cols) >= min_found * len(span):
                found += 1
    return (found, n_loci, kept, on_rbz / max(1, kept),
            kept / max(1, sum(alen.values())))


def main():
    args = parse_args()
    man = read_tsv(args.manifest)
    loci = read_tsv(args.loci)
    cl, sq, strand, bits = read_hits(args.hits, args.max_evalue)

    loci_by_cluster = defaultdict(list)
    rbz_cols = defaultdict(set)
    for l in loci:
        loci_by_cluster[l["cluster"]].append(l)
        rbz_cols[l["cluster"]].update(
            range(int(l["col_lo"]), int(l["col_hi"]) + 1))

    alen = {}
    for fn in os.listdir(args.clusters):
        if not fn.endswith(".afa"):
            continue
        n, started = 0, False
        for line in open(os.path.join(args.clusters, fn)):
            if line.startswith(">"):
                if started:
                    break
                started = True
                continue
            n += len(line.strip())
        alen[fn[7:-4]] = n

    for w in man:
        m = w["model"]
        w["n_other_clusters"] = len(cl.get(m, ()))
        w["n_other_seqs"] = len(sq.get(m, ()))
        w["n_both_strand"] = sum(1 for t, s in strand.get(m, {}).items()
                                 if len(s) > 1)
        w["best_bits"] = bits.get(m, 0.0)

    groups = defaultdict(list)
    for w in man:
        groups[(w["cluster"], w["window"])].append(w["n_other_clusters"])
    med = {k: sorted(v)[len(v) // 2] for k, v in groups.items()}
    for w in man:
        w["outlier"] = ((w["n_other_clusters"] + 1.0)
                        / (med[(w["cluster"], w["window"])] + 1.0))

    if args.shuffled:
        scl, ssq, _, sbits = read_hits(args.shuffled, args.max_evalue)
        for w in man:
            w["shuf_clusters"] = len(scl.get(w["model"], ()))
            w["shuf_bits"] = sbits.get(w["model"], 0.0)
    else:
        for w in man:
            w["shuf_clusters"] = ""
            w["shuf_bits"] = ""

    cols = ["cluster", "model", "window", "offset", "col_lo", "col_hi",
            "n_seqs", "cover", "on_target", "cms", "n_other_clusters",
            "n_other_seqs", "n_both_strand", "best_bits", "outlier",
            "shuf_clusters", "shuf_bits"]
    with open(os.path.join(args.outdir, "windows.tsv"), "w") as f:
        print(*cols, sep="\t", file=f)
        for w in man:
            print(*[w[c] for c in cols], sep="\t", file=f)

    base = sum(len(v) for v in rbz_cols.values()) / max(1, sum(alen.values()))
    n_loci = sum(len(v) for v in loci_by_cluster.values())
    print(f"{len(man)} windows, {n_loci} known ribozyme loci")
    print(f"windows with any cross-cluster hit: "
          f"{sum(1 for w in man if w['n_other_clusters'] > 0)}")
    print(f"ribozyme columns are {100 * base:.1f}% of all alignment columns: "
          f"that is the precision of flagging everything, and the baseline any "
          f"statistic has to beat")
    if args.shuffled:
        nz = sum(1 for w in man if w["shuf_clusters"] and w["shuf_clusters"] > 0)
        print(f"windows with a hit in the shuffled control: {nz} "
              f"({100.0 * nz / len(man):.1f}%)")
    print()

    rows = []
    for stat in ("n_other_clusters", "n_other_seqs", "n_both_strand",
                 "best_bits", "outlier"):
        vals = sorted({float(w[stat]) for w in man}, reverse=True)
        if len(vals) > 50:
            idx = sorted({int(round(i * (len(vals) - 1) / 49.0))
                          for i in range(50)})
            vals = [vals[i] for i in idx]
        print(f"=== ranking by {stat}")
        print(f"{'cutoff':>10}{'windows':>9}{'sens':>8}{'found':>7}"
              f"{'kept_col':>10}{'keep%':>8}{'col_prec':>10}{'enrich':>8}")
        seen = set()
        for cut in vals:
            flagged = defaultdict(list)
            n_win = 0
            for w in man:
                v = float(w[stat])
                if v >= cut and v > 0:
                    flagged[w["cluster"]].append(
                        (int(w["col_lo"]), int(w["col_hi"])))
                    n_win += 1
            if n_win == 0 or n_win in seen:
                continue
            seen.add(n_win)
            found, total, kept, prec, cov = evaluate(
                flagged, rbz_cols, alen, args.merge_gap, args.min_found,
                loci_by_cluster)
            sens = found / max(1, total)
            enr = prec / base if base else 0.0
            rows.append((stat, cut, n_win, sens, found, kept, prec, cov, enr))
            print(f"{cut:>10.3g}{n_win:>9}{sens:>8.3f}{found:>7}"
                  f"{kept:>10}{100 * cov:>8.1f}{prec:>10.3f}{enr:>8.2f}")
        print()

    with open(os.path.join(args.outdir, "curves.tsv"), "w") as f:
        print("stat", "cutoff", "n_windows", "sensitivity", "found",
              "kept_columns", "col_precision", "coverage", "enrichment",
              sep="\t", file=f)
        for r in rows:
            print(r[0], f"{r[1]:.4g}", r[2], f"{r[3]:.4f}", r[4], r[5],
                  f"{r[6]:.4f}", f"{r[7]:.4f}", f"{r[8]:.4f}",
                  sep="\t", file=f)

    print("=== operating points with sensitivity >= 0.90, least sequence kept")
    best = [r for r in rows if r[3] >= 0.90]
    best.sort(key=lambda r: r[7])
    for r in best[:10]:
        print(f"  {r[0]:<17} cut {r[1]:>7.3g}  sens {r[3]:.3f} "
              f"({r[4]}/{n_loci})  keeps {100 * r[7]:>5.1f}% of columns  "
              f"precision {r[6]:.3f}  {r[8]:.2f}x enriched")
    if not best:
        print("  none reach 0.90")


if __name__ == "__main__":
    main()
