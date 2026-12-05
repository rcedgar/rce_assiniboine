#!/usr/bin/env python3
"""Candidate novel circular virus groups from ambi_rbz_no_orf_extended.tsv.

Usage:
  report_novel_circ_virus_candidates.py extended.tsv I2.members.tsv input.faa outdir [top_n]

Strategy
  Candidate group = contigs sharing
    (a) the same pair of cm (ribozyme) models, plus-strand and minus-strand hits.
        The pair is unordered (canonical sorted) because a circular contig can
        be assembled in either orientation, which swaps plus and minus.
    (b) at least one ORF in the same MCL protein cluster (I=2).
  Family = one group, i.e. exactly one MCL cluster. Groups are never merged:
  a shared cm pair (hhr|hhr is very common) is not evidence of homology.
  A virus with several genes gives one family per gene; such families are
  flagged rather than merged: same_contigs_as = the best-scoring family whose
  contigs include >= 50% of this family's contigs (other gene on the same
  genomes). Flagged families are kept in the TSV but not shown in the report.
  Other MCL clusters on the family's contigs are listed as co-occurring
  (annotation only).

  Species = circuclust 90% centroid (nr_species). A family needs >= 2 species.

  Evidence per species = best (lowest) cm E-value sum
  (cm_plus_evalue + cm_minus_evalue) among its member contigs.
  score = sum over species of -log10(best E-value sum), so more species and
  lower E-values both raise the score.

  Also reported: pair_frac (fraction of the MCL cluster's contigs that
  carry this cm pair), co-occurring ORF clusters,
  number of bioprojects and organisms (independent samples), and median
  protein length.

Outputs (outdir):
  novel_circ_virus_candidates.tsv          all groups, best score first
  novel_circ_virus_candidates_members.tsv  group, contig, species, E-values, metadata
  novel_circ_virus_candidates_report.txt   human-readable top_n groups
"""

import math
import statistics
import sys
from collections import Counter, defaultdict

MIN_OVERLAP = 0.5


def read_tsv(fn):
    with open(fn) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            fs = line.rstrip("\n").split("\t")
            yield dict(zip(hdr, fs))


def read_faa_lengths(fn):
    lens = {}
    lab = None
    with open(fn) as f:
        for line in f:
            if line.startswith(">"):
                lab = line[1:].split()[0]
                lens[lab] = 0
            else:
                lens[lab] += len(line.strip())
    return lens


def contig_of(orf):
    i = orf.rfind("_orf")
    assert i > 0, f"bad ORF label {orf}"
    return orf[:i]


def main():
    if len(sys.argv) not in (5, 6):
        sys.exit(__doc__)
    fn_ext, fn_members, fn_faa, outdir = sys.argv[1:5]
    top_n = int(sys.argv[5]) if len(sys.argv) == 6 else 30

    contigs = {}
    for r in read_tsv(fn_ext):
        if r["nr_species"] == "*":
            continue
        e = float(r["cm_plus_evalue"]) + float(r["cm_minus_evalue"])
        r["evalue_sum"] = e
        r["pair"] = "|".join(sorted((r["cm_plus"], r["cm_minus"])))
        contigs[r["contig_label"]] = r

    orf_len = read_faa_lengths(fn_faa)
    cl_size = Counter()
    cl_orfs = defaultdict(list)       # cluster -> ORFs
    for r in read_tsv(fn_members):
        cl_size[r["cluster"]] += 1
        cl_orfs[r["cluster"]].append(r["label"])

    # ORF cluster -> contigs, and (pair, cluster) -> contigs
    cl_contigs = defaultdict(set)
    group = defaultdict(set)
    for cl, orfs in cl_orfs.items():
        if cl_size[cl] < 2:
            continue
        for orf in orfs:
            c = contig_of(orf)
            if c not in contigs:
                continue
            cl_contigs[cl].add(c)
            group[(contigs[c]["pair"], cl)].add(c)

    # contig -> its MCL clusters (non-singleton), for co-occurrence
    contig_cls = defaultdict(set)
    for cl, cs in cl_contigs.items():
        for c in cs:
            contig_cls[c].add(cl)

    results = []
    for (pair, core), cs in group.items():
        best = {}
        for c in cs:
            sp = contigs[c]["nr_species"]
            e = contigs[c]["evalue_sum"]
            if sp not in best or e < best[sp][0]:
                best[sp] = (e, c)
        if len(best) < 2:
            continue
        score = sum(-math.log10(max(e, 1e-300)) for e, _ in best.values())
        pair_frac = len(cs) / len(cl_contigs[core])
        cooc = Counter(cl for c in cs for cl in contig_cls[c] if cl != core)
        # one length per contig (longest ORF in the cluster)
        core_len = {}
        for o in cl_orfs[core]:
            c = contig_of(o)
            if c in cs:
                core_len[c] = max(core_len.get(c, 0), orf_len[o])
        evs = sorted(contigs[c]["evalue_sum"] for c in cs)
        results.append({
            "pair": pair,
            "cluster": core,
            "cooc": cooc,
            "cs": cs,
            "contigs": sorted(cs, key=lambda c: contigs[c]["evalue_sum"]),
            "best": best,
            "score": score,
            "n_species": len(best),
            "n_contigs": len(cs),
            "pair_frac": pair_frac,
            "n_bioprojects": len(set(contigs[c]["bioproject"] for c in cs)),
            "organisms": Counter(contigs[c]["organism"] for c in cs),
            "sources": Counter(contigs[c]["librarysource"] for c in cs),
            "median_aa": statistics.median(core_len.values()),
            "best_evalue_sum": evs[0],
            "median_evalue_sum": statistics.median(evs),
        })
    results.sort(key=lambda g: (-g["score"], -g["n_species"], g["cluster"]))
    for i, g in enumerate(results):
        g["id"] = "G%d" % (i + 1)

    # Flag other genes of already-listed genomes (same contigs, not chaining:
    # compared only with higher-ranked unflagged families).
    contig_fams = defaultdict(list)   # contig -> unflagged families, rank order
    n_flag = 0
    for g in results:
        g["same_as"] = "*"
        shared = Counter(h["id"] for c in g["cs"] for h in contig_fams[c])
        if shared:
            hid, n = max(shared.items(), key=lambda x: (x[1], -int(x[0][1:])))
            if n >= MIN_OVERLAP * len(g["cs"]):
                g["same_as"] = hid
                n_flag += 1
                continue
        for c in g["cs"]:
            contig_fams[c].append(g)
    sys.stderr.write(f"{n_flag} families flagged same_contigs_as\n")
    primary = [g for g in results if g["same_as"] == "*"]

    def top(counter, k=3):
        return ";".join(f"{n}({m})" for n, m in counter.most_common(k))

    def cooc_str(g, k):
        s = ",".join(f"{cl}:{n}" for cl, n in g["cooc"].most_common(k))
        if len(g["cooc"]) > k:
            s += ",..."
        return s if s else "*"

    with open(f"{outdir}/novel_circ_virus_candidates.tsv", "w") as f:
        f.write("group\tscore\tn_species\tn_contigs\tcm_pair\tmcl_cluster\t"
                "same_contigs_as\tpair_frac\tcooccurring_clusters\t"
                "best_evalue_sum\tmedian_evalue_sum\t"
                "n_bioprojects\tmedian_aa\ttop_organisms\tlibrarysources\t"
                "species_reps\n")
        for g in results:
            reps = ",".join(c for _, c in sorted(g["best"].values()))
            f.write("\t".join([
                g["id"], "%.1f" % g["score"], str(g["n_species"]),
                str(g["n_contigs"]), g["pair"], g["cluster"], g["same_as"],
                "%.2f" % g["pair_frac"], cooc_str(g, 10),
                "%.2g" % g["best_evalue_sum"], "%.2g" % g["median_evalue_sum"],
                str(g["n_bioprojects"]), "%g" % g["median_aa"],
                top(g["organisms"]), top(g["sources"]), reps]) + "\n")

    with open(f"{outdir}/novel_circ_virus_candidates_members.tsv", "w") as f:
        cols = ["contig_label", "nr_species", "cm_plus", "cm_plus_evalue",
                "cm_minus", "cm_minus_evalue", "organism", "librarysource",
                "bioproject", "biosample"]
        f.write("group\t" + "\t".join(cols) + "\tevalue_sum\tspecies_best\n")
        for g in results:
            best_c = set(c for _, c in g["best"].values())
            for c in g["contigs"]:
                r = contigs[c]
                f.write(g["id"] + "\t" + "\t".join(r[k] for k in cols)
                        + "\t%.2g\t%d\n" % (r["evalue_sum"], c in best_c))

    with open(f"{outdir}/novel_circ_virus_candidates_report.txt", "w") as f:
        f.write(__doc__.split("Outputs")[0])
        f.write(f"Families with >= 2 species: {len(results)}, of which"
                f" {len(results) - len(primary)} flagged same_contigs_as"
                f" (not shown below)\n")
        f.write("Unflagged families by cm pair: "
                + top(Counter(g["pair"] for g in primary), 20)
                + "\n\n")
        f.write("Best families per cm pair\n")
        per_pair = defaultdict(list)
        for g in primary:
            per_pair[g["pair"]].append(g)
        for pair, gs in sorted(per_pair.items(), key=lambda x: -x[1][0]["score"]):
            f.write(f"  {pair:34s} families={len(gs):4d}  best: " + "  ".join(
                f"{g['id']}(sc={g['score']:.0f},sp={g['n_species']})" for g in gs[:3]) + "\n")
        f.write("\n")
        shown = primary[:top_n]
        ids = set(g["id"] for g in shown)
        for pair, gs in per_pair.items():
            for g in gs[:3]:
                if g["id"] not in ids and g["n_species"] >= 3:
                    shown.append(g)
                    ids.add(g["id"])
        f.write(f"Top {min(top_n, len(primary))} unflagged families, then best (>=3 species)"
                " of each other cm pair\n\n")
        for g in shown:
            f.write(f"{g['id']}  score={g['score']:.1f}  species={g['n_species']}"
                    f"  contigs={g['n_contigs']}  bioprojects={g['n_bioprojects']}\n")
            f.write(f"  cm pair       {g['pair']}\n")
            f.write(f"  MCL cluster   {g['cluster']}  median {g['median_aa']:g} aa"
                    f"  pair_frac={g['pair_frac']:.2f}\n")
            sub = [h["id"] for h in results if h["same_as"] == g["id"]]
            if sub:
                f.write(f"  same contigs  {' '.join(sub[:12])}"
                        + (" ..." if len(sub) > 12 else "") + "\n")
            f.write(f"  co-occurring  {cooc_str(g, 8)} (contigs)\n")
            f.write(f"  E-value sum   best {g['best_evalue_sum']:.2g}"
                    f"  median {g['median_evalue_sum']:.2g}\n")
            f.write(f"  organisms     {top(g['organisms'], 5)}\n")
            f.write(f"  sources       {top(g['sources'], 5)}\n")
            f.write("  species reps (best E-value sum):\n")
            for e, c in sorted(g["best"].values())[:10]:
                f.write(f"    {c:28s} {e:.2g}  {contigs[c]['organism']}\n")
            if g["n_species"] > 10:
                f.write(f"    ... {g['n_species'] - 10} more\n")
            f.write("\n")
    sys.stderr.write(f"{len(results)} families with >= 2 species,"
                     f" {len(primary)} unflagged\n")


if __name__ == "__main__":
    main()
