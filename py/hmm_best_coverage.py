#!/usr/bin/env python3
"""Search sequences against an HMM library and report, per sequence, the best
single domain alignment (lowest i-Evalue) and its query coverage.

Coverage = residues aligned to match states (uppercase in the HMMER alignment)
divided by sequence length. Insert-state residues (lowercase) do not count.

Usage: hmm_best_coverage.py --hmm lib.hmm --fasta seqs.fa --out best.tsv
"""

import argparse
import subprocess
import sys


def read_lengths(fn):
    lens = {}
    order = []
    lab = None
    with open(fn) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                lab = line[1:].split()[0]
                order.append(lab)
                lens[lab] = 0
            elif lab is not None:
                lens[lab] += len(line)
    return order, lens


def parse_hmmsearch(fn):
    """Yield (hmm, target, domain_idx, score, i_evalue, n_match_letters)."""
    hmm = None
    target = None
    doms = {}
    cur_dom = None
    with open(fn) as f:
        for line in f:
            if line.startswith("Query:"):
                hmm = line.split()[1]
                continue
            if line.startswith(">> "):
                target = line[3:].split()[0]
                doms = {}
                cur_dom = None
                continue
            if target is None:
                continue
            fs = line.split()
            if len(fs) >= 16 and fs[1] in ("!", "?") and fs[0].isdigit():
                doms[int(fs[0])] = (float(fs[2]), float(fs[5]))
                continue
            if line.strip().startswith("== domain"):
                cur_dom = int(fs[2])
                continue
            if cur_dom is not None and len(fs) == 4 and fs[0] == target:
                seq = fs[2]
                nmatch = sum(1 for c in seq if c.isupper())
                score, ie = doms[cur_dom]
                yield hmm, target, cur_dom, score, ie, nmatch
                cur_dom = None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hmm", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True, help="Per-sequence TSV")
    ap.add_argument("--hmmsearch_out", default=None, help="Raw hmmsearch output (default OUT.hmmsearch.txt)")
    ap.add_argument("--evalue", type=float, default=0.01, help="Sequence and domain E-value cutoff")
    ap.add_argument("--min_cov", type=float, default=0.5, help="Coverage threshold for the summary")
    ap.add_argument("--Z", type=float, default=None, help="hmmsearch -Z / --domZ")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--hmmsearch", default="hmmsearch")
    a = ap.parse_args()

    raw = a.hmmsearch_out or (a.out + ".hmmsearch.txt")
    cmd = [a.hmmsearch, "--notextw", "--cpu", str(a.threads),
           "-E", str(a.evalue), "--domE", str(a.evalue)]
    if a.Z is not None:
        cmd += ["-Z", str(a.Z), "--domZ", str(a.Z)]
    cmd += [a.hmm, a.fasta]
    with open(raw, "w") as f:
        rc = subprocess.call(cmd, stdout=f)
    if rc != 0:
        sys.exit("ERROR hmmsearch rc=%d" % rc)

    order, lens = read_lengths(a.fasta)
    best = {}
    for hmm, t, d, score, ie, nm in parse_hmmsearch(raw):
        if ie > a.evalue:
            continue
        if t not in best or ie < best[t][3] or (ie == best[t][3] and score > best[t][2]):
            best[t] = (hmm, d, score, ie, nm)

    ncov = 0
    with open(a.out, "w") as f:
        f.write("label\tlength\tbest_hmm\tdomain\tscore\ti_evalue\tmatch_letters\tcoverage\n")
        for lab in order:
            L = lens[lab]
            if lab in best:
                hmm, d, score, ie, nm = best[lab]
                cov = nm / L if L else 0.0
                if cov >= a.min_cov:
                    ncov += 1
                f.write("%s\t%d\t%s\t%d\t%.1f\t%.2g\t%d\t%.3f\n" % (lab, L, hmm, d, score, ie, nm, cov))
            else:
                f.write("%s\t%d\t-\t-\t-\t-\t0\t0.000\n" % (lab, L))
    sys.stderr.write("%d seqs, %d with hit E<=%g, %d with coverage>=%g\n"
                     % (len(order), len(best), a.evalue, ncov, a.min_cov))


if __name__ == "__main__":
    main()
