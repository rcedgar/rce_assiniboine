#!/usr/bin/env python3
"""Look for ribozymes de novo by asking which windows of a rod-like MSA have a
structure that is also found somewhere else in the rod.

The rod is a long imperfect duplex, so every window is base paired to a partner
window across the rod, and the partner's reverse complement is therefore similar
to the window by construction. The question is whether any window pair is more
similar than that construction explains, because both arms independently fold into
the same structure when they are unwound, which is what the two HDV ribozymes do.

Windows are a fixed grid: --window nt every --step nt of the reference, kept if at
least --min-paired-pct of their positions have a consensus partner and those
partners span no more than twice the window, so the window faces one arm. Nothing
in the sequence moves the boundaries, which keeps bit scores comparable between
windows at the price of boundaries that fall wherever they fall. Conservation is
computed per window but is not used to choose them, and neither are the consensus
paired blocks, whose arms are too uneven in length to compare.

For each window of the reference coordinates:
  1. take its columns out of the MSA,
  2. fold the window on its own with RNAalifold, which is the unwound structure,
  3. build a CM from the sub-alignment with that structure, calibrate it,
  4. search all of the (unaligned, rotated) sequences with it.
Hits are mapped back to reference coordinates through the MSA and split into the
window itself, its partner arm across the rod, and anywhere else.

Two controls say whether a partner hit is more than the rod explains:
  complementarity  the fraction of the window's letters that are in a consensus
                   pair whose two bases are complementary in that sequence, which
                   is the identity between the window and its partner's reverse
                   complement, i.e. the score a partner hit gets for free.
  covariation      RNAalifold's covariance term for the unwound fold, which is
                   large only if the local structure, not the rod, is conserved.

Writes the per window table, the hits, and the Stockholm, CM and cmsearch files to
--out, and prints the table of windows ranked by partner hit rate.
"""

import argparse
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from msa_pairing import (choose_reference, get_consensus_partners, read_msa,
                         read_rnafold)

COMPLEMENT = str.maketrans("ACGU", "UGCA")
PAIRS = {"AU", "UA", "GC", "CG", "GU", "UG"}
ALIFOLD = re.compile(r"\(\s*(-?\d+\.\d+)\s*=\s*(-?\d+\.\d+)\s*\+\s*(-?\d+\.\d+)\)")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--msa", required=True, help="aligned FASTA")
    p.add_argument("--rnafold", required=True,
                   help="RNAfold output for the same sequences, unaligned")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--window", type=int, default=80,
                   help="window length in reference nt (default 80)")
    p.add_argument("--step", type=int, default=20,
                   help="distance between windows (default 20)")
    p.add_argument("--min-paired-pct", type=float, default=50,
                   help="skip a window with fewer paired columns (default 50)")
    p.add_argument("--min-coverage-pct", type=float, default=80,
                   help="a sequence is in a window's alignment if it has letters in "
                        "at least this much of it (default 80)")
    p.add_argument("--pairing-consensus-column-pct", type=float, default=75,
                   help="a column has consensus pairing if this many sequences agree "
                        "(default 75)")
    p.add_argument("--alifold-seqs", type=int, default=300,
                   help="sequences given to RNAalifold (default 300)")
    p.add_argument("--evalue", type=float, default=1000,
                   help="report cmsearch hits up to this E-value (default 1000)")
    p.add_argument("--jobs", type=int, default=16, help="parallel jobs (default 16)")
    p.add_argument("--cpu", type=int, default=8,
                   help="threads per Infernal job (default 8)")
    p.add_argument("--stages", default="prepare,build,search,report",
                   help="stages to run, to redo part of a run (default all)")
    return p.parse_args()


def run(cmd, **kw):
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode:
        sys.exit(f"{cmd[0]} failed: {' '.join(cmd)}\n{r.stderr}{r.stdout}")
    return r.stdout


def get_windows(n_cols, partner, length, step, min_paired_pct):
    """[(start, end, partner start, partner end)], 0 based and inclusive, for the
    windows of a fixed grid that are paired to one place across the rod: at least
    min_paired_pct of their positions have a consensus partner, and the partners
    span no more than twice the window"""
    windows = []
    for start in range(0, n_cols - length + 1, step):
        end = start + length - 1
        mates = [partner[i] for i in range(start, end + 1) if partner[i] >= 0]
        if 100 * len(mates) < min_paired_pct * length:
            continue
        lo, hi = min(mates), max(mates)
        if hi - lo > 2 * length:        # partners are scattered, not one arm
            continue
        windows.append((start, end, lo, hi))
    return windows


def write_window_msa(path, rows, alifold_seqs):
    """Stockholm of the window with the unwound RNAalifold structure as SS_cons,
    returns (structure, free energy, covariance term)"""
    afa = path + ".afa"
    with open(afa, "w") as f:
        for acc, seq in rows[:alifold_seqs]:
            f.write(f">{acc}\n{seq}\n")
    out = run(["RNAalifold", "--noPS", "-r", afa]).split("\n")
    ss = out[1].split()[0]
    energy = ALIFOLD.search(out[1])
    with open(path, "w") as f:
        f.write("# STOCKHOLM 1.0\n\n")
        for acc, seq in rows:
            f.write(f"{acc:<24} {seq}\n")
        f.write(f"{'#=GC SS_cons':<24} {ss}\n//\n")
    return ss, float(energy.group(2)), float(energy.group(3))


def main():
    args = parse_args()
    stages = args.stages.split(",")
    os.makedirs(args.out, exist_ok=True)
    cm_dir = os.path.join(args.out, "cm")
    os.makedirs(cm_dir, exist_ok=True)
    db = os.path.join(args.out, "sequences.fa")
    table = os.path.join(args.out, "windows.tsv")
    hits_out = os.path.join(args.out, "hits.tsv")

    msa = read_msa(args.msa)
    is_gap = np.array([[c in "-." for c in seq] for _, seq in msa])
    reference = choose_reference(is_gap)
    keep = ~is_gap[reference]
    n_cols = int(keep.sum())
    shown = np.where(keep, np.cumsum(keep) - 1, -1)

    # Letters of each sequence in reference coordinates, "-" where it has a gap,
    # and the reference position of each of its own letters, for mapping hits back.
    letters = np.array([list(seq.upper().replace("T", "U")) for _, seq in msa])
    letters = letters[:, keep]
    to_reference = [shown[np.flatnonzero(~is_gap[row])] for row in range(len(msa))]

    folds = read_rnafold(args.rnafold)
    partners = get_consensus_partners(msa, folds, keep,
                                      args.pairing_consensus_column_pct)
    partner = np.full(n_cols, -1)
    for col, mate in partners:
        if mate is not None:
            partner[col] = mate
    windows = get_windows(n_cols, partner, args.window, args.step,
                          args.min_paired_pct)
    print(f"{len(msa)} sequences, reference {msa[reference][0]}, {n_cols} nt, "
          f"{int((partner >= 0).sum())} nt with a consensus partner, "
          f"{len(windows)} windows of {args.window} nt every {args.step} nt",
          flush=True)

    if "prepare" in stages:
        with open(db, "w") as f:
            for row, (acc, seq) in enumerate(msa):
                f.write(f">{acc}\n{seq.upper().replace('-', '').replace('.', '')}\n")
        rows = []
        for start, end, lo, hi in windows:
            name = f"w{start + 1:04d}"
            sub = ["".join(letters[row, start:end + 1]) for row in range(len(msa))]
            use = [(msa[row][0], s.replace("-", "-")) for row, s in enumerate(sub)
                   if 100 * (len(s) - s.count("-")) >= args.min_coverage_pct
                   * args.window]
            ss, free, covar = write_window_msa(os.path.join(cm_dir, name + ".stk"),
                                               use, args.alifold_seqs)
            # conservation and how much of the rod pairing is complementary here
            cons = []
            for i in range(start, end + 1):
                col = letters[:, i]
                col = col[col != "-"]
                if len(col):
                    cons.append(max(np.bincount(col.view(np.int32)) / len(col)))
            pair_ok = []
            for i in range(start, end + 1):
                j = partner[i]
                if j < 0:
                    continue
                both = (letters[:, i] != "-") & (letters[:, j] != "-")
                if both.sum():
                    pair_ok.append(np.mean(
                        [a + b in PAIRS
                         for a, b in zip(letters[both, i], letters[both, j])]))
            paired = int((partner[start:end + 1] >= 0).sum())
            rows.append(dict(
                window=name, start=start + 1, end=end + 1,
                partner_start=lo + 1, partner_end=hi + 1, sequences=len(use),
                conservation=np.mean(cons), paired_pct=100 * paired / args.window,
                complementarity=100 * np.mean(pair_ok) * paired / args.window,
                free_energy=free, covariation=covar, structure=ss))
        if not rows:
            sys.exit(f"no window of {args.window} nt has {args.min_paired_pct:g}% "
                     "of its positions consensus paired: this MSA has too little "
                     "consensus pairing for the window grid, try a lower "
                     "--pairing-consensus-column-pct or --min-paired-pct")
        with open(table, "w") as f:
            f.write("\t".join(rows[0]) + "\n")
            for r in rows:
                f.write("\t".join(f"{v:.3f}" if isinstance(v, float) else str(v)
                                  for v in r.values()) + "\n")
        print(f"{table}: {len(rows)} windows", flush=True)

    names = [f"w{start + 1:04d}" for start, _, _, _ in windows]

    if "build" in stages:
        def build(name):
            stem = os.path.join(cm_dir, name)
            run(["cmbuild", "-F", "-n", name, stem + ".cm", stem + ".stk"])
            run(["cmcalibrate", "--cpu", str(args.cpu), stem + ".cm"])
            return name
        with ThreadPoolExecutor(args.jobs) as pool:
            for i, name in enumerate(pool.map(build, names), 1):
                print(f"\rbuilt and calibrated {i}/{len(names)}", end="", flush=True)
        print()

    if "search" in stages:
        def search(name):
            stem = os.path.join(cm_dir, name)
            run(["cmsearch", "--cpu", str(args.cpu), "-E", str(args.evalue),
                 "--tblout", stem + ".tbl", "-o", "/dev/null", stem + ".cm", db])
            return name
        with ThreadPoolExecutor(args.jobs) as pool:
            for i, name in enumerate(pool.map(search, names), 1):
                print(f"\rsearched {i}/{len(names)}", end="", flush=True)
        print()

    if "report" in stages:
        row_of = {acc: row for row, (acc, _) in enumerate(msa)}
        with open(hits_out, "w") as f:
            f.write("window\ttarget\tstrand\tref_start\tref_end\tbits\tevalue\t"
                    "place\n")
            counts = {}
            for name, (start, end, lo, hi) in zip(names, windows):
                n_self = n_partner = n_other = 0
                best = {}
                for line in open(os.path.join(cm_dir, name + ".tbl")):
                    if line.startswith("#"):
                        continue
                    w = line.split()
                    acc, hit_from, hit_to, strand = w[0], int(w[7]), int(w[8]), w[9]
                    bits, evalue = float(w[14]), float(w[15])
                    index = to_reference[row_of[acc]]
                    a, b = sorted((index[hit_from - 1], index[hit_to - 1]))
                    mid = (a + b) / 2
                    if strand == "+" and start - 20 <= mid <= end + 20:
                        place = "self"
                    elif strand == "-" and lo - 20 <= mid <= hi + 20:
                        place = "partner"
                    else:
                        place = "other"
                    f.write(f"{name}\t{acc}\t{strand}\t{a + 1}\t{b + 1}\t{bits:.1f}\t"
                            f"{evalue:.2g}\t{place}\n")
                    key = (acc, place)
                    if bits > best.get(key, (0,))[0]:
                        best[key] = (bits, evalue)
                for (acc, place), (bits, evalue) in best.items():
                    if evalue > 0.01:
                        continue
                    n_self += place == "self"
                    n_partner += place == "partner"
                    n_other += place == "other"
                partner_bits = sorted(b for (acc, place), (b, e) in best.items()
                                      if place == "partner")
                counts[name] = (n_self, n_partner, n_other,
                                partner_bits[len(partner_bits) // 2]
                                if partner_bits else 0,
                                min((e for (acc, place), (b, e) in best.items()
                                     if place == "partner"), default=float("inf")))
        head = open(table).readline().rstrip("\n").split("\t")
        stats = [dict(zip(head, line.rstrip("\n").split("\t")))
                 for line in open(table).readlines()[1:]]
        print(f"\n{'window':>8} {'nt':>12} {'partner':>12} {'cons':>5} {'cmpl':>5} "
              f"{'covar':>6} {'self':>5} {'partner hits':>13} {'best E':>9} "
              f"{'med bits':>8}")
        for s in stats:
            n_self, n_partner, n_other, med, best_e = counts[s["window"]]
            print(f"{s['window']:>8} {s['start']:>5}-{s['end']:<6} "
                  f"{s['partner_start']:>5}-{s['partner_end']:<6} "
                  f"{float(s['conservation']) * 100:5.1f} "
                  f"{float(s['complementarity']):5.1f} "
                  f"{float(s['covariation']):6.2f} {n_self:5d} "
                  f"{n_partner:6d} ({100 * n_partner / int(s['sequences']):4.1f}%) "
                  f"{best_e:9.1g} {med:8.1f}")
        print(f"\n{hits_out}")


if __name__ == "__main__":
    main()
