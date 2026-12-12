#!/usr/bin/env python3
"""Can a short CM find a long ribozyme, and what decides whether it can?

A window cut out of a ribozyme alignment keeps only the base pairs whose two
partners are both inside it; cmbuild demotes the rest to single stranded, so the
model slides towards sequence-only scoring and loses the structural sensitivity
that makes Infernal better than an HMM. The hypothesis this benchmark tests is
that recovery is decided by how much structure survives the cut (registration),
not by the window's length.

--prepare splits a training alignment into train and test halves, writes the full
train alignment and one sliced train alignment per (window, offset) in consensus
columns, writes the test sequences embedded in random flanks as the search
database, and writes a manifest with the retained-pair statistics.
--score reads the cmsearch tables named in the manifest and reports recovery, and
the nhmmer tables too when bash/rbz_window_nhmmer_arm.bash has written them, so
that the cheap sequence-only screen can be compared with the CM on the same
slices and the same targets.

    python3 rbz_window_length_benchmark.py --prepare FAMILY.sto --outdir DIR \\
        --windows 50,75,100 --step 25
    python3 rbz_window_length_benchmark.py --score DIR
"""

import argparse
import os
import random
import sys

OPEN = "<([{"
CLOSE = ">)]}"
GAPS = "-._~"


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--prepare", metavar="STO", help="training alignment")
    p.add_argument("--score", metavar="DIR", help="score a prepared directory")
    p.add_argument("--outdir")
    p.add_argument("--windows", default="50,75,100",
                   help="window sizes in consensus columns (default 50,75,100)")
    p.add_argument("--step", type=int, default=25,
                   help="offset step in consensus columns (default 25)")
    p.add_argument("--flank", type=int, default=200,
                   help="random nt added each side of a test sequence (default 200)")
    p.add_argument("--symfrac", type=float, default=0.5,
                   help="a column is consensus if fewer than this fraction are "
                        "gaps (default 0.5, as cmbuild)")
    p.add_argument("--seed", type=int, default=1)
    args = p.parse_args()
    if bool(args.prepare) == bool(args.score):
        p.error("give exactly one of --prepare and --score")
    if args.prepare and not args.outdir:
        p.error("--prepare needs --outdir")
    return args


def read_stockholm(path):
    """(names, [aligned seq]), {gc tag: string}. One line per sequence."""
    seqs, names, gc = {}, [], {}
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("#=GC "):
            tag, text = line[5:].split(None, 1)
            gc[tag] = gc.get(tag, "") + text
        elif line.startswith("#") or line.startswith("//") or not line.strip():
            continue
        else:
            name, text = line.split(None, 1)
            if name not in seqs:
                names.append(name)
                seqs[name] = ""
            seqs[name] += text
    if "SS_cons" not in gc:
        sys.exit(f"{path}: no #=GC SS_cons")
    return names, [seqs[n] for n in names], gc


def pair_table(ss):
    """partner column of each column, -1 if unpaired. Pseudoknot letters are
    treated as unpaired, which is what Infernal does with them anyway."""
    partner = [-1] * len(ss)
    stacks = {c: [] for c in OPEN}
    for i, c in enumerate(ss):
        if c in OPEN:
            stacks[c].append(i)
        elif c in CLOSE:
            o = OPEN[CLOSE.index(c)]
            if stacks[o]:
                j = stacks[o].pop()
                partner[i], partner[j] = j, i
    return partner


def consensus_columns(seqs, symfrac):
    n = len(seqs)
    return [i for i in range(len(seqs[0]))
            if sum(s[i] in GAPS for s in seqs) < symfrac * n]


def write_slice(path, names, seqs, gc, lo, hi, partner):
    """Columns lo..hi inclusive, with pairs reaching outside made unpaired."""
    ss = []
    for i in range(lo, hi + 1):
        c = gc["SS_cons"][i]
        j = partner[i]
        ss.append(c if (j >= 0 and lo <= j <= hi) else ".")
    with open(path, "w") as f:
        print("# STOCKHOLM 1.0\n", file=f)
        width = max(len(n) for n in names) + 2
        for name, seq in zip(names, seqs):
            sub = seq[lo:hi + 1]
            if len(sub) - sum(ch in GAPS for ch in sub) > 0:
                print(f"{name:<{width}}{sub}", file=f)
        for tag in ("RF", "SS_cons"):
            if tag == "SS_cons":
                print(f"{'#=GC SS_cons':<{width}}{''.join(ss)}", file=f)
            elif tag in gc:
                print(f"{'#=GC RF':<{width}}{gc[tag][lo:hi + 1]}", file=f)
        print("//", file=f)
    return "".join(ss)


def prepare(args):
    names, seqs, gc = read_stockholm(args.prepare)
    family = os.path.splitext(os.path.basename(args.prepare))[0]
    os.makedirs(args.outdir, exist_ok=True)
    rng = random.Random(args.seed)

    order = list(range(len(names)))
    rng.shuffle(order)
    half = len(order) // 2
    train, test = sorted(order[:half]), sorted(order[half:])
    tr_names = [names[i] for i in train]
    tr_seqs = [seqs[i] for i in train]

    # Test database: ungapped test sequences in random flanks of their own
    # composition, so a hit has to be local and the search space is realistic
    letters = [c for i in test for c in seqs[i].upper() if c in "ACGU T"]
    letters = [c.replace("T", "U") for c in letters if c in "ACGUT"]
    db = os.path.join(args.outdir, "test.fa")
    with open(db, "w") as f:
        for i in test:
            raw = "".join(c for c in seqs[i].upper().replace("T", "U")
                          if c in "ACGU")
            lf = "".join(rng.choice(letters) for _ in range(args.flank))
            rf = "".join(rng.choice(letters) for _ in range(args.flank))
            f.write(f">{names[i]}\n{lf}{raw}{rf}\n")

    partner = pair_table(gc["SS_cons"])
    cons = consensus_columns(tr_seqs, args.symfrac)
    n_pairs_all = sum(1 for i, j in enumerate(partner) if j > i)

    rows = []
    full = os.path.join(args.outdir, "full.sto")
    write_slice(full, tr_names, tr_seqs, gc, 0, len(gc["SS_cons"]) - 1, partner)
    rows.append(dict(model="full", window=len(cons), offset=0,
                     cons_cols=len(cons), pairs_in=n_pairs_all,
                     pairs_kept=n_pairs_all, kept_frac=1.0))

    for w in (int(x) for x in args.windows.split(",")):
        if w >= len(cons):
            continue
        for off in range(0, len(cons) - w + 1, args.step):
            lo, hi = cons[off], cons[off + w - 1]
            name = f"w{w:03d}_o{off:03d}"
            write_slice(os.path.join(args.outdir, name + ".sto"),
                        tr_names, tr_seqs, gc, lo, hi, partner)
            # pairs with at least one partner in the window, and with both
            inside = range(lo, hi + 1)
            touched = {min(i, partner[i]) for i in inside
                       if partner[i] >= 0}
            kept = {min(i, partner[i]) for i in inside
                    if partner[i] >= 0 and lo <= partner[i] <= hi}
            rows.append(dict(model=name, window=w, offset=off, cons_cols=w,
                             pairs_in=len(touched), pairs_kept=len(kept),
                             kept_frac=len(kept) / max(1, len(touched))))

    man = os.path.join(args.outdir, "manifest.tsv")
    with open(man, "w") as f:
        print("family", "model", "window", "offset", "cons_cols", "pairs_in",
              "pairs_kept", "kept_frac", sep="\t", file=f)
        for r in rows:
            print(family, r["model"], r["window"], r["offset"], r["cons_cols"],
                  r["pairs_in"], r["pairs_kept"], f"{r['kept_frac']:.3f}",
                  sep="\t", file=f)
    print(f"{family}: {len(names)} seqs -> {len(train)} train / {len(test)} test, "
          f"{len(cons)} consensus columns, {n_pairs_all} base pairs, "
          f"{len(rows)} models")
    print(f"  {db}\n  {man}")


def read_hits(path, e_col, bits_col, max_evalue=0.01):
    """(set of target names, best bit score) from a tblout, or (set(), 0)"""
    found, best = set(), 0.0
    if not os.path.exists(path):
        return None
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split()
        if len(f) > max(e_col, bits_col) and float(f[e_col]) <= max_evalue:
            found.add(f[0])
            best = max(best, float(f[bits_col]))
    return found, best


def score(outdir):
    man = os.path.join(outdir, "manifest.tsv")
    header = None
    rows = []
    for line in open(man):
        f = line.rstrip("\n").split("\t")
        if header is None:
            header = f
            continue
        rows.append(dict(zip(header, f)))
    n_test = sum(1 for line in open(os.path.join(outdir, "test.fa"))
                 if line.startswith(">"))
    print(f"{'model':<14}{'win':>5}{'off':>5}{'kept':>6}"
          f"{'CM_rec':>8}{'CM_bits':>9}{'HMM_rec':>9}{'HMM_bits':>10}")
    out = []
    for r in rows:
        # cmsearch tblout: E-value field 15, score field 14
        cm = read_hits(os.path.join(outdir, r["model"] + ".tbl"), 15, 14)
        # nhmmer tblout: E-value field 12, score field 13
        hm = read_hits(os.path.join(outdir, r["model"] + ".nh.tbl"), 12, 13)
        cm_found, cm_bits = cm if cm else (set(), 0.0)
        hm_found, hm_bits = hm if hm else (set(), 0.0)
        cm_rec = len(cm_found) / max(1, n_test)
        hm_rec = len(hm_found) / max(1, n_test)
        out.append((r, cm_rec, cm_bits, len(cm_found),
                    hm_rec if hm else "", hm_bits if hm else "", len(hm_found)))
        hm_txt = (f"{hm_rec:>9.2f}{hm_bits:>10.1f}") if hm else f"{'-':>9}{'-':>10}"
        print(f"{r['model']:<14}{r['window']:>5}{r['offset']:>5}"
              f"{float(r['kept_frac']):>6.2f}"
              f"{cm_rec:>8.2f}{cm_bits:>9.1f}" + hm_txt)
    with open(os.path.join(outdir, "results.tsv"), "w") as f:
        print("family", "model", "window", "offset", "pairs_in", "pairs_kept",
              "kept_frac", "n_test", "cm_found", "cm_recall", "cm_bits",
              "hmm_found", "hmm_recall", "hmm_bits", sep="\t", file=f)
        for r, cr, cb, cf, hr, hb, hf in out:
            print(r["family"], r["model"], r["window"], r["offset"],
                  r["pairs_in"], r["pairs_kept"], r["kept_frac"], n_test, cf,
                  f"{cr:.3f}", f"{cb:.1f}", hf,
                  f"{hr:.3f}" if hr != "" else "", f"{hb:.1f}" if hb != "" else "",
                  sep="\t", file=f)


def main():
    args = parse_args()
    if args.prepare:
        prepare(args)
    else:
        score(args.score)


if __name__ == "__main__":
    main()
