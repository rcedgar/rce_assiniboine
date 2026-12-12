#!/usr/bin/env python3
"""The unwound MFE Z-score of every window of a cluster MSA.

This is the one signal a rod cannot produce by itself. A window of a rod is paired
to its partner arm, not to itself, so cut out and folded alone it should fold no
better than a shuffle of its own composition. A window holding a real local
structure, a ribozyme for instance, folds much better. Crucially the statistic is
intrinsic to a single window: unlike the cross-cluster test it needs no relatives
anywhere, which is why it is the candidate for finding families confined to one
or two clusters.

Both strands are folded separately, because folding is not symmetric under
reverse complement and a ribozyme belongs to one strand.

Up to --sequences sequences are cut from each window of the MSA, ungapped, and
folded, and so are --shuffles dinucleotide shuffles of each (esl-shuffle -d keeps
base and dinucleotide composition). Each sequence gets its own
Z = (its MFE - the mean MFE of its own shuffles) / the sd of its own shuffles, and
the window's Z is the mean over sequences, so a negative Z means the window folds
better than its composition explains. Keeping each sequence's Z separate keeps the
large and uninteresting spread between sequences out of the denominator.

    python3 rbz_window_mfe_zscore.py --manifest manifest.tsv \\
        --clusters DIR --out mfe_zscore.tsv --only 3,15,25
"""

import argparse
import os
import statistics
import subprocess
import sys
from collections import defaultdict

GAPS = set("-.~")
COMPLEMENT = str.maketrans("ACGU", "UGCA")
SHUF = os.path.expanduser("~/miniconda3/envs/std/bin/esl-shuffle")
RNAFOLD = os.path.expanduser("~/miniconda3/envs/std/bin/RNAfold")


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--manifest", required=True)
    p.add_argument("--clusters", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--only", help="comma separated cluster numbers; default all")
    p.add_argument("--sequences", type=int, default=8,
                   help="sequences folded per window (default 8)")
    p.add_argument("--shuffles", type=int, default=10,
                   help="shuffles of each sequence (default 10)")
    p.add_argument("--chunk", type=int, default=20000)
    p.add_argument("--seed", type=int, default=1)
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


def fold(records, chunk):
    """{name: mfe} for [(name, seq)], in batches so RNAfold is called few times"""
    mfe = {}
    for i in range(0, len(records), chunk):
        part = records[i:i + chunk]
        text = "".join(f">{n}\n{s}\n" for n, s in part)
        out = subprocess.run([RNAFOLD, "--noPS", "--jobs=16"], input=text,
                             capture_output=True, text=True)
        if out.returncode:
            sys.exit("RNAfold failed\n" + out.stderr[:2000])
        name = None
        for line in out.stdout.splitlines():
            if line.startswith(">"):
                name = line[1:].split()[0]
            elif name and "(" in line and line.rstrip().endswith(")"):
                try:
                    mfe[name] = float(line[line.rindex("(") + 1:-1])
                except ValueError:
                    pass
                name = None
    return mfe


def shuffle(records, n, seed, tmp):
    """n dinucleotide shuffles of each record, as [(name, seq)]"""
    with open(tmp, "w") as f:
        for nm, s in records:
            f.write(f">{nm}\n{s}\n")
    out = subprocess.run([SHUF, "-d", "-N", str(n), "--seed", str(seed), tmp],
                         capture_output=True, text=True)
    if out.returncode:
        sys.exit("esl-shuffle failed\n" + out.stderr[:2000])
    res, name, cur = [], None, []
    for line in out.stdout.splitlines():
        if line.startswith(">"):
            if name:
                res.append((name, "".join(cur)))
            name, cur = line[1:].split()[0], []
        elif line.strip():
            cur.append(line.strip())
    if name:
        res.append((name, "".join(cur)))
    return res


def main():
    args = parse_args()
    only = set(args.only.split(",")) if args.only else None

    rows, header = [], None
    for line in open(args.manifest):
        f = line.rstrip("\n").split("\t")
        if header is None:
            header = f
            continue
        r = dict(zip(header, f))
        if only is None or r["cluster"] in only:
            rows.append(r)
    by_cluster = defaultdict(list)
    for r in rows:
        by_cluster[r["cluster"]].append(r)

    tmp = f"/tmp/claude-1000/s/813319350404/scratchpad/mfez_{os.getpid()}.fa"
    out = open(args.out, "w")
    print("cluster", "model", "window", "offset", "cover", "on_target", "cms",
          "z_plus", "z_minus", "z_best", "n_folded", sep="\t", file=out)

    for cn in sorted(by_cluster, key=int):
        wins = by_cluster[cn]
        names, seqs = read_fasta(os.path.join(args.clusters, f"cluster{cn}.afa"))
        # evenly spaced sequences, so a window's sample is not all near-identical
        idx = list(range(len(seqs)))
        if len(idx) > args.sequences:
            step = len(idx) / args.sequences
            idx = [int(i * step) for i in range(args.sequences)]

        real = []
        for w in wins:
            lo, hi = int(w["col_lo"]), int(w["col_hi"])
            for k in idx:
                sub = "".join(c for c in seqs[k][lo:hi + 1].upper()
                              if c not in GAPS).replace("T", "U")
                if len(sub) < 20:
                    continue
                real.append((f"{w['model']}@{k}@p", sub))
                rc = sub.translate(COMPLEMENT)[::-1]
                real.append((f"{w['model']}@{k}@m", rc))

        shuf = shuffle(real, args.shuffles, args.seed, tmp)
        mfe_real = fold(real, args.chunk)
        mfe_shuf = fold(shuf, args.chunk)

        # group shuffle MFEs by the record they came from
        groups = defaultdict(list)
        for nm, _ in shuf:
            base = nm.rsplit("-shuffled-", 1)[0]
            if nm in mfe_shuf:
                groups[base].append(mfe_shuf[nm])

        zs = defaultdict(lambda: {"p": [], "m": []})
        for nm, _ in real:
            if nm not in mfe_real or len(groups.get(nm, ())) < 3:
                continue
            g = groups[nm]
            sd = statistics.pstdev(g)
            if sd <= 0:
                continue
            model, _, strand = nm.split("@")
            zs[model][strand].append((mfe_real[nm] - statistics.fmean(g)) / sd)

        for w in wins:
            z = zs.get(w["model"])
            if not z:
                continue
            zp = statistics.fmean(z["p"]) if z["p"] else float("nan")
            zm = statistics.fmean(z["m"]) if z["m"] else float("nan")
            cands = [v for v in (zp, zm) if v == v]
            if not cands:
                continue
            print(cn, w["model"], w["window"], w["offset"], w["cover"],
                  w["on_target"], w["cms"], f"{zp:.3f}", f"{zm:.3f}",
                  f"{min(cands):.3f}", len(z["p"]) + len(z["m"]),
                  sep="\t", file=out)
        out.flush()
        print(f"cluster {cn}: {len(wins)} windows, {len(real)} folded, "
              f"{len(shuf)} shuffles", file=sys.stderr)

    out.close()
    if os.path.exists(tmp):
        os.remove(tmp)


if __name__ == "__main__":
    main()
