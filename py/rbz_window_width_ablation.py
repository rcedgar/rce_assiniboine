#!/usr/bin/env python3
"""Do the wide windows earn their place, or do the narrow ones already find it all?

Two questions, answered separately because they are not the same.

ABLATION. Restrict the candidate pool to a subset of widths, re-run the whole
selection (top k per cluster, merged) and score against a null matched to that
subset's own geometry. This says what is ACHIEVABLE with those widths. A wider
window covers more columns and so hits loci by chance more often, which is why
the excess over the matched null is the number to read, not raw recovery.

ATTRIBUTION. In the real, unrestricted design, which widths actually get picked,
and how many loci are covered ONLY by a window wider than some cutoff? This says
what the wide windows CONTRIBUTE in practice, which can be less than what they
could achieve alone.

Run on any grid directory; defaults to the diverse arm.
"""

import argparse
import csv
import random
import statistics
from collections import defaultdict

RARE = {"new_vs5", "hairpin-meta", "twister-P1"}
WIDTHS = (50, 75, 100, 150, 200)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="dez_window_grid")
    p.add_argument("--k", type=int, default=4)
    p.add_argument("--reps", type=int, default=200)
    p.add_argument("--merge-gap", type=int, default=15)
    p.add_argument("--seed", type=int, default=41)
    p.add_argument("--out", default="dez_window_grid/width_ablation.tsv")
    return p.parse_args()


def read_tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def regress_out(y, X):
    k = len(X[0])
    A = [[sum(X[i][a] * X[i][c] for i in range(len(X))) for c in range(k)]
         for a in range(k)]
    v = [sum(X[i][a] * y[i] for i in range(len(X))) for a in range(k)]
    for c in range(k):
        p = max(range(c, k), key=lambda r: abs(A[r][c]))
        A[c], A[p] = A[p], A[c]
        v[c], v[p] = v[p], v[c]
        if abs(A[c][c]) < 1e-12:
            return y
        for r in range(k):
            if r != c:
                f = A[r][c] / A[c][c]
                for cc in range(c, k):
                    A[r][cc] -= f * A[c][cc]
                v[r] -= f * v[c]
    co = [v[c] / A[c][c] for c in range(k)]
    return [y[i] - sum(co[c] * X[i][c] for c in range(k)) for i in range(len(X))]


def main():
    args = parse_args()
    g = args.grid
    man = {r["model"]: r for r in read_tsv(f"{g}/manifest.tsv")}
    ali = {r["model"]: r for r in read_tsv(f"{g}/alifold_plus.tsv")}
    win = {r["model"]: r for r in read_tsv(f"{g}/windows.tsv")}
    sp = {r["model"]: float(r["self_paired"])
          for r in read_tsv(f"{g}/self_paired.tsv")}
    ed = {r["model"]: float(r["end_dist"])
          for r in read_tsv(f"{g}/end_dist.tsv")}
    loci = read_tsv(f"{g}/rbz_loci.tsv")
    n_loci = len(loci)
    n_rare = sum(1 for l in loci
                 if (l["cms"].split(",")[0] if l["cms"] else "") in RARE)
    allm = [m for m in ali if m in man and m in sp and m in ed and m in win]
    rng = random.Random(args.seed)

    def merge(iv):
        out = []
        for lo, hi in sorted(iv):
            if out and lo - out[-1][1] - 1 <= args.merge_gap:
                out[-1][1] = max(out[-1][1], hi)
            else:
                out.append([lo, hi])
        return out

    def score(picks):
        tp = fp = 0
        cols = defaultdict(set)
        bycl = defaultdict(list)
        for l in loci:
            bycl[l["cluster"]].append(l)
        for cn, ms in picks.items():
            for lo, hi in merge([(int(man[m]["col_lo"]), int(man[m]["col_hi"]))
                                 for m in ms]):
                cols[cn].update(range(lo, hi + 1))
                if any(min(hi, int(l["col_hi"])) - max(lo, int(l["col_lo"])) + 1 > 0
                       for l in bycl[cn]):
                    tp += 1
                else:
                    fp += 1
        found = rare = 0
        for l in loci:
            span = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
            if len(span & cols[l["cluster"]]) >= 0.5 * len(span):
                found += 1
                if (l["cms"].split(",")[0] if l["cms"] else "") in RARE:
                    rare += 1
        return found / n_loci, rare / max(1, n_rare), fp / max(1, tp + fp)

    def run(widths):
        models = [m for m in allm if int(man[m]["window"]) in widths]
        bycl = defaultdict(list)
        for m in models:
            bycl[man[m]["cluster"]].append(m)

        def stand(valf):
            v = {}
            for W in widths:
                b = [m for m in models if int(man[m]["window"]) == W]
                if len(b) < 30:
                    continue
                y = regress_out([valf(m) for m in b],
                                [[1.0, sp[m], ed[m]] for m in b])
                mu, sd = statistics.fmean(y), statistics.pstdev(y) or 1.0
                for m, yy in zip(b, y):
                    v[m] = (yy - mu) / sd
            return v
        npair = stand(lambda m: -int(ali[m]["n_pairs"]))
        cross = stand(lambda m: -float(win[m]["outlier"]))
        comb = {m: (npair.get(m, 9.0) + cross.get(m, 9.0)) / 2 for m in models}
        picks = {cn: sorted(ms, key=lambda m: comb.get(m, 9.0))[:args.k]
                 for cn, ms in bycl.items()}
        sens, rare, fpr = score(picks)
        shape = {cn: [man[m]["window"] for m in ms] for cn, ms in picks.items()}
        NS, NR = [], []
        for _ in range(args.reps):
            np_ = {}
            for cn, sizes in shape.items():
                pool = defaultdict(list)
                for m in bycl[cn]:
                    pool[man[m]["window"]].append(m)
                np_[cn] = [rng.choice(pool[s]) for s in sizes if pool[s]]
            a, b, _ = score(np_)
            NS.append(a); NR.append(b)
        ge = sum(1 for x in NS if x >= sens)
        return dict(sens=sens, null=statistics.fmean(NS),
                    excess=sens - statistics.fmean(NS),
                    p=(ge + 1) / (args.reps + 1), fpr=fpr, rare=rare,
                    rare_excess=rare - statistics.fmean(NR),
                    nwin=len(models), picks=picks)

    sets = [("single", (w,)) for w in WIDTHS]
    sets += [("cumulative", WIDTHS[:i]) for i in range(2, len(WIDTHS) + 1)]
    sets += [("drop widest", (50, 75, 100, 150)), ("narrow only", (50, 75))]

    rows = []
    print(f"{'widths':<22}{'wins':>7}{'sens':>7}{'null':>7}{'excess':>8}"
          f"{'p':>7}{'FP%':>7}{'rare':>7}{'rexc':>7}")
    seen = set()
    for kind, ws in sets:
        if ws in seen:
            continue
        seen.add(ws)
        r = run(set(ws))
        lab = "+".join(str(w) for w in ws)
        rows.append((lab, r))
        print(f"{lab:<22}{r['nwin']:>7}{r['sens']:>7.3f}{r['null']:>7.3f}"
              f"{r['excess']:>+8.3f}{r['p']:>7.3f}{100 * r['fpr']:>7.1f}"
              f"{r['rare']:>7.3f}{r['rare_excess']:>+7.3f}")

    with open(args.out, "w") as f:
        print("widths\tn_windows\tsens\tnull\texcess\tp\tfpr\trare\trare_excess",
              file=f)
        for lab, r in rows:
            print(f"{lab}\t{r['nwin']}\t{r['sens']:.4f}\t{r['null']:.4f}\t"
                  f"{r['excess']:.4f}\t{r['p']:.4f}\t{r['fpr']:.4f}\t"
                  f"{r['rare']:.4f}\t{r['rare_excess']:.4f}", file=f)
    print(f"\nwrote {args.out}")

    # ---- attribution, on the real unrestricted design
    full = run(set(WIDTHS))
    picked = defaultdict(int)
    for cn, ms in full["picks"].items():
        for m in ms:
            picked[int(man[m]["window"])] += 1
    tot = sum(picked.values())
    avail = defaultdict(int)
    for m in allm:
        avail[int(man[m]["window"])] += 1
    atot = sum(avail.values())
    print("\nattribution, in the real unrestricted design")
    print(f"  {'width':>6}{'available':>11}{'picked':>8}{'% of picks':>12}"
          f"{'% of pool':>11}{'enrichment':>12}")
    for w in WIDTHS:
        pf, af = picked[w] / tot, avail[w] / atot
        print(f"  {w:>6}{avail[w]:>11}{picked[w]:>8}{100 * pf:>11.1f}%"
              f"{100 * af:>10.1f}%{pf / af:>12.2f}")

    # loci reachable only via a window at least this wide
    bycl = defaultdict(list)
    for l in loci:
        bycl[l["cluster"]].append(l)
    for cut in (75, 100, 150, 200):
        only = 0
        for l in loci:
            span = set(range(int(l["col_lo"]), int(l["col_hi"]) + 1))
            nar = set()
            wide = set()
            for m in full["picks"].get(l["cluster"], []):
                r = range(int(man[m]["col_lo"]), int(man[m]["col_hi"]) + 1)
                (wide if int(man[m]["window"]) >= cut else nar).update(r)
            if (len(span & (nar | wide)) >= 0.5 * len(span)
                    and len(span & nar) < 0.5 * len(span)):
                only += 1
        print(f"  loci recovered only with help from windows >= {cut:>3}: "
              f"{only:>3} of {n_loci}")


if __name__ == "__main__":
    main()
