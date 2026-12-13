#!/usr/bin/env python3
"""Does the vleness LLR table depend on circle length?

The table in vleness/vleness.cpp was fitted on 400-900 nt circles drawn from
members of ROD clusters of size >= 8. Most of ROD is shorter than 400 nt, and
drawing members over-weights large families. This refits on 70% circuclust
centroids, one per family, sampled uniformly within length bins, and asks per
bin whether a bin-specific table beats the current global one.

Subcommands:
  sample   reservoir-sample centroid dot-brackets per length bin
  extract  write doubled sequences of the sample for cmsearch
  analyze  fit per-bin and pooled tables, cross-validated, and compare
"""

import argparse
import math
import random
import sys

# Inclusive length ranges.
BINS = [(100, 249), (250, 399), (400, 900), (901, 1500), (1501, 3000),
        (3001, 6000)]
BIN_NAMES = ["%d-%d" % b for b in BINS]

F_EDGES = [0.0, 0.002, 0.005, 0.01, 0.02, 0.04, 0.08, 0.13, 0.20, 0.30, 1.01]
B_EDGES = [0.0, 5, 8, 10, 12, 15, 18, 21, 24, 27, 101.0]
# The table now in vleness.cpp.
CUR_F = [2.290, 3.798, 4.675, 3.207, 3.144, 2.777, 1.694, -0.520, -0.680, -0.515]
CUR_B = [0.707, 0.746, 0.384, -0.426, -0.779, -0.985, 0.234, 1.735, 2.658, 4.487]
PSEUDO = 1.0
TARGETS = (0.30, 0.50, 0.70)


def len_bin(L):
    for k, (lo, hi) in enumerate(BINS):
        if lo <= L <= hi:
            return k
    return -1


def binof(v, edges):
    for i in range(len(edges) - 1):
        if edges[i] <= v < edges[i + 1]:
            return i
    return len(edges) - 2


# ---------------------------------------------------------------- sample

def cmd_sample(a):
    cen = set()
    with open(a.clusters) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 3)
            if f[2] == "centroid":
                cen.add(f[0])
    print("%d centroids" % len(cen), file=sys.stderr, flush=True)
    nwant = [int(x) for x in a.n.split(",")]
    if len(nwant) == 1:
        nwant = nwant * len(BINS)
    assert len(nwant) == len(BINS), "--n needs 1 or %d values" % len(BINS)
    rng = random.Random(a.seed)
    res = [[] for _ in BINS]
    seen = [0] * len(BINS)
    with open(a.folds) as fh:
        next(fh)
        for n, line in enumerate(fh, 1):
            if n % 2000000 == 0:
                print("  read %d" % n, file=sys.stderr, flush=True)
            lab, rest = line.split("\t", 1)
            if lab not in cen:
                continue
            f = line.rstrip("\n").split("\t")
            L = int(f[1])
            db = f[3]
            k = len_bin(L)
            if k < 0 or len(db) != L:
                continue
            seen[k] += 1
            r = res[k]
            if len(r) < nwant[k]:
                r.append((lab, L, db))
            else:
                j = rng.randrange(seen[k])
                if j < nwant[k]:
                    r[j] = (lab, L, db)
    with open(a.out, "w") as out:
        out.write("label\tlen_bin\tlength\tdot_bracket\n")
        for k, r in enumerate(res):
            rng.shuffle(r)
            for lab, L, db in r:
                out.write("%s\t%s\t%d\t%s\n" % (lab, BIN_NAMES[k], L, db))
            print("%s\tpool %d\tsampled %d" % (BIN_NAMES[k], seen[k], len(r)),
                  file=sys.stderr, flush=True)


# ---------------------------------------------------------------- extract

def cmd_extract(a):
    want = {}
    with open(a.sample) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 2)
            want[f[0]] = f[1]
    outs = {}
    for name in BIN_NAMES:
        outs[name] = open("%s/doubled_%s.fa" % (a.outdir, name), "w")
    n = 0

    def flush(lab, seq):
        s = "".join(seq)
        outs[want[lab]].write(">%s\n%s%s\n" % (lab, s, s))

    lab, seq, keep = None, [], False
    with open(a.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if keep:
                    flush(lab, seq)
                    n += 1
                lab = line[1:].split()[0]
                keep = lab in want
                seq = []
            elif keep:
                seq.append(line.strip())
    if keep:
        flush(lab, seq)
        n += 1
    for o in outs.values():
        o.close()
    print("wrote %d of %d doubled sequences" % (n, len(want)), file=sys.stderr)


# ---------------------------------------------------------------- analyze

def fit_llr(rows, col, edges):
    nb = len(edges) - 1
    pos = [PSEUDO] * nb
    neg = [PSEUDO] * nb
    for r in rows:
        b = binof(r[col], edges)
        if r[3]:
            pos[b] += 1
        else:
            neg[b] += 1
    tp, tn = sum(pos), sum(neg)
    return [math.log((pos[i] / tp) / (neg[i] / tn)) for i in range(nb)]


def score(r, tf, tb):
    return tf[binof(r[1], F_EDGES)] + tb[binof(r[2], B_EDGES)]


def recall_at_precision(scored, target):
    s = sorted(scored, key=lambda t: -t[0])
    npos = sum(1 for _, y in s if y)
    if npos == 0:
        return float("nan")
    tp = fp = 0
    best = 0.0
    i = 0
    # Thresholds fall between distinct scores only: ties move together.
    while i < len(s):
        j = i
        while j < len(s) and s[j][0] == s[i][0]:
            if s[j][1]:
                tp += 1
            else:
                fp += 1
            j += 1
        i = j
        if tp + fp >= 20 and tp / (tp + fp) >= target:
            best = max(best, tp / npos)
    return best


def auc(scored):
    s = sorted(scored, key=lambda t: t[0])
    npos = sum(1 for _, y in s if y)
    nneg = len(s) - npos
    if npos == 0 or nneg == 0:
        return float("nan")
    rank_sum = 0.0
    i = 0
    while i < len(s):
        j = i
        while j < len(s) and s[j][0] == s[i][0]:
            j += 1
        mid = (i + 1 + j) / 2.0
        rank_sum += mid * sum(1 for t in s[i:j] if t[1])
        i = j
    return (rank_sum - npos * (npos + 1) / 2.0) / (npos * nneg)


def cmd_analyze(a):
    rows_by_bin = {n: [] for n in BIN_NAMES}
    binname = {}
    with open(a.sample) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 2)
            binname[f[0]] = f[1]
    hit_strong, hit_any = set(), set()
    for path in a.tblout:
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split()
                if len(f) < 17:
                    continue
                hit_any.add(f[0])
                if f[16] == "!":
                    hit_strong.add(f[0])
    hits = hit_any if a.any_hit else hit_strong
    with open(a.features) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            lab = f[0]
            rows_by_bin[binname[lab]].append(
                (lab, float(f[2]), float(f[3]), lab in hits))

    out = open(a.report, "w")

    def p(s=""):
        print(s)
        out.write(s + "\n")

    p("labels: %s cmsearch hits (%d circles with any hit, %d with a ! hit)"
      % ("any" if a.any_hit else "significant (!)", len(hit_any),
         len(hit_strong)))
    p()
    p("bin\tn\tpos\tbase_rate")
    for name in BIN_NAMES:
        r = rows_by_bin[name]
        npos = sum(1 for x in r if x[3])
        p("%s\t%d\t%d\t%.2f%%" % (name, len(r), npos,
                                   100.0 * npos / max(1, len(r))))
    p()

    rng = random.Random(a.seed)
    fold_of = {}
    for name in BIN_NAMES:
        labs = [x[0] for x in rows_by_bin[name]]
        rng.shuffle(labs)
        for i, lab in enumerate(labs):
            fold_of[lab] = i % a.folds

    allrows = [x for n in BIN_NAMES for x in rows_by_bin[n]]
    rules = ["flatness alone", "pct_bulge alone", "current table",
             "pooled refit", "per-bin refit"]
    scored = {n: {r: [] for r in rules} for n in BIN_NAMES}
    for k in range(a.folds):
        tr_all = [x for x in allrows if fold_of[x[0]] != k]
        pf, pb = fit_llr(tr_all, 1, F_EDGES), fit_llr(tr_all, 2, B_EDGES)
        for name in BIN_NAMES:
            r = rows_by_bin[name]
            tr = [x for x in r if fold_of[x[0]] != k]
            te = [x for x in r if fold_of[x[0]] == k]
            bf, bb = fit_llr(tr, 1, F_EDGES), fit_llr(tr, 2, B_EDGES)
            sc = scored[name]
            for x in te:
                y = x[3]
                sc["flatness alone"].append((-x[1], y))
                sc["pct_bulge alone"].append((x[2], y))
                sc["current table"].append((score(x, CUR_F, CUR_B), y))
                sc["pooled refit"].append((score(x, pf, pb), y))
                sc["per-bin refit"].append((score(x, bf, bb), y))

    p("%d-fold cross-validated, folds within each length bin" % a.folds)
    p("recall at precision >= 30/50/70%, and AUC; nan = no positives")
    for name in BIN_NAMES:
        p()
        p("length %s" % name)
        p("%-16s\t%8s\t%8s\t%8s\t%6s" % ("rule", "p>=30%", "p>=50%",
                                         "p>=70%", "AUC"))
        for rule in rules:
            sc = scored[name][rule]
            p("%-16s\t%8s\t%8s\t%8s\t%6.3f" % tuple(
                [rule] + ["%.1f%%" % (100 * recall_at_precision(sc, t))
                          for t in TARGETS] + [auc(sc)]))

    p()
    p("LLR tables fitted on all data in each bin (pooled = all bins)")
    tables = [("current", CUR_F, CUR_B),
              ("pooled", fit_llr(allrows, 1, F_EDGES),
               fit_llr(allrows, 2, B_EDGES))]
    for name in BIN_NAMES:
        r = rows_by_bin[name]
        tables.append((name, fit_llr(r, 1, F_EDGES), fit_llr(r, 2, B_EDGES)))
    p()
    p("flatness bin\t" + "\t".join(t[0] for t in tables))
    for i in range(len(F_EDGES) - 1):
        p("[%.3f,%.3f)\t" % (F_EDGES[i], F_EDGES[i + 1]) +
          "\t".join("%+.2f" % t[1][i] for t in tables))
    p()
    p("pct_bulge bin\t" + "\t".join(t[0] for t in tables))
    for i in range(len(B_EDGES) - 1):
        p("[%g,%g)\t" % (B_EDGES[i], B_EDGES[i + 1]) +
          "\t".join("%+.2f" % t[2][i] for t in tables))

    with open(a.tables, "w") as fh:
        fh.write("table\tfeature\tlo\thi\tllr\n")
        for tname, tf, tb in tables:
            for i in range(len(F_EDGES) - 1):
                fh.write("%s\tflatness\t%g\t%g\t%.4f\n"
                         % (tname, F_EDGES[i], F_EDGES[i + 1], tf[i]))
            for i in range(len(B_EDGES) - 1):
                fh.write("%s\tpct_bulge\t%g\t%g\t%.4f\n"
                         % (tname, B_EDGES[i], B_EDGES[i + 1], tb[i]))
    out.close()


# ---------------------------------------------------------------- final

# The length bins vleness uses. Below 400 the two sample bins are merged,
# weighted by pool size, because neither has enough ribozymes alone.
VBINS = [("<400", 0, 399, ["100-249", "250-399"]),
         ("400-900", 400, 900, ["400-900"]),
         ("901-1500", 901, 1500, ["901-1500"]),
         ("1501-3000", 1501, 3000, ["1501-3000"]),
         (">3000", 3001, 10 ** 9, ["3001-6000"])]
THRESHOLDS = [-6, -5, -4, -3, -2, -1, 0, 1, 2, 3]


def read_pools(path):
    """pool / sampled per sample bin, from sample.log"""
    w = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == 3 and f[1].startswith("pool "):
                w[f[0]] = int(f[1].split()[1]) / int(f[2].split()[1])
    return w


def fit_weighted(rows, wt):
    """(flatness LLR, pct_bulge LLR, log prior odds) from weighted rows"""
    out = []
    for col, edges in ((1, F_EDGES), (2, B_EDGES)):
        nb = len(edges) - 1
        pos = [0.0] * nb
        neg = [0.0] * nb
        for r in rows:
            b = binof(r[col], edges)
            if r[3]:
                pos[b] += wt[r[0]]
            else:
                neg[b] += wt[r[0]]
        # add-one smoothing in units of a typical row weight
        unit_p = sum(pos) / max(1, sum(1 for r in rows if r[3]))
        unit_n = sum(neg) / max(1, sum(1 for r in rows if not r[3]))
        pos = [x + PSEUDO * unit_p for x in pos]
        neg = [x + PSEUDO * unit_n for x in neg]
        tp, tn = sum(pos), sum(neg)
        out.append([math.log((pos[i] / tp) / (neg[i] / tn)) for i in range(nb)])
    wp = sum(wt[r[0]] for r in rows if r[3])
    wn = sum(wt[r[0]] for r in rows if not r[3])
    out.append(math.log(wp / wn))
    return out


def raw_score(r, t):
    return t[0][binof(r[1], F_EDGES)] + t[1][binof(r[2], B_EDGES)]


def platt(zs, ys, ws):
    """weighted 1-D logistic fit p = 1/(1+exp(-(a z + b))) by Newton"""
    a, b = 1.0, 0.0
    W = sum(ws)
    P = sum(w for y, w in zip(ys, ws) if y)
    b = math.log(P / (W - P))
    for _ in range(100):
        ga = gb = haa = hab = hbb = 0.0
        for z, y, w in zip(zs, ys, ws):
            t = a * z + b
            pr = 1.0 / (1.0 + math.exp(-t)) if t > -700 else 0.0
            d = (pr - (1.0 if y else 0.0)) * w
            v = pr * (1 - pr) * w
            ga += d * z
            gb += d
            haa += v * z * z
            hab += v * z
            hbb += v
        det = haa * hbb - hab * hab
        if det <= 0:
            break
        da = (hbb * ga - hab * gb) / det
        db = (haa * gb - hab * ga) / det
        a -= da
        b -= db
        if abs(da) < 1e-9 and abs(db) < 1e-9:
            break
    return a, b


def cmd_final(a):
    pools = read_pools(a.sample_log)
    sbin, rows = {}, {}
    with open(a.sample) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t", 2)
            sbin[f[0]] = f[1]
    hits = set()
    for path in a.tblout:
        with open(path) as fh:
            for line in fh:
                f = line.split()
                if not line.startswith("#") and len(f) >= 17 and f[16] == "!":
                    hits.add(f[0])
    wt = {}
    with open(a.features) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            lab = f[0]
            wt[lab] = pools[sbin[lab]]
            rows.setdefault(sbin[lab], []).append(
                (lab, float(f[2]), float(f[3]), lab in hits))

    rng = random.Random(a.seed)
    fold_of = {}
    for name in BIN_NAMES:
        labs = [x[0] for x in rows[name]]
        rng.shuffle(labs)
        for i, lab in enumerate(labs):
            fold_of[lab] = i % a.folds

    out = open(a.report, "w")

    def p(x=""):
        print(x)
        out.write(x + "\n")

    p("Calibrated S = a * (LLR(flatness) + LLR(pct_bulge)) + b, one table and")
    p("one (a, b) per length bin. Tables are fitted on 70% circuclust centroids")
    p("weighted to the full centroid pool; (a, b) is a logistic fit to the")
    p("out-of-fold LLR sums, so S is calibrated log-odds of carrying a")
    p("ribozyme. Positives are significant (!) cmsearch hits. Out-of-fold, %d"
      % a.folds)
    p("folds; counts are weighted to the ROD centroid pool.")
    oof = {}
    tables = {}
    for vname, lo, hi, members in VBINS:
        vrows = [x for m in members for x in rows[m]]
        z = {}
        for k in range(a.folds):
            t = fit_weighted([x for x in vrows if fold_of[x[0]] != k], wt)
            for x in vrows:
                if fold_of[x[0]] == k:
                    z[x[0]] = raw_score(x, t)
        # Platt scaling, itself cross-validated for the evaluation.
        for k in range(a.folds):
            tr = [x for x in vrows if fold_of[x[0]] != k]
            pa, pb = platt([z[x[0]] for x in tr], [x[3] for x in tr],
                           [wt[x[0]] for x in tr])
            for x in vrows:
                if fold_of[x[0]] == k:
                    oof[x[0]] = (vname, pa * z[x[0]] + pb, x[3], wt[x[0]])
        tf, tb, _ = fit_weighted(vrows, wt)
        pa, pb = platt([z[x[0]] for x in vrows], [x[3] for x in vrows],
                       [wt[x[0]] for x in vrows])
        tables[vname] = (tf, tb, pa, pb)

    def table_for(pred):
        sel = [v for v in oof.values() if pred(v)]
        P = sum(w for _, _, y, w in sel if y)
        N = sum(w for _, _, y, w in sel)
        p("  pool %.0f circles, %.0f ribozymes, base rate %.3f%%"
          % (N, P, 100 * P / N))
        p("  S >=\tkept\tribozymes\tprecision\trecall\texpected_precision")
        for th in THRESHOLDS:
            k = [(s, y, w) for _, s, y, w in sel if s >= th]
            kn = sum(w for _, _, w in k)
            kp = sum(w for _, y, w in k if y)
            if kn == 0:
                continue
            exp = sum(w / (1 + math.exp(-s)) for s, _, w in k) / kn
            p("  %d\t%.0f\t%.0f\t%.1f%%\t%.1f%%\t%.1f%%"
              % (th, kn, kp, 100 * kp / kn, 100 * kp / P, 100 * exp))

    p()
    p("all lengths")
    table_for(lambda v: True)
    for vname, _, _, _ in VBINS:
        p()
        p("length %s" % vname)
        table_for(lambda v, n=vname: v[0] == n)

    p()
    p("tables fitted on all data")
    p("scale a, offset b\t" + "\t".join(
        "%s %.3f %+.3f" % (v[0], tables[v[0]][2], tables[v[0]][3]) for v in VBINS))
    with open(a.tables, "w") as fh:
        fh.write("len_bin\tlen_lo\tlen_hi\tfeature\tlo\thi\tllr\n")
        for vname, lo, hi, _ in VBINS:
            tf, tb, pa, pb = tables[vname]
            fh.write("%s\t%d\t%d\tscale\tNA\tNA\t%.4f\n" % (vname, lo, hi, pa))
            fh.write("%s\t%d\t%d\toffset\tNA\tNA\t%.4f\n" % (vname, lo, hi, pb))
            for i in range(len(F_EDGES) - 1):
                fh.write("%s\t%d\t%d\tflatness\t%g\t%g\t%.4f\n"
                         % (vname, lo, hi, F_EDGES[i], F_EDGES[i + 1], tf[i]))
            for i in range(len(B_EDGES) - 1):
                fh.write("%s\t%d\t%d\tpct_bulge\t%g\t%g\t%.4f\n"
                         % (vname, lo, hi, B_EDGES[i], B_EDGES[i + 1], tb[i]))
    out.close()

    # Source snippets, so vleness.cpp and vleness_reference.py match exactly.
    with open(a.cpp, "w") as fh:
        fh.write("static const int kLenBins = %d;\n" % len(VBINS))
        fh.write("static const int kLenBinMax[kLenBins] = {%s};\n"
                 % ", ".join(str(min(v[2], 2147483647)) for v in VBINS))
        fh.write("static const double kScale[kLenBins] = {%s};\n"
                 % ", ".join("%.3f" % tables[v[0]][2] for v in VBINS))
        fh.write("static const double kOffset[kLenBins] = {%s};\n"
                 % ", ".join("%.3f" % tables[v[0]][3] for v in VBINS))
        for nm, idx in (("kFlatLlr", 0), ("kBulgeLlr", 1)):
            fh.write("static const double %s[kLenBins][kBins] = {\n" % nm)
            for v in VBINS:
                fh.write("    {%s},  // %s\n" % (
                    ", ".join("%.3f" % x for x in tables[v[0]][idx]), v[0]))
            fh.write("};\n")
    with open(a.py, "w") as fh:
        fh.write("LEN_BIN_MAX = [%s]\n" % ", ".join(str(v[2]) for v in VBINS))
        fh.write("SCALE = [%s]\n" % ", ".join("%.3f" % tables[v[0]][2] for v in VBINS))
        fh.write("OFFSET = [%s]\n" % ", ".join("%.3f" % tables[v[0]][3] for v in VBINS))
        for nm, idx in (("F_LLR", 0), ("B_LLR", 1)):
            fh.write("%s = [\n" % nm)
            for v in VBINS:
                fh.write("    [%s],  # %s\n" % (
                    ", ".join("%.3f" % x for x in tables[v[0]][idx]), v[0]))
            fh.write("]\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sample")
    s.add_argument("--clusters", required=True)
    s.add_argument("--folds", required=True)
    s.add_argument("--n", required=True,
                   help="sample size per length bin: one value, or one per bin, comma-separated")
    s.add_argument("--seed", type=int, default=31)
    s.add_argument("--out", required=True)
    e = sub.add_parser("extract")
    e.add_argument("--sample", required=True)
    e.add_argument("--fasta", required=True)
    e.add_argument("--outdir", required=True)
    z = sub.add_parser("analyze")
    z.add_argument("--sample", required=True)
    z.add_argument("--features", required=True, help="vleness output")
    z.add_argument("--tblout", required=True, nargs="+")
    z.add_argument("--folds", type=int, default=5)
    z.add_argument("--seed", type=int, default=17)
    z.add_argument("--any-hit", action="store_true",
                   help="count '?' hits as positives too")
    z.add_argument("--report", required=True)
    z.add_argument("--tables", required=True)
    fz = sub.add_parser("final")
    fz.add_argument("--sample", required=True)
    fz.add_argument("--sample-log", required=True)
    fz.add_argument("--features", required=True)
    fz.add_argument("--tblout", required=True, nargs="+")
    fz.add_argument("--folds", type=int, default=5)
    fz.add_argument("--seed", type=int, default=17)
    fz.add_argument("--report", required=True)
    fz.add_argument("--tables", required=True)
    fz.add_argument("--cpp", required=True)
    fz.add_argument("--py", required=True)
    a = ap.parse_args()
    {"sample": cmd_sample, "extract": cmd_extract,
     "analyze": cmd_analyze, "final": cmd_final}[a.cmd](a)


if __name__ == "__main__":
    main()
