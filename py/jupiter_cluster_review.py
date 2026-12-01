#!/usr/bin/python3
"""Jupiter-plot review sheet for randomly chosen circuclust clusters.

Usage:
  jupiter_cluster_review.py ROTATED_FA DOTBRACKET_TSV [--nclusters 10] [--min_members 4]
      [--seed 1] [--cols 4] > out.svg

ROTATED_FA is output of rotate_circuclust_dotbracket.py (sorted by cluster,
centroid first, centroid labels have rotated=R;cluster_size=N;).
One row per cluster: centroid then (cols-1) randomly chosen members.

Structures:
  centroid, strand + member: dot-bracket from DOTBRACKET_TSV (RNAfold --circ of the
    original sequence), pairs remapped by rotated= (exact).
  strand - member: stored sequence is a reverse complement, so it is refolded with
    RNAfold --circ in its stored (rotated) frame.
Layout: position 1 at north, positions run clockwise.
"""

import argparse
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile

parser = argparse.ArgumentParser()
parser.add_argument("fasta")
parser.add_argument("dotbracket_tsv")
parser.add_argument("--nclusters", type=int, default=10)
parser.add_argument("--min_members", type=int, default=4, help="members excluding centroid")
parser.add_argument("--seed", type=int, default=1)
parser.add_argument("--cols", type=int, default=4)
parser.add_argument("--diameter", type=float, default=300)
parser.add_argument("--rnafold", default=os.path.expanduser("~/.conda/envs/std/bin/RNAfold"))
parser.add_argument("--threads", type=int, default=32)
parser.add_argument("--title", default=None)
Args = parser.parse_args()

sys.argv = [sys.argv[0]]  # jupiter_svg_lib reads argv[2] as config at import
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import jupiter_svg_lib  # noqa: E402

COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")
STROKE = 3.75
FONT_SIZE = 12
LINE_H = 16
ROW_HEAD_H = 22
LABEL_H = 2 * LINE_H


def log(*a):
    print(*a, file=sys.stderr)


def read_fasta(fn):
    lab = None
    seq = []
    with open(fn) as f:
        for line in f:
            if line.startswith(">"):
                if lab is not None:
                    yield lab, "".join(seq)
                lab = line[1:].rstrip("\n")
                seq = []
            else:
                seq.append(line.strip())
    if lab is not None:
        yield lab, "".join(seq)


def parse_ann(label):
    contig = label.split(" ", 1)[0]
    ann = label.rsplit(" ", 1)[1]
    flds = ann.rstrip(";").split(";")
    kind = "centroid" if flds[0].startswith("centroid") else "member"
    cluster = int(flds[0][len(kind):])
    d = dict(f.split("=", 1) for f in flds[1:] if "=" in f)
    return contig, kind, cluster, d


def pairs_from_db(db):
    st = []
    P = []
    for k, c in enumerate(db):
        if c == "(":
            st.append(k)
        elif c == ")":
            P.append((st.pop(), k))
    assert not st
    return P


def xml(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def text(x, y, slot_w, s, size=FONT_SIZE, weight="normal", anchor="middle"):
    fit = slot_w * 0.92
    tl = ""
    if anchor == "middle" and len(s) * 0.6 * size > fit:
        tl = ' textLength="%.6g" lengthAdjust="spacingAndGlyphs"' % fit
    print('<text x="%.6g" y="%.6g" text-anchor="%s" font-family="sans-serif" font-size="%d" '
          'font-weight="%s"%s>%s</text>' % (x, y, anchor, size, weight, tl, xml(s)))


# ---- pass 1: candidate clusters ----
cands = []
with open(Args.fasta) as f:
    for line in f:
        if line.startswith(">") and " centroid" in line:
            contig, kind, c, d = parse_ann(line[1:].rstrip("\n"))
            if kind == "centroid" and int(d["cluster_size"]) - 1 >= Args.min_members:
                cands.append(c)
log("%d clusters with >= %d members" % (len(cands), Args.min_members))
rng = random.Random(Args.seed)
chosen = sorted(rng.sample(cands, Args.nclusters))
chosen_set = set(chosen)

# ---- pass 2: records of chosen clusters ----
recs = {c: {"centroid": None, "members": []} for c in chosen}
for lab, seq in read_fasta(Args.fasta):
    contig, kind, c, d = parse_ann(lab)
    if c not in chosen_set:
        continue
    r = (contig, d, seq)
    if kind == "centroid":
        recs[c]["centroid"] = r
    else:
        recs[c]["members"].append(r)

rows = []
for c in chosen:
    m = recs[c]["members"]
    picks = rng.sample(m, Args.cols - 1)
    rows.append((c, len(m) + 1, [("centroid",) + recs[c]["centroid"]] + [("member",) + p for p in picks]))

# ---- structures ----
need_db = set()
minus = []
for c, size, plots in rows:
    for kind, contig, d, seq in plots:
        if kind == "member" and d["strand"] == "-":
            minus.append((contig, seq))
        else:
            need_db.add(contig)

dbs = {}
with open(Args.dotbracket_tsv) as f:
    f.readline()
    for line in f:
        flds = line.rstrip("\n").split("\t")
        if flds[0] in need_db:
            dbs[flds[0]] = (flds[3], flds[2])
missing = need_db - set(dbs)
if missing:
    sys.exit("dot-brackets not found: %s" % sorted(missing)[:5])

folded = {}
if minus:
    log("folding %d minus-strand members with RNAfold --circ" % len(minus))
    inp = "".join(">%s\n%s\n" % (c, s.replace("T", "U")) for c, s in minus)
    out = subprocess.run([Args.rnafold, "--circ", "--noPS", "--jobs=%d" % Args.threads],
                         input=inp, capture_output=True, text=True, check=True).stdout
    lines = [l for l in out.splitlines() if l.strip()]
    i = 0
    while i < len(lines):
        name = lines[i][1:].split()[0]
        struct, mfe = lines[i + 2].rsplit(" ", 1) if " " in lines[i + 2] else (lines[i + 2], "")
        mfe = mfe.strip("() ")
        folded[name] = (struct.strip(), mfe)
        i += 3


def plot_pairs(kind, contig, d, seq):
    """Return (pairs in stored/rotated frame, n, mfe, source)."""
    n = len(seq)
    if kind == "member" and d["strand"] == "-":
        db, mfe = folded[contig]
        assert len(db) == n
        return pairs_from_db(db), n, mfe, "refold"
    db, mfe = dbs[contig]
    assert len(db) == n, (contig, len(db), n)
    k = int(d["rotated"])
    return [((i - k) % n, (j - k) % n) for i, j in pairs_from_db(db)], n, mfe, "rotated"


# ---- SVG ----
Diam = Args.diameter
Radius = Diam / 2
Margin = 0.05 * Diam
SlotW = Diam + STROKE + 2 * Margin
SlotH = ROW_HEAD_H + LABEL_H + Diam + STROKE + 2 * Margin
TitleH = 30 if Args.title else 0
Width = Args.cols * SlotW
Height = TitleH + len(rows) * SlotH

print('<?xml version="1.0" encoding="UTF-8"?>')
print('<svg xmlns="http://www.w3.org/2000/svg" width="%.6f" height="%.6f" viewBox="0 0 %.6f %.6f">'
      % (Width, Height, Width, Height))
print('<rect width="100%" height="100%" fill="#ffffff"/>')
if Args.title:
    text(Width / 2, 22, Width, Args.title, size=18, weight="bold")

tmp = tempfile.mkdtemp(prefix="jupiter_review_")
try:
    for ri, (c, size, plots) in enumerate(rows):
        y0 = TitleH + ri * SlotH
        print('<line x1="0" y1="%.6g" x2="%.6g" y2="%.6g" stroke="#bbbbbb" stroke-width="1"/>' % (y0 + 2, Width, y0 + 2))
        text(8, y0 + 17, Width, "Cluster %d  (size %d)" % (c, size), size=14, weight="bold", anchor="start")
        for ci, (kind, contig, d, seq) in enumerate(plots):
            P, n, mfe, src = plot_pairs(kind, contig, d, seq)
            cx = ci * SlotW + Margin + STROKE / 2 + Radius
            cy = y0 + ROW_HEAD_H + LABEL_H + Margin + STROKE / 2 + Radius
            text(cx, y0 + ROW_HEAD_H + FONT_SIZE, SlotW, ("CENTROID " if kind == "centroid" else "") + contig,
                 weight="bold" if kind == "centroid" else "normal")
            if kind == "centroid":
                stats = "L=%d MFE=%s rotated=%s" % (n, mfe, d["rotated"])
            else:
                stats = "L=%d strand=%s pctid=%s rotated=%s%s" % (
                    n, d["strand"], d.get("pctid", "?"), d["rotated"], " (refold)" if src == "refold" else "")
            text(cx, y0 + ROW_HEAD_H + FONT_SIZE + LINE_H, SlotW, stats)

            partner = {}
            for i, j in P:
                partner[i] = j
            path = os.path.join(tmp, "%d_%d.tsv" % (ri, ci))
            with open(path, "w") as f:
                f.write("i\tx\ty\tS\tj\n")
                for q in range(n):
                    th = 2 * math.pi * q / n  # from north, clockwise (SVG y down)
                    x = (1 + math.sin(th)) / 2
                    y = (1 - math.cos(th)) / 2
                    if q in partner:
                        f.write("%d\t%.5f\t%.5f\t1\t%d\n" % (q, x, y, partner[q]))
                    else:
                        S = 1 if q in partner.values() else 0
                        f.write("%d\t%.5f\t%.5f\t%d\t.\n" % (q, x, y, S))
            jupiter_svg_lib.DrawJupiter(path, cx, cy, Radius)
            # north tick marks position 1
            print('<line x1="%.6g" y1="%.6g" x2="%.6g" y2="%.6g" stroke="black" stroke-width="3"/>'
                  % (cx, cy - Radius - 8, cx, cy - Radius + 8))
finally:
    shutil.rmtree(tmp)

print("</svg>")
log("done: %d rows" % len(rows))
