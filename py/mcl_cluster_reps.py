#!/usr/bin/env python3
# Summarize an MCL clustering and pick one representative per cluster.
#
# Representative = member with the highest summed bitscore to other members
# of the same cluster (most "central"); singletons represent themselves.
#
# Usage: mcl_cluster_reps.py blast.tsv input.faa mcl_out.txt out_prefix
# Writes:
#   out_prefix.clusters.tsv   cluster_id  size  rep  members(comma-sep)
#   out_prefix.reps.faa       representative sequences, largest cluster first
#   out_prefix.members.tsv    label  cluster_id  is_rep

import sys

blast_fn, faa_fn, mcl_fn, prefix = sys.argv[1:5]

seqs = {}
order = []
label = None
with open(faa_fn) as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith(">"):
            label = line[1:]
            order.append(label)
            seqs[label] = []
        else:
            seqs[label].append(line)
seqs = {k: "".join(v) for k, v in seqs.items()}

# Best bitscore per unordered pair
bits = {}
with open(blast_fn) as f:
    for line in f:
        fs = line.rstrip("\n").split("\t")
        q, t, b = fs[0], fs[1], float(fs[11])
        if q == t:
            continue
        key = (q, t) if q < t else (t, q)
        if b > bits.get(key, 0.0):
            bits[key] = b

clusters = []
with open(mcl_fn) as f:
    for line in f:
        line = line.rstrip("\n")
        if line:
            clusters.append(line.split("\t"))

# Sequences absent from MCL output (no hits at all) become singletons
seen = set(x for c in clusters for x in c)
for lab in order:
    if lab not in seen:
        clusters.append([lab])
clusters.sort(key=lambda c: -len(c))

with open(prefix + ".clusters.tsv", "w") as fc, \
     open(prefix + ".reps.faa", "w") as fr, \
     open(prefix + ".members.tsv", "w") as fm:
    fc.write("cluster\tsize\trep\tmembers\n")
    fm.write("label\tcluster\tis_rep\n")
    for ci, c in enumerate(clusters):
        best, best_score = c[0], -1.0
        for a in c:
            s = 0.0
            for b in c:
                if a != b:
                    s += bits.get((a, b) if a < b else (b, a), 0.0)
            if s > best_score:
                best, best_score = a, s
        cid = "C%d" % ci
        fc.write("%s\t%d\t%s\t%s\n" % (cid, len(c), best, ",".join(c)))
        for a in c:
            fm.write("%s\t%s\t%d\n" % (a, cid, 1 if a == best else 0))
        fr.write(">%s;cluster=%s;size=%d\n" % (best, cid, len(c)))
        s = seqs[best]
        for i in range(0, len(s), 80):
            fr.write(s[i:i + 80] + "\n")

sizes = [len(c) for c in clusters]
print("%s\tclusters=%d\tsingletons=%d\tmax=%d" %
      (prefix, len(clusters), sizes.count(1), max(sizes)))
