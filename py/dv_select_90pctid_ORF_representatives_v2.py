#!/usr/bin/env python3
# Select one representative sequence per 90% id protein cluster.
# Usage: python py/dv_select_90pctid_ORF_representatives_v2.py clusters.uc seqs.fa > reps.fa
#   clusters.uc: uclust output (S=centroid, H=member, C=cluster summary)
#   seqs.fa: GenBank proteins (labels like QED55974.1) plus predicted
#     ORFs (labels like SRR10849655_345564_orf8)
# Priority: GenBank > orf, then fewest Xs, then cluster order (centroid first).
# Special case: if cluster has both GenBank and orf, prefer the best orf
#   if it has at least 50% fewer Xs than the best GenBank sequence.

import sys
import re
import fasta

ucfn = sys.argv[1]
fafn = sys.argv[2]

label2seq = {}

def on_seq(label, seq):
	assert label not in label2seq, "duplicate label " + label
	label2seq[label] = seq

fasta.ReadSeqsOnSeq(fafn, on_seq)

centroids = []
cluster2members = {}
for line in open(ucfn):
	flds = line.rstrip("\r\n").split('\t')
	X = flds[0]
	q = flds[8]
	if X == 'S':
		centroids.append(q)
		cluster2members[q] = [ q ]
	elif X == 'H':
		cluster2members[flds[9]].append(q)

orf_re = re.compile(r'_orf\d+$')

def is_orf(label):
	return orf_re.search(label) is not None

def nx(label):
	return label2seq[label].upper().count('X')

def best(labels):
	# min() keeps the first of ties, i.e. cluster order
	if len(labels) == 0:
		return None
	return min(labels, key=nx)

ngb = 0
norf = 0
nspecial = 0
for centroid in centroids:
	members = cluster2members[centroid]
	best_gb = best([ m for m in members if not is_orf(m) ])
	best_orf = best([ m for m in members if is_orf(m) ])
	if best_gb is None:
		rep = best_orf
	elif best_orf is None:
		rep = best_gb
	elif nx(best_orf) <= 0.5*nx(best_gb) and nx(best_orf) < nx(best_gb):
		rep = best_orf
		nspecial += 1
	else:
		rep = best_gb
	if is_orf(rep):
		norf += 1
	else:
		ngb += 1
	fasta.WriteSeq(sys.stdout, label2seq[rep], rep)

sys.stderr.write("%d clusters, %d GenBank reps, %d orf reps (%d orf preferred over GenBank by Xs)\n" % \
	(len(centroids), ngb, norf, nspecial))
