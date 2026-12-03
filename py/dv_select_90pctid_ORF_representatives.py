#!/usr/bin/env python3
# Select one representative ORF per 90% id protein cluster.
# Usage: python py/dv_select_90pctid_ORF_representatives.py clusters.uc orfs.fa > reps.fa
#   clusters.uc: uclust output, labels are protein_ids
#   orfs.fa: output of gb_get_orfs.py, labels are
#     NT_ACC DEFINITION [/note="..."] /protein_id="..."
# Preference: RefSeq nt accession (NC_), then fewest Xs, then cluster order (centroid first).

import sys
import re
import fasta

ucfn = sys.argv[1]
fafn = sys.argv[2]

pid2label = {}
pid2seq = {}

def on_seq(label, seq):
	m = re.search(r'/protein_id="([^"]+)"', label)
	if m is None:
		pid = label.split()[0]
	else:
		pid = m.group(1)
	assert pid not in pid2label, "duplicate protein_id " + pid
	pid2label[pid] = label
	pid2seq[pid] = seq

fasta.ReadSeqsOnSeq(fafn, on_seq)

centroids = []
cluster2members = {}
for line in open(ucfn):
	flds = line.rstrip("\r\n").split('\t')
	X = flds[0]
	q = flds[8]
	t = flds[9]
	if X == 'S':
		centroids.append(q)
		cluster2members[q] = [ q ]
	elif X == 'H':
		cluster2members[t].append(q)

def is_refseq(pid):
	return pid2label[pid].startswith("NC_")

def key(pid):
	# smaller is better
	return (0 if is_refseq(pid) else 1, pid2seq[pid].upper().count('X'))

for centroid in centroids:
	members = cluster2members[centroid]
	rep = members[0]
	for member in members[1:]:
		if key(member) < key(rep):
			rep = member
	fasta.WriteSeq(sys.stdout, pid2seq[rep], pid2label[rep])
