#!/usr/bin/env python3
# Given PAF from mapping queries (e.g. ROD contigs) to a doubled circular
# reference, report for each reference contig whether a query covers it.
# A hit counts if query coverage >= minqcov, coverage of the original
# (undoubled) reference length >= mintcov, and identity >= minid.
# Usage: circ_paf_present.py lengths.tsv hits.paf out.tsv [minid minqcov mintcov]
import sys

flens, fpaf, fout = sys.argv[1:4]
minid = float(sys.argv[4]) if len(sys.argv) > 4 else 0.9
minqcov = float(sys.argv[5]) if len(sys.argv) > 5 else 0.9
mintcov = float(sys.argv[6]) if len(sys.argv) > 6 else 0.9

Labels = []
Len = {}
for Line in open(flens):
	Label, L = Line.rstrip("\n").split("\t")
	Labels.append(Label)
	Len[Label] = int(L)

Best = {}	# tlabel -> (score, qname, qlen, id, qcov, tcov)
NHits = {}
for Line in open(fpaf):
	f = Line.split("\t")
	qname = f[0]
	qlen = int(f[1])
	qs, qe = int(f[2]), int(f[3])
	tname = f[5]
	ts, te = int(f[7]), int(f[8])
	nmatch, alen = int(f[9]), int(f[10])
	L = Len[tname]
	pid = nmatch/alen
	qcov = (qe - qs)/qlen
	tcov = min(1.0, (te - ts)/L)
	if pid < minid or qcov < minqcov or tcov < mintcov:
		continue
	NHits[tname] = NHits.get(tname, 0) + 1
	score = pid*qcov*tcov
	if tname not in Best or score > Best[tname][0]:
		Best[tname] = (score, qname, qlen, pid, qcov, tcov)

out = open(fout, "w")
out.write("dez_label\tdez_len\tpresent\tn_hits\tbest_rod\trod_len\tpctid\tqcov\ttcov\n")
n = 0
for Label in Labels:
	if Label in Best:
		n += 1
		s, q, ql, pid, qc, tc = Best[Label]
		out.write("%s\t%d\tyes\t%d\t%s\t%d\t%.1f\t%.3f\t%.3f\n" % \
			(Label, Len[Label], NHits[Label], q, ql, 100*pid, qc, tc))
	else:
		out.write("%s\t%d\tno\t0\t.\t.\t.\t.\t.\n" % (Label, Len[Label]))
out.close()
sys.stderr.write("%d / %d present (%.1f%%)\n" % (n, len(Labels), 100.0*n/len(Labels)))
