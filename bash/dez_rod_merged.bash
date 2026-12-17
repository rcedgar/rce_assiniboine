#!/bin/bash -e

# Build one positive set from dez plus the CM-positive ROD circles, then run the
# dez_denovo recipe over it from scratch.
#
# Why merge before clustering rather than benchmark the two sets separately:
# dez is a different assembly, not a subset of ROD, so the same biological
# circle appears in both under different contig names and at different lengths.
# Clustering the merged pool handles that without anyone having to detect it,
# because step 1 of dez_denovo is circuclust -cluster -id 0.97 and cross-assembly
# duplicates collapse there. It also removes a confound: the dez families and the
# earlier ROD rod-like families were built by different procedures, and one
# recipe over one pool ends that.
#
# What it costs: the merged benchmark is no longer held-out for features that
# were chosen by looking at dez. Cross-validating by family does not undo that,
# since feature CHOICE saw all of dez. Families containing no dez sequence are
# still effectively held out, and provenance stays readable because every dez
# label carries ';' and no '_circle_', and every ROD label the reverse.
#
# The ROD side is the CM-positive members of the 720 rod-like families, 6,903 of
# 16,691 sequences. That is narrower than "all CM-positive ROD circles", which
# would need a cmsearch over all of ROD; this uses the hits already computed.
#
# Run from bash/. Output in dez_rod_denovo/.

cd "$(dirname "$0")"

MERGED=../dez_rod_denovo/dez_rod_merged.fa
OUT=../dez_rod_denovo
TBL=../dez_rod_denovo/dez_rbz_background_null/rodfam_rbz.tbl
ROD=../dez_rod_denovo/dez_rbz_background_null/rodfam_members.fa
mkdir -p $OUT

########## 1. The CM-positive ROD labels, from the answer-key search
if [ ! -s $OUT/rod_cmpos_labels.txt ] ; then
	grep -v '^#' $TBL | awk '{ print $1 }' \
		| sed 's/.*|//; s!/[0-9-]*$!!' | sort -u > $OUT/rod_cmpos_labels.txt
fi
echo "CM-positive ROD circles: $(wc -l < $OUT/rod_cmpos_labels.txt)"

########## 2. Merge. ROD headers lose the cluster prefix, since the old family
# assignment is discarded and families are rebuilt from the merged pool.
if [ ! -s $MERGED ] ; then
	cat ../dez/dez.fa > $MERGED
	awk -v lab=$OUT/rod_cmpos_labels.txt '
		BEGIN { while ((getline l < lab) > 0) keep[l] = 1 }
		/^>/ { h = substr($1, 2); sub(/.*\|/, "", h); p = (h in keep)
		       if (p) print ">" h
		       next }
		p { print }
	' $ROD >> $MERGED
fi
echo "merged: $(grep -c '>' $MERGED) sequences" \
	"($(grep -c ';' $MERGED) dez, $(grep -c '_circle_' $MERGED) ROD)"

########## 3. The same recipe, from scratch, over the merged pool
DENOVO_SRC=$MERGED DENOVO_OUT=$OUT bash ./dez_denovo.bash 60
