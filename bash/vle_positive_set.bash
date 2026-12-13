#!/bin/bash -e

# A positive set from the broadest VLE collection available: GenBank plus the
# literature plus the dez-equivalent circles, dereplicated at 90% identity,
# 50,370 sequences over 8 families in vle_genbank_plus_lit_pctid90/.
#
# Why this and not dez + ROD. Merging dez with the CM-positive ROD circles added
# 12 families, all hammerhead, because its non-hammerhead elements had no
# diverged relatives and could not form a family of 8; 80% of nr97 sequences were
# dropped at clustering for that reason. The question this set answers is whether
# deeper sampling supplies the non-hammerhead families that ROD could not, in
# particular from ribozy (ribozyviruses, delta ribozymes, 14,235 sequences) and
# avsun (avsunviroids, hammerhead, 111).
#
# Sequences are searched DOUBLED so a ribozyme spanning the rotation origin is
# found. Some families here are not circular, mitoviruses in particular, so
# doubling creates an artificial junction for those; junction-spanning hits are
# rare and are reported per family rather than silently pooled.
#
# Known ribozyme CMs are the answer key only. Nothing here selects on them.
#
# Run from bash/. Output in vle_positive_set/.

cd "$(dirname "$0")"

SRC=../vle_genbank_plus_lit_pctid90
OUT=../vle_positive_set
CM=../data/small-2026-11-06.cm
threads=64
mkdir -p $OUT

########## 1. Merge. Labels already carry the family prefix.
if [ ! -s $OUT/all_genomes.fa ] ; then
	for f in $SRC/*_genomes.pctid90.fna.zst ; do
		zstdcat $f
	done > $OUT/all_genomes.fa
fi
echo "merged: $(grep -c '>' $OUT/all_genomes.fa) sequences"

########## 2. Double, so an element across the origin is still found
if [ ! -s $OUT/all_doubled.fa ] ; then
	awk '/^>/ { if (s != "") print s; print; s = ""; next }
	     { s = s $0 }
	     END { if (s != "") print s }' $OUT/all_genomes.fa \
	| awk '/^>/ { print; next } { print $0 $0 }' > $OUT/all_doubled.fa
fi
echo "doubled: $(grep -c '>' $OUT/all_doubled.fa) sequences"

########## 3. The answer key
if [ ! -f $OUT/rbz.done ] ; then
	time ../bin/cmsearch -o /dev/null --cpu $threads \
		--tblout $OUT/rbz.tbl $CM $OUT/all_doubled.fa
	touch $OUT/rbz.done
fi
echo "hits: $(grep -vc '^#' $OUT/rbz.tbl)"
