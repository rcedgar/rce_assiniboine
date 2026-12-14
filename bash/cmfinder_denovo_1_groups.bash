#!/bin/bash -e
# Stage 1b of claude_plans/cmfinder_denovo.md: region nodes, star groups,
# Jaccard dedup, farthest-first cap at 40, extraction with 50 nt flanks, then
# the Stage 1 gate (how many of the 10,907 discarded CM-positive elements now
# land in a group). Run cmfinder_denovo_1_blast.bash first.
#
# The answer key is read only by the gate check; group selection never sees it.
# Run from bash/. Output in ../cmfinder_denovo/.
cd "$(dirname "$0")"

OUT=../cmfinder_denovo
py=~/.conda/envs/std/bin/python
word=${WORD:-11}
P=$OUT/w$word

if [ ! -s $P.groups.tsv ] ; then
	$py ../py/cmf_regions.py --hsps $OUT/blast_w$word.b6 \
		--index $OUT/corpus.index.tsv --prefix $P --threads 200 \
		2> $P.regions.log
fi
tail -3 $P.regions.log

if [ ! -f $P.extract.done ] ; then
	$py ../py/cmf_extract.py $P.members.tsv $OUT/corpus.single.fa $P.groups
	touch $P.extract.done
fi

check() {
	$py ../py/cmf_stage1_check.py $1 $OUT/corpus.index.tsv \
		../vle_positive_set/rbz.tbl ../vle_positive_set/min_id60/dez.members.tsv \
		> $1.stage1_check.txt
	cat $1.stage1_check.txt
}
[ -s $P.stage1_check.txt ] || check $P

# Locus-redundancy cap. The 165k Jaccard-deduped groups would cost ~23 h of
# CMfinder on 200 cores and give ~1.75M motifs. Keeping a group only if half
# its member regions are covered by < K kept groups gives, for w11:
#   K=1  7,102   K=2  13,397   K=3  19,141 groups.
# K=3 keeps discarded-set locus coverage at 53-54% for hairpin-meta,
# twister-P1 and dvr_rdva2 (60-61% unreduced; chance 13-24%). Stage 3 searches
# each motif against the whole corpus, so groups need to reach each variant,
# not each locus. The Stage 2 list is $P.K3.
K=${K:-3}
if [ ! -s ${P}K$K.groups.tsv ] ; then
	$py ../py/cmf_reduce_groups.py $P ${P}K$K $OUT/corpus.index.tsv -K $K
fi
[ -s ${P}K$K.stage1_check.txt ] || check ${P}K$K
if [ ! -s $OUT/stage2_real.txt ] ; then
	tail -n +2 ${P}K$K.groups.tsv | cut -f1 > $OUT/stage2_real.txt
	shuf --random-source=<(yes) -n 1000 $OUT/stage2_real.txt > $OUT/stage2_null.txt
fi
