#!/bin/bash -e
# Stage 2 of claude_plans/cmfinder_denovo.md: one cmfinder04.pl run per group.
#
# Flags (checked against cmfinder04.pl -h, CMfinder 0.4.1.9):
#   -minspan1/-maxspan1 30..120, -minspan2/-maxspan2 40..120
#                            motif span for h1/h2 seeds; brackets the known
#                            ribozymes. (-m/-M appear in -h but are not
#                            implemented in 0.4.1.9.)
#   -s1 5 -s2 5              up to 5 single- and 5 double-stem-loop motifs
#   -combine                 merge overlapping motifs
#   -cpu 1                   one core per run; parallelism is across groups
# Each run happens in its own work dir and is killed after $TIMEOUT seconds.
#
# Modes:
#   LIST=file  run only the groups named in file (one gNNNNNN per line), e.g.
#              the 50-group timing pilot.
#   NULL=1     dinucleotide-shuffle every member (esl-shuffle -d) first; the
#              matched null for the "shuffled motif" class.
#
# Run from bash/. Output in ../cmfinder_denovo/cmf_w11[_null]/gNNN/gNNNNNN/.
cd "$(dirname "$0")"

OUT=$(cd ../cmfinder_denovo && pwd)
word=${WORD:-11}
threads=${THREADS:-200}
timeout_s=${TIMEOUT:-3600}
tag=w$word
[ -n "$NULL" ] && tag=${tag}_null
RUN=$OUT/cmf_$tag
mkdir -p $RUN

run_one() {
	g=$1
	sub=${g:0:4}
	d=$CMF_RUN/$sub/$g
	[ -f $d/done ] && return 0
	mkdir -p $d
	if [ -n "$CMF_NULL" ] ; then
		$CMF_ESL/esl-shuffle -d --seed 1 $CMF_GROUPS/$sub/$g.fa > $d/$g.fa
	else
		cp $CMF_GROUPS/$sub/$g.fa $d/$g.fa
	fi
	cd $d
	start=$(date +%s.%N)
	set +e
	timeout $CMF_TIMEOUT $CMF_BIN/cmfinder04.pl -skipClustalw -cpu 1 \
		-minspan1 30 -maxspan1 120 -minspan2 40 -maxspan2 120 \
		-s1 5 -s2 5 -combine -motifList $g.motifs.txt -saveTimer $g.timer.tsv \
		$g.fa > $g.log 2>&1
	rc=$?
	set -e
	end=$(date +%s.%N)
	nseq=$(grep -c '>' $g.fa)
	len=$(grep -v '>' $g.fa | awk '{ n += length($0) } END { print n }')
	nm=$(ls $g.fa.motif.* 2>/dev/null | wc -l)
	printf "%s\t%d\t%d\t%d\t%.1f\t%d\n" $g $rc $nseq $len \
		$(echo "$end - $start" | bc) $nm > timing.tsv
	touch done
}
export -f run_one
export CMF_RUN=$RUN CMF_GROUPS=$OUT/w$word.groups CMF_TIMEOUT=$timeout_s \
	CMF_BIN=$HOME/.conda/envs/std/bin CMF_ESL=/watson/rnalab/js/programs/bin \
	CMF_NULL=$NULL

if [ -n "$LIST" ] ; then
	cat $LIST
else
	tail -n +2 $OUT/w$word.groups.tsv | cut -f1
fi | xargs -P $threads -I{} bash -c "run_one {}"

# group rc nseq total_nt seconds n_motif_files
{ printf 'group\trc\tnseq\ttotal_nt\tseconds\tmotif_files\n'
  find $RUN -name timing.tsv -exec cat {} +
} > $OUT/cmf_$tag.timing.tsv
echo "runs: $(( $(wc -l < $OUT/cmf_$tag.timing.tsv) - 1 ))"
