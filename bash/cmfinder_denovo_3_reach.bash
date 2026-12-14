#!/bin/bash -e
# Stage 3 of claude_plans/cmfinder_denovo.md: build a CM per representative
# motif and measure its reach in the real corpus and in a dinucleotide-
# shuffled copy, searched with identical settings (one shared composition,
# fixed -Z so filter thresholds match).
#
#  - Motifs are collected (cmf_motifs.py) and collapsed by locus overlap
#    (cmf_collapse.py) first; one cmsearch per representative.
#  - cmcalibrate -L 0.01 (~6 s) only so uncalibrated CMs can run the filter
#    pipeline; no E-value is used. Thresholds come from the shuffled scores.
#  - Real db: corpus.search.fa, single copy + 500 nt origin junction pieces,
#    equivalent to the doubled corpus at 56 vs 74 Mb (checked on one motif:
#    1,420 shared hits, discordant ones all low scoring).
#  - Null db: shuffled.single.fa, esl-shuffle -d of every element.
#  - Motifs from the shuffled-group CMfinder null (cmf_w11_null) go through
#    the same search, as the "shuffled motif" class.
#
# Run from bash/ after Stage 2. Output in ../cmfinder_denovo/s3_w11/.
cd "$(dirname "$0")"

OUT=$(cd ${CMF_OUT:-../cmfinder_denovo} && pwd)   # CMF_OUT=dir for a test run
B=$HOME/.conda/envs/std/bin
py=$B/python
threads=${THREADS:-200}
batch=${BATCH:-10}
S3=$OUT/s3_w11
mkdir -p $S3

########## 1. Collect and collapse motifs (real and null-group runs)
for tag in w11 w11_null ; do
	if [ ! -s $OUT/m_$tag.motifs.tsv ] ; then
		$py ../py/cmf_motifs.py $OUT/cmf_$tag $OUT/w11.groups \
			$OUT/w11.members.tsv $OUT/corpus.index.tsv $OUT/m_$tag \
			--threads $threads
	fi
	if [ ! -s $OUT/m_$tag.reps.tsv ] ; then
		$py ../py/cmf_collapse.py $OUT/m_$tag $OUT/corpus.index.tsv
	fi
done

########## 2. Job list: "tag<TAB>rep<TAB>path", in batches
if [ ! -s $S3/jobs.tsv ] ; then
	for tag in w11 w11_null ; do
		awk -F'\t' 'NR == FNR { if (FNR > 1) p[$1] = $3; next }
			FNR > 1 { print t "\t" $1 "\t" p[$1] }' t=$tag \
			$OUT/m_$tag.motifs.tsv $OUT/m_$tag.reps.tsv
	done > $S3/jobs.tsv
	rm -rf $S3/batches ; mkdir -p $S3/batches
	split -l $batch -d -a 5 $S3/jobs.tsv $S3/batches/b
fi
echo "representatives to search: $(wc -l < $S3/jobs.tsv)"

########## 3. Build, minimal calibrate, search
run_batch() {
	set -e
	b=$1
	d=$S3_DIR/work/$b
	[ -f $d/done ] && return 0
	mkdir -p $d
	cd $d
	rm -f batch.cm calibrate_L.tsv calibrate.err
	while IFS=$'\t' read tag rep path ; do
		name=$tag.$rep
		$S3_B/cmbuild -n $name -F $name.cm $path > /dev/null || return 1
		# A few models fail the exp-tail fit at -L 0.01 ("too few hits in
		# histogram"); retry longer, else skip and log. An uncalibrated model
		# would make cmsearch stop and silently drop the rest of the batch.
		ok=0
		for L in 0.01 0.05 0.2 ; do
			if $S3_B/cmcalibrate --cpu 1 -L $L --seed 1 $name.cm > /dev/null 2>> calibrate.err ; then
				ok=1 ; echo -e "$name\t$L" >> calibrate_L.tsv ; break
			fi
		done
		if [ $ok = 1 ] ; then
			cat $name.cm >> batch.cm
		else
			echo -e "$name\tuncalibrated_skipped" >> calibrate_L.tsv
		fi
		rm $name.cm
	done < $S3_DIR/batches/$b
	# Explicit checks: run_batch is called as "run_batch || echo FAIL", and
	# bash ignores set -e inside a function in an || list, so a failed or
	# killed cmsearch would otherwise still reach "touch done".
	$S3_B/cmsearch --cpu 1 -Z 100 -T 10 --tblout null.tbl -o /dev/null \
		batch.cm $S3_OUT/shuffled.single.fa || return 1
	tail -1 null.tbl | grep -q '\[ok\]' || return 1
	$S3_B/cmsearch --cpu 1 -Z 100 -T 10 --tblout real.tbl -o /dev/null \
		batch.cm $S3_OUT/corpus.search.fa || return 1
	tail -1 real.tbl | grep -q '\[ok\]' || return 1
	# Keep real hits >= 0.75 x the motif's shuffled max (floor 10): about a
	# third of raw hits clear the max itself, and raw tblouts would total
	# ~50 GB. Compact: entry motif from to strand score.
	awk 'NR == FNR { if ($1 !~ /^#/ && $15 > m[$3]) m[$3] = $15; next }
	     $1 !~ /^#/ { t = 0.75 * (($3 in m) ? m[$3] : 10); if (t < 10) t = 10
	                  if ($15 >= t) print $1 "\t" $3 "\t" $8 "\t" $9 "\t" $10 "\t" $15 }' \
		null.tbl real.tbl | gzip > real.tsv.gz || return 1
	rm real.tbl
	touch done
}
export -f run_batch
export S3_DIR=$S3 S3_B=$B S3_OUT=$OUT

mkdir -p $S3/work
ls $S3/batches | xargs -P $threads -I{} bash -c "run_batch {} 2> $S3/work/{}.err || echo FAIL {}"

########## 4. Completion (each work dir keeps batch.cm, real.tsv.gz, null.tbl)
n=$(ls $S3/batches | wc -l)
ndone=$(ls $S3/work/*/done 2>/dev/null | wc -l)
echo "batches done: $ndone of $n"
