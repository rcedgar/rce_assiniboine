#!/bin/bash -e
# Does the vleness LLR table depend on circle length? Refit per length bin on
# 70% circuclust centroids (one per family), labelled by cmsearch with the
# answer-key CMs, and compare with the current global table.
#
#   ./fit_vleness_by_length.bash pilot   time cmsearch on 1000 per bin
#   ./fit_vleness_by_length.bash         full run
#
# Run from bash/. Steps are skipped when their output exists.

OUT=../fit_vleness_by_length
# Sample size per length bin. Base rates among centroids run from about 0.1%
# (100-249) to 2% (400-900), so short bins get more; the three long bins take
# every centroid.
N=${N:-400000,150000,100000,200000,200000,200000}
CPU=${CPU:-100}
BINS="100-249 250-399 400-900 901-1500 1501-3000 3001-6000"
PY=../py/fit_vleness_by_length.py
mkdir -p $OUT

if [ ! -s $OUT/sample.tsv ] ; then
	python3 $PY sample \
		--clusters ../dez_rbz_background_null/clusters.tsv \
		--folds ../big_output/ROD_v1.1_dotbracket.tsv \
		--n $N \
		--out $OUT/sample.tsv 2>&1 | tee $OUT/sample.log
fi

if [ ! -s $OUT/features.tsv ] ; then
	../vleness/vleness --minscore -1000 --tsv 1,4 \
		$OUT/sample.tsv $OUT/features.tsv
fi

if [ ! -f $OUT/extract.done ] ; then
	python3 $PY extract \
		--sample $OUT/sample.tsv \
		--fasta ../big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa \
		--outdir $OUT 2>&1 | tee $OUT/extract.log
	touch $OUT/extract.done
fi

if [ "$1" == "pilot" ] ; then
	mkdir -p $OUT/pilot
	for b in $BINS ; do
		awk '/^>/{n++} n<=1000' $OUT/doubled_$b.fa > $OUT/pilot/doubled_$b.fa
		/usr/bin/time -f "$b\t%e s" -a -o $OUT/pilot/time.tsv \
			../bin/cmsearch -o /dev/null --cpu $CPU \
			--tblout $OUT/pilot/rbz_$b.tbl \
			../data/small-2026-11-06.cm $OUT/pilot/doubled_$b.fa
		echo "pilot $b: $(grep -v '^#' $OUT/pilot/rbz_$b.tbl | awk '$17=="!"{print $1}' | sort -u | wc -l) of 1000 with a ! hit"
	done
	cat $OUT/pilot/time.tsv
	exit 0
fi

for b in $BINS ; do
	if [ ! -f $OUT/rbz_$b.done ] ; then
		/usr/bin/time -f "$b\t%e s" -a -o $OUT/cmsearch_time.tsv \
			../bin/cmsearch -o /dev/null --cpu $CPU \
			--tblout $OUT/rbz_$b.tbl \
			../data/small-2026-11-06.cm $OUT/doubled_$b.fa
		touch $OUT/rbz_$b.done
	fi
done

tbls=""
for b in $BINS ; do tbls="$tbls $OUT/rbz_$b.tbl" ; done

python3 $PY analyze \
	--sample $OUT/sample.tsv \
	--features $OUT/features.tsv \
	--tblout $tbls \
	--report $OUT/report.txt \
	--tables $OUT/llr_tables.tsv

python3 $PY analyze --any-hit \
	--sample $OUT/sample.tsv \
	--features $OUT/features.tsv \
	--tblout $tbls \
	--report $OUT/report_any_hit.txt \
	--tables $OUT/llr_tables_any_hit.tsv

# The tables vleness uses: five length bins with prior log-odds, so S is a
# calibrated log-odds. Writes the C++ and Python source snippets.
python3 $PY final \
	--sample $OUT/sample.tsv \
	--sample-log $OUT/sample.log \
	--features $OUT/features.tsv \
	--tblout $tbls \
	--report $OUT/final_report.txt \
	--tables $OUT/vleness_tables.tsv \
	--cpp $OUT/vleness_tables.cpp.inc \
	--py $OUT/vleness_tables.py.inc
