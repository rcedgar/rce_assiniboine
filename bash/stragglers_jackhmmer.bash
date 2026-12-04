#!/bin/bash -e

# Build one HMM per sequence in stragglers/stragglers.fa by jackhmmer
# iteration against ROD v1.1 reorf proteins + stragglers, then cluster
# stragglers by HMM->straggler hits and merge HMMs/seed alignments per cluster.
# Run from bash/.
#
# Outputs (under ../stragglers/jackhmmer/):
#   queries/N.fa          single-sequence query
#   chk/N-ITER.hmm        HMM checkpoint after each iteration
#   chk/N-ITER.sto        alignment checkpoint after each iteration
#   tbl/N.tbl             per-target hits table (final iteration)
#   log/N.log             jackhmmer stdout summary
#   done.txt              one line per finished query (watch with wc -l)
# Merge outputs (under ../stragglers/):
#   stragglers_jackhmmer.hmm   last-iteration HMM per query (unmerged)
#   merge/                     per-cluster pooled fasta, hmmalign .sto, hmm
#   stragglers_clusters.tsv    query_index, query_label, cluster, rep
#   stragglers_merged.hmm      one HMM per cluster

PY=python3
DB0=../big_output/ROD_v1.1_all_reorf_fixed_labels.faa
DB=../big_output/ROD_v1.1_all_reorf_plus_stragglers.faa
OUT=$(realpath ../stragglers)/jackhmmer
NPAR=${NPAR:-80}
CPU=${CPU:-4}
ITERS=${ITERS:-5}
EVALUE=${EVALUE:-1e-5}

# 1. Search DB = reorf proteins + stragglers not already present
if [ ! -s $DB ] ; then
	grep '^>' $DB0 | sed 's/^>//;s/ .*//' > ../stragglers/db_labels.tmp
	$PY - ../stragglers/stragglers.fa ../stragglers/db_labels.tmp > ../stragglers/stragglers_not_in_db.fa <<'EOF'
import sys
names = set(l.strip() for l in open(sys.argv[2]))
keep = False
for line in open(sys.argv[1]):
	if line.startswith(">"):
		keep = line[1:].split()[0] not in names
	if keep:
		sys.stdout.write(line)
EOF
	rm -f ../stragglers/db_labels.tmp
	echo "adding $(grep -c '^>' ../stragglers/stragglers_not_in_db.fa) stragglers to DB"
	cat $DB0 ../stragglers/stragglers_not_in_db.fa > $DB
fi
DB=$(realpath $DB)

# 2. jackhmmer per query
mkdir -p $OUT/queries $OUT/chk $OUT/tbl $OUT/log
rm -f $OUT/done.txt

awk -v dir=$OUT/queries '
/^>/ { n++; f = dir "/" n ".fa" }
{ print > f }' ../stragglers/stragglers.fa

N=$(ls $OUT/queries/*.fa | wc -l)
echo "$N queries, NPAR=$NPAR CPU=$CPU ITERS=$ITERS"

run_one() {
	i=$1
	jackhmmer \
		--cpu $CPU \
		-N $ITERS \
		--noali \
		--chkhmm $OUT/chk/$i \
		--chkali $OUT/chk/$i \
		--tblout $OUT/tbl/$i.tbl \
		-o $OUT/log/$i.log \
		$OUT/queries/$i.fa \
		$DB
	echo $i >> $OUT/done.txt
}
export -f run_one
export OUT DB CPU ITERS

seq 1 $N | xargs -P $NPAR -I{} bash -c 'run_one {}'

# Unmerged: last-iteration HMM for each query
rm -f ../stragglers/stragglers_jackhmmer.hmm
for i in $(seq 1 $N)
do
	last=$(ls $OUT/chk/$i-*.hmm 2>/dev/null | sed "s/.*-\([0-9]*\)\.hmm/\1/" | sort -n | tail -1)
	if [ -z "$last" ] ; then
		echo "WARNING no HMM for query $i" >&2
		continue
	fi
	cat $OUT/chk/$i-$last.hmm >> ../stragglers/stragglers_jackhmmer.hmm
done
echo "unmerged HMMs: $(grep -c '^NAME' ../stragglers/stragglers_jackhmmer.hmm)"

# 3+4. Cluster and merge
$PY ../py/stragglers_merge_hmms.py \
	--stragglers ../stragglers/stragglers.fa \
	--jdir $OUT \
	--evalue $EVALUE \
	--outdir ../stragglers/merge \
	--clusters ../stragglers/stragglers_clusters.tsv \
	--merged_hmm ../stragglers/stragglers_merged.hmm
