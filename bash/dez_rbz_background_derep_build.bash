#!/bin/bash -e

# Build the background from dereplicated ROD clusters, and run the window
# pipeline on it.
#
# Three constructions were tried. Selecting ROD 70% clusters gave median
# pairwise identity 0.972 against dez's 0.689, which inverted the structure
# statistic: median consensus pairs at W=50 were 11.0 against dez's 3.0.
# Pooling ROD 70% centroids failed outright, because the 70% clustering only
# guarantees centroids are BELOW 70% identical to each other, not above 60%:
# median neighbour count was 0 once self-hits are discounted, and just 460 of
# 60,001 had the 7 neighbours needed to seed a cluster.
#
# What works is dereplicating the large clusters, which strips the near-
# duplicate stack and leaves the divergent members. At 85% the keep rate is
# 0.079 and median identity falls to 0.757, within 0.068 of dez. It cannot go
# much further: a ROD 70% cluster recruited members at >=70% to its centroid,
# so divergence below about 0.73 was excluded before we saw the data.
#
# nr85 with 2 replicates is the chosen point. Diversity matters more than exact
# size matching, since identity is what broke the earlier attempt, and nr85
# gives the closest diversity with workable supply (1,168 candidates). The
# residual mismatch is real and reported: about 22% of clusters are off on size
# or length, and dez's single 132-member cluster has no counterpart at all.
#
# Needs survivors_85.tsv and pool/nr85/ from py/rbz_background_derep.py.

cd "$(dirname "$0")/.."

OUT=dez_rbz_background_null
SRCD=$OUT/pool/nr85
RUN=$OUT/d85
REPS=2
threads=32
py=~/miniconda3/envs/std/bin

mkdir -p $RUN

# ---------------------------------------------------------------------------
# Step 1: size-and-length matched selection, then copy the dereplicated FASTA
# into one directory per replicate. No pass over the 5 GB source is needed,
# because dereplication already wrote the sequences we want.

if [ ! -s $RUN/selection.tsv ] ; then
	$py/python py/rbz_background_select.py \
		--stats $OUT/stats_nr85.tsv --reps $REPS --out $RUN/selection.tsv
fi

if [ ! -f $RUN/copy.done ] ; then
	echo "step 1: laying out replicates"
	for r in $(seq 1 $REPS) ; do
		rm -rf $RUN/rep$r/clusters
		mkdir -p $RUN/rep$r/clusters
	done
	awk -F'\t' -v srcd="$SRCD" -v run="$RUN" 'NR > 1 {
			printf "cp %s/cluster%s.fa %s/rep%s/clusters/cluster%s.fna\n",
				srcd, $3, run, $1, $2
		}' $RUN/selection.tsv | bash
	for r in $(seq 1 $REPS) ; do
		echo "  rep$r: $(ls $RUN/rep$r/clusters/*.fna | wc -l) clusters, $(cat $RUN/rep$r/clusters/*.fna | grep -c '^>') sequences"
	done
	touch $RUN/copy.done
fi

# ---------------------------------------------------------------------------
# Step 2: align. Sequences are already rotated by circuclust.

if [ ! -f $RUN/msa.done ] ; then
	echo "step 2: muscle3 alignments"
	for r in $(seq 1 $REPS) ; do ls $RUN/rep$r/clusters/*.fna ; done \
		| xargs -P $threads -I{} bash -c \
		'f="{}"; o="${f%.fna}.afa"; [ -s "$o" ] || muscle3 -in "$f" -out "$o" -maxiters 2 -quiet 2>/dev/null'
	echo "  $(ls $RUN/rep*/clusters/*.afa 2>/dev/null | wc -l) alignments"
	touch $RUN/msa.done
fi

# ---------------------------------------------------------------------------
# Step 3: how much of this background holds a known ribozyme. Searched doubled,
# so a ribozyme across the rotation origin is still found. Contamination makes
# the background conservative rather than wrong, but its size has to be known.

if [ ! -s $RUN/contamination.tsv ] ; then
	echo "step 3: known ribozymes in the background"
	printf 'rep\tclusters\tclusters_with_rbz\tloci\n' > $RUN/contamination.tsv
	for r in $(seq 1 $REPS) ; do
		d=$RUN/rep$r
		[ -s $d/rbz_doubled.fa ] || python3 py/cluster_ribozyme_gff.py \
			$d/clusters --doubled $d/rbz_doubled.fa
		if [ ! -f $d/rbz.done ] ; then
			bin/cmsearch -o /dev/null --cpu $threads --tblout $d/rbz.tbl \
				data/small-2026-11-06.cm $d/rbz_doubled.fa
			touch $d/rbz.done
		fi
		python3 py/cluster_ribozyme_gff.py $d/clusters --tbl $d/rbz.tbl \
			--max_evalue 1e-3 --summary $d/ribozymes.tsv > $d/ribozymes.log 2>&1 || true
		nc=$(ls $d/clusters/*.fna | wc -l)
		wc=$(awk -F'\t' 'NR > 1 {print $1}' $d/ribozymes.tsv 2>/dev/null | sort -u | wc -l)
		nl=$(( $(wc -l < $d/ribozymes.tsv 2>/dev/null || echo 1) - 1 ))
		printf '%s\t%s\t%s\t%s\n' "$r" "$nc" "$wc" "$nl" >> $RUN/contamination.tsv
		echo "  rep$r: $wc of $nc clusters hold a known ribozyme, $nl loci"
	done
fi

# ---------------------------------------------------------------------------
# Step 4: the round-1 window pipeline, identical to bash/dez_window_grid.bash.
# Each replicate searches its own ~2000 sequences, so the cross-cluster ratio
# is computed in a universe the size of dez's.

grid_one() {
	set -e
	py=~/miniconda3/envs/std/bin
	g=$1 ; sto=$2
	cn=$(basename $sto .sto)
	[ -s $g/$cn.tbl ] && return 0
	$py/hmmbuild --dna -o /dev/null $g/$cn.hmm $sto 2>/dev/null
	$py/nhmmer --cpu 2 --noali -E 1 --tblout $g/$cn.tbl -o /dev/null \
		$g/$cn.hmm $g/db_doubled.fa 2>/dev/null
}
export -f grid_one

alifold_one() {
	set -e
	g=$1 ; sto=$2
	cn=$(basename $sto .sto)
	[ -s $g/alifold_parts/$cn.tsv ] && return 0
	~/miniconda3/envs/std/bin/python py/rbz_window_alifold.py $sto \
		> $g/alifold_parts/$cn.tsv
}
export -f alifold_one

for r in $(seq 1 $REPS) ; do
	g=$RUN/rep$r/grid
	[ -f $g/geometry.done ] && continue
	echo "step 4, replicate $r"
	mkdir -p $g $g/alifold_parts

	if [ ! -s $g/manifest.tsv ] ; then
		python3 py/rbz_window_grid.py --clusters $RUN/rep$r/clusters \
			--ribozymes $RUN/rep$r/ribozymes.tsv --outdir $g > $g/grid.log 2>&1
		echo "  $(( $(wc -l < $g/manifest.tsv) - 1 )) windows"
	fi
	[ -s $g/db_doubled.fa ] || python3 py/rbz_build_doubled_db.py \
		--clusters $RUN/rep$r/clusters --out $g/db_doubled.fa
	if [ ! -s $g/all_hits.tbl ] ; then
		echo "  nhmmer"
		ls $g/cluster*.sto | xargs -P 16 -I{} bash -c "grid_one $g {}"
		cat $g/cluster*.tbl > $g/all_hits.tbl
		echo "  $(grep -vc '^#' $g/all_hits.tbl) hits"
	fi
	[ -s $g/windows.tsv ] || python3 py/rbz_window_grid_score.py \
		--manifest $g/manifest.tsv --hits $g/all_hits.tbl --loci $g/rbz_loci.tsv \
		--clusters $RUN/rep$r/clusters --outdir $g > $g/score.txt 2>&1
	if [ ! -s $g/alifold_plus.tsv ] ; then
		echo "  RNAalifold"
		ls $g/cluster*.sto | xargs -P 12 -I{} bash -c "alifold_one $g {}"
		{ printf 'model\ttotal\tenergy\tcovar\tn_pairs\tlen\n'
		  for f in $g/alifold_parts/cluster*.tsv ; do tail -n +2 $f ; done
		} > $g/alifold_plus.tsv
	fi
	[ -s $g/end_dist.tsv ] || python3 py/rbz_window_rod_geometry.py \
		--clusters $RUN/rep$r/clusters --manifest $g/manifest.tsv \
		--outdir $g > $g/geometry.log 2>&1
	touch $g/geometry.done
	echo "  replicate $r done"
done
