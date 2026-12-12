#!/bin/bash -e

# Construct background families the way dez's were constructed, from ROD
# centroids.
#
# Two earlier attempts failed on diversity. Selecting ROD 70% clusters gave
# median pairwise identity 0.972 against dez's 0.689, because such a cluster is
# a stack of near-identical circles. Dereplicating them closed most of the gap,
# to 0.742 at 97% then 80%, but no further: a 70% cluster recruits members at
# >=70% to its centroid, so divergence below about 0.73 was excluded before we
# saw it. Dereplication removes duplicates, it cannot create divergence the
# clustering threshold forbade.
#
# The centroids escape that floor. Any two ROD 70% centroids are under 70%
# identical to each other by construction, so a pool of centroids holds no
# duplicate stacks and no abundance bias, and clustering it at 60% produces
# families whose members lie in the 60 to 70 band, which is dez's range.
#
# This also mirrors dez exactly: dez.fa -> nr97 (10,944) -> all-vs-all at 60%
# -> msa_diverse_clusters -> 129 families. The all-vs-all is cheap, 1 min 56 s
# for 10,944 sequences, so a pool several times that size is affordable.
#
# Needs dez_rbz_background_null/clusters.tsv from dez_rbz_background_null.bash.

cd "$(dirname "$0")/.."

SRC=big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa
OUT=dez_rbz_background_null
CEN=$OUT/centroids
threads=32
len_lo=350
len_hi=1300
target=60000          # pool size; dez used 10,944

mkdir -p $CEN

# ---------------------------------------------------------------------------
# Step A: every centroid whose circle length is in the dez band.

if [ ! -f $CEN/extract.done ] ; then
	echo "step A: extracting centroids with length $len_lo-$len_hi"
	awk -v lo=$len_lo -v hi=$len_hi '
		/^>/ {
			if (keep && n >= lo && n <= hi) { print hdr; print seq ; kept++ }
			n = 0; seq = ""; hdr = $0
			line = $0
			sub(/^>/, "", line)
			nf = split(line, f, / /)
			keep = (f[nf] ~ /^centroid[0-9]+;/)
			next
		}
		{ n += length($0); seq = seq $0 }
		END {
			if (keep && n >= lo && n <= hi) { print hdr; print seq ; kept++ }
			printf "  %d centroids in band\n", kept > "/dev/stderr"
		}
	' $SRC > $CEN/all_centroids.fa
	echo "  $(grep -c '^>' $CEN/all_centroids.fa) centroids in band"
	touch $CEN/extract.done
fi

# ---------------------------------------------------------------------------
# Step B: subsample to the target pool size, evenly through the file so the
# length sort of the source does not bias the sample.

if [ ! -s $CEN/pool.fa ] ; then
	total=$(grep -c '^>' $CEN/all_centroids.fa)
	echo "step B: subsampling $target of $total centroids"
	awk -v total=$total -v target=$target '
		BEGIN { step = total / target ; next_i = 0 }
		/^>/ { i++ ; take = (i >= next_i) ; if (take) next_i += step }
		take { print }
	' $CEN/all_centroids.fa > $CEN/pool.fa
	echo "  pool: $(grep -c '^>' $CEN/pool.fa) sequences"
fi

# ---------------------------------------------------------------------------
# Step C: all-vs-all at 60%, then the same greedy diverse clustering dez used.

if [ ! -f $CEN/allvsall.done ] ; then
	echo "step C: all-vs-all at 60%"
	time circuclust -search $CEN/pool.fa -db $CEN/pool.fa -id 0.6 \
		-maxaccepts 100000 -maxrejects 100000 -threads $threads \
		-tsvout $CEN/allvsall.tsv > $CEN/allvsall.log 2>&1
	touch $CEN/allvsall.done
fi
echo "all-vs-all: $(wc -l < $CEN/allvsall.tsv) hits"

if [ ! -s $CEN/bg.clusters.tsv ] ; then
	echo "step D: greedy diverse clusters at 60%"
	~/miniconda3/envs/std/bin/python py/msa_diverse_clusters.py \
		$CEN/allvsall.tsv $CEN/bg --min_id 60 --min_size 8 \
		2>&1 | tee $CEN/diverse.log
fi
