#!/bin/bash -e

# Construct matched background clusters, rather than select them.
#
# Selecting ROD 70% clusters failed, and the reason was diversity. Matched on
# cluster size and circle length the background still had median mean pairwise
# identity 0.972 against dez's 0.689, because a ROD 70% cluster is mostly a
# stack of near-identical circles from different SRA runs. That inverted the
# structure statistic: median consensus pairs at W=50 were 11.0 in the
# background against 3.0 in dez, since RNAalifold reads the rod straight off an
# alignment of near-duplicates.
#
# So construct each background cluster the way dez itself was constructed: take
# a large ROD cluster and dereplicate it, which strips the stack and leaves the
# genuinely divergent members. dez went 52,757 -> 10,944 at 97% before any
# family was built, and the background should get the same treatment.
#
# Order matters. Dereplicate first, then select by size, because size before
# dereplication counts duplicates and means nothing. Candidates are therefore
# drawn from clusters large enough to survive: size >= 40 in the dez length
# band, 4,863 of them holding 506,009 sequences.
#
# Needs dez_rbz_background_null/clusters.tsv and cluster_stats.tsv from
# bash/dez_rbz_background_null.bash steps 1 and 1b.

cd "$(dirname "$0")/.."

SRC=big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa
OUT=dez_rbz_background_null
POOL=$OUT/pool
threads=32
min_src_size=40
len_lo=350
len_hi=1300

mkdir -p $POOL

# ---------------------------------------------------------------------------
# Step A: the candidate list, from stats already computed.

if [ ! -s $OUT/pool_candidates.tsv ] ; then
	awk -F'\t' -v lo=$len_lo -v hi=$len_hi -v ms=$min_src_size \
		'NR == 1 { print; next }
		 $2 + 0 >= ms && $4 + 0 >= lo && $4 + 0 <= hi { print }' \
		$OUT/cluster_stats.tsv > $OUT/pool_candidates.tsv
	echo "step A: $(( $(wc -l < $OUT/pool_candidates.tsv) - 1 )) candidate clusters"
fi

# ---------------------------------------------------------------------------
# Step B: pull their sequences out of the 5 GB source, one FASTA per cluster.

if [ ! -f $POOL/extract.done ] ; then
	echo "step B: extracting candidate clusters"
	rm -f $POOL/cluster*.fna
	awk -v pool="$POOL" -F'\t' '
		FNR == NR { if (FNR > 1) want[$1] = 1 ; next }
		/^>/ {
			line = $0
			sub(/^>/, "", line)
			nf = split(line, f, / /)
			label = f[1]
			m = split(f[nf], g, /;/)
			cl = ""
			for (i = 1; i <= m; i++) {
				if (g[i] ~ /^centroid[0-9]+$/) cl = substr(g[i], 9)
				else if (g[i] ~ /^member[0-9]+$/) cl = substr(g[i], 7)
			}
			if (cl != "" && (cl in want)) {
				dest = pool "/cluster" cl ".fna"
				print ">" label > dest
				kept++
			} else dest = ""
			next
		}
		dest != "" { print > dest }
		END { printf "  %d sequences in %d files\n", kept, length(want) }
	' $OUT/pool_candidates.tsv $SRC
	touch $POOL/extract.done
fi
echo "pool: $(ls $POOL/cluster*.fna 2>/dev/null | wc -l) clusters"

# ---------------------------------------------------------------------------
# Step C: dereplicate each cluster. The threshold is swept, because 97% may not
# be enough: a ROD 70% cluster's members sit at >=70% to the centroid, so even
# after removing near-duplicates the survivors can stay well above dez's 0.689.
# Whichever threshold lands closest to dez is the one used.

derep_one() {
	set -e
	f=$1
	id=$2
	o="${f%.fna}.nr$id.fa"
	[ -s "$o" ] && return 0
	circuclust -cluster "$f" -id 0.$id -threads 1 -centroids "$o" \
		-tsvout /dev/null > /dev/null 2>&1 || true
}
export -f derep_one

for id in "$@" ; do
	echo "step C: dereplicating at 0.$id"
	ls $POOL/cluster*.fna | xargs -P $threads -I{} bash -c "derep_one {} $id"
	printf 'cluster\tsrc_size\tnr_size\tmean_len\n' > $OUT/survivors_$id.tsv
	for f in $POOL/cluster*.nr$id.fa ; do
		b=$(basename $f .nr$id.fa)
		cl=${b#cluster}
		n=$(grep -c '^>' $f 2>/dev/null || echo 0)
		src=$(grep -c '^>' $POOL/$b.fna 2>/dev/null || echo 0)
		ml=$(awk '/^>/{if(n){s+=n;c++};n=0;next}{n+=length($0)}END{if(n){s+=n;c++}; if(c) printf "%.0f", s/c; else print 0}' $f)
		printf '%s\t%s\t%s\t%s\n' "$cl" "$src" "$n" "$ml" >> $OUT/survivors_$id.tsv
	done
	awk -F'\t' -v id=$id 'NR > 1 {
			n++; keep += $3 / $2
			if ($3 >= 8) { big++; if ($4 >= 350 && $4 <= 1300) usable++ }
		}
		END {
			printf "  %d clusters, mean keep rate %.3f\n", n, keep / n
			printf "  >=8 survivors: %d, of those in the dez length band: %d\n", big, usable
		}' $OUT/survivors_$id.tsv
done
