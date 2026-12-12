#!/bin/bash -e

# A background null for the round-1 window score, built from ROD circles.
#
# The nulls tried so far are both unsatisfactory. A dinucleotide shuffle
# destroys the rod, so shuffled windows have almost no structure and everything
# real looks significant. Estimating the null from the bulk of the observed
# score distribution cannot separate signal from background when the signal
# lives in the tail that defines the bulk; cross-validated, it needed q <= 0.10
# to match plain top-4 on rare families.
#
# This null instead uses a large set of rod-like circular contigs from ROD
# v1.1, already clustered at 70% identity and rotated by circuclust. Most
# clusters will not contain a ribozyme, so their window scores describe the
# background directly. The rod is intact, the alignments are built exactly as
# the dez ones are, and the set is large enough to calibrate a small-q tail.
# Some clusters will hold real ribozymes; that only makes the null conservative.
#
# Step 1 reads the headers and writes the cluster table. The labels carry the
# clustering, e.g.
#   ... centroid1;rotated=3244;cluster_size=3;
#   ... member1;rotated=3613;strand=-;pctid=99.3;

cd "$(dirname "$0")/.."

SRC=big_output/ROD_v1.1.len100to6k.sortedbylength.circuclust_pctd70.dotbracket_rotate.fa
OUT=dez_rbz_background_null
mkdir -p $OUT

if [ ! -s $OUT/clusters.tsv ] ; then
	echo "step 1: reading headers from $SRC ($(du -h $SRC | cut -f1))"
	printf 'label\tcluster\trole\tcluster_size\tpctid\n' > $OUT/clusters.tsv
	grep -a '^>' $SRC \
		| awk -F'\t' '{
			line = $0
			sub(/^>/, "", line)
			n = split(line, f, / /)
			label = f[1]
			tag = f[n]
			cl = ""; role = ""; size = "NA"; pid = "NA"
			m = split(tag, g, /;/)
			for (i = 1; i <= m; i++) {
				if (g[i] ~ /^centroid[0-9]+$/) {
					role = "centroid"; cl = substr(g[i], 9)
				} else if (g[i] ~ /^member[0-9]+$/) {
					role = "member"; cl = substr(g[i], 7)
				} else if (g[i] ~ /^cluster_size=/) {
					size = substr(g[i], 14)
				} else if (g[i] ~ /^pctid=/) {
					pid = substr(g[i], 7)
				}
			}
			if (cl != "")
				printf "%s\t%s\t%s\t%s\t%s\n", label, cl, role, size, pid
		}' >> $OUT/clusters.tsv
	echo "step 1 done: $(( $(wc -l < $OUT/clusters.tsv) - 1 )) labelled sequences"
fi

if [ ! -s $OUT/size_hist.txt ] ; then
echo "cluster size distribution (from centroid labels):" > $OUT/size_hist.txt
awk -F'\t' 'NR > 1 && $3 == "centroid" && $4 != "NA" {
		n++
		s = $4
		b = (s < 2 ? "1" : s < 4 ? "2-3" : s < 8 ? "4-7" : s < 16 ? "8-15" \
			: s < 32 ? "16-31" : s < 64 ? "32-63" : s < 128 ? "64-127" : "128+")
		c[b]++
		if (s >= 8) { big++; bigseq += s }
		tot += s
	}
	END {
		split("1 2-3 4-7 8-15 16-31 32-63 64-127 128+", o, " ")
		for (i = 1; i <= 8; i++)
			printf "  %-8s %8d clusters\n", o[i], c[o[i]]
		printf "  total    %8d clusters, %d sequences\n", n, tot
		printf "  size>=8  %8d clusters, %d sequences\n", big, bigseq
	}' $OUT/clusters.tsv >> $OUT/size_hist.txt
fi
cat $OUT/size_hist.txt

# ---------------------------------------------------------------------------
# Step 2: pull the selected clusters out of the 5 GB source, one FASTA per
# cluster, laid out as rep$R/clusters/cluster$N.fna so each replicate looks
# exactly like dez_denovo/min_id60/clusters. Sequences are already rotated by
# circuclust, so they go straight to muscle3.

REPS=$(awk -F'\t' 'NR > 1 {if ($1 > m) m = $1} END {print m}' $OUT/selection.tsv)

if [ ! -f $OUT/extract.done ] ; then
	echo
	echo "step 2: extracting $(( $(wc -l < $OUT/selection.tsv) - 1 )) clusters into $REPS replicates"
	for r in $(seq 1 $REPS) ; do
		rm -rf $OUT/rep$r/clusters
		mkdir -p $OUT/rep$r/clusters
	done
	awk -v out="$OUT" -F'\t' '
		FNR == NR {
			if (FNR > 1) { rep[$3] = $1; idx[$3] = $2 }
			next
		}
		/^>/ {
			line = $0
			sub(/^>/, "", line)
			n = split(line, f, / /)
			label = f[1]
			m = split(f[n], g, /;/)
			cl = ""
			for (i = 1; i <= m; i++) {
				if (g[i] ~ /^centroid[0-9]+$/) cl = substr(g[i], 9)
				else if (g[i] ~ /^member[0-9]+$/) cl = substr(g[i], 7)
			}
			if (cl != "" && (cl in rep)) {
				dest = out "/rep" rep[cl] "/clusters/cluster" idx[cl] ".fna"
				print ">" label > dest
				kept++
			} else dest = ""
			next
		}
		dest != "" { print > dest }
		END { printf "  wrote %d sequences\n", kept }
	' $OUT/selection.tsv $SRC
	for r in $(seq 1 $REPS) ; do
		echo "  rep$r: $(ls $OUT/rep$r/clusters/*.fna 2>/dev/null | wc -l) clusters, $(cat $OUT/rep$r/clusters/*.fna | grep -c '^>') sequences"
	done
	touch $OUT/extract.done
fi

# ---------------------------------------------------------------------------
# Step 1b: mean circle length per background cluster.
#
# Matching on cluster size alone is not enough, and the error is large: the
# size>=8 background is dominated by short circles, so a size-matched draw has
# median length 293 nt against dez's 548. Length matters at least as much as
# size. It sets the alignment length, hence how many windows a cluster yields,
# and the rod geometry that self_paired and end_dist measure is defined
# relative to circle length. Selection has to match both.

if [ ! -s $OUT/cluster_stats.tsv ] ; then
	echo
	echo "step 1b: mean circle length per cluster, for clusters of size >= 8"
	printf 'cluster\tsize\tn_seen\tmean_len\n' > $OUT/cluster_stats.tsv
	awk -F'\t' '
		FNR == NR {
			if (FNR > 1 && $3 == "centroid" && $4 != "NA" && $4 + 0 >= 8)
				size[$2] = $4
			next
		}
		/^>/ {
			if (cl != "" && (cl in size)) { tot[cl] += n; cnt[cl]++ }
			n = 0
			line = $0
			sub(/^>/, "", line)
			nf = split(line, f, / /)
			m = split(f[nf], g, /;/)
			cl = ""
			for (i = 1; i <= m; i++) {
				if (g[i] ~ /^centroid[0-9]+$/) cl = substr(g[i], 9)
				else if (g[i] ~ /^member[0-9]+$/) cl = substr(g[i], 7)
			}
			next
		}
		{ n += length($0) }
		END {
			if (cl != "" && (cl in size)) { tot[cl] += n; cnt[cl]++ }
			for (c in cnt)
				printf "%s\t%d\t%d\t%.0f\n", c, size[c], cnt[c], tot[c] / cnt[c]
		}
	' $OUT/clusters.tsv $SRC >> $OUT/cluster_stats.tsv
	echo "  $(( $(wc -l < $OUT/cluster_stats.tsv) - 1 )) clusters with length stats"
	awk -F'\t' 'NR > 1 {print $4}' $OUT/cluster_stats.tsv | sort -n \
		| awk '{a[NR]=$1} END {printf "  mean length: q1=%d median=%d q3=%d p95=%d max=%d\n", a[int(NR*.25)], a[int(NR*.5)], a[int(NR*.75)], a[int(NR*.95)], a[NR]}'
	awk -F'\t' 'NR > 1 && $4 >= 400 && $4 <= 900 {n++; if ($2 >= 8 && $2 <= 15) s++} END {printf "  in the dez length band 400-900: %d clusters (%d of size 8-15)\n", n, s}' $OUT/cluster_stats.tsv
fi

# ---------------------------------------------------------------------------
# Step 3: align each background cluster, exactly as dez_denovo.bash step 7 does.
# The sequences are already rotated by circuclust, so muscle3 runs directly.

threads=32

if [ ! -f $OUT/msa.done ] ; then
	echo
	echo "step 3: muscle3 alignments"
	for r in $(seq 1 $REPS) ; do
		ls $OUT/rep$r/clusters/*.fna
	done | xargs -P $threads -I{} bash -c \
		'f="{}"; o="${f%.fna}.afa"; [ -s "$o" ] || muscle3 -in "$f" -out "$o" -maxiters 2 -quiet 2>/dev/null'
	n=$(ls $OUT/rep*/clusters/*.afa 2>/dev/null | wc -l)
	echo "  $n alignments built"
	[ "$n" -eq 645 ] && touch $OUT/msa.done
fi

# ---------------------------------------------------------------------------
# Step 4: how much of the background actually contains a known ribozyme.
#
# The null's one assumption is that most background clusters are ribozyme-free.
# That has to be measured, not asserted. Sequences are searched doubled so a
# ribozyme spanning the rotation origin is still found, as in dez_denovo.bash.
# Contamination does not invalidate the null, it makes it conservative: real
# ribozymes in the background raise its scores and so raise the p-values of
# genuine dez hits. But we need to know the size of the effect.

if [ ! -s $OUT/contamination.tsv ] ; then
	echo
	echo "step 4: known ribozymes in the background (cmsearch, 30 models)"
	printf 'rep\tclusters\tclusters_with_rbz\tloci\n' > $OUT/contamination.tsv
	for r in $(seq 1 $REPS) ; do
		d=$OUT/rep$r
		if [ ! -s $d/rbz_doubled.fa ] ; then
			python3 py/cluster_ribozyme_gff.py $d/clusters --doubled $d/rbz_doubled.fa
		fi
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
		printf '%s\t%s\t%s\t%s\n' "$r" "$nc" "$wc" "$nl" >> $OUT/contamination.tsv
		echo "  rep$r: $wc of $nc clusters hold a known ribozyme, $nl loci"
	done
fi

# ---------------------------------------------------------------------------
# Step 5: the full round-1 window pipeline on each replicate, identical to
# bash/dez_window_grid.bash. Each replicate gets its own search database of its
# own ~2000 sequences, so the cross-cluster ratio is computed in a universe the
# same size as the dez one. That comparability is the whole point: an outlier
# ratio measured against 4.2M background circles would mean nothing next to one
# measured against 10,944 dez circles.

py=~/miniconda3/envs/std/bin

grid_one() {
	set -e
	py=~/miniconda3/envs/std/bin
	g=$1
	sto=$2
	cn=$(basename $sto .sto)
	[ -s $g/$cn.tbl ] && return
	$py/hmmbuild --dna -o /dev/null $g/$cn.hmm $sto 2>/dev/null
	$py/nhmmer --cpu 2 --noali -E 1 --tblout $g/$cn.tbl -o /dev/null \
		$g/$cn.hmm $g/db_doubled.fa 2>/dev/null
}
export -f grid_one

alifold_one() {
	set -e
	py=~/miniconda3/envs/std/bin/python
	g=$1
	sto=$2
	cn=$(basename $sto .sto)
	[ -s $g/alifold_parts/$cn.tsv ] && return
	$py py/rbz_window_alifold.py $sto > $g/alifold_parts/$cn.tsv
}
export -f alifold_one

for r in $(seq 1 $REPS) ; do
	g=$OUT/rep$r/grid
	[ -f $g/geometry.done ] && continue
	echo
	echo "step 5, replicate $r"
	mkdir -p $g $g/alifold_parts

	if [ ! -s $g/manifest.tsv ] ; then
		echo "  window grid"
		python3 py/rbz_window_grid.py --clusters $OUT/rep$r/clusters \
			--ribozymes $OUT/rep$r/ribozymes.tsv --outdir $g > $g/grid.log 2>&1
		echo "    $(( $(wc -l < $g/manifest.tsv) - 1 )) windows"
	fi

	if [ ! -s $g/db_doubled.fa ] ; then
		python3 py/rbz_build_doubled_db.py --clusters $OUT/rep$r/clusters \
			--out $g/db_doubled.fa
	fi

	if [ ! -s $g/all_hits.tbl ] ; then
		echo "  nhmmer cross-cluster search"
		ls $g/cluster*.sto | xargs -P 16 -I{} bash -c "grid_one $g {}"
		cat $g/cluster*.tbl > $g/all_hits.tbl
		echo "    $(grep -vc '^#' $g/all_hits.tbl) hits"
	fi

	if [ ! -s $g/windows.tsv ] ; then
		python3 py/rbz_window_grid_score.py --manifest $g/manifest.tsv \
			--hits $g/all_hits.tbl --loci $g/rbz_loci.tsv \
			--clusters $OUT/rep$r/clusters --outdir $g > $g/score.txt 2>&1
	fi

	if [ ! -s $g/alifold_plus.tsv ] ; then
		echo "  RNAalifold"
		ls $g/cluster*.sto | xargs -P 12 -I{} bash -c "alifold_one $g {}"
		{ printf 'model\ttotal\tenergy\tcovar\tn_pairs\tlen\n'
		  for f in $g/alifold_parts/cluster*.tsv ; do tail -n +2 $f ; done
		} > $g/alifold_plus.tsv
		echo "    $(( $(wc -l < $g/alifold_plus.tsv) - 1 )) folded"
	fi

	if [ ! -s $g/end_dist.tsv ] ; then
		echo "  rod geometry"
		python3 py/rbz_window_rod_geometry.py --clusters $OUT/rep$r/clusters \
			--manifest $g/manifest.tsv --outdir $g > $g/geometry.log 2>&1
	fi
	touch $g/geometry.done
	echo "  replicate $r done"
done
