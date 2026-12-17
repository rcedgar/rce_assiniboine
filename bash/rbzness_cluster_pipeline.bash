#!/bin/bash -e

# rbzness pipeline for one cluster of circular RNAs (family-agnostic version
#   of the corona/ MG711750 HDV work). Run from bash/.
#
# Usage: ./rbzness_cluster_pipeline.bash NAME MEMBERS.fna
#
#   NAME         cluster name, used for output directories
#   MEMBERS.fna  circles of the cluster, already rotated to a common origin
#                (circuclust -rotated), any labels
#
# Outputs
#   ../rbzness_generalize/NAME/       small files: MSA, GFF, reports, PNG, summary
#   ../big_rbzness_generalize/NAME/   RNAfold outputs and pairprobs
#
# Exits 0 without folding if < 25% of members carry a cmscan ribozyme hit
#   (writes NAME/SKIPPED with the reason).

NAME=$1
MEMBERS=$2
[ -n "$NAME" ] && [ -s "$MEMBERS" ] || { echo "Usage: $0 NAME MEMBERS.fna"; exit 1; }

REPO=$(cd .. && pwd)
out=$REPO/rbzness_generalize/$NAME
big=$REPO/big_rbzness_generalize/$NAME
cm=$REPO/data/small-2026-11-06.cm
model=$REPO/corona/out/MG711750_cluster_rbzness_model.json
PY=python3
PYSTD="conda run -n std python"
TEMPS=`seq 0 10 100`
JOBS=32

mkdir -p $out $big
rm -f $out/SKIPPED

# 1. Sanitized unique short labels (RNAfold names its .ps files by label)
awk -v map=$out/labels.tsv '
	/^>/ {
		lab = substr($0, 2)
		id = $1; sub(/^>/, "", id); sub(/^ribozy_/, "", id); sub(/\.[0-9]+$/, "", id)
		gsub(/[^A-Za-z0-9_]/, "_", id)
		if (id in seen) { seen[id]++; id = id "_" seen[id] } else seen[id] = 1
		print id "\t" lab > map
		print ">" id
		next
	}
	{ gsub(/[^A-Za-z]/, ""); print toupper($0) }' $MEMBERS \
	> $out/members.fna
nseq=`grep -c '^>' $out/members.fna`
maxlen=`awk '!/^>/ { if (length($0) > m) m = length($0) } END { print m }' $out/members.fna`
# RNAfold -p memory grows with L^2: fewer parallel jobs for long circles
if [ $maxlen -gt 3000 ]; then JOBS=8; fi
echo "$NAME: $nseq members, max length $maxlen, RNAfold jobs $JOBS"

# 2. cmscan on doubled sequences -> GFF
awk '/^>/ { if (s != "") print h "\n" s s; h = $0; s = ""; next } { s = s $0 } END { print h "\n" s s }' \
	$out/members.fna > $big/members_doubled.fna
cmscan --cpu $JOBS -o /dev/null --tblout $big/cmscan.tbl -E 10 $cm $big/members_doubled.fna
$PY $REPO/py/rbzness_cmscan_gff.py $out/members.fna $big/cmscan.tbl 0.01 > $out/ribozymes.gff

nwith=`awk -F'\t' '$3=="ribozyme" {print $1}' $out/ribozymes.gff | sort -u | wc -l`
echo "$NAME: $nwith / $nseq members with a ribozyme hit"
if [ $((4 * nwith)) -lt $nseq ]; then
	echo "fewer than 25% of members ($nwith/$nseq) have a ribozyme hit" > $out/SKIPPED
	echo "$NAME: skipped"
	exit 0
fi

# 3. MSA
muscle3 -in $out/members.fna -out $out/members.muscle3.afa -maxiters 2 -quiet

# 4. Circles: RNAfold --circ -p at every T, pairprobs
for T in $TEMPS
do
	rdir=$big/circle_rnafold_T$T
	rm -rf $rdir; mkdir -p $rdir
	(cd $rdir && RNAfold -j$JOBS --circ -p -T $T $out/members.fna \
		> RNAfold_T$T.txt 2> RNAfold_T$T.stderr.txt)
	pdir=$big/circle_mfepairprobs_T$T
	rm -rf $pdir; mkdir -p $pdir
	$PY $REPO/py/rnafold_mfe_pairprobs.py $rdir/RNAfold_T$T.txt $rdir $pdir
done
pdir0=$big/circle_pairprobs_T0
rm -rf $pdir0; mkdir -p $pdir0
for x in `grep '^>' $out/members.fna | tr -d '>'`
do
	$PY $REPO/py/rnafold_pairprobs.py $big/circle_rnafold_T0/${x}_dp.ps > $pdir0/$x.txt
done

# 5. Consensus poles and pole cuts
$PY $REPO/py/rnafold_msa_consensus_equator_pole.py \
	$out/members.muscle3.afa $pdir0 $out/pole_consensus_report.txt \
	--polecut $out/polecut.fna
awk -F';' '/^>/ { sub(/^seg=/, "", $2); print $1 "_" $2; next } { print }' \
	$out/polecut.fna > $out/polecut_shortlabels.fna

# 6. Halves: RNAfold linear -p at every T
for T in $TEMPS
do
	rdir=$big/polecut_rnafold_T$T
	rm -rf $rdir; mkdir -p $rdir
	(cd $rdir && RNAfold -j$JOBS -p -T $T $out/polecut_shortlabels.fna \
		> RNAfold_T$T.txt 2> RNAfold_T$T.stderr.txt)
	pdir=$big/polecut_mfepairprobs_T$T
	rm -rf $pdir; mkdir -p $pdir
	$PY $REPO/py/rnafold_mfe_pairprobs.py $rdir/RNAfold_T$T.txt $rdir $pdir
done

# 7. Cluster consensus figure, frozen HDV model + in-family refit
$PYSTD $REPO/py/rnafold_cluster_melt_corona_plot.py \
	--msa $out/members.muscle3.afa \
	--circle_pp "$big/circle_mfepairprobs_T{T}" \
	--cut_pp "$big/polecut_mfepairprobs_T{T}" \
	--polecut $out/polecut.fna \
	--gff $out/ribozymes.gff \
	--name $NAME \
	--model_in $model \
	--extra_models $REPO/corona/out/MG711750_cluster_rbzness_model.json,$REPO/corona/out/MG711750_cluster_rbzness_model_W41.json \
	--rbzness_report $out/rbzness_fits.txt \
	--model_out $out/rbzness_model.json \
	--summary_out $out/rbzness_summary.tsv \
	--out $out/${NAME}_melt_corona.png \
	2> >(grep -v '^[0-9]*/[0-9]*$' > $out/cluster_plot.log)

echo "$NAME: done"
cat $out/rbzness_summary.tsv
