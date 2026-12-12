#!/bin/bash -e

# Can a short CM find a long ribozyme? Tested on the four training alignments
# whose median sequence is over 100 nt. For each family the sequences are split
# train/test; a full model and one model per (window, offset) are built from the
# train half and searched against the test half in random flanks. The question is
# whether recovery follows the window's length or how much of its base pairing
# survived the cut. See py/rbz_window_length_benchmark.py.
#
# Run from bash/. Output in rbz_window_length_benchmark/FAMILY/.

cd "$(dirname "$0")"

families="hairpin1_meta newhhr2_b hatchet vs4_serra_ref"
windows=50,75,100
step=25
threads=64
out=../rbz_window_length_benchmark

mkdir -p $out
for fam in $families ; do
	d=$out/$fam
	if [ ! -s $d/manifest.tsv ] ; then
		python3 ../py/rbz_window_length_benchmark.py \
			--prepare ../small_cm_training_alignments/$fam.sto \
			--outdir $d --windows $windows --step $step
	fi

	# One cmbuild + cmcalibrate + cmsearch per model, models in parallel
	build_and_search() {
		set -e
		d=$1
		m=$2
		if [ -s $d/$m.tbl ] ; then
			return
		fi
		cmbuild -F -n $m $d/$m.cm $d/$m.sto > $d/$m.build.log 2>&1
		cmcalibrate --cpu 4 $d/$m.cm > $d/$m.cal.log 2>&1
		cmsearch --cpu 4 -E 10 --tblout $d/$m.tbl -o /dev/null \
			$d/$m.cm $d/test.fa > /dev/null 2>&1
	}
	export -f build_and_search

	awk -F'\t' 'NR > 1 { print $2 }' $d/manifest.tsv \
		| xargs -P 16 -I{} bash -c "build_and_search $d {}"

	echo "=== $fam"
	python3 ../py/rbz_window_length_benchmark.py --score $d | tee $d/score.txt
done

echo
echo "=== all families, recovery against surviving base pairs"
head -1 $out/hairpin1_meta/results.tsv > $out/results.tsv
for fam in $families ; do
	tail -n +2 $out/$fam/results.tsv >> $out/results.tsv
done
echo "$out/results.tsv"
