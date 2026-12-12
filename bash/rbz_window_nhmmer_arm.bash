#!/bin/bash -e

# The nhmmer arm of the window length benchmark: the same window slices, built
# as profile HMMs instead of CMs, searched against the same test sequences.
#
# The point is round 1 of the cascade. nhmmer needs no calibration and is about
# 500x cheaper than cmbuild + cmcalibrate, so it is the natural cheap screen, but
# it scores sequence only. Its blind spot would be structure-conserved,
# sequence-divergent RNA, which is exactly what a de novo ribozyme search is
# looking for. This measures how much recall that costs on known ribozymes.
#
# Run from bash/, after rbz_window_length_benchmark.bash has prepared the slices.

cd "$(dirname "$0")"

out=../rbz_window_length_benchmark
py=~/miniconda3/envs/std/bin

for d in $out/*/ ; do
	[ -s $d/test.fa ] || continue
	fam=$(basename $d)
	n=0
	for sto in $d*.sto ; do
		m=$(basename $sto .sto)
		if [ -s $d$m.nh.tbl ] ; then
			continue
		fi
		$py/hmmbuild --rna -n $m $d$m.hmm $sto > $d$m.hmmbuild.log 2>&1
		$py/nhmmer --cpu 16 -E 10 --tblout $d$m.nh.tbl -o /dev/null \
			$d$m.hmm $d/test.fa > /dev/null 2>&1
		n=$((n + 1))
	done
	echo "$fam: $n HMMs built and searched"
done

echo
echo "=== CM vs HMM recall on the same window slices"
for d in $out/*/ ; do
	[ -s $d/manifest.tsv ] || continue
	echo "--- $(basename $d)"
	python3 ../py/rbz_window_length_benchmark.py --score $d
done | tee $out/cm_vs_hmm.txt
