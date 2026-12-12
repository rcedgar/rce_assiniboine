#!/bin/bash -e

# Are the ribozyme CM hits of the dez clusters real, or what any sequence of that
# composition would give? Control: shuffle each circle preserving mono- AND
# dinucleotide composition, which keeps base stacking propensity, then run exactly
# the same doubled cmsearch and count how often one circle carries a hit on BOTH
# strands. Noise has no reason to produce the both-strand architecture that
# rolling-circle replication of both polarities needs.
#
# Run from bash/. Input is dez_denovo/min_id$min_id/clusters from dez_denovo.bash.
#
#   ./dez_rbz_shuffle_control.bash           # min_id 60, 5 shuffles per circle

min_id=${1:-60}
n_shuffle=${2:-5}       # shuffled circles per real circle
max_evalue=1e-3
threads=64
seed=1

run=../dez_denovo/min_id$min_id
out=$run/rbz_shuffle
mkdir -p $out

########## 1. The real circles, undoubled, as one FASTA
if [ ! -s $out/real.fa ] ; then
	cat $run/clusters/cluster*.fna > $out/real.fa
fi
echo "real: $(grep -c '>' $out/real.fa) circles"

########## 2. Dinucleotide-preserving shuffle
if [ ! -s $out/shuffled.fa ] ; then
	esl-shuffle -d -N $n_shuffle --seed $seed -o $out/shuffled.fa $out/real.fa
fi
echo "shuffled: $(grep -c '>' $out/shuffled.fa) circles"

########## 3. Double and search, exactly as the real data was searched
if [ ! -f $out/shuffled.done ] ; then
	python3 ../py/double_fasta.py $out/shuffled.fa $out/shuffled_doubled.fa
	time ../bin/cmsearch -o /dev/null --cpu $threads --tblout $out/shuffled.tbl \
		../data/small-2026-11-06.cm $out/shuffled_doubled.fa
	touch $out/shuffled.done
fi

########## 4. Count both sets with the same code
{
	python3 ../py/rbz_pair_stats.py $run/rbz.tbl $out/real.fa \
		--max_evalue $max_evalue --label real --tsv $out/real.bycm.tsv
	echo
	python3 ../py/rbz_pair_stats.py $out/shuffled.tbl $out/shuffled.fa \
		--max_evalue $max_evalue --label "shuffled (dinucleotide)" \
		--tsv $out/shuffled.bycm.tsv
} | tee $out/shuffle_control.txt
