#!/bin/bash -e

dir=$src/rce_assiniboine/deltavirus/msa_clusters/min_id60_rotated/

cd $dir

RNAfold \
	--infile=cluster1.fa \
	--circ \
	--noPS \
	--jobs=32 \
	--outfile=cluster1_rnafold.txt \
	> cluster1_rnafold.stdout \
	2> cluster1_rnafold.stderr

for x in *.std???
do
	if [ ! -s $x ] ; then
		rm -f $x
	fi
done

ls -lh $dir
