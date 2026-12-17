#!/bin/bash -e

mkdir -p ../out
cd ../out

usearch \
	-fastx_getseq ../data/ribozy.fa \
	-label "complete genome" \
	-label_substr_match \
	-fastaout complete_genomes.fna

circuclust \
	-cluster complete_genomes.fna \
	-id 0.97 \
	-rotated complete_genomes_circuclust_rotated_pctid97.fna \
	-centroids complete_genomes_circuclust_centroids_pctid97.fna \
	-tsvout complete_genomes_circuclust_pctid97.tsv

circuclust \
	-cluster complete_genomes_circuclust_centroids_pctid97.fna \
	-id 0.7 \
	-rotated complete_genomes_circuclust_rotated_pctid97_70.fna \
	-tsvout complete_genomes_circuclust_pctid97_70.tsv

grep ribozy_MG711750.1 complete_genomes_circuclust_pctid97_70.tsv \
	| cut -f2 \
	| sed "-es/ .*//" \
	> MG711750_cluster.accs

usearch \
	-fastx_getseqs complete_genomes_circuclust_rotated_pctid97_70.fna \
	-labels MG711750_cluster.accs \
	-label_prefix_match \
	-fastaout MG711750_cluster.fna

muscle3 \
	-in MG711750_cluster.fna \
	-out MG711750_cluster.muscle3.afa \
	-maxiters 2

sed "-es/^>ribozy_/>/" MG711750_cluster.fna \
	| sed "-es/\.[0-9] .*//" \
	> MG711750_cluster_shortlabels.fna

grep "^>" MG711750_cluster_shortlabels.fna \
	| tr -d '>' \
	> MG711750_cluster.accs

cd ../bash
./run_rnafold_MG711750_cluster.bash
