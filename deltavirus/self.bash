#!/bin/bash -e

usearch \
	-usearch_global Deltavirus.fna \
	-db Deltavirus.fna \
	-id 0.7 \
	-strand both \
	-userfields query+target+id \
	-maxaccepts 8 \
	-maxrejects 64 \
	-userout Deltavirus.usearch_self_pctid70.tsv

circuclust \
	-search Deltavirus.fna \
	-db Deltavirus.fna \
	-id 0.7 \
	-maxaccepts 8 \
	-maxrejects 64 \
	-tsvout Deltavirus.circuclust_self_pctid70.tsv

wc -l Deltavirus.usearch_self_pctid70.tsv Deltavirus.circuclust_self_pctid70.tsv
