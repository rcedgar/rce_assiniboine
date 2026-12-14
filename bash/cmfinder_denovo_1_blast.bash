#!/bin/bash -e
# Stage 1a of claude_plans/cmfinder_denovo.md: local all-vs-all blastn of the
# nr97 corpus against a DOUBLED copy of itself, so a shared region spanning a
# circular origin is found contiguously on the subject side.
#
# Filtering happens in-stream so the raw all-vs-all never hits disk:
# drop self hits, keep aligned length >= 40 and pident >= 55. The 40..300
# window is applied later, in grouping; longer HSPs are kept as identity
# evidence between close relatives.
# Known ribozyme CMs are not used anywhere in Stage 1.
#
# Run from bash/. Output in ../cmfinder_denovo/.
# WORD=7 bash cmfinder_denovo_1_blast.bash for the slower fallback.
cd "$(dirname "$0")"

OUT=../cmfinder_denovo
BL=~/blast/ncbi-blast-2.17.0+/bin
py=~/.conda/envs/std/bin/python
threads=${THREADS:-200}
word=${WORD:-11}
nchunks=${NCHUNKS:-1200}
mkdir -p $OUT/blast_parts_w$word $OUT/query_chunks

########## 1. Index and double
if [ ! -s $OUT/corpus.index.tsv ] ; then
	$py ../py/cmf_index_corpus.py ../vle_denovo/dez.nr97.fa \
		$OUT/corpus.single.fa $OUT/corpus.doubled.fa $OUT/corpus.index.tsv
fi

########## 2. Blast db on the doubled corpus
if [ ! -s $OUT/corpus.doubled.fa.nsq ] && [ ! -s $OUT/corpus.doubled.fa.00.nsq ] ; then
	$BL/makeblastdb -in $OUT/corpus.doubled.fa -dbtype nucl -out $OUT/corpus.doubled.fa > $OUT/makeblastdb.log
fi

########## 3. Split queries (round-robin so long sequences spread evenly)
if [ ! -s $OUT/query_chunks/c0.fa ] ; then
	awk -v n=$nchunks -v d=$OUT/query_chunks '
		/^>/ { k = (i++) % n }
		{ print > (d "/c" k ".fa") }' $OUT/corpus.single.fa
fi

########## 4. blastn per chunk, filtered in-stream
blast_one() {
	set -e
	c=$1
	out=$CMF_OUT/blast_parts_w$CMF_WORD/$c.b6
	[ -f $out.done ] && return
	$CMF_BL/blastn -task blastn -word_size $CMF_WORD -evalue 1e-3 -dust no \
		-soft_masking false -max_target_seqs 5000 -num_threads 1 \
		-query $CMF_OUT/query_chunks/$c.fa -db $CMF_OUT/corpus.doubled.fa \
		-outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen" \
	| awk -F'\t' '$1 != $2 && $4 >= 40 && $3 >= 55' > $out
	touch $out.done
}
export -f blast_one
export CMF_OUT=$OUT CMF_BL=$BL CMF_WORD=$word

if [ ! -s $OUT/blast_w$word.b6 ] ; then
	ls $OUT/query_chunks | sed 's/\.fa$//' | xargs -P $threads -I{} bash -c "blast_one {}"
	cat $OUT/blast_parts_w$word/*.b6 > $OUT/blast_w$word.b6
fi
echo "filtered HSPs (word $word): $(wc -l < $OUT/blast_w$word.b6)"
