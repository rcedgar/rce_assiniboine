#!/bin/bash -e
# Classify Lee 2023 viroid-like sequences to family by BLAST best hit against
# clustered GenBank VLE references (family = subject id prefix before '_').
# blastn on nucleotide first; blastp of reorf ORFs as backup; else uncvir.
cd "$(dirname "$0")"
D=../vle_notgenbank_rce/Lee2023_viroids
R=../vle_genbank_rce/big_gb_records
B=$D/blastdb
EVALUE=0.01
THREADS=32
source ~/miniconda3/etc/profile.d/conda.sh
conda activate std

mkdir -p $B
makeblastdb -in $R/all_Nucleotide.pctid90.fna -dbtype nucl -out $B/all_Nucleotide.pctid90 > /dev/null
makeblastdb -in $R/all_Protein.pctid90.faa   -dbtype prot -out $B/all_Protein.pctid90   > /dev/null

blastn -query $D/mmc1_viroid_like.fna -db $B/all_Nucleotide.pctid90 \
    -evalue $EVALUE -max_target_seqs 5 -num_threads $THREADS \
    -outfmt "6 qseqid sseqid pident length evalue bitscore" \
    -out $D/mmc1_viroid_like.blastn.tsv

blastp -query $D/mmc1_viroid_like.reorf.faa -db $B/all_Protein.pctid90 \
    -evalue $EVALUE -max_target_seqs 5 -num_threads $THREADS \
    -outfmt "6 qseqid sseqid pident length evalue bitscore" \
    -out $D/mmc1_viroid_like.reorf.blastp.tsv

python3 ../py/classify_by_best_hit.py \
    --fna    $D/mmc1_viroid_like.fna \
    --blastn $D/mmc1_viroid_like.blastn.tsv \
    --blastp $D/mmc1_viroid_like.reorf.blastp.tsv \
    --out    $D/mmc1_viroid_like_classified.fna \
    --tsv    $D/mmc1_viroid_like_classified.tsv

# Split classified FASTA into one file per family: $D/FAMILY.fna
# (awk '>' truncates each output file on first open, so reruns overwrite)
awk -v D=$D '/^>/ { fam = substr($1, 2); sub(/_.*/, "", fam); out = D "/" fam ".fna" } { print > out }' \
    $D/mmc1_viroid_like_classified.fna
