#!/bin/bash -e
# Extract the viroid / viroid-like subset of Lee 2023 Table S1 to FASTA.
# Keeps viroid + satellite RNA + virus (= ribozyviruses, Kolmioviridae).
# Drops retrozyme + retroviroid (DNA stage) and unannotated records.
cd "$(dirname "$0")"
D=../vle_notgenbank_rce/Lee2023
python3 ../py/lee2023_extract_fasta.py \
    --xlsx $D/mmc1.xlsx \
    --out  $D/mmc1_viroid_like.fa \
    --tsv  $D/mmc1_viroid_like.tsv
