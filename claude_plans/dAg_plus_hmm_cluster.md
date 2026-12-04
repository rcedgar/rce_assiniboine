# Iterative cluster -> align -> HMM -> remove-hits pipeline

Driver: `py/hmm_cluster.py` (argparse, general purpose).
Experiment: `bash/dAg_plus_hmm_cluster.bash` -> `dAg_plus_hmm_cluster/`.
Input: `dv/combined_dAg_plus.uclust_pctid90.faa`.

## Loop (N = 1, 2, ...)

1. `usearch -cluster_fast seqsN.fa -id ID -uc iterN.uc`
2. Biggest cluster -> `bigN.fa` (stop if size < `--min_cluster_size`).
3. `muscle5 -align bigN.fa -output bigN.afa`
4. `hmmbuild bigN.hmm bigN.afa`
5. `hmmsearch --tblout bigN.tbl bigN.hmm seqsN.fa`
6. `seqs(N+1).fa` = seqsN.fa minus (hits with full-sequence E < `--evalue`)
   minus the members of bigN.fa. Removing the members as well means every
   iteration makes progress even if the HMM fails to hit its own members.

Stop when: no sequences remain, the biggest cluster is smaller than
`--min_cluster_size`, or `--max_iters` is reached.

hmmsearch (one HMM vs many seqs) is used rather than hmmscan (needs hmmpress,
same scores).

## Labels

usearch keeps the full header line as the label, while HMMER and muscle use
only the first word. Some input contigs carry several ORFs ("contig orf3"), so
first words are not unique. The driver relabels to the first `--label_words`
whitespace tokens joined by `_`, aborts if those are not unique, and writes
`label_to_header.tsv`.

## Outputs

- `seqsN.fa`, `iterN.uc`, `bigN.fa`, `bigN.afa`, `bigN.hmm`, `bigN.tbl`, per-step logs
- `summary.tsv`: iter, nseqs, nclusters, big_size, big_centroid, nhits, nremoved, nremaining
- `assignments.tsv`: label, iter that removed it, how (member/hit), E-value
- `all.hmm`: every HMM concatenated (names `bigN`)
- `remaining.fa`: sequences left when the loop stops

## Caveat

The input is already clustered at 90% identity, so `-id 0.9` gives clusters of
at most 2 sequences. `--id` is a parameter. HMMER E-values depend on database size, which
shrinks each iteration. `--Z` fixes it if comparable E-values are wanted.

## Seed-expansion variant (`--seed_evalue`)

`bash/dAg_plus_hmm_cluster_seed2.bash` -> `dAg_plus_hmm_cluster_seed2/`
(`--id 0.5 --seed_evalue 1e-10 --evalue 1e-6`). After step 5:

5a. `seedN.fa` = bigN members + bigN.hmm hits with E < 1e-10.
5b. muscle -> `seedN.afa`, hmmbuild -> `seedN.hmm`, hmmsearch vs seqsN.fa -> `seedN.tbl`.
6'. Remove all of seedN.fa plus seedN.hmm hits with E < 1e-6.

`all.hmm` holds the seedN HMMs.
