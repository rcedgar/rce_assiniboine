# dez_denovo: diverse MSA clusters of dez circles, ORFs resolved, MSA + conservation figures

## Context

The Deltavirus warmup (`doc/visualization_and_rbz_search_lessons_from_DV.md`,
`doc/resolving_reorf_ORFs_using_nt_MSA.md`) built a pipeline that needs no
annotation: cluster and rotate circles, align, call ORFs, group ORFs on stop + frame
in MSA columns, and draw the MSA with conservation graphs. The next step is to run
it on real putative circular contigs, `dez/dez.fa` (52,757 seqs, 200-5294 nt,
median 586), to get diverse families for the "does conservation find ribozymes"
question and for de novo ORF calls.

**Scaling problem.** The DV recipe is a true all-vs-all (`-maxaccepts/-maxrejects
100000`) into `msa_diverse_clusters.py`, which builds a dense n x n float64 matrix.
At n = 52,757 that is ~22 GB plus temporaries and ~2.8e9 alignments (DV: 860 seqs,
2 min). So circuclust is used first to shrink and partition the input, and the
exhaustive all-vs-all runs only inside partitions.

## Pipeline (`bash/dez_denovo.bash`, run from `bash/`, outputs in `../dez_denovo/`)

1. **Remove redundancy** (msa_diverse_clusters drops >97% pairs anyway):
   `circuclust -cluster ../dez/dez.fa -id 0.97 -centroids dez.nr97.fa -tsvout dez.nr97.tsv`
2. **Partition** into superclusters at 60%, the lowest identity likely to be
   meaningful (no other identity is tried unless 60% fails the boundary test below
   or the size cap):
   `circuclust -cluster dez.nr97.fa -id 0.6 -maxrejects 64 -centroids sc60_centroids.fa -tsvout sc60.tsv`
   (`-maxrejects 64`, not the default 8, so that fewer sequences become spurious
   centroids).
   A small core-python script, `py/split_by_circuclust_clusters.py`, writes
   `super/scN.fa` for every supercluster with >= 8 sequences (centroid + members).
   Caveat noted in the script: UCLUST assigns to the first centroid >= 50%, so a few
   sequences near a boundary can land in a neighbouring supercluster.
3. **All-vs-all per supercluster** (DV recipe):
   `circuclust -search scN.fa -db scN.fa -id 0.6 -maxaccepts 100000 -maxrejects 100000 -tsvout scN.allvsall.tsv`.
   Any `-id` makes circuclust use its k-mer index, so this is not strictly
   exhaustive; with limits far above n it is effectively so, and
   `msa_diverse_clusters.py`'s one-way warning is the check. Cost is O(n^2) per
   supercluster (DV: 7.4e5 pairs in 2 min at 10 threads), so it is limited by
   time, not memory: the script stops if a supercluster exceeds 5000. Superclusters
   of >= 500 run one at a time at `-threads 64`, the rest 8 at a time.
4. **Greedy diverse clusters per supercluster**, keeping >= 8 members:
   `py/msa_diverse_clusters.py scN.allvsall.tsv super/scN --min_id 80 --min_size 8`
   (defaults `--full_id 90 --max_id 97`). `min_id` is the script's first argument,
   default 80; steps 4-9 write to `dez_denovo/min_idM/` so a rerun at 70 does not
   overwrite.
5. **Rotate**: `py/msa_rotate_clusters.py super/scN.fa super/scN super/scN_rotated`.
6. **Collect and renumber**: new core-python `py/collect_msa_clusters.py` reads every
   `super/scN.clusters.tsv`, sorts all clusters by `eff_size` descending, copies
   `scN_rotated/clusterK.fa` to `clusters/clusterM.fna` (M = global rank), and writes
   `clusters.tsv` (global id, supercluster, local id, plus the original columns)
   and a merged `rotate.tsv`.
7. **Per cluster** (in parallel with `xargs -P 16`, a function in the bash script),
   inside `clusters/`:
   ```
   reorf -getorfs clusterN.fna -circular -mincodons 60 -output clusterN.reorf.faa
   muscle3 -in clusterN.fna -out clusterN.afa -maxiters 2
   RNAfold --circ --noPS < clusterN.fna > clusterN.rnafold.txt   # pairing bar, same rotation
   python3 ../py/reorf_faa_to_gff.py clusterN.reorf.faa clusterN.reorf.gff
   std python ../py/visualize_msa_and_gff.py --msa clusterN.afa --gff clusterN.reorf.gff \
       --rnafold clusterN.rnafold.txt --orf-consensus-pct 25 \
       --orf-tsv clusterN.orfs.tsv --title "dez cluster N (scS/K)" --output clusterN.png
   ```
   stdout of each figure goes to `clusterN.visualize.txt`.
8. **Summary**: concatenate the `clusterN.orfs.tsv` files (with a cluster column)
   into `dez_denovo/min_idM/orfs.tsv`, and the candidate-ORF subset into
   `candidate_orfs.tsv`.
9. **Boundary test** for the 60% partition: search the MSA cluster centers against
   all of nr97 at `min_id` and count neighbours in a different supercluster
   (`py/check_supercluster_boundaries.py`). If that is more than a few percent,
   60% is splitting families.

## Resolving ORFs: new `--orf-tsv` in `py/visualize_msa_and_gff.py`

Grouping already exists (`group_orfs`, stop + frame + merge). The doc's de novo
diagnostics were computed by hand for DV; add them as a TSV so they can be computed
for every cluster. One row per consensus ORF:

| column | definition (from the ORF doc) |
|---|---|
| name, strand, start, end | reference coordinates, as in the figure legend; reference acc too |
| codons | median length of members |
| intact_pct | % of sequences that have the ORF |
| n_ends | number of distinct 3' ends (stop drift) |
| p_stop | P(stop codon) from base composition of this cluster's sequences, complemented for a - ORF (strand-specific, so it differs slightly from the doc's single 0.031) |
| null_pct | `100 * (1 - p_stop)^codons` |
| enrichment | intact_pct / null_pct |
| opp_overlap, opp_wins | best-overlapping consensus ORF on the other strand, and whether that one has higher intactness (fewer ends as tie-break), i.e. this one is a candidate shadow |
| shadow | opp_overlap_pct >= 50 and the opposite ORF wins |
| paired_pct | % of the ORF's columns in consensus paired blocks (`--rnafold`) |
| candidate | intact > 90%, n_ends <= 3, enrichment >= 100, not a shadow (the doc's first filter) |

`group_orfs` now also returns a stats dict per consensus ORF (median start and end
columns, codons, n_ends), since these were only in the name string. Figure output
must not change.

## Files

- new `bash/dez_denovo.bash` (chmod +x)
- new `py/split_by_circuclust_clusters.py`, `py/collect_msa_clusters.py`,
  `py/check_supercluster_boundaries.py` (core python)
- edit `py/visualize_msa_and_gff.py` (add `--orf-tsv`)
- reuse unchanged: `py/msa_diverse_clusters.py`, `py/msa_rotate_clusters.py`,
  `py/reorf_faa_to_gff.py`, `py/msa_pairing.py`

## Verification

1. **Figure unchanged**: rerun `bash/deltavirus_reorf_gff.bash` with the edited
   script to a new name and `cmp` against `deltavirus/visualize_msa_and_reorf.png`.
2. **ORF TSV calibrated on DV**: with `--orf-tsv`, cluster 1 must reproduce the doc
   table: `- 1598-957` 213 codons, 99%, 2 ends, candidate=yes; the four plus
   ORFs flagged as shadows / not candidates. Result: as expected, overlaps 89/100/
   100/79% and paired 84/82/80/97/89% match the doc; enrichment is 1280x for the
   delta antigen (doc 864x) because p_stop on the minus strand is 0.0331, not 0.031.
3. **Scaling checks before the long step**: report nr97 size, supercluster size
   distribution, and time the largest supercluster's all-vs-all; if the largest is
   too big for a dense matrix (> ~15k) split it further (e.g. `-id 0.6`) before
   continuing.
4. **Pipeline sanity**: `msa_diverse_clusters.py` prints no one-way warning; every
   `clusterN.fna` has >= 8 seqs; `msa_rotate_clusters.py` warn_id warnings counted;
   each cluster has `.afa`, `.reorf.gff`, `.png`, `.orfs.tsv`; open a few PNGs.
5. Report: number of clusters, members, sizes, and the candidate ORFs table.
