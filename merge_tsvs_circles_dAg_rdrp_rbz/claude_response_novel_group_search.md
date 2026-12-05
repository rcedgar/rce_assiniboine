The report has been regenerated with a stricter family definition. There are 968 candidate families with at least 2 species. After flagging families that are other genes on the same genomes, 376 remain as distinct candidates.

**How families are built:**
- **Family = one MCL cluster.** A family is the set of circle contigs that have the same pair of ribozyme hits (the cm hits on the two strands) and an ORF in the same I=2 MCL cluster. Families are never merged. Two hhr ribozymes are very common, so a shared ribozyme pair is a filter, not evidence of homology. Earlier versions merged clusters through shared contigs or species, which chained them together (G1 reached 321 species and 189 clusters).
- **Only the 5,492 contigs below the cutoff are used.** The cutoff is plus-strand plus minus-strand E-value < 1e-6. Only these contigs have species and cluster assignments.
- **Pair order is ignored.** hhr+twister counts the same as twister+hhr, because a circle can be assembled on either strand, which swaps the plus and minus hits.
- **Genes of the same genome are flagged, not merged.** A virus with several genes gives one family per gene. A family is flagged `same_contigs_as=Gx` when at least 50% of its contigs are already in a higher-ranked unflagged family. This compares contigs, so a flag means the two genes are on the same genomes and it cannot chain. 592 families are flagged. They stay in the TSV and are left out of the report.
- **Other clusters are annotation only.** The other MCL clusters on a family's contigs are listed with contig counts. For example, C0's contigs also carry C1 on 144 contigs and C2 on 96.
- **Score:** for each species (90% circuclust group), take its member contig with the lowest E-value sum and add up −log10 of those sums.

**Strongest candidates (unflagged):**

| Family | Score | Species | Contigs | Bioprojects | Ribozyme pair | MCL cluster | Median aa | Notes |
|---|---|---|---|---|---|---|---|---|
| G1 | 1592 | 219 | 477 | 155 | hhr / hhr | C0 | 258 | Mostly soil, rhizosphere and sediment metatranscriptomes; C1 and C2 on the same contigs |
| G4 | 280 | 35 | 68 | 36 | hhr / hhr | C10 | 216 | C31 on 45 contigs; C0 on 22 |
| G5 | 272 | 36 | 89 | 70 | hhr / hhr | C5 | 257 | Almost the same length as C0, but almost never on the same contigs |
| G6 | 272 | 38 | 78 | 30 | hhr / hhr | C6 | 81 | Peat and soil |
| G7, G8, G11 | 204–259 | 30–36 | 38–63 | 22–31 | hhr / hhr | C29, C13, C42 | 97–207 | Share clusters (C13, C29, C42, C96, C102) on some contigs; may be one genome type |
| G9 | 247 | 34 | 72 | 33 | hhr / hhr | C8 | 63 | Soil |
| G10 | 213 | 24 | 57 | 45 | hhr / hhr | C21 | 88 | Very consistent E-values (median 2.7e-10) |
| G19 | 134 | 15 | 19 | 14 | hhr / hhr | C160 | 656 | Includes *Phyllostachys edulis*; large ORF |
| G31 | 97 | 15 | 58 | 19 | hhr / hhr | C9 | 690 | Fungal transcriptomes (*Trametes*, *Hericium*, *Wolfiporia*); large ORF |
| G60 | 66 | 9 | 12 | 11 | new_vs5 / twister | C323 | 62.5 | Best mixed pair; mostly sediment |
| G67 | 63 | 8 | 8 | 8 | twister / twister | C500 | 33.5 | Best twister family; small ORF |
| G70 | 62 | 5 | 6 | 2 | new_vs5 / new_vs5 | C652 | 63 | Lowest E-values (best 1.3e-15) |
| G81 | 58 | 7 | 17 | 8 | twister / twister | C190 | 42 | Sugarcane transcriptomes |

**Caveats:**
- **hhr dominates:** 324 of the 376 unflagged families are hhr/hhr. Next are twister/twister with 39 and new_vs5/new_vs5 with 5; the other pairs have 1–3 each. The report has a separate section with the best families for each ribozyme pair.
- **Some unflagged families may still be one genome type:** they share contigs, but less than 50%. Check the co-occurring clusters column. Examples are G8 (C13), G11 (C42) and G24 (C96).
- **C0 and C5:** G1 and G5 have almost the same protein length (258 vs 257 aa) but almost never occur on the same contigs. They may be related proteins that MCL split at I=2. A direct comparison of the C0 and C5 sequences would tell.
- **The score is mostly a species count:** every contig is below 1e-6, so each species adds at least 6. The median is about 7.5 per species, so the E-value part barely changes the ranking.
- **Some low-ranked families have doubtful sample sources**, for example SARS-CoV-2 or human libraries (G501, G520, G547). Check the sample metadata before trusting them.
- **The parameters are my choice:** the score formula, the 2-species minimum and the 50% flagging threshold can all be changed.

The script is `py/report_novel_circ_virus_candidates.py`, run by `bash/report_novel_circ_virus_candidates.bash`. It uses the `mcl_cluster` and `nr_species` columns that `py/extend_ambi_rbz_no_orf.py` (`bash/extend_ambi_rbz_no_orf.bash`) adds to `ambi_rbz_no_orf_extended.tsv`. Nothing is committed yet.

Files are in `merge_tsvs_circles_dAg_rdrp_rbz/novel_circ_virus_candidates/`:
- `novel_circ_virus_candidates_report.txt`: top 30 unflagged families plus the best of each other ribozyme pair. Each entry lists its flagged genes on the same contigs and its co-occurring clusters.
- `novel_circ_virus_candidates.tsv`: all 968 families, best score first, with `mcl_cluster`, `same_contigs_as`, `pair_frac` and `cooccurring_clusters`.
- `novel_circ_virus_candidates_members.tsv`: every contig in each family, with species, E-values and sample metadata.
