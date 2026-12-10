# kitchen_sink on 8 assiniboine families: run report

Date: 2026-12-10. Search database: ROD_v1.1 (`ROD_v1.1_all_reorf_fixed_labels.faa`, 30,121,000 ORFs).
Families: obelisk, ribozy, ambi, mito, uncvir, uncsat, avsun, pospi.
Server: 128 cores, all 8 families run concurrently.

## Summary

- All 8 families completed. Together they produced **3,624 HMMs**: 670 target HMMs and 2,954 accessory HMMs. The output is **198,368 sequences**, of which **89,051 are ROD hits** that are not seeds.
- Wall time was about 10 h, including restarts. Per family, the final run took between 0.3 h (pospi) and 7.5 h (obelisk).
- The seed files are **every ORF of every genome**, not one protein family. kitchen_sink was designed for seeds that are homologs of one protein, so several stages behaved badly at this scale and had to be changed during the run (see "Problems and changes"). The biggest effects:
  - The new cap of 100 HMMs was reached in 5 families. In those families, 68,229 seed ORFs that got no HMM were written to `stragglers.faa` for a later DIAMOND search.
  - Many seed ORFs are short or spurious and are hit by no HMM at all.
- Most of the growth into ROD comes from a few HMMs. In each case a single seed ORF, or a small group, reaches a large set of ROD ORFs (e.g. avsun_jack46, ambi_round85, uncsat_jack13, uncvir_mcl41). These are **candidates for discovery**; domain creep is intended, and putative genomes are to be verified by other means.
- **Possible accessory domains**: 2,954 accessory HMMs, built from domains found only in subgroups of seed alignments. 1,535 ambi and 5,935 ribozy ROD sequences are found *only* by accessory HMMs. None of the HMMs have been annotated yet (see Recommendations).

## Results by family

| family | trusted seeds | input HMMs | target HMMs | accessory HMMs | output seqs | ROD hits | accessory-only | stragglers (cap) | run time |
|---|---|---|---|---|---|---|---|---|---|
| obelisk | 68,692 | 3 | 103 | 1,472 | 93,287 | 24,595 | 698 | 39,526 (39,526) | 7.5 h |
| ribozy | 23,657 | 4 | 104 | 646 | 45,067 | 21,410 | 5,935 | 18,829 (18,829) | 4.3 h |
| uncvir | 754 | 0 | 100 | 124 | 17,989 | 17,235 | 764 | 421 (176) | 1.2 h |
| ambi | 6,386 | 2 | 102 | 279 | 16,528 | 10,142 | 1,535 | 4,474 (4,474) | 2.1 h |
| uncsat | 461 | 0 | 76 | 159 | 12,461 | 12,000 | 462 | 224 (0) | 2.6 h |
| mito | 9,146 | 0 | 100 | 218 | 9,259 | 113 | 67 | 5,224 (5,224) | 2.1 h |
| avsun | 105 | 0 | 58 | 55 | 3,646 | 3,541 | 122 | 34 (0) | 1.3 h |
| pospi | 116 | 0 | 27 | 1 | 131 | 15 | 0 | 18 (0) | 0.3 h |
| **total** | | 9 | **670** | **2,954** | **198,368** | **89,051** | 9,583 | 68,750 (68,229) | |

- Target HMMs include the input HMMs.
- Trusted seeds include the gap-free rows of input MSAs, so obelisk's count includes the 8,214 sequences of the Oblin1 MSA.
- The stragglers column shows seed-pool sequences that ended up in no HMM; the number in brackets is those left over because the 100-HMM cap was reached.
- Run time is for the final run.

## Interpretation by family

**obelisk.** The input Oblin1 HMM dominates. It hits 15,605 ROD ORFs and is the best HMM for 4,829 of them. Two input files are the same model: the `Oblin1_v250407` MSA and `Oblin1_v250407.hmm` (8,214 sequences each, identical hit counts). Oblin2 hits 543.
- Round HMMs built from other obelisk ORFs add about 7,700 hits. The largest is round14, built from 54 seeds, which hits 6,637 ROD ORFs. Like the round HMMs in other families, these are candidates for obelisk proteins other than Oblin1.
- The seeds are very fragmented: median length 72 aa, 10% are 26 aa or shorter, some are 1 aa. 30,476 trusted seeds are hit by no HMM.
- The cap stopped HMM building after 100 rounds, leaving 39,526 stragglers. jackhmmer was off for obelisk (`--no-jack`).
- 1,472 accessory HMMs were built and 1,363 have ROD hits, but only 698 sequences are accessory-only. So most accessory HMMs re-find sequences that target HMMs already found.
- The accessory search took 6.6 h of the 7.5 h run.

**ribozy.** The four dAg input HMMs hit only 151–218 ROD ORFs each. dAg is a minor component of these genomes.
- Most of the 21,410 hits come from round HMMs built from other ribozy ORFs: round10 hits 2,023 and round29 hits 1,401.
- ribozy has the strongest accessory signal of all families, with **5,935 accessory-only sequences**. The top candidates are acc212 (1,920 hits), acc208 (1,460) and acc349 (1,151, built from 180 sequences).
- The cap was reached: 18,829 stragglers.

**ambi.** The AmRdRp_chong MSA and HMM each hit 780 ROD ORFs.
- The largest single expansion in the whole run is **ambi_round85**. It is built from just 2 seed ORFs and is the best HMM for 6,399 ROD sequences. This is a candidate discovery to check.
- Accessory candidates: acc220 (built from 753 sequences, 1,871 hits), acc223 (374 sequences, 1,775 hits) and acc256 (1,889 hits). Together the accessory HMMs give 1,535 accessory-only sequences.
- The cap was reached: 4,474 stragglers.

**mito.** Almost nothing new: only 113 ROD hits from 9,146 seeds, and 267 HMMs hit no ROD sequence.
- A likely cause is the genetic code. Mitoviruses use the mitochondrial code, where UGA codes for Trp. Every seed ORF is tagged `code1` (standard code), and ROD ORFs are probably also standard-code translations. Standard-code ORFs from mitoviruses would be broken at every UGA.
- I recommend retranslating mito seeds, and the relevant ROD contigs, with code 4 before drawing conclusions.

**uncvir.** 17,235 ROD hits from 754 seeds, the largest growth relative to seed count.
- mcl41, built from 2 seeds, hits 4,999 ROD ORFs. round50 (2 seeds) hits 3,277.
- The cap was reached exactly (55 round, 43 MCL and 2 jackhmmer HMMs), leaving 176 singletons capped.
- 245 singletons had no DIAMOND hit and were skipped.

**uncsat.** 12,000 ROD hits, mostly from jackhmmer: jack13 hits 5,545 and jack17 hits 3,855. Single seed ORFs expanded into large ROD groups. 159 accessory HMMs.

**avsun.** 3,541 ROD hits from 105 seeds.
- 3,149 of them come from two jackhmmer HMMs, jack46 (2,214) and jack35 (935). Both were seeded by ORFs of one genome, NV_a942a7ac24b79cfc: orf2 (185 aa, protein-like) and orf1.
- Avsunviroids are thought to be non-coding. So a large protein family reached from one "avsun" genome is interesting in itself: it may be a coding contig mis-assigned to the family, or a genuine finding. Worth a look.

**pospi.** 15 ROD hits and 27 HMMs. This is the result you would expect if pospiviroid "ORFs" are not real proteins, so pospi acts as a near-negative control. 13 of the 116 seeds are hit by no HMM.

## Ribozymes on the new hits

The 89,051 new ROD hits lie on **54,801 ROD contigs**. These contigs (from `ROD_v1.1.fa`) were searched with `cmsearch` using the 30-model ribozyme library `small-2026-11-06.cm`. Contigs with ribozyme hits on both strands ("ambisense") were then found with `~/rce_assiniboine/py/dv_find_ambisense_rbzs.py`. The script is `bash/assiniboine_rbz.bash`, and the output is in `assiniboine/rbz/`.

- **11,247 contigs** have at least one ribozyme hit and **9,316 are ambisense**. **7,857 are ambisense with both hits at E ≤ 1e-3** ("strict"). 89% of all ribozyme hits are hammerhead (`hhr_all_270322`).
- E-values here are for the 72 Mb subset searched, so they are about 66× smaller than ROD-wide E-values would be. As a check, the existing ROD-wide cmsearch (`big_output/ROD_v1.1_cmsearch_small-2026-11-06.tbl`) gives 7,448 ambisense contigs among these 54,801. 7,447 of those are also found here, so the strict count is the conservative figure to quote.

| family | new hits | contigs | with ribozyme | ambisense | ambisense, strict |
|---|---|---|---|---|---|
| ribozy | 21,410 | 13,584 | 10,158 | 8,544 | 7,249 |
| uncvir | 17,235 | 13,681 | 4,471 | 3,511 | 2,964 |
| obelisk | 24,595 | 19,521 | 3,297 | 2,558 | 2,180 |
| avsun | 3,541 | 2,462 | 2,149 | 1,535 | 1,283 |
| ambi | 10,142 | 8,488 | 910 | 812 | 656 |
| uncsat | 12,000 | 11,410 | 513 | 323 | 247 |
| mito | 113 | 62 | 23 | 22 | 19 |
| pospi | 15 | 15 | 0 | 0 | 0 |
| **all (distinct contigs)** | 89,051 | 54,801 | 11,247 | 9,316 | 7,857 |

A contig can carry hits from more than one family, so family rows do not add up to the total.

**What this says about the candidate discoveries.** The large single-HMM expansions split into two groups.

- **Supported by ambisense ribozymes.** avsun_jack46: 1,106 of 2,167 contigs (51%) are strict ambisense. avsun_jack35: 495 of 859 (58%). ribozy_round10: 493 of 960 (51%). The two avsun HMMs come from one "avsun" genome, and most of the ROD circles they hit carry hammerhead-type ribozymes on both strands. *But see the novelty check below:* most avsun_jack46 contigs are already known as obelisk or ribozy seed proteins, so this is mostly not a new group.
- **No ambisense ribozymes at all.** ambi_round85 (0 of 2,010 contigs), uncsat_jack13 (0 of 5,448), uncsat_jack17 (0 of 2,305), uncvir_mcl41 (0 of 4,276), uncvir_round50 (0 of 3,277) and obelisk_round14 (0 of 1,632). These expansions are not on ribozyme-bearing circles. They may be proteins of other element types, or of cellular origin, and would need verification by other means.
- The input Oblin1 and Oblin2 HMMs are also almost never on ambisense contigs: Oblin1 2 of 1,802, Oblin2 0 of 195. The new obelisk ambisense contigs come from round HMMs such as round8, round15 and round57 (53–71% strict).

Per-HMM counts are in `assiniboine/rbz/rbz.hmm.tsv`. Ambisense contigs, with their ribozymes, families, ORFs and best HMMs, are in `rbz.contigs.tsv`.

## Novelty of the ambisense contigs

The ORFs (≥ 50 aa) of the 9,316 ambisense contigs, 37,156 in total, were compared with all 109,317 trusted proteins of the 8 families using DIAMOND `--sensitive`. A contig is **known** if any of its ORFs matches a trusted protein at ≥ 90% identity over ≥ 90% of the ROD ORF. We skipped a nucleotide comparison: all contigs were found by HMMs, and below 90% protein identity the nucleotide identity over that ORF cannot exceed about 97% (and in practice is lower).

- **6,228 contigs are known** and **3,088 are protein-novel**.
- 2,889 are novel. **2,408** of those are also strict ambisense.
- 137 are **borderline_partial**: a ≥ 90% identity hit covering under 90% of the ROD ORF, 79 of them at 98–100% identity. An ORF boundary changed by an indel or a stop codon could cause this, so these may be near-identical to known genomes at the nucleotide level.
- 62 are **borderline_no_hit**: no protein hit to any trusted protein.
- Most novel contigs have a best-hit identity of 35–70%. The histogram is in `assiniboine/novelty/protein_novel_identity_hist.png`.

| family | novel | novel, strict ambisense | borderline_partial | borderline_no_hit |
|---|---|---|---|---|
| ribozy | 2,594 | 2,175 | 119 | 41 |
| ambi | 693 | 571 | 2 | 3 |
| uncvir | 484 | 367 | 32 | 18 |
| uncsat | 116 | 67 | 0 | 1 |
| obelisk | 103 | 95 | 16 | 0 |
| avsun | 69 | 54 | 14 | 4 |
| mito | 18 | 15 | 0 | 0 |
| **all (distinct contigs)** | 2,889 | 2,408 | 137 | 62 |

- **ribozy** has by far the most novel ambisense contigs. The leading HMMs are acc349 (90 contigs), round63, acc639 and round15.
- **ambi's** novel contigs include 118 whose best HMM is the input AmRdRp HMM: 74 via the MSA, 44 via `hmm_Ambi_RdRp`. These are candidate new ambiviruses that carry an RdRp.
- **avsun_jack46 is mostly not novel.** Its contigs match trusted obelisk proteins (1,184 contigs) and ribozy proteins (974) at ≥ 90/90. Only 10 of its contigs are novel.

The full table is in `assiniboine/novelty/novel_contigs.tsv`, one row per protein-novel contig. Columns:
- status
- families, and best kitchen_sink HMM with its kind and E-value
- ORF counts, best protein hit (family, label, identity, coverage, E-value)
- ribozymes on each strand with E-values, and the strict-ambisense flag

## Problems and changes made during the run

All code changes are committed in the kitchen_sink repo, and the regression tests pass unchanged at 32 threads.

1. **The seeds are all ORFs, not one protein family.** This is the root cause of most issues below. The seeds also had duplicate labels (several ORFs per genome under one label), so I relabelled them `LABEL_orfN` (`py/relabel_orfs.py`).
2. **The input MSA had a stray character.** `Oblin1_v250407.fa` starts with `z>`. The per-family copy was fixed; the original file is unchanged.
3. **Round 0 was too big.** It aligns all trusted sequences in one muscle run: 61.6k sequences for obelisk and 23.6k for ribozy. It was still running after more than 1.5 h, and for these seed sets its HMM finds nothing. New option `--max-round0-seqs` (default 500) skips round 0 above that size.
4. **jackhmmer would have taken days.** There were thousands of singletons, run one at a time. Three changes:
   - A DIAMOND `--very-sensitive` prefilter now runs jackhmmer only on singletons that have a ROD hit (`--diamond-effort`). In a check on 57 singletons it skipped 60% of runs and lost 2 of 24 kept HMMs.
   - jackhmmer now runs several jobs in parallel (`--jack-jobs`).
   - New `--no-jack` option, used for obelisk.
5. **Too many HMMs.** The old 1,000-round cap allowed up to 1,000 round HMMs. It was replaced by `--max-hmms` (default 100), a cap on all HMMs built from seeds (round, MCL and jackhmmer). Seeds left when the cap is reached go to `stragglers.faa` as `reason=hmm_cap:PHASE`.
6. **DIAMOND hung once.** pospi's DIAMOND search deadlocked (no CPU use for 24 min). It ran fine when repeated by hand. The pospi run was resumed with `--resume`. A watchdog (`bash/assiniboine_watchdog.bash`) now flags stalled tool processes.
7. **Accessory HMMs are not capped, and their search dominates run time.** It took 80–90% of run time in the big families: obelisk searched 1,472 accessory HMMs in 6.6 h.
8. **Results depend on thread count.** Running the regression tests at 8 threads instead of 32 changed counts (e.g. RdRp jack origin 57 vs 146). This was already the case before these changes, probably from the multithreaded usearch and muscle steps.
9. **Not all families ran the same code version.** avsun, pospi and uncsat finished before the HMM cap and the round-0 skip were added. They are under both thresholds (at most 76 HMMs; round 0 only for ≤ 500 trusted sequences), so their results are what the final code would give. The run settings logged for them still show `max_rounds` rather than `max_hmms`.

## Recommendations

1. **Choose seeds by protein, not by genome.** Either select the target protein's ORFs (e.g. ORFs hit by the family HMMs), or cluster all ORFs across genomes and run kitchen_sink once per protein cluster. Also drop ORFs shorter than about 50 aa.
2. **Annotate the HMMs.** Run `hmmscan` of all 3,624 HMMs against Pfam to name the accessory domains and the large-expansion HMMs: ambi_round85, avsun_jack46/35, uncsat_jack13/17, uncvir_mcl41, obelisk_round14 and ribozy_round10.
3. **Search the 68,229 capped stragglers with DIAMOND**, as planned.
4. **Speed up and cap the accessory stage.** Either cap accessory HMMs (e.g. 100 per family), or split the accessory hmmsearch into parallel chunks. The second option could cut obelisk from 7.5 h to about 2 h.
5. **Redo mito with the mitochondrial genetic code** (code 4).
6. **Drop redundant inputs.** For obelisk and ambi, give the same model either as an MSA or as an HMM, not both.

## Files

- Outputs: `assiniboine/FAMILY_output/`. Each has `kitchen_sink.tsv`, `kitchen_sink.faa`, `summary_report.txt`, `hmm_stats.tsv`, `stragglers.faa` and `hmms/` (`library.hmm` and `accessory.hmm`).
- Summary tables: `assiniboine/collected.tsv` and `assiniboine/collected.top.tsv` (top HMMs per family).
- Scripts:
  - `bash/assiniboine.bash` runs the families (`RESUME=1` resumes a run).
  - `bash/assiniboine_collect.bash` builds the summary tables.
  - `bash/diamond_prefilter_check.bash` is the DIAMOND sensitivity check.
  - `bash/assiniboine_rbz.bash` runs the ribozyme and ambisense analysis (output in `assiniboine/rbz/`).
  - `bash/assiniboine_novelty.bash` (protein part), `bash/assiniboine_novelty_diamond_all.bash`, `bash/assiniboine_novelty_hist.bash` and `bash/assiniboine_novel_table.bash` run the novelty check (output in `assiniboine/novelty/`). The circuclust step in `assiniboine_novelty.bash` was stopped as too slow and is not used.
