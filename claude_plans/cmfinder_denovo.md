# Implementation plan: CMfinder de novo ribozyme discovery

## Context
`rce_assiniboine/doc/cmfinder_plan.md` replaces the retired per-window pipeline, which
dropped 79.5% of known ribozymes because it clustered whole circles at 60% identity.
The new approach groups sequences by **shared local regions** (blastn HSPs), runs CMfinder
per group, and measures each motif's reach against a dinucleotide-shuffled null. It
ranks motifs with CM-free features only. The answer key (CM hits) is opened only at the end.

Once plan mode ends, copy this plan to `rce_assiniboine/claude_plans/cmfinder_denovo.md`,
as CLAUDE.md requires.

## Environment (verified)
- Input: `vle_denovo/dez.nr97.fa`, 45,124 seqs (present).
- 480 cores, 754 GB RAM.
- `cmfinder04.pl`, `cmfinder04`, `RNAalifold` 2.7.2: `~/.conda/envs/std/bin/`. Note that old scripts use `~/miniconda3/envs/std`, which is wrong here.
- `cmsearch` 1.1.5: `bin/`.
- `blastn`/`makeblastdb`: `~/blast/ncbi-blast-2.17.0+/bin`.
- `esl-shuffle`/`esl-sfetch`: `/watson/rnalab/js/programs/bin/`.
- **Robert to provide:**
  - `vle_positive_set/rbz.tbl`. It was run on doubled `all_genomes.fa`. Subset it to nr97 labels and map coordinates mod L.
  - `vle_denovo/min_id60/` (old cluster membership), which defines the 10,907 discarded set.
  - An Infernal install path for `cmbuild`. Set it as `INFERNAL_BIN` in the scripts.

## Layout
Output dir `cmfinder_denovo/`. Scripts in `bash/`, written to run from `bash/` with `../` paths, `chmod +x`.
Each script is idempotent (skips a step if its output exists) and writes directly to the final files.
Python uses `~/.conda/envs/std/bin/python`. Reuse `py/fasta.py` (`ReadSeqsOnSeq`, `WriteSeq`) and
`py/circ_double_fasta.py` (doubling plus `lengths.tsv`).

## Stage 1: region groups (`bash/cmfinder_denovo_1_groups.bash`)
1. Double the corpus with `circ_double_fasta.py`, which gives `nr97.doubled.fa` and `lengths.tsv`. Then `makeblastdb`.
2. blastn: single-copy queries split into ~480 chunks, run in parallel against the doubled db, with flags exactly as in the doc (word_size 11). Concatenate to `blast.b6`.
3. `py/cmf_regions.py`:
   - Map subject coordinates mod L and collapse the duplicate hits the doubling creates.
   - Keep HSPs with alignment length 40–300 and pident ≥ 55. Drop all same-element hits.
   - Merge overlapping intervals into region nodes per sequence.
   - Make **star groups**: a node plus its direct hit regions. Record the strand of each member relative to the center, so members can be extracted in a consistent orientation.
   - Deduplicate groups at Jaccard > 0.8.
   - Require ≥ 5 members from ≥ 5 distinct elements.
   - Cap at 40 members by farthest-first, porting the `pick_members` logic from `py/msa_diverse_clusters.py:108`. The distance matrix is HSP pident between members, with a missing pair counting as most distant.
   - Write `groups.tsv` (group, member, element, start, end, strand) and per-group mean identity.
4. `py/cmf_extract.py`: extract each member with a 50 nt flank, wrapping around the circle and reverse-complementing for minus-strand members. Output `groups/gNNNNN.fa`.
5. **Gate, `py/cmf_stage1_check.py`:** count the 10,907 discarded CM-positive elements that appear in ≥ 1 group. The set is defined as cmpos labels ∩ nr97 minus min_id60 members. Also report the group count, the distributions of size, length and mean identity, and the fraction of corpus bases covered. **Stop and report before Stage 2.** If recovery is poor, try `-word_size 7` on a subset first and time it.

## Stage 2: CMfinder (`bash/cmfinder_denovo_2_cmfinder.bash`)
- Run one `cmfinder04.pl` per group in its own work dir, with `-m 30 -M 120`, `-s1`/`-s2` allowing several motifs, `-combine`, `-motifList`, and `-saveTimer`. Use `-skipClustalw` if clustalw is absent. The flags were checked with `-h`: `-c -m -M -f -s1 -s2 -combine -motifList -saveTimer` all exist.
- **Pilot:** time 50 random groups, extrapolate to the full set, and **report before the full launch**. Run with `xargs -P` across cores and a per-group timeout.
- **Matched null:** dinucleotide-shuffle each member sequence (`esl-shuffle -d`) of a random sample of about 1,000 groups, then run CMfinder with the same flags. The resulting motifs are the "shuffled-null motif" class for Q3.

## Stage 3: build models, measure reach (`bash/cmfinder_denovo_3_reach.bash`)
- Make the shuffled corpus: run `esl-shuffle -d` on the single-copy corpus, then double it. This keeps it circular and gives one shared database composition.
- For each motif: `$INFERNAL_BIN/cmbuild`, with no cmcalibrate. Then run `cmsearch -T <low> --tblout` against the doubled real corpus and against the doubled shuffled corpus. Batch many CMs per job.
  - **Pilot check:** uncalibrated `cmsearch` with `-T` works, as cmfinder04 itself relies on this. Confirm it on 1 CM before batching.
- Per motif null threshold: the maximum shuffled bit score, or its 99.9th percentile. Count real hits above it, mapped mod L and deduplicated.

## Stage 4: CM-free ranking (`py/cmf_rank.py`)
Write a feature table per motif:
- CMfinder score per column.
- RNAalifold on the motif `.sto`: pair count and covariance term.
- **Breadth**: distinct elements above the null.
- **Ambisense fraction**: elements with hits on both strands at p and about C − p. Adapt the existing logic in `py/dv_find_ambisense_rbzs.py` / `py/cmscan_fev_find_pairs.py` and define the geometry from first principles, not from CM hits.
- Span, and group mean identity.

Score = mean of rank-normalised features, computed two ways: with and without ambisense. **No weights tuned on the key.**

## Stage 5: analysis (`py/cmf_analysis.py`, `bash/cmfinder_denovo_5_analysis.bash`)
- Parse `rbz.tbl`, mapping mod L and keeping E ≤ 1e-3 as in `cm_summary.log`.
- Label each motif known, novel or mixed by instance overlap. **Mixed motifs are never counted as false positives.**
- **Q1:** per-family recovery, never pooled, counting a locus only when ≥ 50% of its columns are covered. Report the discarded-10,907 subset separately. Report the fraction of all corpus columns the predictions cover.
- **Q2:** top 50 novel motifs, and a separate mixed table, with breadth, ambisense, consensus structure, span, mean identity, null score and example elements.
- **Q3 plots** (load the dataviz skill first):
  1. Score distributions for the known, novel and shuffled-null classes.
  2. Tail precision vs N on a log axis, with the base-rate line, lift, and the base rate stated.
  3. Per-family recovery bars, hammerhead separate and discarded separate.
  4. Span and breadth, known vs novel.
- Results go in `cmfinder_denovo/` plus a dated note in `notes/`.

## Verification
- Unit sanity: small hand-made FASTA tests for mod-L mapping, wrap-around extraction and reverse-complement in `cmf_regions.py`/`cmf_extract.py`.
- The Stage 1 gate and the Stage 2 timing pilot are explicit stop-and-report points.
- Positive control: the known families should rank above the shuffled-null motifs, and the shuffled corpus should yield near-zero breadth.
- Every precision figure is reported with its base rate, and every result per family.

## Deviations and decisions during implementation (2026-12-13)
- **CM-positive definition**: inclusion-threshold (`!`) hits in `rbz.tbl` reproduce the doc
  exactly (13,713 positives; 2,806 clustered; 10,907 discarded). Old clusters:
  `vle_positive_set/min_id60/dez.members.tsv`.
- **Blast filter**: HSPs > 300 nt are kept (only for member-member identity); the 40..300 window
  applies to region/group formation. 14.5M filtered HSPs, 7.8M after mod-L dedup, 24 s on 200 cores.
- **Stage 1**: 305,726 region nodes -> 165,246 groups after Jaccard 0.8. Gate: 88.6% of discarded
  elements in a group; locus coverage 46-61% for non-hammerhead families vs 13-27% chance.
- **Locus-redundancy cap (K=3)**, `cmf_reduce_groups.py`: 19,141 groups. Full set would cost ~23 h
  and ~1.75M motifs. Discarded-locus coverage 53-54% (hairpin-meta, twister-P1, dvr_rdva2) vs 60-61%
  unreduced.
- **CMfinder flags**: `-m/-M` are in `-h` but not implemented in 0.4.1.9; span set via
  `-minspan1/2 -maxspan1/2`. Stage 2: 19,141 runs, all rc 0, mean 68 s, 9.8 motifs/group.
- **Shuffled-group null**: 1,000 groups (+50 pilot), 0.22 motifs/group (13% of groups give any).
  Weak null by construction (shuffling destroys shared homology); the corpus-level shuffled
  thresholds are the null to quote.
- **Motif collapse** (`cmf_collapse.py`): 130,681 motifs -> 29,017 representatives (+191 null).
- **cmcalibrate**: uncalibrated CMs cannot run in cmsearch; `cmcalibrate -L 0.01` (~6 s) only enables
  the filter pipeline. Thresholds = per-motif max score in the shuffled corpus. Both dbs searched with
  `-Z 100 -T 10`. Real db = single copy + 500 nt junction pieces (56 vs 74 Mb). Real hits stored only
  if >= 0.75 x the motif's shuffled max.
- **Ambisense**: `ambi_frac` (both strands, as `dv_find_ambisense_rbzs.py`) and `ambi_mirror`
  (rotation-invariant: + hit pairs into the - hit in the element's circular MFE fold, >= 25% of
  positions, 20 nt pad). A single global rod constant K drifts with asymmetric loops, so it was
  rejected. Scores are reported as base, +ambi_frac, and +ambi_mirror.
- Core limit: 200 cores on this server.
- **Stage 3 robustness**: `run_batch || echo FAIL` disables `set -e` inside the function, so a failed
  calibration or killed cmsearch still reached `touch done` (batch b01192: 4 of 10 models unsearched).
  Now explicit `|| return 1` checks, tblout must end in `# [ok]`, and calibration retries
  -L 0.01/0.05/0.2. All other batches verified complete. b01192 rerun split per model (counts
  reproduced exactly); one model took 48 min (weak filter).
- **Labels**: added `antisense` (CM overlaps mostly on the opposite strand), which was previously
  the top of "novel". The chance baseline (`cmf_label_null.py`, instances at random offsets) shows
  "known" is real signal (chance 0%), but "mixed" as defined is at chance level; it needs a per-motif
  enrichment test before use.
- **Rod-mirror ambisense** is confounded by rod pairing (the opposite arm's minus-strand reading
  equals the plus sequence). Results in `notes/2026-12-14_cmfinder_denovo_results.md`.
