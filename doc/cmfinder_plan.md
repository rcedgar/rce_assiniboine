# CMfinder plan: de novo structural motif discovery for ribozymes

Written 2026-12-13. Part A is for Robert, the file list. Parts B onward are
written for a Claude session on another server with none of this project's
context, so they restate what is needed from scratch.

---

# Part A. Files to copy to the server

| file | size | why |
|---|---|---|
| `vle_denovo/dez.nr97.fa` | 38 M | **The input.** 45,124 circular elements, dereplicated at 97%. Median 639 nt, 10th pct 200, 90th pct 1340, max 9986, 36.8 Mb total. |
| `data/small-2026-11-06.cm` | 832 K | **Answer key. Scoring only.** 15 ribozyme covariance models. |
| `vle_positive_set/rbz.tbl` | 16 M | **Answer key.** Precomputed `cmsearch` hits of those CMs. Saves recomputing; coordinates are on *doubled* sequences, so map them mod L. |
| `vle_positive_set/cmpos_labels.txt` | 864 K | Convenience list of CM-positive sequence names. |
| `doc/cmfinder_plan.md` | this file | The plan. |
| `doc/rbz_background_design_issues.md` | ~770 lines | **Read this.** What has already been tried and failed, and the four measurement traps that produced inflated results here. |

Optional, only if pre-dereplication data is wanted: `vle_positive_set/all_genomes.fa`
(45 M, 50,370 sequences).

Do **not** copy `vle_window_grid/`. It is the old per-window pipeline, 2.6 GB,
and this plan deliberately does not use it.

Total to copy: about 55 MB.

---

# Part B. The goal, and what has already failed

## Goal

Find ribozymes **de novo** in circular RNA elements: with no annotation and no
ribozyme CM used for selection. Known CMs are the answer key, used only to score
at the very end. The target was stated as roughly 90% sensitivity at 25%
precision, on the understanding that candidates get independent verification, so
false positives are cheap and misses are not.

These elements are viroid-like: small circular RNAs, mostly rod-shaped, that
replicate by rolling circle. Many carry a self-cleaving ribozyme, and such
ribozymes usually occur as an **ambisense pair**, one on each strand, at
positions p and about C - p on the rod.

## What failed, so it is not repeated

A per-window scoring pipeline was built and has now been retired. It tiled each
family's alignment into windows and scored each window on two features:
`structure`, how many consensus base pairs RNAalifold finds in the window's own
alignment, and `recurrence`, how far the window's profile reaches into other
clusters. Four results matter here:

1. **`recurrence` was an artifact of the search database.** Positives and
   negatives had been scored against *different* databases, one where every
   family carried a ribozyme and one where almost none did. Family-level AUC fell
   from 0.78 to 0.54, barely above chance, once they shared one database.
2. **The entire high-precision tail came from `recurrence`.** With intrinsic
   features only, top-50 precision against a 23.1% base rate was 32.0% for
   `structure` and 48.0% for structure plus a de-confounded MFE Z-score, against
   100.0% for the inflated `recurrence`. Nothing intrinsic reaches 70% precision
   at any depth.
3. **Covariation does not work on these alignments,** and neither does its
   mirror image. At 60% clustering identity there are too few substitutions for
   RNAalifold's covariance term, which scored worse than its null. The reverse
   idea, that a catalytic core should show invariance that base pairing does not
   explain, was also tested and is at chance, AUC 0.457.
4. **The pipeline discarded 79.5% of the known ribozymes before scoring
   anything.** This is the big one, and it is why this plan exists.

## Why the old pipeline could not have worked

It clustered **whole circles** at 60% identity, requiring 8 members, and then
tiled only the survivors. Of 13,713 CM-positive sequences in the dereplicated
pool, 2,806 reached a cluster and **10,907, or 79.5%, did not**. Those are
distinct elements, not duplicates. They fail only because they cannot find eight
relatives at 60% identity *across the whole circle* - a condition a 65 nt
ribozyme does not impose. Clustering runs before any ribozyme search, so a
dropped sequence never gets a window and can never be found. Total recall was
capped near 20% no matter how good the score was.

It also explains the observed hammerhead dominance mechanically: hammerhead
elements are simply the ones that arrive with eight diverged relatives.

## Why CMfinder, and the one thing to get right

CMfinder finds conserved RNA secondary-structure motifs in **unaligned**
sequences. It is the engine behind the comparative-genomics pipelines that
discovered twister, pistol and hatchet, so it is the method that has actually
solved this problem before. It needs no pre-existing alignment, so it is not
blocked by whole-element clustering.

But it will only work on the right input groups, and this is the crux:

- Our existing clusters are about 76% identical. Too similar: the dominant shared
  structure is the **rod**, so CMfinder would find the rod, not the ribozyme.
  This is the same failure mode as `structure`.
- The corpus as a whole shares no single motif, so it cannot be run on everything
  at once.

CMfinder wants groups that are **diverse but share a short region**. So the
grouping must be done at the level of a *region*, not a whole element. That is
Stage 1 below, it is the part that unblocks the 79.5%, and it is more important
than CMfinder's own parameters.

---

# Part C. Pipeline

## Stage 1. Region-level grouping, no CM involved

Goal: groups of 5 to 40 short sequences, drawn from elements that are otherwise
unrelated, that share one local region.

1. **Local all-vs-all.** `blastn` the 45,124 sequences against a *doubled*
   version of themselves, so a region spanning the circular origin is found.
   Start with `-task blastn -word_size 11 -evalue 1e-3 -dust no
   -soft_masking false -outfmt 6 -max_target_seqs 5000 -num_threads N`.
   `-word_size 7` is the fallback if recovery in Stage 5 is poor; it is far
   slower, so measure before committing. Map subject coordinates mod L.
2. **Keep HSPs that could be a ribozyme**: aligned length 40 to 300 nt, identity
   at or above about 55%. Drop self-hits.
3. **Merge overlapping HSP intervals** on the same sequence into region nodes.
4. **Group by star, not by connected component.** For each region node, its
   direct hits form one candidate group. Connected components chain transitively
   and produce a few giant useless groups; star grouping does not. Then
   deduplicate groups by Jaccard overlap of their member sets, say above 0.8.
5. **Cap and diversify.** Require at least 5 members from at least 5 distinct
   source elements. Cap at 40 members, chosen farthest-first for diversity, not
   by taking the first 40. `py/msa_diverse_clusters.py` has a `pick_members`
   implementing farthest-first if it was copied.
6. **Extract each member region with about 50 nt of flank** on each side, so
   inputs land near 150 to 400 nt.

**Sanity check before going on:** count how many of the 10,907 CM-positive
elements that failed whole-element clustering now appear in at least one group.
If that number is not large, Stage 1 has not solved the problem it exists to
solve, and the parameters need revisiting before any CMfinder time is spent.

## Stage 2. CMfinder

Run CMfinder once per group. **Confirm flags with `cmfinder.pl -h` rather than
trusting any written here**, but the intent is: allow several motifs per group,
and constrain motif span to roughly 30 to 120 nt, which brackets the known
ribozymes.

**Cost control is the main risk, and it is entirely about input shape.** Cost
grows steeply with both sequence length and count. The caps in Stage 1, 40
sequences and a few hundred nt, are what keep a run to seconds or a few minutes.
Without them a run on full-length circles will take hours and find the rod. Time
50 groups first, extrapolate, and only then launch the full set. As a rough
guide, 10,000 groups at 1 minute each is about 167 CPU-hours, so around 3 hours
wall clock on 56 cores; at 10 minutes each it is 30 hours.

## Stage 3. Build models and measure reach, with an empirical null

For each motif: `cmbuild`, then `cmsearch` against the whole 45,124-sequence
corpus, doubled.

**Skip `cmcalibrate`.** It costs hours per model and there will be thousands.
Instead set thresholds empirically: run the same `cmsearch` against a
**dinucleotide-shuffled** copy of the corpus and use the shuffled score
distribution as the null. This is cheaper than calibration, it is more honest,
and it matches what the rest of this project does.

Positives and negatives must be searched against **one shared database**. Scoring
two classes against two differently-composed databases is exactly the error that
produced the retired 0.78 result.

## Stage 4. Rank motifs, still with no CM

De novo criteria only:

- CMfinder's own motif score, per column rather than per motif, so long motifs
  are not favoured automatically.
- Structural conservation: RNAalifold on the motif alignment, both the consensus
  pair count and the covariance term.
- **Breadth**: number of *distinct source elements* hit above the shuffled-null
  threshold. A motif recurring across many otherwise-unrelated circles is the
  core signal this whole plan is built on.
- **Ambisense pairing**: fraction of source elements where the motif occurs
  twice, at p and about C - p. This is the one architectural fact a structured
  background cannot easily imitate. Treat it as a ranking feature, and report
  results with and without it, because it is biased toward the hammerhead
  architecture and will understate anything with a different layout.
- Compactness: span in the 30 to 120 nt range.

---

# Part D. Analysis, the three questions

Only now is the answer key opened.

**Labelling rule, applied throughout.** For any motif, classify by overlap of
its instances with CM hits: **known** if essentially all instances overlap a CM
hit; **novel** if none does; **mixed** if some do and some do not. Mixed motifs
are not negatives and not failures - they are the most interesting class, because
a CM-negative instance sitting at a locus where its neighbours are CM-positive is
a candidate diverged variant that the CM misses. Never let a mixed motif count as
a false positive.

## Question 1. How well are known ribozymes recovered?

- Per CM family, the fraction of its known loci covered by at least one motif.
  **Report every family separately and never pool.** Hammerhead is the large
  majority and will dominate any pooled number; the non-hammerhead families,
  hairpin-meta, twister-P1, new_vs5, dvr_rdva2, DVR4, are the point of the
  exercise.
- Recovery among the 10,907 elements the old pipeline discarded, reported
  separately. This is the direct test of whether the new grouping fixed the
  ceiling.
- A recovered locus should be counted only if a motif covers a real share of it,
  say half its columns. Flagging wide regions recovers everything and means
  nothing.

## Question 2. What are the best novel candidates?

Rank the **novel** motifs by the Stage 4 score and report the top ~50 with:
breadth, ambisense fraction, consensus structure, span, mean identity, the
shuffled-null score for comparison, and example source elements. Include the
**mixed** motifs as a second table; their CM-negative instances are the
diverged-variant candidates.

The honest framing to apply: a novel motif is only interesting if it ranks like
the known ribozymes do and unlike the shuffled null. Say so with the
distributions in Question 3 rather than asserting it.

## Question 3. Plots and tables

1. **The key plot: score distributions of three classes** - motifs overlapping a
   known ribozyme, novel motifs, and motifs from the shuffled-null run - on the
   de novo score. If novel motifs sit with the knowns, there is something there.
   If they sit with the shuffled null, there is not. This single figure is the
   result.
2. **Tail precision.** Among the top N motifs by de novo score, the fraction
   overlapping a known ribozyme, N on a log axis, with the base rate drawn as a
   reference line. **Report lift against the base rate and state the base rate.**
   AUC hides tail behaviour and has misled this project three separate times; a
   headline AUC without a tail curve is not an acceptable deliverable.
3. **Per-family recovery**, a bar chart and a table, hammerhead separated from
   the rest, and old-pipeline-discarded elements separated from the rest.
4. **Motif span and breadth distributions**, known versus novel, as a sanity
   check that novel motifs are ribozyme-shaped rather than long low-complexity
   junk.

---

# Part E. Traps, every one of which has already caught this project

- **Never select on the answer key.** If a motif is chosen or tuned because a CM
  hit it, "the pipeline found a ribozyme" is circular. Select on CM-free
  criteria, then open the key once.
- **A good first number is unverified until a null has been run.** Several
  headline results here were later withdrawn: a 91.4% sensitivity that a
  permutation null matched at 90.8%, and the 0.78 AUC above. Build the shuffled
  run in Stage 3 and quote everything against it.
- **State the base rate with every precision figure.** The benchmarks in this
  project sit at 5% to 23% base rates because they start from curated sets dense
  in ribozymes. A real scan is orders of magnitude lower and precision falls
  roughly as base rate times lift. At a 23% base rate, flagging everything
  already scores the stated 25% precision target.
- **Report per family, never pooled.** Hammerhead dominance makes any pooled
  number look good while the families of interest fail.
- **Watch for coverage inflation.** If predictions cover most of the sequence,
  high sensitivity is guaranteed and meaningless. Report what fraction of all
  columns the predictions occupy.
- **Check group composition before blaming the method.** If a CMfinder group is
  90% identical, it will return the rod. Report per-group mean identity
  alongside its motifs.
