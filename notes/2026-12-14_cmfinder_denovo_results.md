# CMfinder de novo ribozyme discovery: first full results (2026-12-14)

Plan: `doc/cmfinder_plan.md`, implementation and deviations: `claude_plans/cmfinder_denovo.md`.
Scripts: `bash/cmfinder_denovo_{1_blast,1_groups,2_cmfinder,3_reach,4_5_rank_analysis}.bash`.
Outputs: `cmfinder_denovo/` (analysis in `cmfinder_denovo/analysis/`).

## Pipeline as run
- 45,124 nr97 elements; blastn local all-vs-all vs doubled corpus; 305,726 region nodes;
  165,246 star groups; locus-redundancy cap K=3 -> 19,141 groups (5-40 members, median pairwise
  identity 75%).
- CMfinder 0.4.1.9 on every group (mean 68 s); 130,681 motifs -> 29,017 locus-collapsed
  representatives; 191 more from 1,000 dinucleotide-shuffled groups.
- Each representative: cmbuild, `cmcalibrate -L 0.01` (filters only), cmsearch of real corpus and of
  a dinucleotide-shuffled corpus with identical settings. Reach = distinct elements hit above the
  motif's own shuffled max score.
- CM-free score = mean percentile rank of per-column CMfinder score, RNAalifold pairs/column,
  covariance term, log breadth, compactness. Variants add both-strand fraction or rod-mirror fraction.

## Q1. Recovery of known ribozymes (CM loci, inclusion threshold), top 1,000 motifs by score
Instances of these motifs cover 9.9% of corpus columns. Chance = same loci at random offsets.

| family | discarded by old pipeline | chance | clustered | chance |
|---|---|---|---|---|
| hairpin-meta | 81.2% of 1,345 | 11.6% | 90.7% of 86 | 24.7% |
| twister-P1 | 86.1% of 1,342 | 15.5% | 100% of 41 | 31.7% |
| dvr_rdva2 | 86.4% of 472 | 11.7% | 6.2% of 16 | 0% |
| DVR4 | 44.4% of 54 | 5.6% | 50.8% of 378 | 1.6% |
| new_vs5 | 0.3% of 1,049 | 0.2% | 1.3% of 154 | 0.4% |
| hammerhead hhr_all | 99.7% of 13,959 | 27.2% | 99.5% of 4,360 | 31.8% |
| newhhr2_b | 0% of 150 | 1.6% | - | - |

The 79.5% ceiling of the old pipeline is gone for every family except new_vs5 and newhhr2_b.
new_vs5 reaches 61% only with all 29k motifs, whose instances cover 61.8% of the corpus, so that
figure is coverage inflation.

## Labels, and what survived a chance baseline
Labels: known (>= 90% of instances on a CM locus, same strand), antisense (overlaps mostly on the
opposite strand), mixed, novel. Real motifs: known 1,522; antisense 3,224; mixed 1,923;
novel 22,348.

Chance baseline (`cmf_label_null.py`): every instance moved to a random offset on its element and
re-labelled.

| top N | known | chance known | known or mixed | chance known or mixed |
|---|---|---|---|---|
| 10 | 70.0% | 0.0% | 70.0% | 70.0% |
| 100 | 61.0% | 0.0% | 64.0% | 59.0% |
| 1,000 | 33.4% | 0.0% | 42.9% | 48.3% |
| all 29,017 | 5.2% | 0.0% | 11.9% | 28.8% |

- **"known" is real signal**: base rate 5.2%, lift 13.5x at top 10, 11.7x at top 100, 6.4x at top 1,000.
- **"mixed" as defined in the plan is not distinguishable from chance.** A motif with hundreds of
  instances in ribozyme-rich elements gets an incidental sense overlap. So known-or-mixed precision
  is not evidence, and mixed motifs are not yet usable as diverged-variant candidates. They need a
  per-motif enrichment test against their own random-offset expectation.
- **Antisense**: region groups take members in both orientations and a ribozyme's reverse complement
  also folds, so CMfinder returns antisense copies of known ribozymes. Before this label they were
  the top of the "novel" list: 72% of top-200 novel instances overlapped a CM locus on the other
  strand. Locus-level precision (known, mixed or antisense) is 100% of the top 100 against a 23%
  base rate.

## Q2. Novel candidates: none convincing yet
With antisense excluded, the top novel motifs are single stem-loops, 30-58 nt (h1 motifs).
78% of their instances are in obelisks and 15% in mitoviruses, and 85% are on elements with no CM
hit. Ambisense fraction is about 0. They look like conserved structural hairpins, not ribozymes.

## Rod-mirror ambisense is confounded by the rod itself
In a well-paired rod the minus-strand reading of the opposite arm approximately equals the plus
sequence, so any motif within a paired rod region gets a minus-strand hit at the mirror position.
Ranking novel motifs with the mirror feature again surfaces single hairpins, mostly in obelisks (70%)
and mitoviruses (23%). The plan expects ambisense pairing to be hard for a structured background to
imitate; for rods, it is not. A usable version must require the two copies to differ (for example,
a + vs - instance identity well below what rod pairing predicts) or must exclude hairpin-only motifs.

## Score distributions (fig1)
Median score: known 0.64, mixed 0.57, novel 0.48, shuffled-group null 0.43. The shuffled-group
null is weak by construction (shuffling removes shared homology; breadth median 1).

## Open
1. Replace "mixed" with a per-motif enrichment test: sense-overlap fraction vs its random-offset
   expectation.
2. Novel ranking: exclude single-hairpin motifs, or require multi-helix consensus; a rod-aware
   ambisense test.
3. new_vs5 and newhhr2_b are not recovered; check their group membership and motif spans.
4. Batch b01192 had to be rerun split per model; one model (g114289.h1_2.h2_2.h2_4) took 48 min of
   cmsearch vs 5-12 s typical (weak filter). Timing of other batches not yet audited.
