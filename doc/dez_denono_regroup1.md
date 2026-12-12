# dez_denovo regroup 1

Written 2026-12-11, summarising one working session. The goal of the thread is to
find ribozymes de novo in the dez circles, i.e. with no annotation and no
ribozyme CM, and to know whether any signal we use for that is real. Known
ribozyme CMs are used only as the right answer to score against.

Everything below the summary is working notes, kept for the detail. Read the
summary; consult the rest when a number needs checking.

---

# Summary

## Bottom line

**Round 1 is validated as a detector. Its novel candidates are weak. 2026-12-11 evening.**

An earlier version of this summary claimed 91.4% sensitivity at 29.7% false
positives. Withdrawn: a permutation null that keeps the geometry and scrambles
only which windows are picked reached 90.8% at the same operating point
(p = 0.33). At 25% of windows flagged, the merged predictions covered 77% of all
columns, so everything was hit whatever the ranking said. **Raw sensitivity on
this dataset is not evidence**; every number below is an excess over a
geometry-matched null, and a locus counts as found only when half its columns are
covered.

The design, `bash/dez_rbz_candidates.bash`: rank each cluster's windows by the
mean of two ranks, take the top 4 per cluster, merge.

| | result | excess over null | p |
|---|---|---|---|
| loci recovered, all 280 | **65.4%** | **+0.267** | 0.003 |
| hammerhead, 255 | 65.6% | +0.263 | - |
| **rare families, 25** | **64.0%** | **+0.279** | **0.003** |
| false positives | **12.6%** | null 52% | - |

**206 predictions, median width 91 columns** against a ~65-column ribozyme, in
all 129 clusters. 87.4% of predictions hit a known locus. Of the 26 that do not,
**5 are sub-threshold hits to a known CM**, one at E = 1e-06, so the ground truth
is incomplete and true precision is 89.8%.

Lower sensitivity than the 90% target, far better than the 75% false-positive
allowance, and this time real.

### But the 21 novel candidates are probably mostly artifacts

**All 21 sit at end_dist < 0.6, near a rod end**, where known ribozymes are
depleted (6.5% of rod-end windows are on target against 44.1% at the equator) and
where self-pairing inflates the very consensus-pair count that selected them.
Only one candidate has two independent lines of evidence: **c100 cols 35-84,
end_dist 0.59, hitting 10 other clusters**. Start there, expect little from the
rest, and see `dez_window_grid/candidates.txt`.

So the honest position is: **the pipeline detects ribozyme-like loci well, and has
not yet produced a convincing novel one.** Those are separate claims and only the
first is established.

### The tradeoff behind that

Residualising on end_dist as well as self-paired fraction is what lifts
rare-family excess from +0.185 to +0.279 (p 0.030 to 0.003), because the rare
new_vs5 clusters are the ones whose circles are **not** rod-partnered and sit at a
median end_dist of 0.574 against hammerhead's 0.956. Removing the positional
penalty finds them. But it also stops penalising rod-end windows in general, which
is why every unexplained prediction is now a rod-end region.

**Filtering on end_dist instead of residualising destroys the signal**: a
cutoff at 0.5 drops rare excess to +0.025 (p = 0.48) and at 0.7 to -0.015. The
rare loci are on the wrong side of any cutoff. Remove the bias, keep the windows.

If the goal shifts from recovering known rare families to proposing novel ones,
drop end_dist from the residualisation: rare excess falls to +0.185 but candidates
are no longer confined to rod ends.

## The two signals, and the one that was missing

| statistic | finds rare families? | precision |
|---|---|---|
| `n_pairs`, RNAalifold consensus pairs | **yes, +0.206 excess, p = 0.027** | moderate |
| `outlier`, cross-cluster ratio | no, +0.033, p = 0.45 | **excellent, 1.7% FP** |
| MFE Z-score, de-confounded | no, +0.02 | poor |
| RNAalifold covariance | **no, worse than null** | poor |

The new ingredient is **`n_pairs`: how many consensus base pairs RNAalifold finds
in the window's own alignment**, i.e. do the cluster's sequences agree on a
structure at all. It is the first statistic that beats chance on rare families,
and it needs no relatives outside the cluster, which is exactly what a family
confined to one or two clusters requires. On-target windows average 15.6
consensus pairs against 6.2.

**Covariation does not work**, which was the obvious thing to try: at 60% identity
there are too few substitutions, and RNAalifold's covariance term scores *worse*
than the null. Agreement on a structure is informative; compensating
substitutions supporting it are not detectable here.

**Selection must be per cluster, not by a global threshold.** A global threshold
concentrates picks in whichever clusters score well and loses coverage elsewhere.
Per-cluster selection is what rescues cross-cluster's rare-family coverage, from
0.00 to 0.44.

## The trap to keep checking for

Every statistic can be pushed past 90% sensitivity by flagging more windows, and
every time, the null catches up. Unioning three statistics at k=6 gives 92.5%
sensitivity and rare-family coverage of 0.720 that is **worse than its own null**
of 0.778. The tight designs are the real ones. Two metrics earlier in this
session had the same fault, so the rule is: **a good first number is unverified
until a null has been run** (`py/rbz_null_test.py`, `py/rbz_null_sweep.py`).

## How it works, in three steps

1. **Cluster** (`bash/dez_denovo.bash`). 52,757 dez circles to 10,944
   non-redundant, global all-vs-all at 60% identity, diverse clustering:
   **129 clusters, 2,000 members**.
2. **Window grid** (`bash/dez_window_grid.bash`). Every cluster alignment is
   tiled with **17,784 windows** at five widths, no pairing filter.
3. **Fold each window's alignment** with RNAalifold
   (`py/rbz_window_alifold.py`) for the consensus base-pair count, and take the
   cross-cluster ratio from the nhmmer search
   (`bash/dez_window_grid.bash`).
4. **Rank and select** (`py/rbz_round1_predict.py`). Residualise both statistics
   on the rod-end confound within each window width, average their ranks, take
   the top 4 windows **per cluster**, merge.
5. **Validate** (`py/rbz_null_sweep.py`). Never report a number without the
   permutation null beside it.

## Combining the two scores, and why there is no threshold

Step 4 above is the part that was missing from this document. In full, from
`py/rbz_round1_predict.py`:

**1. Put the two statistics on one scale.** They are not comparable as they
stand: `n_pairs` is a count that grows with window width, `outlier` is a ratio.
Each is negated first, so that "better" means lower (more consensus pairs is
better, a higher cross-cluster ratio is better). Then, **separately within each
of the five window widths**:

   - regress the statistic on `self_paired` and `end_dist` and keep the
     residual, which removes the rod-end confound described below;
   - z-standardise the residual to mean 0, sd 1.

Doing this within each width is what makes windows of different widths
comparable at all, and it is why the five widths can be pooled in one ranking.

**2. Combine them.** A plain unweighted mean of the two z-scores. Nothing is
fitted or tuned: there is no training step anywhere in this pipeline, so there
are no weights to learn and nothing that could be overfitted to the answer key.

**3. There is no threshold.** This is the part that reads as a gap, because
every other method of this kind has one. Selection is **the top k = 4 windows of
each cluster**, whatever their absolute score. The picked windows of a cluster
are then merged when they overlap or lie within 15 columns of each other, and
each merged interval is one prediction. 129 clusters give 206 predictions.

**Why per cluster rather than a global cutoff.** It was measured. A global
threshold spends its budget wherever scores happen to run high, which starves
every other cluster; per-cluster selection forces a guess everywhere. For the
cross-cluster statistic this is the difference between finding 0.00 and 0.44 of
the rare-family loci. A rare family lives in one or two clusters, so any rule
that can skip a cluster entirely can skip the whole family.

**Why k = 4.** Raising k buys recall and loses evidence, because wider merged
intervals let the permutation null catch up:

| k | predictions | recall | null | excess | FP% | rare | rare excess | p (rare) |
|---|---|---|---|---|---|---|---|---|
| 1 | 129 | 0.404 | 0.109 | +0.294 | 10.9 | 0.280 | +0.169 | 0.005 |
| 2 | 168 | 0.518 | 0.212 | **+0.306** | 13.1 | 0.400 | +0.205 | 0.005 |
| 3 | 191 | 0.604 | 0.305 | +0.298 | **12.0** | 0.640 | **+0.358** | 0.005 |
| 4 | 206 | 0.654 | 0.388 | +0.266 | 12.6 | 0.640 | +0.277 | 0.005 |
| 6 | 230 | 0.736 | 0.524 | +0.212 | 13.5 | 0.680 | +0.195 | 0.015 |
| 8 | 246 | **0.800** | 0.628 | +0.172 | 14.2 | 0.720 | +0.140 | 0.070 |

Recall rises all the way to k = 8 while excess falls from +0.306 to +0.172 and
the rare-family result slides from p = 0.005 to p = 0.070. Past k = 8 it stops
being evidence at all: three statistics unioned at k = 6 reach 0.925 recall with
rare coverage **below** its own null.

**Superseded in part: a fixed k is the wrong knob.** `doc/rbz_background_null.md`
calibrates the window score against an external ROD background and finds that
allocating per cluster with a budget set by that score, `mod_z <= -2` with the
count clamped to 1 to 8, reaches excess +0.482 against +0.430 for top 4, at
4.7% false positives. It has no fitted operating point, where any fixed k was
chosen against the same 280 loci used to score it. Per-cluster allocation
survives; the fixed budget does not. The k discussion below still describes what
the code does today, and the fixed budget keeps one advantage, rare-family
excess of +0.224 against +0.162.

**k = 3 is probably the better default and the code still says 4.** At k = 3 the
rare-family excess is its highest anywhere (+0.358 against +0.277), false
positives are lower (12.0% against 12.6%) and rare coverage is identical at
0.640; only raw recall is worse (0.604 against 0.654). The published 65.4% / 12.6%
figures are all k = 4, so changing the default means restating them.

## The one subtlety that makes it work

Raw MFE Z is worthless. A window cut from a rod folds alone, so its rod partners
are absent and it can only form local structure, **except near the rod ends**,
where a window contains both its own partners. Those rod-end windows fold far
better than their shuffles and dominate the raw score, and they are
**ribozyme-poor** (6.5% on target against 44.1% at the equator). The confound is
anti-correlated with the signal.

Removing it, by regressing Z on each window's self-paired fraction within each
window width, improves discrimination **three- to eighty-fold** and is what turns
a useless statistic into a working one. Length normalisation does not help and
makes things worse; stratify by width, do not divide.

## Superseded: an earlier reading of the two signals

Kept to mark what changed. This table said the de-confounded MFE Z-score reached
96% of rare families and closed the gap. It does not: measured against the
permutation null it scores **below chance** on rare loci. The cross-cluster
column was right about the blindness but understated the precision, which is
1.7% false positives at per-cluster k=4. See the summary above for the corrected
figures and `n_pairs` for the statistic that actually reaches rare families.

The equator heuristic locates rod ends cheaply and accurately, but as a selection
rule it carries the same bias as cross-cluster abundance and goes *worse than
null* beyond k=4, so it is for interpretation, never a gate.

## Settled, do not revisit

- **The ribozymes are real.** 0 hits in 10,000 dinucleotide-shuffled circles
  against 92.4% of real circles having hits on both strands.
- **The architecture is ambisense.** 96 of 129 clusters have exactly two loci,
  and they sit at the rod equator because a rod-partnered pair at an end would
  collapse onto itself.
- **ORFs are a dead end here.** 94 consensus ORFs, 2 candidates, 1,741
  whole-circle artifacts. These elements are essentially non-coding.
- **Short windows do find long ribozymes**, and surviving base pairing does not
  predict which window works. But on the most diverged family only 3 of 12
  windows work, which is why the grid must be dense.
- **Round 1 must be calibration-free.** A CM grid would need 250+ hours;
  nhmmer matches CMs at 51% identity and loses 36 points at 38%.
- **Requiring both strands to fold well adds nothing** (z+ and z- are
  correlated), despite the ambisense architecture.
- **RNAalifold covariation does not work** at 60% identity: too few
  substitutions, and it scores worse than the permutation null. The consensus
  base-pair *count* from the same program does work.
- **Raw sensitivity is not evidence on this dataset.** Each cluster holds about
  two loci, so wide intervals hit them by chance; always report excess over the
  permutation null.

## Next, in order

0. **DONE this evening**: the null framework, RNAalifold consensus pairs as a
   rare-family signal, per-cluster selection, the two-covariate residualisation,
   and a validated design at 65.4% sensitivity / 12.6% FP, rare families 64.0%,
   all p = 0.003. The open problem has changed: it is no longer "can we detect
   ribozymes without annotation" but **"can we tell a novel ribozyme from rod-end
   structure"**, since all 21 candidates sit near rod ends. A structure-level
   test on the candidates, rather than another ranking statistic, is the thing to
   try next: fold the candidate region's consensus and ask whether it looks like
   a compact catalytic motif or like a continuation of the rod duplex.
1. **Every candidate statistic must be reported against the permutation null**
   (`py/rbz_null_test.py`, `py/rbz_null_sweep.py`). Raw sensitivity on this
   dataset is uninformative because each cluster holds about two loci and a wide
   interval hits them by chance. The flat ~30% FP rate that looked suspicious was
   the symptom.
2. **Find a signal for rare families.** Still the central problem. Cross-cluster
   abundance cannot reach them by construction, and the MFE Z-score does worse
   than chance on them. The untried idea is **structure conservation within a
   cluster**: the Z-score folds each sequence alone and averages, so it never asks
   whether the cluster's members fold into the *same* structure. RNAalifold's
   covariance term measures exactly that, and compensating substitutions among a
   cluster's own members are the only intrinsic evidence a one-cluster family can
   offer. See the section on it below.
3. **Exploit the cross-cluster statistic for what it is**: 0.9% FP at cut 0.03.
   That is a seed set good enough to bootstrap from, which is what it was always
   meant for.
4. **Inspect the false positives** at the tight cross-cluster cuts. At 0.9% there
   is only about one, but at cut 0.05 there are six, and "overlaps nothing the 15
   known CMs found" is also the definition of a novel ribozyme.

## Caveats on the headline

- Performance rides partly on how regular this architecture is: nearly every
  cluster has about two loci near the equator, so a dataset where ribozymes were
  sparse would score worse. That is the cost of one dataset as both train and
  test.
- Ground truth is what 15 CMs found, so it is incomplete by construction.
- Two metrics in this session flattered a method before being challenged: the
  supercluster boundary test run at the wrong threshold, and locus counting that
  scored 99.6% sensitivity at 0% FP by flagging everything. Treat a good first
  number as unverified.

---

## What was built

`bash/dez_denovo.bash` (run from `bash/`, output in `dez_denovo/min_id$min_id/`):

1. `circuclust -cluster -id 0.97` -> `dez.nr97.fa`, 52,757 -> 10,944 circles.
2. Global all-vs-all at `-id 0.6` over all of nr97, 56,484 hits, about a minute
   at 64 threads.
3. `py/msa_diverse_clusters.py --min_id 60 --min_size 8` over everything at once.
4. `py/msa_rotate_clusters.py`, then one FASTA per cluster.
5. Known ribozymes: one `cmsearch` of `data/small-2026-11-06.cm` over all cluster
   sequences **doubled**, then `py/cluster_ribozyme_gff.py`.
6. Per cluster: `reorf`, `muscle3`, `RNAfold --circ`, and a figure from
   `py/visualize_msa_and_gff.py`.

New scripts: `py/cluster_ribozyme_gff.py`, `py/rbz_pair_stats.py`,
`py/rbz_rod_partner.py`, `py/double_fasta.py`,
`py/split_by_circuclust_clusters.py`, `py/collect_msa_clusters.py`,
`py/check_supercluster_boundaries.py`, `bash/dez_rbz_shuffle_control.bash`.
Changes to `py/visualize_msa_and_gff.py`: `--orf-tsv`, `--max-orf-circle-pct`,
`--draw-on-top`, and the light gray "gaps not counted" line removed.

**The supercluster partition was removed.** An earlier version partitioned nr97
with `circuclust -cluster -id 0.6` and ran the all-vs-all inside each
supercluster. That partition decided the answer instead of the clustering: 5,078
of 10,944 circles became singletons, only 1,250 sequences reached a supercluster
of >= 8, and 47% of a cluster centre's >= 60% relatives were put in a *different*
supercluster. The global all-vs-all is cheap (about a minute, ~1 GB matrix), so
there was never a reason to partition. Result: 129 clusters, 2,000 members,
sizes 8-132, against 107 clusters and 1,250 members through the partition.
`py/split_by_circuclust_clusters.py`, `py/collect_msa_clusters.py` and
`py/check_supercluster_boundaries.py` belong to the old path and are now unused
by `dez_denovo.bash`; `check_supercluster_boundaries.py` produced the 47% number.

Tonight (2026-12-11 evening):

- `py/rbz_window_alifold.py` — RNAalifold over all 17,784 window alignments on
  both strands. The consensus base-pair count is the rare-family signal; the
  covariance term from the same run is useless here.
- `py/rbz_null_test.py`, `py/rbz_null_sweep.py` — the permutation nulls. Run
  these before believing any new statistic.
- `py/rbz_round1_predict.py` — the validated design, with the two-covariate
  residualisation.
- `py/rbz_candidates_report.py` — triaged candidate list, separating genuine
  candidates from predictions that are sub-threshold hits to a known CM.
- `bash/dez_rbz_candidates.bash` — runs the three steps end to end.

## ORFs: a dead end for this data

94 consensus ORFs over 129 clusters, 2 candidates, and 1,741 ORFs discarded for
wrapping the whole circle (in 100 of 129 clusters). These circles are short and
GC-rich enough that frames routinely read open all the way round, which produced
"100% intact on both strands" artifacts until whole-circle ORFs were excluded.
The conclusion is that these elements are mostly non-coding, so protein-based
approaches (including BLASTP to link diverged circles) have little to work with.

## Ribozymes: the signal is strong

`cmsearch` of the 15 known CMs over the cluster sequences, doubled so that a
ribozyme across the rotation origin is not lost (268 hits do cross it), with
overlapping hits on one strand resolved to the lowest E-value model:

| CM | hits | clusters |
|---|---|---|
| `hhr_all_270322` | 3,511 | 120 |
| `new_vs5` | 155 | 5 |
| `hairpin-meta` | 102 | 4 |
| `twister-P1` | 62 | 2 |

`fusarihhr1_NCBI_2_10` (7 hits) and `twister-P3` (1) win **nothing**: every one
of their hits is a weaker call on a site `hhr_all_270322` already explains. Both
look like low-information models — fusarihhr1 also produced 43 of the 58 hits in
the shuffled control.

- 1,982 of 2,000 circles (99.1%) have a ribozyme hit.
- **1,848 (92.4%) have hits on both strands**, the architecture that
  rolling-circle replication of both polarities needs.

### Control 1: dinucleotide shuffle (`bash/dez_rbz_shuffle_control.bash`)

10,000 circles shuffled preserving mono- and dinucleotide composition, through
the identical doubled cmsearch: **0 hits** at E <= 1e-3, so the both-strand rate
is 0.00% against 92.4% observed, at least a ~3,000-fold enrichment (rule of
three). The best shuffled hit of any kind is E = 0.074 at 19.1 bits; real hits
reach E = 4.5e-21 at 94.7 bits, and 98.8% of real hits survive a 5x stricter
cutoff, so the 5x larger shuffled database does not explain the gap.

**The ribozyme hits are real.** That question is closed.

### Control 2: are the two ribozymes rod partners? (`py/rbz_rod_partner.py`)

`doc/finding_ribozymes_de_novo_in_a_rod.md` found that HDV's two ribozymes are
the same piece of rod read on opposite strands, so rod complementarity and
ribozyme homology predict the same thing and no cross-arm test can be
interpreted. Asking the same of dez, using each circle's own RNAfold structure:

- 1,693 circles have a plus and a minus `hhr_all` hit.
- Median fraction of plus-hit positions pairing into the minus-hit span: **1.000**.
- **1,563 (92.3%) are rod partners** (fraction >= 0.5), 1,200 of them above 0.9.
  These are HDV-like and therefore confounded.
- **130 (7.7%) are not**, and all 130 have disjoint spans (< 10% overlap), so
  this is genuinely "two ribozymes at independent places", not "one site read
  both ways".

The 130 fall in 6 clusters: **28, 41, 55, 82, 128, 129**. These are just as
rod-like as the rest (median paired fraction 0.662 against 0.695 for the other
123), so the lack of partnering is not an absence of rod.

**These 6 clusters are the interpretable test set**: a benchmark with a known
answer where the rod confound is absent.

## The window approach: feasibility problems

The plan was to reuse `py/rod_window_cm_search.py` (windows -> RNAalifold ->
cmbuild -> cmcalibrate -> cmsearch) and `py/rod_window_mfe_zscore.py` on those 6
clusters. Two problems surfaced.

**1. Only 3 of 6 clusters produce any windows** at `--window 80 --step 20
--pairing-consensus-column-pct 60 --min-paired-pct 50`: cluster 129 gives 7,
128 gives 10, 41 gives 4; clusters 82, 55 and 28 give **0**. Cluster 82 has only
14 of 465 nt consensus paired; cluster 28 has 928 paired nt smeared over 4,645
columns so no 80 nt window reaches 50%. Consensus pairing is low across dez
generally — cluster 1, with 132 sequences, has only 128 of 842 columns paired at
60%, against DV's ~37%. This may be alignment quality at ~60% identity rather
than biology.

**2. The window grid misses the ribozymes it is supposed to find.** Of the 5
known hammerheads in the 3 usable clusters, the grid covers 3, partially:

| cluster | ribozyme | best window coverage |
|---|---|---|
| 129 | 295-398 (+) | 75% |
| 129 | 402-453 (-) | 37% |
| 128 | 664-715 (-) | **0%** |
| 41 | 270-318 (-) | **0%** |
| 41 | 689-739 (+) | 63% |

This is structural, not bad luck: window selection requires >= 50% of a window's
positions to be consensus rod-paired, and a ribozyme is a local fold competing
with the rod for the same nucleotides. **The filter is biased against the
target.** Running the grid as it stands would give a negative result about the
filter, not about the method.

## Cost measurements

- `cmcalibrate` is unavoidable: `cmsearch` refuses an uncalibrated model, and
  `--max` and `--nohmm` do not bypass it.
- 80 nt window model from a cluster MSA: ~437 s CPU to calibrate, and
  `cmsearch` against all 10,944 doubled circles takes **1.8 s**. Search is free;
  calibration is the whole cost.
- Cheap calibration `-L 0.1` costs 26 s CPU instead of 420 s, and **bit scores
  are identical** (same hits, max difference 0.0000) — calibration only converts
  bits to E-values. But its E-values are shifted by a near-constant ~1.1e6, and
  Infernal's speed comes from HMM filters whose thresholds derive from those
  parameters, so the filters discard real hits upstream: only 32% recovered.
  Loosening `-E` does not fix it. Turning filters off (`--max`) recovers
  everything at 9,826 s CPU per window, 23x worse than calibrating properly.
- So: calibrate properly. A 500-window round is ~59 h CPU, about **55 min wall
  at 64 cores**. Cost is not the constraint.
- `nhmmer` needs no calibration at all (analytic E-values): hmmbuild + search
  over all 10,944 doubled circles took **0.77 s**. It ignores structure, so it is
  a round-1 screen at best, not an arbiter.
- Calibration cost tracks model complexity and training set size, not length
  alone, and is not monotonic in CLEN. Complete, `cmcalibrate --cpu 64`:

  | alignment | CLEN | NSEQ | wall |
  |---|---|---|---|
  | `fusarihhr1_NCBI_2_10` | 51 | 198 | 19.4 s |
  | `hhr_all_270322` | 59 | 1622 | 43.4 s |
  | `DVR4` | 86 | 56 | 20.7 s |
  | `newhhr2_b` | 103 | 69 | 91.4 s |
  | `hatchet` | 151 | 153 | 89.5 s |
  | `vs4_serra_ref` | 168 | 1976 | 404.0 s |

  The long end costs about 20x the short end, roughly 25,000 s CPU for one
  168-column model, so the long windows are affordable but not free: a few
  hundred of them, not tens of thousands. Cost is still not the binding
  constraint on the cascade, whose round 2 works on ~1,000 candidates.

## Things I got wrong during the session, corrected

Recorded because they each changed a conclusion:

- Applied the user's "60%" to `circuclust -cluster` only and left
  `msa_diverse_clusters --min_id` at 80, which made the first clusters tiny.
- Tested the partition's boundaries at 80% when the partition operates at 60%,
  which made a broken partition look fine (0.8% vs the true 46.6%).
- Called `fusarihhr1_NCBI_2_10` a different CM whose evidence was independent of
  `hhr_all`. It is a hammerhead model, so they are competing models for the same
  thing.
- Used a linear overlap test that ignored origin-crossing hits, which made 2
  fusarihhr1 hits look standalone when all 7 are redundant.
- Argued that a long window's RNAalifold consensus would be dominated by the rod
  duplex. **Wrong**: the rod pairs position i with ~L-i, so a mid-rod window's
  partners lie outside the window and a window folded alone shows only unwound
  local structure. Rod duplex inside a window happens only near the rod ends.
  The real concern with a long window is weaker: the extra unwound sequence folds
  opportunistically and those spurious pairs can distort the ribozyme's stems in
  a single consensus, and add noise columns to the CM.
- Proposed window sizes clustered on the known-ribozyme length modes, which bakes
  prior knowledge into a search for novel types.
- Predicted that registration, how much base pairing survives a window's cut,
  decides whether a short model recovers a long ribozyme. Refuted on three
  families: windows retaining 0% of their pairs reach 0.94-1.00 recall and
  windows retaining 96% reach 0.55.
- Scored round 1 by counting predicted loci, which is degenerate: flagging every
  window merges to one interval per cluster and reports 99.6% sensitivity at 0%
  false positives. Replaced with column-level accounting against the 17.5% base
  rate. The first version of a metric flattered the method, for the second time
  this session after the supercluster boundary test.

## The agreed design: a two-round cascade

Settled in discussion after the sections above. The strategy is divide and
conquer: a cheap, weak, high-sensitivity round 1 that cuts the compute for a
more expensive round 2.

**The asymmetry that drives it.** A round 1 false positive costs compute; a round
1 false negative is unrecoverable, because nothing downstream can find what the
screen never emitted. So round 1 is tuned for sensitivity only, and its threshold
is set by the round 2 budget rather than by any notion of significance.

**Budget.** A dense grid over 129 clusters at ~700 nt, several window sizes at
step W/4, is roughly 22,000 windows. nhmmer at 0.77 s per model against all
10,944 doubled circles is minutes when parallelised. Round 2 at ~400 s CPU per CM
is 1-2 h wall at 64 cores for ~1,000 candidates. So round 1 can pass of order
1,000-5,000 candidates comfortably: that is the number to tune its threshold
against, not a p-value.

**Round 1, sensitivity first.** Cheap signals, combined by union rather than
intersection, since intersection trades away the sensitivity that round 1 exists
to protect:
  - cross-cluster hits of a window model (see the outlier test below),
  - the unwound MFE Z-score, structure-aware and CM-free, and the one signal
    `doc/finding_ribozymes_de_novo_in_a_rod.md` found a rod cannot fake,
  - nucleotide conservation outliers.
No reciprocity test in round 1: it is a specificity test and belongs in round 2.

**The cross-cluster outlier test** replaces the synthetic dataset. If clusters A
and B are distant homologs, *many* windows of A hit B, because the whole rod is
related. If only one or two windows hit, the homology is localised to a discrete
element, which is what a conserved functional RNA looks like. The test is
self-normalising: each cluster's other windows are its own null, so cluster
composition, alignment quality and rod-ness cancel. It needs no prior knowledge
of whether clusters are homologous, which is fortunate because the all-vs-all was
thresholded at 60% and inter-cluster identity below that was never measured.

Two properties worth recording:
  - **It dissolves the test-set bottleneck.** The 6 non-rod-paired clusters were
    needed for the *within-circle* cross-arm test, which is confounded when a
    circle's two ribozymes are the same rod read both ways. The cross-*cluster*
    test asks a different question, and rod complementarity inside one circle
    cannot explain a hit in a different cluster. So the test set is all 129
    clusters, not 6.
  - **It is scoreable on real data.** Rank each cluster's windows by how many
    distinct other clusters they hit, then ask whether the top-ranked windows
    coincide with the known positions in `ribozymes.tsv`. No synthetic data is
    needed for that.

**Round 2, verification.** Refine the window boundaries around each candidate,
then fold the window and its cross-cluster hits with RNAfold and ask whether they
converge on the same structure (base-pair distance between individual folds, or
RNAalifold's covariation term on the aligned hits). Structural agreement between
clusters that are not globally homologous is hard to explain except by a
conserved fold, and it stays independent of the known CMs, so it does not become
circular. Reciprocity and the CM test belong here too.

**Boundary refinement removes the window-design problem.** If round 2 refines
boundaries, round 1 only has to land approximately on a candidate, so the grid
can be coarse and the window sizes do not have to be guessed well. This was the
hardest part of the design and the cascade makes it much less critical.

### Controls the cascade still needs

- **Shuffled circles**, which already exist: searching each window model against
  the 10,000 dinucleotide shuffles alongside the real circles separates "hits
  many clusters because it is structured and conserved" from "hits many clusters
  because it is AT-rich or low complexity". That failure mode looks exactly like
  an outlier and the outlier test alone does not catch it.
- **Non-ribozyme seed windows**, to show the statistic carries information.
- **Seeds chosen CM-free**, or "the pipeline found a ribozyme" is circular.

### Caveats

- "Only this window hits elsewhere" identifies conserved localised functional
  RNA, not ribozymes specifically. A shared replication or promoter element would
  score the same way. That is a find, not a false positive.
- Hammerheads are in 120 of 129 clusters, so cross-cluster hits will be abundant
  for that family everywhere. The test is most informative for the rarer families
  and for anything unknown.
- Synthetic rods are not needed for this and are **kept in reserve** for the two
  things real data cannot give: detection limit as a function of divergence, and
  lengths or architectures that no known family occupies. A further reason not to
  lead with them is that we could not specify what "unpaired" should mean
  physically, and a control whose faithfulness is unknown is a weak basis for a
  negative result.

## Window length: can a short model find a long ribozyme?

`bash/rbz_window_length_benchmark.bash` and `py/rbz_window_length_benchmark.py`,
on the four training alignments with median sequence over 100 nt. Each family is
split train/test; a full model and one model per (window, offset) in consensus
columns are built from the train half and searched against the test half embedded
in random flanks. `bash/rbz_window_nhmmer_arm.bash` repeats it with profile HMMs
instead of CMs, to measure what a cheap sequence-only round 1 would cost in
recall.

**Answer: yes, and surviving base pairing does not predict which window does
it.** Three of four families are in (vs4_serra_ref still running).

hairpin1_meta, 87 consensus columns, 42 train / 42 test:

| model | kept_frac | CM recall | best bits |
|---|---|---|---|
| full, 87 cols | 1.00 | 1.00 | 63.9 |
| w050_o000 | 0.96 | **0.55** | 37.4 |
| w050_o025 | **0.43** | **1.00** | 41.8 |
| w075_o000 | 0.97 | 1.00 | 54.4 |

newhhr2_b, 105 consensus columns, 34 train / 35 test:

| model | kept_frac | CM recall | best bits |
|---|---|---|---|
| full, 105 cols | 1.00 | 1.00 | 71.7 |
| w050_o000 | 0.77 | 0.91 | 41.6 |
| w050_o025 | **0.00** | **0.00** | - |
| w050_o050 | **0.17** | **1.00** | 35.9 |
| w075_o025 | **0.09** | **1.00** | 45.6 |
| w100_o000 | 0.68 | 1.00 | 66.9 |

hatchet, 155 consensus columns, 76 train / 77 test, the clearest case:

| model | kept_frac | CM recall | best bits |
|---|---|---|---|
| full, 155 cols | 1.00 | 0.97 | 113.6 |
| w050_o050 | **0.00** | 0.66 | 21.9 |
| w050_o075 | **0.00** | **0.00** | - |
| w050_o100 | **0.00** | **0.94** | 32.9 |
| w100_o050 | 0.93 | 0.97 | 76.6 |

vs4_serra_ref, 168 consensus columns, 988 train / 988 test, the hardest case and
the one that qualifies the conclusion:

| model | kept_frac | CM recall | best bits |
|---|---|---|---|
| full, 168 cols | 1.00 | **0.995** | 123.4 |
| w050_o000 | 0.00 | 0.153 | 22.8 |
| w050_o025 | 0.32 | **0.017** | 36.9 |
| w050_o050 | **0.71** | **0.045** | 37.8 |
| w050_o075 | 0.12 | 0.090 | 34.4 |
| w050_o100 | 0.67 | **0.829** | 53.4 |
| w075_o075 | 0.63 | 0.829 | 68.7 |
| w100_o025 | 0.48 | 0.653 | 75.4 |
| w100_o050 | 0.69 | 0.818 | 79.8 |

A 50 nt window retaining **zero** base pairs recovers a ~156 nt hatchet at 0.94
recall, while another 50 nt window also retaining zero recovers nothing, and
vs4's `w050_o050` retains 71% of its pairs and recovers 4.5% while `w050_o100`
retains 67% and recovers 83%. The prediction that registration (how much
structure survives the cut) decides recovery is **refuted on all four families**.
What separates the windows must be whether the window covers a conserved region
at all, which points at sequence conservation and is encouraging for a
sequence-based round 1.

**But the usable fraction of windows falls with divergence.** On hatchet (51%
mean identity) most windows work; on vs4 (38%) only 3 of 12 exceed 0.65 recall
and nine are under 0.35, against 0.995 for the full model. So a short model finds
a long ribozyme only from the right place, and the chance that a given window is
that place drops as the family diverges.

This **justifies the dense grid** rather than undermining it: at `step = W/4`
each ribozyme-length region gets about four windows, so a one-in-four hit rate
still lands one. A sparse grid would have missed vs4 altogether. It also means a
window's failure is weak evidence about its region, and that per-region results
should be taken as the max over overlapping windows, not the mean.

Two caveats against over-reading it. The test is easy, 35-77 sequences in random
flanks, so recall saturates; the bit scores separate much more sharply (full
models 64-114, windows 22-77) and that separation is what matters when searching
thousands of real circles. And a window that recovers its own family's held-out
members is not the same as a window that finds a *diverged* homolog, which is the
actual round-1 job.

Caveat on the metric: `kept_frac` in the manifest counts pairs over all alignment
columns, including gappy ones that never become model positions, so it is an
inflated proxy. The authoritative base-pair count per model is in each
`*.build.log` from cmbuild and should be used when the run is scored properly.

## Round 1 built and measured: the cross-cluster statistic

`bash/dez_window_grid.bash`, `py/rbz_window_grid.py`,
`py/rbz_window_grid_score.py`. Run 2026-12-11.

**Built as agreed.** A dense grid with no pairing filter over all 129 cluster
MSAs: 17,784 windows at W in {50, 75, 100, 150, 200}, step W/4, in consensus
columns. Each window is a profile HMM (one `hmmbuild` per cluster, from a
multi-alignment Stockholm, so 129 calls instead of 17,784) searched with nhmmer
against all 2,000 cluster circles doubled. Own-cluster hits are discarded. The
whole round is minutes of compute; nhmmer needs no calibration.

**Ground truth.** 280 known ribozyme loci in alignment-column space, mean width
65 columns. 96 of 129 clusters hold exactly 2 loci, which is the ambisense
architecture visible directly in the data.

### A measurement trap worth recording

Scoring predicted *loci* is degenerate. Flag every window, merge the overlapping
intervals, and each cluster collapses to one interval that covers all of its
known loci: 129 predictions, 99.6% sensitivity, 0% false positives, and no
information. The first version of the scorer reported exactly that. Round 1's
purpose is to shrink the search space, so the honest units are **how many
alignment columns it keeps and how enriched they are**. Ribozyme columns are
**17.5% of all columns**, which is the precision of keeping everything and the
number any statistic has to beat.

### Result: excellent precision, poor recall

Ranking windows by the outlier ratio, against a 23.1% base rate of windows
covering a ribozyme:

| top N windows | on target | enrichment |
|---|---|---|
| 25 | 100.0% | 4.33x |
| 50 | 100.0% | 4.33x |
| 100 | 99.0% | 4.29x |
| 200 | 97.5% | 4.22x |
| 800 | 92.6% | 4.01x |
| 1600 | 87.3% | 3.78x |

The top of the ranking is clean. But reaching high locus sensitivity means going
deep into the tail, where enrichment collapses:

| statistic | best at sens >= 0.5 | best at sens >= 0.9 |
|---|---|---|
| `outlier` | keeps 23% of columns, 2.16x | keeps 70%, **1.28x** |
| `n_other_clusters` | keeps 36%, 1.42x | keeps 82%, 1.10x |
| `n_other_seqs` | keeps 38%, 1.31x | keeps 82%, 1.10x |
| `n_both_strand` | keeps 38%, 1.38x | never reaches 0.9 |
| `best_bits` | keeps 77%, 1.14x | keeps 79%, 1.13x |

**At 90% sensitivity the best statistic discards only 30% of the search space.**
As a filter that is close to useless. The profile is the opposite of the stated
goal of 90% sensitivity at 75% FP: what this delivers is about 90% precision at
about 50% sensitivity.

### Why, and this is the important part

Per-locus, taking the best outlier score of any window covering it:

| family | loci | found | rate |
|---|---|---|---|
| `hhr_all_270322` | 255 | 206 | **81%** |
| `new_vs5` | 16 | 0 | **0%** |
| `hairpin-meta` | 6 | 1 | 17% |
| `twister-P1` | 3 | 0 | **0%** |

All 195 on-target windows in the top 200 are hammerhead, drawn from 41 clusters.
Hammerhead is in 120 of 129 clusters; `new_vs5` is in 5, `hairpin-meta` in 4,
`twister-P1` in 2.

**A cross-cluster abundance statistic cannot find a family that exists in one or
two clusters, and rare is what novel means.** This is structural, not a tuning
problem: the statistic asks "does this window have relatives in other clusters",
and for a family confined to one cluster the answer is no however the threshold
is set. The 25 rare-family loci are nearly invisible to it.

A second, milder effect: the hardest hammerhead loci sit in clusters of 8-11
sequences, where a window HMM built from few sequences is weak.

### The shuffled control: the signal is real

Each cluster circle dinucleotide-shuffled once, cluster labels kept, searched
with the same 17,784 HMMs through the identical code path:

- **90 of 17,784 windows (0.5%)** have any hit in the shuffled circles, against
  **9,406 (52.9%)** with a real cross-cluster hit. About a 100-fold separation.
- Contamination is **uniform across the ranking, not concentrated at the top**:
  0 of the top 100, 1 of the top 200, 4 of the top 800, 0.51% overall.
- Best shuffled bit score anywhere is 22.2 (median 17.5); the top 50 real windows
  have a median cross-cluster score of 36.5.

So the cross-cluster hits are not low-complexity or compositional artifacts, and
the failure mode the outlier test could not catch on its own is not occurring.
**The signal is real; its limitation is coverage, not spuriousness.** That is
worth separating clearly, because the two call for different fixes.

### What this changes

- The cross-cluster test is **a confirmation and seed-finding instrument, not a
  filter**. Taking the top ~800 windows gives ~93% precision for free, which is
  an excellent seed set for the bootstrap, and the bootstrap was always the plan
  for amplifying thin families.
- It must **not** be round 1's only signal, and now we know precisely which part
  of the space it cannot cover. The union of cheap signals is no longer a
  hedge: the other signals have to carry the rare families specifically. The
  unwound MFE Z-score is intrinsic to one window and needs no relatives
  anywhere, so it is the natural complement, and testing it on the 25 rare-family
  loci is the next measurement.
- The dataset's own composition is a trap for this whole line of work. Hammerhead
  is so dominant that any abundance-based statistic will score well overall while
  failing completely on everything else. **Report per-family, never pooled.**

## nhmmer versus CM for round 1: measured

`bash/rbz_window_nhmmer_arm.bash`, the same window slices built as profile HMMs
and searched against the same targets. Best window per family, since a dense grid
lets a region be judged on its best window:

| family | mean id | CM best | HMM best | CM full | HMM full | windows >= 0.9 CM / HMM |
|---|---|---|---|---|---|---|
| hatchet | 51% | 0.974 | **0.974** | 0.974 | 0.974 | 8 / 6 |
| hairpin1_meta | 47% | 1.000 | 0.810 | 1.000 | 0.976 | 2 / 0 |
| newhhr2_b | 41% | 1.000 | 0.971 | 1.000 | 1.000 | 5 / 2 |
| vs4_serra_ref | 38% | 0.829 | **0.471** | 0.995 | 0.764 | 0 / 0 |

**The cost of dropping structure scales with divergence**: nothing at 51% mean
identity, 3 points at 41%, 19 at 47%, and 36 points at 38%. The count of usable
windows also shrinks, so the grid keeps less redundancy precisely where it is
most needed. On individual windows the loss can be severe: hairpin's `w050_o000`
goes 0.55 with a CM to 0.02 with an HMM.

**But a CM-based dense grid is not affordable.** Calibration ran 19-91 s wall at
`--cpu 64` for CLEN 51-151, so 17,784 models is 250+ hours of wall time even with
the whole box. Round 1 therefore has to be calibration-free, and we now know its
blind spot quantitatively rather than as a worry.

### The pipeline shape the measurements support

1. **Round 1, nhmmer dense grid plus the cross-cluster statistic.** Cheap, and
   delivers ~93% precision in the top 800 windows. Use it to produce
   high-confidence *seeds*, not to filter.
2. **Bootstrap from those seeds.** The HMM's divergence hole is tolerable if
   iteration can reach the diverged members: seed on the easy instances, deepen
   the alignment, rebuild, re-search. This is also the only route to a CM, which
   is affordable for hundreds of candidates but not for 17,784 windows.
3. **Rare families need a different round-1 signal, still untested.** Neither
   nhmmer nor the cross-cluster statistic can reach a family confined to one or
   two clusters. This is the gap that open question 1 addresses.

## The MFE Z-score, the rod-end confound, and the equator heuristic

`py/rbz_window_mfe_zscore.py`, `py/rbz_window_nt_length.py`,
`py/rbz_rod_ends.py`, `py/rbz_mfe_zscore_score.py`. All 17,784 windows, both
strands, 8 sequences each, 10 dinucleotide shuffles per sequence.

### Raw Z is nearly useless, and the reason is a rod effect at the ends

Pooled, raw Z looked like it separated on-target windows (0.317). Almost all of
that was a window-size confound: |Z| grows as n^0.72, and the on-target base rate
itself rises with window size (13.6% at W=50 to 49.6% at W=200). Within a fixed
window size the separation collapses to 0.03-0.26, and at W=150 it **reverses**
(-0.047).

Normalising by length does not fix it and makes it worse. Dividing by actual
folded nucleotides is the principled choice over nominal width, since windows are
cut in consensus columns and a 50-column window runs 36-105 nt, but it is nearly
moot: within a fixed window size n barely varies, so z/n scores 0.246 against
0.256 for raw. Pooled, every normalisation **loses** signal (raw 0.317, z/sqrt(n)
0.199, z/n^0.72 0.145, z/n 0.084) because it removes the real size-related signal
along with the confound. **Stratify by window size; do not divide.**

### What actually confounds it

For each window, the fraction of its paired positions whose partner is also
inside the window, from each circle's own fold:

- Median 0.096, 25th percentile 0.000, and only **20.1%** of windows hold more
  than half their own partners. **Rod duplex inside a window is rare**, as
  expected: the rod pairs i with about C-i, so a mid-rod window's partners lie in
  the opposite arm and a window cut out and folded alone can only form local
  structure. An earlier claim in this session that a rod makes windows fold
  better than their shuffles "nearly everywhere" was wrong for exactly this
  reason, and it was the second time that mistake was made.
- Where rod duplex *is* present, it dominates the Z-score: correlation of z with
  the self-paired fraction is -0.52 to -0.66 **within every window size**.
- And those windows are **ribozyme poor**. At W=50, windows with self-paired
  below 0.2 are 17.6% on target; above 0.6 they are 1.9%.

So the confound is anti-correlated with the signal: the windows that fold best are
the ones least likely to hold a ribozyme. That is why raw Z fails.

### De-confounded Z is a real, unbiased signal

Regressing z on the self-paired fraction within each window size and ranking on
the residual improves separation three- to eighty-fold:

| W | raw | residual on self_paired | residual on end_dist | both |
|---|---|---|---|---|
| 50 | 0.217 | **0.599** | 0.283 | 0.500 |
| 75 | 0.137 | **0.555** | 0.262 | 0.470 |
| 100 | 0.072 | **0.504** | 0.236 | 0.419 |
| 150 | 0.006 | **0.502** | 0.225 | 0.436 |
| 200 | 0.074 | **0.489** | 0.302 | 0.432 |

Per locus, the best residual-Z percentile of any window covering it:

| family | loci | median pct | in top 10% | in top 25% |
|---|---|---|---|---|
| `hhr_all_270322` | 254 | 0.053 | 182 | 232 (91%) |
| `new_vs5` | 16 | 0.037 | 12 | **14 (88%)** |
| `hairpin-meta` | 6 | 0.107 | 3 | **6 (100%)** |
| `twister-P1` | 3 | 0.008 | 2 | **3 (100%)** |

**23 of 25 rare-family loci are in the top 25%, against 1 of 25 for the
cross-cluster statistic.** This is the signal that closes the gap round 1 had.
Operating curve, locus sensitivity against sequence kept:

| cut | keep% | enrich | sens all | sens hammerhead | sens rare |
|---|---|---|---|---|---|
| 0.10 | 48.7 | 1.52 | 0.725 | 0.722 | 0.760 |
| 0.25 | 76.6 | 1.23 | **0.914** | 0.910 | **0.960** |

It is a weak filter (1.23x enrichment, keeps 77% of columns) but an **unbiased**
one, with rare families tracking hammerhead slightly better. That is the exact
complement of the cross-cluster statistic, which compresses hard and precisely but
is blind to rare families.

### The equator heuristic locates rod ends, and is itself biased

A rod with register i + j = C has the same midpoint C/2 for every pair, and the
two rod ends are at C/2 and C/2 + L/2, the two branches of the ambiguous circular
midpoint. The pair of largest circular separation sits at the equator and gives
the most reliable estimate. `py/rbz_rod_ends.py` implements this and it confirms
the circles are clean rods:

- equator separation / L: **median 0.499**, where 0.5 is a perfect rod, and 90.3%
  above 0.45.
- circular sd of the midpoint over all pairs: median 0.029 of L, 25th percentile
  0.0024. A single consistent register.
- It agrees with the per-window measure independently:
  `corr(end_dist, self_paired) = -0.461`.

**Ribozymes sit at the equator, not the ends**, a 6.8-fold gradient: windows
within 0.15 of an end are 6.5% on target, windows beyond 0.85 are 44.1%. The
ambisense architecture explains it. If a circle's two ribozymes are rod partners,
which they are in 92% of pairs, they occupy p and C-p; those coincide at an end
and are maximally separated at the equator, so a partnered pair **cannot** sit at
an end.

But that argument is specific to the partnered architecture, and so is the rule:

| family | loci | median end distance | frac near an end |
|---|---|---|---|
| `hhr_all_270322` | 254 | 0.956 | 0.02 |
| `new_vs5` | 16 | **0.574** | 0.25 |
| `hairpin-meta` | 6 | 0.935 | 0.17 |
| `twister-P1` | 3 | 0.923 | 0.00 |

`new_vs5` sits mid-arm, and its clusters (3, 107, 115, 125) are among those that
measured as not rod partnered earlier, so this is self consistent. As a filter
end distance therefore reproduces the bias we are trying to remove: at cut 0.25 it
keeps less sequence (59.5%) and beats residual Z on hammerhead (0.871) while
finding only **36%** of rare loci, and averaging the two ranks **degrades** rare
sensitivity from 0.96 to 0.68.

**Use the equator heuristic for interpretation and as a hammerhead-specific
feature, never as a round-1 gate.** Use the self-paired fraction, which is the
direct measure, to de-confound Z.

## Open questions for the next step

Reordered after the round-1 measurement. The top one is new and is now the
central problem.

1. **DONE: the rare-family signal is de-confounded MFE Z.** 23 of 25 rare loci in
   the top 25% of windows, 91.4% locus sensitivity overall with no family bias.
   It must be stratified by window size and residualised on the self-paired
   fraction; raw Z is worthless and length normalisation does not help.

   **At locus level this meets the stated target**: 259 predictions, 182 true,
   77 false, 29.7% FP at 91.4% sensitivity, against a target of 90% sensitivity
   with 75% FP acceptable. An earlier version of this section called it a weak
   filter on the strength of 1.23x *column* enrichment, which measures how much
   sequence is kept rather than how many calls are right, and was the wrong
   yardstick for the goal. The predictions are median 195 columns against a
   ~65-column ribozyme, so what remains is narrowing them, not finding a better
   signal. Also tested and negative: requiring both strands to fold well adds
   nothing over the better strand, because z+ and z- are correlated.
2. **Superseded, kept for the record: find a signal for rare families.** The cross-cluster statistic gets 81% of
   hammerhead loci and 0-17% of everything else, structurally, because it asks
   whether a window has relatives elsewhere. Novel types will be rare by
   definition, so round 1 needs at least one signal that is **intrinsic to a
   single window** and needs no relatives anywhere. The candidate is the unwound
   MFE Z-score (`py/rod_window_mfe_zscore.py`), the one signal
   `doc/finding_ribozymes_de_novo_in_a_rod.md` found a rod cannot fake. **The
   next measurement is to run it over the same 17,784 windows and score it on
   the 25 rare-family loci specifically.** The grid, the ground truth and the
   scorer are all in place, so this is cheap.
2. **Always report per family, never pooled.** Hammerhead is in 120 of 129
   clusters, so any abundance-based statistic scores well overall while failing
   completely on the families we care about. Pooled numbers on this dataset are
   actively misleading, and the 23.1% window base rate plus the 17.5% column base
   rate are the references to quote against.
3. **Use the cross-cluster statistic for what it is good at.** ~93% precision in
   the top 800 windows is an excellent seed set. Feed those seeds to the
   bootstrap rather than treating the statistic as a filter. Its measured profile
   is ~90% precision at ~50% sensitivity, not the 90%/75% target.
4. **The shuffled control is done and is clean.** 0.5% of windows hit the
   shuffled circles against 52.9% hitting real other clusters, uniform across the
   ranking and zero in the top 100. Nothing further needed here; the cross-cluster
   signal is genuine and the problem is purely that it cannot reach rare
   families. `shuf_clusters` and `shuf_bits` are columns in
   `dez_window_grid/windows.tsv`.
5. **Small clusters are a second, milder failure.** The hardest hammerhead loci
   are in clusters of 8-11 sequences, where a window HMM is weak. Either require
   a minimum cluster size for seeding, or let the bootstrap deepen those
   alignments first.
6. **Window lengths.** Mostly settled: a 50 nt window recovers a 156 nt ribozyme,
   and structure retention does not predict which window works, so the grid can
   be coarse and need not guess sizes well. Still open: whether a long window
   dilutes a short ribozyme, and whether `vs4_serra_ref` (CLEN 168) behaves like
   the other three. Note `step <= W - L` is the containment criterion, so "50%
   overlap" only guarantees L <= W/2.
7. **Does nhmmer cost recall against a CM?** The arm is built
   (`bash/rbz_window_nhmmer_arm.bash`) and queued behind the CM run. If HMMs lose
   little, round 1 stays sequence-only and free. Note the benchmark is easy and
   saturates recall; the bit-score separation is the more informative column, and
   recovering held-out members of one's own family is not the same task as
   finding a diverged homolog.
8. **Seed choice must stay de novo.** If a window is selected because a known CM
   hit it, "the pipeline found a ribozyme" is circular. Select by a CM-free
   statistic, iterate blind, compare to `ribozymes.tsv` only at the end. The
   round-1 grid already respects this: `on_target` is in the manifest for scoring
   and is never read during selection.
9. **The bootstrap needs a null.** A mediocre seed can drift onto hammerhead and
   "many hits" looks like success. Controls: iterate from non-ribozyme seeds, and
   search the shuffled circles each round for a per-round FDR.
10. **Structure rescoring, designed but not built.** Fold each candidate window
    and its cross-cluster hits alone (same length, same context), score shared
    base pairs on the alignment nhmmer already provides as
    `2S / (P_q + P_h)`, and normalise against dinucleotide shuffles of the hit
    regions, since two unrelated short RNAs share pairs by chance. Aggregate per
    candidate by median Z and distinct clusters contributing. RNAalifold's
    covariance term on the induced alignment is the cheap covariation check.
    Main weakness: the induced alignment degrades below ~50% identity.
11. **A bracket-aware profile search is not worth building yet.** BEAR already
    provides a structural alphabet and the MBR substitution matrix derived from
    Rfam, but only as pairwise aligners (BEAGLE, bpRNA-align), so the fast
    profile engine is a real gap. Three reasons to wait: round 1 may not need it;
    structure can be added as rescoring (10) instead of inside the search; and
    BEAR uses 83 characters rather than 3 precisely because raw dot-bracket is
    too brittle to window boundary shifts. If it is ever built, a reduced
    alphabet inside MMseqs2 (custom substitution matrices, fast) beats writing a
    new engine.
12. **Covariation (R-scape), conditionally.** Ribozyme catalytic cores are
    invariant rather than covarying, and our alignments are thin, but if the
    bootstrap yields hundreds of instances the stems could covary. R-scape is not
    installed; RNAalifold's covariance term is the available substitute.
13. **Housekeeping.** `doc/dez_denovo_experiment_plan.md` still describes the
    removed partition and has no ribozyme step. Nothing from this session is
    committed.
