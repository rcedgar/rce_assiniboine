# De novo ribozyme discovery

Status: method validated 2026-12-11.

## Test data: Jupiter DEZ set (Forgia et al. 2022)

Research goal: rediscover ribozymes in the "DEZ" set (virioid-like_circles supp. data file from
[Extant hybrids of RNA viruses and viroid-like elements. (Forgia, Navarro et al., 2022)](http://dx.doi.org/10.1038/s41467-023-38301-2). This dataset has **52,757** distinct circular genomes. DEZ is my jargon for Delta-Epsilon-Zeta.

Marcos' ribozyme CM models `data/small-2026-11-06.cm` are used at the end to measure accuracy of predictions
(of course, they are not used in the pipeline).

## First step, cluster and align "family" groups

A family is one multiple sequence alignment of related circles. An ideal family is large, diverse and can be aligned well
by nucleotide similarity. These are competing goals. Naively, it seems we might as well use `circuclust` clusters,
but it turns out that it pays to spend more CPU to better optimize the clusters with the `msa_diverse_clusters` step.
The key benefit of `msa_diverse_clusters` is constructing more large but alignable clusters compared to UCLUST.

Building them takes four steps (`bash/dez_denovo.bash`):

1. **Reduce redundancy.** `circuclust -cluster -id 0.97` reduces 52,757 circles to
   **10,944** non-redundant ones.
2. **All-vs-all circuclust search.** `circuclust -search -id 0.6`, with
   high `-maxaccepts`/`-maxrejects`. About a minute at 64 threads.
3. **Pick diverse clusters.** `py/msa_diverse_clusters.py --min_id 60
   --min_size 8`. A cluster is a center plus every remaining sequence at least
   **60% identical to that center**; members are then taken **farthest-first**
   (lowest identity), so a
   cluster spans as much diversity as it can rather than piling up near-identical
   copies. Clusters of fewer than 8 sequences are dropped. This yields
   **129 clusters, 2,000 members** in total.
4. **Rotate and align.** Circles have no natural start point, so members are
   rotated to their center's frame, then aligned with
   `muscle3 -maxiters 2`. This is progressive MSA, it is much faster than
   default muscle3 (which does a refinement pass), and vastly faster than
   muscle5, while giving MSAs which are just as good by eye.

## Pipeline

Each of the 129 alignments is covered with overlapping windows at five widths
(50, 75, 100, 150, 200 alignment columns, stepping a quarter of the width) —
**17,784 windows**. Each window gets two scores.

**1. Do the family's own sequences agree on a structure?**
`RNAalifold` folds the window's alignment and returns a consensus structure; we
count its base pairs (`py/rbz_window_alifold.py`). A functional structure is
conserved across the family, so its window shows many consensus pairs — on
average **15.6, against 6.2** for windows that contain no ribozyme. This turned
out to be the key signal, and it is computed entirely from the family's own
alignment.

**2. Does this window resemble other families?**
Each window becomes a profile HMM (`hmmbuild --dna`) and is searched with
`nhmmer -E 1` against all 2,000 member sequences — circles doubled end to end so
that matches spanning the arbitrary start point are still found
(`bash/dez_window_grid.bash`). Hits to the window's own family are discarded. A
window that finds relatives in other families, when its neighbours do not, is
likely something conserved and functional. `nhmmer` is used rather than `cmsearch`
because it needs no calibration: calibrating 17,784 covariance models
would take 250+ hours. It does not pay to run faster calibration with smaller `-L`
option because this makes `cmsearch` much slower (reasons not fully understood).

We then take the four highest-scoring windows in each family and merge any that
overlap (`py/rbz_round1_predict.py`), giving **206 predicted locations**, median
width 91 alignment columns.

**3. Correction near rod tips**
These circles fold into long rod shapes, and the two tips of the rod are naturally rich
in base pairing for reasons unrelated to function, which inflates both scores. We measure how
close each window is to a rod tip (`py/rbz_rod_ends.py`, which finds the
rod's "equator" as the base pair spanning the greatest distance) and subtract
that effect by linear regression within each window width. We do **not** exclude
the rod tips: that throws away real ribozymes, because some families genuinely
sit there. Correcting raises rare-family performance; excluding destroys it.

## Combining the two scores, and why there is no threshold

Implemented in `py/rbz_round1_predict.py`:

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

## Validation

| | result |
|---|---|
| Known ribozyme sites correctly located | **65%** |
| Predictions that are wrong | **13%** |
| Rare families located | **64%** |

A site counts as located when at least half its columns are covered. Of the 26
predictions that matched nothing in the answer key, 5 turned out to be real
ribozymes the answer key had missed (one at E = 1e-06), so the error rate is
really about 10%.

## Null model
This matters, and cost us a false result. An earlier version appeared to
locate 91% of sites. But re-running it with the scores randomly shuffled — 
so that it picked windows blindly, while still picking the same number of
windows of the same widths in each family — also gave 91%. It had been
flagging so much of each alignment (77% of all columns) that it hit the
right spots by accident. Every number above has been rechecked
this way (`py/rbz_null_sweep.py`, `py/rbz_null_test.py`) and each is
comfortably better than its shuffled counterpart, with about a 1 in
300 chance of arising by accident.

## The hold-out test: is this really discovery?

The second score works by finding a window's relatives in other
families. Hammerheads (`hhr_all_270322`), the commonest ribozyme here, appear in 119 of the 129
families, so hammerhead windows have plenty of relatives to find. A genuinely new
ribozyme would have none. We should worry the method only works on what is already
common, which would make it useless for discovery.

We tested this directly (`bash/dez_rbz_holdout.bash`). For each family in turn we
made it artificially solitary: every nhmmer hit landing in a *different* family
that contains the same ribozyme was discarded, so the family could no longer
support itself. All other similarity, including ordinary rod resemblance, was
left intact. Then we re-ran the selection and asked whether the family's sites
were still found.

| ribozyme | sites | in N families | normally found | **found when solitary** | structure score alone |
|---|---|---|---|---|---|
| hhr_all_270322 | 255 | 119 | 66% | **63%** | 64% |
| new_vs5 | 16 | 5 | 44% | **44%** | 44% |
| twister-P1 | 3 | 2 | 100% | **100%** | 100% |
| hairpin-meta | 6 | 4 | 100% | **50%** | 33% |

**Three of the four survive.** Hammerhead (`hhr_all_270322`) gives up relatives in 119 families and
loses almost nothing. `new_vs5` is completely unaffected, and its margin over
chance actually improves. These families are found on the strength of their own
conserved structure, which is exactly what is available for a ribozyme nobody has
seen before.

**hairpin-meta does not survive**, dropping from 100% to 50%. It was being found
largely because it appears in four families that reinforce each other. This is
the honest limitation: roughly one family in four would be missed if genuinely
new.

The last column is a useful side-effect: the structure score **alone**, with the
cross-family search removed entirely, matches or beats both scores together on
three of the four families. The cross-family search mainly buys precision (2%
wrong predictions instead of 26%) rather than finding more sites. We may demote
it from half the ranking to a confidence flag.

## Scripts

Python needs the `std` conda environment (`~/miniconda3/envs/std/bin/python`).
Most of these can be launched from anywhere because they `cd` to the right place
themselves; the first one cannot, and must be run from inside `bash/`.

```bash
# Build the 129 family alignments. Slow. -> dez_denovo/min_id60/
# NOTE: run from inside bash/, it uses ../ paths and does not cd itself.
cd bash && ./dez_denovo.bash && cd ..

# Window grid, profile HMMs, nhmmer search, RNAalifold, rod geometry.
# Slow (hours). -> dez_window_grid/
bash bash/dez_window_grid.bash

# Predictions and the triaged candidate list.
# -> dez_window_grid/predictions.tsv, candidates.txt
bash bash/dez_rbz_candidates.bash

# The hold-out test. -> dez_window_grid/holdout.tsv
bash bash/dez_rbz_holdout.bash

# Check any new score against chance. Do this before believing any new idea:
# four of the five we tried failed here.
python py/rbz_null_sweep.py
```

| script | what it does |
|---|---|
| `py/msa_diverse_clusters.py` | greedy diverse clusters from the all-vs-all |
| `py/rbz_window_grid.py` | cuts each alignment into the 17,784 windows |
| `py/rbz_window_alifold.py` | RNAalifold per window; consensus pair count |
| `py/rbz_rod_ends.py` | locates the rod tips, so they can be corrected for |
| `py/rbz_round1_predict.py` | combines both scores, makes the predictions |
| `py/rbz_candidates_report.py` | triages the unmatched predictions |
| `py/rbz_holdout_test.py` | the hold-out test |
| `py/rbz_null_sweep.py`, `py/rbz_null_test.py` | the comparison against chance |

External tools: `circuclust`, `muscle3`, `hmmbuild`/`nhmmer` (HMMER 3),
`RNAalifold` (ViennaRNA), `cmsearch` (Infernal, only for scoring against the
answer key).

Outputs of interest:

- `dez_window_grid/predictions.tsv` — the 206 predicted locations.
- `dez_window_grid/candidates.txt` — the 21 unexplained ones, triaged, caveats
  attached.
- `dez_window_grid/holdout.tsv` — the hold-out results.

Full working notes, including the ideas that failed and why, are in
`doc/dez_denono_regroup1.md`.
