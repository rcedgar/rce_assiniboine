# Finding ribozymes without being told what to look for

Status: method validated 2026-12-11. Shareable summary.

## The question

Our circular RNA set ("dez" circles) contains ribozymes — small self-cleaving
structures. We can already find them the easy way, by searching with covariance
models of the ribozyme families we know about. The harder and more useful
question is whether we can find them **without** that: given only the sequences,
can we point at the right spots? A method that can do that would also find
ribozyme families nobody has described yet.

No ribozyme model is used anywhere in the method below. The known-ribozyme models
in `data/small-2026-11-06.cm` are used only at the end, as the answer key.

## What a "family" is here

A family is one multiple sequence alignment of related circles. Building them
takes four steps (`bash/dez_denovo.bash`):

1. **Dereplicate.** `circuclust -cluster -id 0.97` reduces 52,757 circles to
   **10,944** non-redundant ones.
2. **Compare everything with everything.** `circuclust -search -id 0.6`, with
   `-maxaccepts`/`-maxrejects` at 100,000 so the search is effectively
   exhaustive. About a minute at 64 threads.
3. **Pick diverse clusters.** `py/msa_diverse_clusters.py --min_id 60
   --min_size 8`. A cluster is a center plus every remaining sequence at least
   **60% identical to that center**; members are then taken farthest-first, so a
   cluster spans as much diversity as it can rather than piling up near-identical
   copies. Clusters of fewer than 8 sequences are dropped. This yields
   **129 clusters, 2,000 members** in total.
4. **Rotate and align.** Circles have no natural start point, so members are
   rotated to their center's frame, then aligned with
   `muscle3 -maxiters 2`.

Worth noting, since it is the obvious thing to try: we do **not** partition with
`circuclust -cluster -id 0.6`. That was the first version, and it put 47% of a
center's ≥60% relatives into a different supercluster and left 5,078 of the
10,944 sequences as singletons — the partition, not the clustering, was deciding
the answer. The all-vs-all is cheap enough that there is no need for it.

## What the method does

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
likely something conserved and functional. nhmmer is used rather than Infernal
`cmsearch` because it needs no calibration: calibrating 17,784 covariance models
would take 250+ hours.

We then take the four highest-scoring windows in each family and merge any that
overlap (`py/rbz_round1_predict.py`), giving **206 predicted locations**, median
width 91 alignment columns.

One correction matters, because it caused us trouble. These circles fold into
long rod shapes, and the two tips of the rod are naturally rich in base pairing
for reasons unrelated to function, which inflates both scores. We measure how
close each window is to a rod tip (`py/rbz_rod_ends.py`, which finds the
rod's "equator" as the base pair spanning the greatest distance) and subtract
that effect by linear regression within each window width. We do **not** exclude
the rod tips: that throws away real ribozymes, because some families genuinely
sit there. Correcting raises rare-family performance; excluding destroys it.

## How well it works

| | result |
|---|---|
| Known ribozyme sites correctly located | **65%** |
| Predictions that are wrong | **13%** |
| Rare families located | **64%** |

A site counts as located when at least half its columns are covered. Of the 26
predictions that matched nothing in the answer key, 5 turned out to be real
ribozymes the answer key had missed (one at E = 1e-06), so the error rate is
really about 10%.

**These numbers are measured against chance**, which matters, and which cost us a
false result earlier the same day. An earlier version appeared to locate 91% of
sites. But re-running it with the scores randomly shuffled — so that it picked
windows blindly, while still picking the same number of windows of the same
widths in each family — also gave 91%. It had been flagging so much of each
alignment (77% of all columns) that it hit the right spots by accident. Every
number above has been rechecked this way (`py/rbz_null_sweep.py`,
`py/rbz_null_test.py`) and each is comfortably better than its shuffled
counterpart, with about a 1 in 300 chance of arising by accident.

## The hold-out test: is this really discovery?

A fair objection: the second score works by finding a window's relatives in other
families. Hammerheads, the commonest ribozyme here, appear in 119 of the 129
families, so hammerhead windows have plenty of relatives to find. A genuinely new
ribozyme would have none. Perhaps the method only works on what is already
common, which would make it useless for discovery.

We tested this directly (`bash/dez_rbz_holdout.bash`). For each family in turn we
made it artificially solitary: every nhmmer hit landing in a *different* family
that contains the same ribozyme was discarded, so the family could no longer
support itself. All other similarity, including ordinary rod resemblance, was
left intact. Then we re-ran the selection and asked whether the family's sites
were still found.

| ribozyme | sites | in N families | normally found | **found when solitary** | structure score alone |
|---|---|---|---|---|---|
| hammerhead | 255 | 119 | 66% | **63%** | 64% |
| new_vs5 | 16 | 5 | 44% | **44%** | 44% |
| twister-P1 | 3 | 2 | 100% | **100%** | 100% |
| hairpin-meta | 6 | 4 | 100% | **50%** | 33% |

**Three of the four survive.** Hammerhead gives up relatives in 119 families and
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

## What this does and does not establish

**Established:** the method locates ribozymes with no prior knowledge of them,
and keeps doing so for families made artificially solitary, so it is not simply
recognising what is already abundant.

**Not established:** that it has found anything new. It produced 21 predictions
matching no known ribozyme, but all 21 sit at the rod tips, where the scores are
known to be unreliable, and only one has independent support (cluster 100, cols
35–84, which resembles 10 other families). We would not claim any of them yet. It
is also quite possible there is simply little left to find in this dataset: all
280 known sites fall into four families.

Next step is a structural check on those 21 — does each look like a compact
catalytic unit, or just a continuation of the rod?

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
