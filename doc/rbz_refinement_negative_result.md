# Boundary refinement does not improve round-1 predictions

Negative result, 2026-12-12. Script: `py/rbz_round2_refine.py`.

Refining the boundaries of a round-1 prediction makes it worse, not better. True
positives fall, false positives stay about the same, and the null-corrected
excess is flat. The only thing that improves is how well a prediction lines up
with the locus, and that gain is small.

## Why we expected it to work

Round 1 picks whole windows off a coarse grid and merges them. Its intervals are
median 91 alignment columns. A ribozyme locus is median 57. So the predictions
looked too wide.

Width is also why the null is high. A wide interval covers a locus by luck, so
shuffling the ranking recovers nearly as much as the real ranking does. Narrow
the interval and the null should drop. Recovery could stay the same and the
excess would rise on its own.

## What was tried

Inside each round-1 interval, cut sub-alignments at every offset and several
widths. Fold each one with RNAalifold. Keep the sub-window with the most
consensus base pairs, or the highest pairs per column. 6,772 sub-windows for 206
predictions, about 20 seconds.

## What happened

| design | median width | recall | FP | rare | mean IoU |
|---|---|---|---|---|---|
| round 1, no refinement | 91 | **0.654** | 12.6% | **0.640** | 0.368 |
| most pairs | 84 | 0.636 | 12.1% | 0.640 | 0.390 |
| highest pairs per column | 50 | 0.518 | 15.0% | 0.200 | **0.411** |
| middle 80 columns (no folding) | 80 | 0.550 | 15.5% | 0.200 | - |

Recall counts a locus as found when half its columns are covered. IoU is the
overlap between a prediction and the locus, divided by their union, so it
rewards a tight fit rather than a wide net.

The null did drop as expected, from 0.227 to 0.127. But recall dropped just as
fast, so the excess went from +0.426 to +0.398. The two effects cancel.

## Why it fails

Rare ribozymes are much longer than hammerheads.

| family | loci | median width | longest |
|---|---|---|---|
| `hhr_all_270322` | 255 | 57 | 159 |
| `new_vs5` | 16 | **119** | **329** |
| `hairpin-meta` | 6 | 90 | 277 |
| `twister-P1` | 3 | 72 | 78 |

A prediction has to cover half a locus to count. Half of a 119-column `new_vs5`
is 60 columns. Cut the prediction down to 50 and that locus can no longer be
found at all. The first run used widths of 40 to 80, which fits a hammerhead and
excludes the rare families. Rare recall fell from 0.640 to 0.120.

Widening the scan to 250 columns did not fix it, because pairs per column always
favours the shortest window on offer. Standardising the score within each width
made it worse still (recall 0.496), as it then picks short windows that are
unusually well paired, which in a rod means a clean helix.

This is the same effect seen earlier with the window grid: 150 and 200 column
windows reach 0.760 of rare loci where 50 column windows reach 0.440. Wide
windows are not better at rare families in any subtle way. Rare loci are simply
bigger.

The second reason is that round-1 intervals are not as oversized as they look.
At 91 columns against targets of 57 to 119, there is little slack to trim.

## What this does not rule out

Refinement here used RNAalifold on sub-windows of the same alignment, which
mostly re-reads the evidence round 1 already used. Cross-cluster evidence at fine
scale, by running nhmmer against sub-windows, is untested and brings independent
information. That is the expensive second round originally intended.

If the aim is accurate boundaries rather than maximum recall, the pairs-per-column
refinement is a small win (IoU 0.368 to 0.411) and could be reported alongside a
prediction instead of replacing it.
