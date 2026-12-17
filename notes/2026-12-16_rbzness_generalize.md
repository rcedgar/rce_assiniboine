# Does rbzness generalize beyond Deltavirus? (2026-12-16)

Plan: claude_plans/rbzness_generalize_families.md. Scripts:
bash/rbzness_generalize.bash (clusters -> bash/rbzness_cluster_pipeline.bash
per cluster), bash/rbzness_cross_family.bash (features, nulls, LOFO).
Results: rbzness_generalize/ (summary.tsv, cross_family_report.txt,
cross_family_{single,null,lofo}.tsv, per-cluster dirs with PNG figures).

## Data

12 clusters, 5 families, ribozymes re-annotated with cmscan
(small-2026-11-06.cm, E <= 0.01, doubled circles) so every family is
annotated the same way. Consensus ribozyme = projected hits present in
>= 25% of members.

| family | clusters (members) | ribozymes | source |
|---|---|---|---|
| Deltavirus | MG711750 (239) | HDV-type +/- | corona/ |
| avsun | c1 (22), c3 (60 of 193), c4 (31) | hammerhead +/- | viroiddb avsunviroidae, circuclust 97 -> 70 |
| dez | c1 (60 of 132), c2 (52), c3 (48) | hammerhead +/-; c3 VS-like +/- | dez_denovo/min_id60 clusters |
| obelisk | c396 (15), c873 (18) | hammerhead +/- | Zheludev2024 id90 centroids -> 70 |
| ambi | c68, c193, c228 (7 each, ~4.6 kb) | hammerhead +/- | ambivirus id90 -> 70 (largest clusters have 7) |

Not usable: mitoviruses (Lee2023 13 circles, largest 70% cluster = 3);
obelisk_c10952 (0/17 with a ribozyme hit). Pospiviroids (no ribozymes) not
run.

## Results

1. Frozen HDV formula (fitted on MG711750 only) on the 11 other clusters:
   AUC 0.30-0.93, median 0.76; Pearson r <= 0 in 5/11. Raw coefficients are
   miscalibrated outside HDV (e.g. near 0 everywhere in obelisks while
   still ranking ribozymes above background). Not a usable predictor as is.

2. In-family fits are mostly not better than chance given the search
   (63 feature subsets x windows, 2 ribozyme blocks): best-fit r vs 50
   random placements of the same-length blocks gives p < 0.05 only for
   avsun_c1 and avsun_c3; MG711750 (the original rbzness, r = 0.858) has
   p = 0.06. The high in-family r values (0.6-0.95) should not be read as
   evidence on their own.

3. Leave-one-family-out (features and window chosen + logistic fitted on
   the other families, applied unchanged; features z-scored within each
   cluster; Deltavirus never used for training): held-out AUC median 0.84,
   11/12 clusters > 0.7, p < 0.05 vs random block placement in 6/12,
   Fisher combined p ~ 1.6e-7. Including Deltavirus in training changes
   little (median 0.85). Raw (unscaled) features generalize worse (median
   0.76 without Deltavirus). Chosen window: 61 nt in every fold (choices
   11-85). The one failure is dez_c3 (VS-like ribozymes, AUC 0.47-0.61).

   Held-out AUC (training = noDV, z): Deltavirus 0.86; ambi 0.79, 0.90,
   0.77; avsun 0.73, 0.87, 0.82; dez 0.84, 0.83, 0.55; obelisk 0.97, 0.84.

4. Which features carry over (single-feature AUC, 41 nt window):
   - M (melt first, rod state) is LOW in ribozymes in 12/12 clusters
     (AUC 0.05-0.42): ribozyme regions are among the last to melt in the
     rod, in every family. MS likewise (11/12).
   - Conservation: Top_freq high in 9/12, Entropy low in 11/12.
   - Bulge_pct low in 9/12.
   - S (stabilize first when unwound), the strongest HDV feature, is
     inconsistent (> 0.5 in only 6/12). The HDV-specific part of rbzness is
     the part that does not generalize.

## Interpretation

There is a cross-family signal, but it is "conserved and stably paired in
the rod (does not melt early)", not "stabilizes when unwound". The original
HDV formula overweights S and its raw scale is cluster-specific; a pooled,
per-cluster z-scored model with Entropy/Bulge/M/S at ~61 nt generalizes to
held-out families at AUC ~0.84.

## Caveats

- Only 2 ribozymes per cluster and 2-3 clusters per family: per-cluster
  p-values are coarse (min 0.002 with 500 null reps); 4 LOFO configurations
  were tried.
- Ribozyme labels are cmscan hits; hammerheads dominate the non-HDV set,
  but ambi_c228 and ambi_c68 carry HDV-type ribozymes (held-out AUC 0.90,
  0.77 with Deltavirus never in training), so the transfer is not only
  HDV -> hammerhead.
- Combined figure of held-out rbzness for all clusters:
  rbzness_generalize/figures/all_families.png (bash/rbzness_all_families_plot.bash).
- Low M can partly reflect hammerhead stems being stable helices;
  ribozymes are not compared against other conserved stable elements.
- Ambivirus clusters have 7 members each, so their consensus features are
  noisy.
