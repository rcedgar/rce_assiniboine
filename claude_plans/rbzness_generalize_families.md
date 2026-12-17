# Does rbzness generalize beyond Deltavirus?

Date: 2026-12-16. Run unsupervised (user away), report afterwards.

## Question

rbzness was fitted on one HDV cluster (MG711750_cluster, 239 genomes, 2
HDV-type ribozymes):

    rbzness = 1/(1+exp(-z)),  z = -6.13 - 10.1*<Entropy> + 20.3*<S> - 14.3*<MS>
    <f> = mean over a centred 85 nt window

(corona/out/MG711750_cluster_rbzness_model.json). Does the same frozen formula
peak on ribozymes in other virioid families (obelisks, dez circles,
mitoviruses with paired ribozymes, ambiviruses, avsunviroids ...), and does an
in-family refit pick similar features and window?

## Method (same pipeline as the HDV cluster, family-agnostic)

Per family:
1. Circles FASTA (complete circles only).
2. circuclust -id 0.97 (centroids), then circuclust -id 0.70 on centroids, as
   for HDV (corona/bash/run.bash). Clusters with >= MIN_MEMBERS members are
   candidates; at most MAX_MEMBERS members per cluster (deterministic subset)
   to bound RNAfold cost.
3. Per cluster: sanitized short labels, muscle3 MSA, cmscan
   (data/small-2026-11-06.cm, E <= 0.01, doubled sequence so hits across the
   origin are found) -> GFF in MSA-sequence coordinates. Skip the cluster
   unless >= 25% of members carry a ribozyme hit (folding is the expensive
   step).
4. RNAfold --circ -p at T = 0..100 step 10; pairprobs (reciprocal, P>=0.5) at
   T=0 for the equator/poles; MFE pairprobs (foldviewR method) at every T.
5. Consensus poles (rnafold_msa_consensus_equator_pole.py), pole cuts,
   RNAfold linear -p of the halves at every T, MFE pairprobs.
6. rnafold_cluster_melt_corona_plot.py with --model_in (frozen HDV model):
   Pearson r and AUC of the frozen rbzness vs the consensus ribozyme
   indicator, per-ribozyme window percentile; plus in-family refit (best
   features / window) and leave-one-ribozyme-out.

Outputs: rbzness_generalize/<cluster>/ (MSA, GFF, reports, PNG, summary TSV),
big_rbzness_generalize/<cluster>/ (RNAfold .ps and pairprobs),
rbzness_generalize/summary.tsv (all clusters).

## Caveats to report

- Entropy / Top_freq depend on cluster diversity; clusters are made at the
  same identity thresholds as HDV to keep them comparable.
- Ribozyme boundaries are cmscan model boundaries, so window length is
  partly set by the model length (hammerheads ~50-60 nt vs HDV ~85 nt).
- Few ribozymes per cluster: per-cluster numbers are noisy; the useful
  signal is consistency across clusters / families.

## Update (user feedback, 2026-12-16)

The benchmark risks being Deltavirus-heavy: Deltavirus ribozymes are highly
conserved at the nt level, and the Ribozyviria set is mostly HDV (its three
large 70% clusters are all HDV). So:
- the whole genus is one family ("Deltavirus") for hold-out testing; only
  one HDV cluster (MG711750) is used, the other HDV clusters are not added;
- the frozen HDV-trained model is reported but is not the main test;
- leave-one-family-out is also run with Deltavirus excluded from training
  ("noDV"), so the fair cross-family estimate does not depend on it.
- cross-family analysis: bash/rbzness_cross_family.bash ->
  rbzness_generalize/cross_family_*.
