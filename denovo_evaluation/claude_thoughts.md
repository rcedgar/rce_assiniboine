# Does the de novo pipeline recover the known ribozymes? Thoughts and recommendation

Written 2026-12-14. The decision: whether to deploy the CMfinder de novo pipeline
(`claude_plans/cmfinder_denovo.md`) on new metagenomic data where ribozymes may be more diverged.
Tables are in `summary.md` and figures in `fig1`-`fig3` in this directory; it was regenerated
by `bash/denovo_evaluation.bash`.

## What was checked
De novo loci are the merged instances of the top N motifs by the CM-free score. CM loci are the
inclusion-threshold hits of `data/small-2026-11-06.cm` in the 45,124 nr97 elements. A match is
>= 50% overlap of the shorter interval on the same strand. "Chance" moves each de novo locus to a
random offset on the same element. This is deliberately rough.

Only 8 of the 15 library models have enough loci here to say anything: hhr_all, hairpin-meta,
twister-P1, new_vs5, dvr_rdva2, DVR4, newhhr2_b and fusarihhr1. Hatchet, Pistol and
Twister-sister have no loci in this corpus, so this check says nothing about them.

## Short answer
**Yes. On this data the pipeline finds the same loci as the CMs, for 7 of the 8 testable
families.** It does so at a modest depth, far above chance, and including the elements the old
pipeline discarded. Top 1,000 motifs, de novo loci covering 9.9% of the corpus:

| family | recall | chance | elements the old pipeline discarded |
|---|---|---|---|
| hammerhead hhr_all | 100% | 28% | 100% |
| hairpin-meta | 97% | 20% | 97% |
| dvr_rdva2 | 93% | 12% | 94% |
| twister-P1 | 88% | 20% | 88% |
| new_vs5 | 87% | 37% | 86% |
| fusarihhr1 (47 loci) | 98% | 28% | 98% |
| DVR4 | 59% | 9% | 67% |
| **newhhr2_b (150 loci)** | **1%** | 10% | 1% |

At the top 3,000 (19% coverage) every family except newhhr2_b is at 91-100%.

## Caveats that matter for the decision
1. **The match here is lenient.** A de novo piece that covers half of itself inside a CM locus
   counts. The stricter test in `cmfinder_denovo/analysis/` asks one motif instance to cover
   >= 50% of the CM locus. Under that test hairpin-meta, twister-P1 and dvr_rdva2 stay at 81-86%,
   but **new_vs5 drops to 0.3%**. So for new_vs5 the pipeline finds a fragment of the ribozyme,
   not the whole thing. That is fine as a flag for verification, but not as a model of the
   ribozyme.
2. **One hammerhead variant is missed entirely.** newhhr2_b is at 1% at a depth where every other
   family is at 60-100%, and it is below chance even at 3,000 motifs. Families can fall through,
   and nothing in the de novo signal tells you which. I have not yet looked at why.
3. **Weak CM score is only a weak proxy for divergence.** Recall holds up for weak CM hits
   (30-50 bits): hairpin-meta 93%, dvr_rdva2 90%, new_vs5 79%, twister-P1 75%, hammerhead 100%
   (fig2). That is encouraging. But every one of those weakly scoring loci still sits in a corpus
   full of relatives. Diverged ribozymes in a new metagenome may have no relatives in their own
   dataset.
4. **The sequence-identity gate is in how this pipeline forms groups, not in CMfinder.**
   (Corrected after Robert's comment. An earlier draft called nucleotide similarity "the real
   requirement for recovery", which conflated the two.)
   - **Stage 1 grouping is gated on sequence.** A group exists only where blastn finds a local
     match (word 11, >= 55% identity over 40-300 nt) from a center to at least 4 other elements.
     That gate is my implementation choice for producing CMfinder inputs.
   - **CMfinder is not.** Within a group it aligns by conserved base pairing, and it already does
     so across members that blastn cannot connect: in the median group only 64% of member pairs
     have any detectable HSP. If the base-pairing pattern is conserved, CMfinder should find it,
     provided the sequences reach it as a group.
   - **Stage 3 reach is structure-aware but carries some sequence specificity.** A motif's CM
     scores base pairs jointly, so compensatory changes are cheap. But the CMs were trained on
     groups with a median pairwise identity of 75%, so their emission probabilities are fairly
     sharp. Reach is where most recall comes from: 150 random groups already gave 93% of hammerhead
     loci.

   So a ribozyme is at risk only if (a) no center has >= 4 blastn-detectable local relatives
   carrying it, and (b) no CM built from another group reaches it. Neither condition is
   structural divergence. Structurally conserved but sequence-diverged ribozymes are exactly the
   case the blastn gate can miss and CMfinder could handle.
5. **Precision drops fast with depth.** In the top 30, 52% of de novo loci are on a CM locus on the
   same strand and 42% on the opposite strand, so almost all are at a known ribozyme. By the
   top 1,000, 41% are on elements with no CM hit, mostly obelisk and mitovirus hairpins.
   **Novel-ribozyme discovery is not demonstrated.** The novel tail is single hairpins (see
   `notes/2026-12-14_cmfinder_denovo_results.md`).

## Recommendation
**Deploy it, but as a sensitive locus finder for known-like and moderately diverged ribozymes. Do
not deploy it yet as a novel-class discovery tool.** Six changes, in order of value:

1. **Run the new data together with this nr97 corpus,** or at least search it with the 29k motif
   CMs built here. The known families then seed groups and reach, and diverged metagenomic copies
   only need to resemble something in the combined pool. This is the cheapest protection against
   the grouping gate in caveat 4.
2. **Do a spike-in test that separates the two kinds of divergence.** Plant known ribozymes
   at low copy number into real elements in two versions:
   - **sequence-diverged, structure-conserved:** compensatory substitutions in the stems, to
     50-70% identity, base pairing unchanged;
   - **structure-diverged:** pairs broken or helices changed at the same identity.

   Then run end to end. This tests your point directly. If the first version is lost, the loss
   happens at blastn grouping and is fixable. The second version is the real limit of any
   structure method. It is small: a few hundred planted copies, rerun on a subset.
3. **If the blastn gate is what loses them, loosen or replace grouping, not CMfinder.** Options,
   cheapest first:
   - `-word_size 7` and a lower identity floor;
   - an iterative step: build CMs from the first-round motifs, cmsearch the corpus, and regroup
     the new hits, so structure-similar sequences join groups that blastn never formed;
   - structure-aware seeding, e.g. RNAfold-based local hairpin clustering, for elements with no
     blastn neighbours.
4. **Collapse sense and antisense motifs** before Stage 3. That halves cmsearch cost and removes
   the antisense copies from the "novel" list.
5. **For novel candidates, drop single-hairpin motifs** and replace the "mixed" label with a
   per-motif enrichment test; the current definition is at chance level.
6. **Budget for scale.** This run took about 10 h on 200 cores for 45k elements, 36.8 Mb. The
   all-vs-all blast and the number of groups grow faster than linearly with dataset size, so a
   large metagenome may need the K-redundancy cap tightened or a sample-first approach.

If structure-conserved spike-ins are recovered down to about 50-60% identity, deploy with
changes 1 and 4. If they are lost, the loss is in blastn grouping, not in CMfinder, and change 3
is the fix to try before deploying. Loss of the structure-diverged spike-ins is expected and is
not a reason to drop the method.

## Literature check (added 2026-12-14): has this kind of pipeline found new ribozymes?
Yes. Checked against the PubMed abstracts and the PMC methods sections.

- **Weinberg et al. 2015, Nat Chem Biol (PMID 26167874)** discovered twister-sister, pistol and
  hatchet. Input: about 7 Mb of bacterial intergenic regions (IGRs) near "ribozyme-associated
  genes", i.e. genes found within 6 kb of known hammerhead or twister ribozymes. Methods: "a
  computational pipeline that first employed BLAST to identify IGR groups that are presumably
  homologous, and then employed the CMfinder program to predict conserved secondary structures".
  Candidates were then tested for self-cleavage in the lab.
- **Roth et al. 2014, Nat Chem Biol (PMID 24240507)**: twister, "revealed by bioinformatics",
  with the same group's comparative genomics approach.
- **Pipeline papers.** Weinberg et al. 2007, NAR (PMID 17621584) grouped 5' UTRs of homologous
  genes, ran CMfinder, then iterative Infernal/RaveNnA homology search with CMfinder refinement.
  Weinberg et al. 2017, NAR (PMID 28977401) clusters "similar subsequences within the IGRs based
  on BLAST scores" by single-linkage on subsequences, then runs CMfinder 0.4.1. Its key idea is
  choosing IGR subsets that concentrate rare RNA classes.
- **In viroid-like / metatranscriptome RNA** the record differs:
  - The 941 new hairpin ribozymes (Weinberg CE et al. 2021, NAR, PMID 34096583) were found by
    pattern search (RNAMotif/DARN!) plus iterative Infernal. CMfinder was used only to extend
    the alignment with extra stems.
  - Lee et al. 2023, Cell (PMID 36696902) reports ribozymes in viroid-like cccRNAs mostly with
    known models.
  - A PubMed search for CMfinder with viroid, circular RNA or ribozyme returned nothing. That
    covers abstracts only, so methods-only uses may be missed.

**What this means for the decision.**
1. Our skeleton is the published recipe: BLAST-grouped local regions, then CMfinder, then CM
   homology search. Robert's understanding is right. The recipe also groups by BLAST, so the
   point in caveat 4 still applies to it. The 2007 paper says CMfinder "will exploit whatever
   sequence similarity is present".
2. Four differences from the published successes probably matter more than parameters:
   - **Background.** Bacterial IGRs have a low structured background. Rod-shaped VLEs are paired
     almost everywhere, which is why our novel tail is hairpins.
   - **Selection.** Their candidates were picked by expert review and tested biochemically, not
     by an automated score.
   - **Iteration.** They ran several rounds of homology search and CMfinder refinement; we ran
     one round of reach and no refinement.
   - **Enrichment prior.** Their input was concentrated with a gene-association prior. Our corpus
     is already ribozyme-rich, but nothing in it suppresses the rod background.
3. In viroid-like RNA specifically, the recent ribozyme expansions came from structure-pattern
   search plus iterative Infernal more than from de novo CMfinder. A pattern-plus-Infernal arm is
   a cheap complement worth running alongside this pipeline on the metagenomic data.
