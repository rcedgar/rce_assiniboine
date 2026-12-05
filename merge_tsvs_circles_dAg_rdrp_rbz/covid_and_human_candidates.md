# Circle candidates from human and coronavirus-labelled libraries

Contigs in `ambi_rbz_no_orf_extended.tsv` whose SRA `organism` is *Homo sapiens* or a coronavirus. These are ambiguous-ribozyme circle candidates with no ORF of their own: hits on both strands to the same or different ribozyme CMs, no dAg and no RdRp.

## Counts

118 contigs in total, from 65 bioprojects:

| organism | contigs |
|---|---|
| *Homo sapiens* | 104 |
| SARS-CoV-2 | 9 |
| *Mops condylurus* alphacoronavirus | 2 |
| unclassified *Alphacoronavirus* | 1 |
| Bat alphacoronavirus | 1 |
| MERS-related coronavirus | 1 |

Only **15** pass the cutoff used everywhere else in this analysis (plus-strand + minus-strand E-value sum < 1e-6), from 13 bioprojects. Those 15 are the only ones with species and ORF-cluster assignments, and they are the whole of the table below. The other 103 are discussed under "The weak tail".

Ribozyme pairs among the 15: twister-P1/twister-P1 8, hhr/hhr 6, new_vs5/new_vs5 1. All are same-model pairs; there is no mixed pair in this set.

## The 15 candidates above the cutoff

`nt` is contig length. `cluster → family` gives the contig's MCL clusters and the candidate families (from `novel_circ_virus_candidates.tsv`) they map to with this ribozyme pair. "Species co-members" are the other contigs in the same circuclust 90% group, which is the best evidence of where else the same element occurs.

| Contig | Organism | Ribozyme pair | E-values (+/−) | nt | Clusters → family | Species co-members |
|---|---|---|---|---|---|---|
| SRR16388572_153030 | SARS-CoV-2 | twister/twister | 1.4e-12 / 2e-10 | 522 | C760→G520, C1308, C1309→G501 | SRR21386283_177800 (SARS-CoV-2, other project), SRR19594506_234660 (*Culicoidini*, 1.4e-12) |
| SRR21386283_177800 | SARS-CoV-2 | twister/twister | 2.6e-07 / 2e-10 | 522 | same as above | same group |
| SRR4785999_531989 | *Homo sapiens* | new_vs5/new_vs5 | 1.5e-10 / 2.2e-10 | 1161 | C653→G376 | none (singleton group); G376 is otherwise freshwater/aquatic metagenomes, best 4.9e-16 |
| SRR17222189_1162781 | *Homo sapiens* | twister/twister | 8.6e-10 / 3.8e-10 | 503 | C286→G513, C350, C522→G514, C689 | 10 others, mostly *Cucumis melo* and phyllosphere metagenome |
| SRR16126212_49152 | *Homo sapiens* | twister/twister | 1.3e-09 / 1.4e-10 | 589 | none | none |
| SRR20307439_6056 | *Homo sapiens* | twister/twister | 3.4e-09 / 7.3e-12 | 514 | C7→G101 | none; G101 is leaf litter and phyllosphere (72 contigs) |
| SRR7369130_146706 | *Homo sapiens* | twister/twister | 1.3e-09 / 8.8e-09 | 462 | C1376→G547, C1429, C2051 | SRR11852779_5255 (*Zea mays*, 1.3e-09) |
| SRR7357211_8030 | *Homo sapiens* | twister/twister | 1.6e-08 / 3.6e-08 | 494 | C190→G81 | none; G81 is sugarcane transcriptomes |
| SRR26073793_792655 | *Homo sapiens* | hhr/hhr | 7.1e-09 / 3.1e-07 | 465 | C2374, C2375, C2376 | SRR26073806_87450 (*Homo sapiens*, same project) |
| SRR26073806_87450 | *Homo sapiens* | hhr/hhr | 3.1e-07 / 7.1e-09 | 465 | same as above | same group |
| SRR10529456_79249 | *Homo sapiens* | hhr/hhr | 2.7e-07 / 2.5e-07 | 418 | C1657 | SRR10529457_1486165 (*Homo sapiens*, same project), one *Mus musculus* |
| SRR10529457_1486165 | *Homo sapiens* | hhr/hhr | 2.7e-07 / 2.5e-07 | 418 | C1657 | same group |
| SRR25628723_51047 | *Homo sapiens* | twister/twister | 5.2e-07 / 6.2e-09 | 604 | none | none |
| SRR23982608_149712 | *Homo sapiens* | hhr/hhr | 6.4e-08 / 5.1e-07 | 1404 | none | none |
| SRR8750812_120487 | *Homo sapiens* | hhr/hhr | 9.3e-07 / 2e-08 | 341 | none | none |

Families that these contigs put on the candidate list are all 2-species families: G501 and G520 (SARS-CoV-2 plus *Mus musculus* or *Culicoidini*), G547 (plus *Zea mays*), G513 and G514 (plus plant sources), G376 and G81 and G101 (the human contig is one member of an otherwise environmental family).

## How strong is the evidence

**The organism field is a label on the library, not a host assignment.** It records what the submitter said they sequenced. A circle in a human RNA-seq library can be a genuine human-infecting element, or it can come from diet, from the sampling environment, from reagents, or from index hopping off another sample on the same flow cell. Nothing in this table distinguishes those. That is the main thing to keep in mind for every row.

**The two SARS-CoV-2 contigs are the most interesting and also the most suspect.** They are identical in length (522 nt), fall in the same 90% group, and come from two independent bioprojects (PRJNA678831, hybrid selection; PRJNA875643, random PCR and `librarysource=GENOMIC`). Two projects is better than one. But both are SARS-CoV-2 clinical amplicon or capture libraries, which are among the most contamination-prone libraries in the SRA: the capture and amplification steps concentrate whatever low-abundance nucleic acid is present, and these projects process many samples in parallel. The decisive fact against a human-associated element is the third member of the same 90% group: SRR19594506_234660, a *Culicoidini* (biting midge) metatranscriptome, where the same circle has the best E-value in the group (1.4e-12). An element shared between biting midges and COVID swab libraries is far more easily explained as an environmental or arthropod-associated circle appearing as a low-level contaminant than as a human satellite.

**Most of the human contigs have clearly environmental relatives.** SRR20307439_6056 belongs to G101, which is 72 contigs of leaf litter and phyllosphere. SRR7357211_8030 belongs to G81, a sugarcane family. SRR17222189_1162781's own 90% group is mostly *Cucumis melo* and phyllosphere. SRR7369130_146706 shares its group with *Zea mays*. SRR4785999_531989's family G376 is otherwise freshwater and aquatic metagenome, with E-values far better there (4.9e-16) than in the human library. In each of these the human library is a single outlier member of a plant- or water-associated element. Plant RNA in human RNA-seq is routine, from diet and from airborne material, so these are best read as plant or environmental circles detected incidentally.

**Two human-only pairs are the only candidates with no non-human relative.** SRR26073793_792655 and SRR26073806_87450 (PRJNA1017886, clusters C2374–C2376, 465 nt, best E-value 7.1e-09) and SRR10529456_79249 with SRR10529457_1486165 (PRJNA591591, C1657, 418 nt, 2.7e-07). Both pairs are two samples from one bioproject, and the second pair's 90% group also contains a *Mus musculus* contig. Replication within a single project is weak evidence, because the samples share a library prep, a reagent lot and usually a flow cell, so a contaminant appears in several of them. Both pairs carry hhr/hhr, which is by far the commonest pair in the whole dataset and the least specific.

**Four contigs have no cluster and no relative at all** (SRR16126212_49152, SRR25628723_51047, SRR23982608_149712, SRR8750812_120487). A single contig in a single library, with no second occurrence anywhere, is not yet evidence of anything. SRR23982608_149712 is from a clinical trial library with `libraryselection=PCR`.

**Nothing here has a protein of its own.** By construction these contigs have no dAg and no RdRp, and the ORF clusters listed are the clusters of ORFs found on the contigs, not necessarily coding for anything. A satellite would be expected to be non-coding, so this is consistent with a satellite, but it also means the ribozyme hit is the only functional signal, and a ribozyme CM hit on both strands of a 400–600 nt contig is a weak discriminator on its own.

**Overall.** None of the 15 reaches the standard the better environmental families meet (many species, many independent bioprojects, consistent low E-values). The SARS-CoV-2 pair has the best E-value and cross-project support, but its midge relative argues against a human element. The two single-project human pairs are the only ones without an obvious environmental explanation, and both are weak. These are worth a look, not a claim.

## What would settle it

1. **Fold and inspect the ribozymes.** Check that the hits in these specific contigs are real hammerhead or twister folds with the conserved core, not just CM score. The `vleness` and `rce_naview` tools do this.
2. **Check read support in the source runs.** Map the original reads back to each contig and look at coverage, evenness, and whether the circle junction is spanned. A contaminant typically has low, patchy coverage.
3. **Look for the element in more human libraries.** Search the full ROD set, or search the SRA directly, for the two human-only pairs' sequences. Appearing across unrelated human projects would be the single most convincing result; appearing only in PRJNA1017886 and PRJNA591591 would point to a project-specific contaminant.
4. **Check the flow cell and project context.** For the human-only pairs, see what else was sequenced in the same project and run. If a plant or environmental sample was on the same run, index hopping is the likely explanation.
5. **Blast the contigs.** A hit to a known plant viroid, satellite, or environmental element would resolve several of these immediately.

Source data: `ambi_rbz_no_orf_extended.tsv` (built by `bash/extend_ambi_rbz_no_orf.bash`), families from `novel_circ_virus_candidates/` (`bash/report_novel_circ_virus_candidates.bash`). Nothing is committed.
