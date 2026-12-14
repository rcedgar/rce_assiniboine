# De novo loci vs small-2026-11-06.cm loci

Rough sanity check from existing outputs. De novo loci = merged instances of the top N motifs by CM-free score. Match = >= 50% overlap of the shorter, same strand. Chance = same de novo loci at random offsets on their elements.

## Corpus coverage by depth

| top N motifs | de novo loci | median locus nt | corpus covered |
|---|---|---|---|
| 30 | 31,366 | 59 | 3.1% |
| 100 | 42,198 | 60 | 3.9% |
| 300 | 60,417 | 62 | 5.9% |
| 1,000 | 95,785 | 59 | 9.9% |
| 3,000 | 153,986 | 62 | 19.4% |
| 10,000 | 240,509 | 78 | 36.4% |
| 29,017 | 251,596 | 133 | 61.8% |

## Recall of CM loci, top 300 motifs (5.9% of corpus covered)

| family | loci | recall | chance | antisense only | discarded: loci | discarded: recall |
|---|---|---|---|---|---|---|
| hairpin-meta | 1431 | 96% | 19% | 1% | 1345 | 95% |
| twister-P1 | 1383 | 72% | 16% | 4% | 1342 | 71% |
| new_vs5 | 1203 | 57% | 27% | 19% | 1049 | 57% |
| dvr_rdva2 | 488 | 66% | 8% | 0% | 472 | 67% |
| DVR4 | 432 | 3% | 0% | 0% | 54 | 22% |
| hhr_all_270322 (HH) | 18319 | 99% | 22% | 0% | 13959 | 99% |
| newhhr2_b (HH) | 150 | 1% | 10% | 1% | 150 | 1% |
| fusarihhr1_NCBI_2_10 (HH) | 47 | 70% | 21% | 21% | 47 | 70% |

## Recall of CM loci, top 1,000 motifs (9.9% of corpus covered)

| family | loci | recall | chance | antisense only | discarded: loci | discarded: recall |
|---|---|---|---|---|---|---|
| hairpin-meta | 1431 | 97% | 20% | 1% | 1345 | 97% |
| twister-P1 | 1383 | 88% | 20% | 3% | 1342 | 88% |
| new_vs5 | 1203 | 87% | 37% | 4% | 1049 | 86% |
| dvr_rdva2 | 488 | 93% | 12% | 1% | 472 | 94% |
| DVR4 | 432 | 59% | 9% | 28% | 54 | 67% |
| hhr_all_270322 (HH) | 18319 | 100% | 28% | 0% | 13959 | 100% |
| newhhr2_b (HH) | 150 | 1% | 10% | 3% | 150 | 1% |
| fusarihhr1_NCBI_2_10 (HH) | 47 | 98% | 28% | 2% | 47 | 98% |

## Recall of CM loci, top 3,000 motifs (19.4% of corpus covered)

| family | loci | recall | chance | antisense only | discarded: loci | discarded: recall |
|---|---|---|---|---|---|---|
| hairpin-meta | 1431 | 99% | 25% | 0% | 1345 | 99% |
| twister-P1 | 1383 | 97% | 26% | 2% | 1342 | 97% |
| new_vs5 | 1203 | 91% | 48% | 3% | 1049 | 90% |
| dvr_rdva2 | 488 | 97% | 15% | 1% | 472 | 98% |
| DVR4 | 432 | 97% | 19% | 2% | 54 | 80% |
| hhr_all_270322 (HH) | 18319 | 100% | 40% | 0% | 13959 | 100% |
| newhhr2_b (HH) | 150 | 16% | 24% | 7% | 150 | 16% |
| fusarihhr1_NCBI_2_10 (HH) | 47 | 100% | 36% | 0% | 47 | 100% |

## Recall by CM bit score, top 1,000 motifs

| family | 0-30 bits | 30-50 bits | 50-80 bits | >=80 bits |
|---|---|---|---|---|
| hairpin-meta | - | 93% (n=557; chance 23%) | 100% (n=874; chance 17%) | - |
| twister-P1 | 67% (n=9; chance 26%) | 75% (n=579; chance 18%) | 98% (n=795; chance 21%) | - |
| new_vs5 | 100% (n=7; chance 38%) | 79% (n=325; chance 38%) | 87% (n=612; chance 34%) | 98% (n=259; chance 41%) |
| dvr_rdva2 | - | 90% (n=328; chance 11%) | 98% (n=160; chance 14%) | - |
| DVR4 | - | 61% (n=28; chance 15%) | 59% (n=404; chance 9%) | - |
| hhr_all_270322 | 99% (n=965; chance 30%) | 100% (n=15475; chance 28%) | 100% (n=1879; chance 29%) | - |
| newhhr2_b | - | 2% (n=102; chance 11%) | 0% (n=48; chance 8%) | - |
| fusarihhr1_NCBI_2_10 | 97% (n=29; chance 31%) | 100% (n=18; chance 22%) | - | - |

## Where de novo loci land

| top N | same-strand CM locus | chance | opposite strand | CM elsewhere on element | element without CM hit |
|---|---|---|---|---|---|
| 30 | 52% | 10% | 42% | 4% | 3% |
| 100 | 46% | 10% | 44% | 6% | 4% |
| 300 | 36% | 9% | 34% | 9% | 20% |
| 1,000 | 25% | 7% | 23% | 10% | 41% |
| 3,000 | 17% | 7% | 15% | 12% | 57% |
| 10,000 | 11% | 6% | 9% | 13% | 68% |
| 29,017 | 10% | 7% | 8% | 13% | 69% |

## De novo loci by element family, top 1,000 motifs

| element family | de novo loci | same-strand CM | opposite strand | element without CM hit |
|---|---|---|---|---|
| obelisk | 42,948 | 10% | 10% | 74% |
| ribozy | 42,142 | 43% | 40% | 2% |
| mito | 6,776 | 0% | 0% | 99% |
| ambi | 2,308 | 45% | 44% | 2% |
| uncvir | 1,058 | 43% | 40% | 2% |
| avsun | 433 | 35% | 25% | 6% |
| uncsat | 118 | 42% | 32% | 4% |
| pospi | 2 | 0% | 0% | 100% |

Figures: fig1_recall_vs_depth.png, fig2_recall_by_cm_score.png, fig3_denovo_loci_breakdown.png
