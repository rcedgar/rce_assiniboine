 ▐▛███▛█   Claude Code v2.1.339
▝▜██████▀  Opus 5.5 · Claude Pro
 ▝▝   ▝▝   /mnt/c/src/rce_assiniboine/rod_rf_classifier


❯ Review k2-circ-runs-main, this should be code for a random-forest classifier  
  which predicts rods from RNAfold structures, is it runnable and if so command 
  line, and can you infer what threshold was used in a large run on the Logan   
  circles (LSC) dataset                                                         

  Read 1 file, ran 3 shell commands (ctrl+o to expand)

● Short answer: This isn't the classifier. It's a set of wrapper scripts and
  documentation around it, and it can't be run as it stands. The Logan circles
  run used the default random-forest cutoff, P(rod) ≥ 0.5.

  What's in k2-circ-runs-main

  There are 37 files, all shell scripts and markdown or text. There is no
  Python, no model and no CM files. The README says so directly
  (README.md:100-104):

  ▎ The pipeline itself (run_pipeline.py, fold.py, prop-orf.py, 
  ▎ ribozyme_screen.py, circrna_classify.py), the trained rodnotrod model and 
  ▎ the CM files come from a collaborator's drive and are deliberately not in 
  ▎ this repo… they expect to find them under Lebowski/.

  .gitignore also excludes Lebowski/ and *.pkl. I found no copy of Lebowski,
  run_pipeline.py or circrna_classify.py under /mnt/c/src.

  What the repo does document:
  - Pipeline: Kraken2 filter against core_nt → split at 6000 nt → exact dedup →
    per-circle getorf on the doubled sequence, RNAfold --noPS --circ, and
    cmsearch with dvr5.cm plus 18 Rfam ribozyme CMs → a 31-feature sklearn
    random forest (rodnotrod).
  - Output: a CSV with 48 columns: sample_name, length, predicted_class, 
    confidence, below_confidence_floor, 43 features, and ribozyme annotations.
  - Environment: conda env circpipe, built by 06_env/make_env.sh, with Python
    3.12, ViennaRNA, Infernal and EMBOSS. scikit-learn is pinned to 1.9.1
    because the pickle was saved with that version.

  Command line (if you get Lebowski/)

  From step2_run.sh:546, one chunk was run as:

  python3 Lebowski/Scripts/run_pipeline.py -i input.fa -o out.csv \
      --lib-dir Lebowski/Scripts --circular -j 30 \
      --model Lebowski/rodnotrod_model/model.pkl \
      --dvr5-cm Lebowski/CM/dvr5.cm --cmsearch-cpu 30 \
      --rfam-cache-dir <private_dir_per_process> --batch-size 50000

  To re-score a features table you already have, without refolding
  (SUMMARY_step2.txt:327):

  python3 Lebowski/Scripts/run_pipeline.py --features-csv rod_all.csv -o
  rescored.csv --model model.pkl

  Points from their notes worth keeping in mind:
  - RNAfold stops without an error on very long circles (it exits 0 and drops
    every record after that one). Keep input ≤ 6000 nt and check that output
    rows equal input records.
  - Each process needs its own --rfam-cache-dir, because builds that share a
    directory collide.

  The threshold used in the Logan circles run

  It was 0.5, the default for a binary classifier. No custom cutoff was applied:
  - predicted_class is the class the forest scores highest, and confidence is
    that class's probability. "rod" therefore means P(rod) ≥ 0.5.
  - The model also has a confidence_floor of 0.5, but the notes point out that
    it can never fire, because the winning class of a binary classifier always
    scores at least 0.5. below_confidence_floor is False in every row, so no
    second filter was applied either.
  - The numbers fit a 0.5 cutoff. 25,222,331 circles (4.62%) were called rod,
    with a mean confidence of only 0.66. Just 3.96% of them score ≥ 0.9 and
    10.6% score 0.8–0.9, so most rod calls sit only a little above 0.5.

  Thresholds applied afterwards, as filters rather than as the classifier's
  cutoff:
  - ≥ 0.8 defines shortlist tier 2 (ribozymes on both strands plus conf ≥ 0.8).
  - ≥ 0.9 is what they call the "defensible subset" (998,131 circles).

  One inconsistency: step2/README.md, written during the run, expected a rod
  rate of about 0.98% (~5.3M circles), but the final rate was 4.62%. The cutoff
  didn't change, so the early chunks were probably just not representative. It's
  worth knowing about if you compare against their numbers.

  To run or inspect the model itself you'll need Lebowski/ from the
  collaborator. The README says the 129 GB of per-chunk results are on watson at
  /watson/rnalab/dzhu/k2-circ-runs/ and in s3://petadex-tmp/circs-results/.

✻ Crunched for 42s · done 7:44 AM

※ recap: You asked me to review k2-circ-runs-main, the rod classifier for Logan circles. It's only wrapper scripts without the model or Python code, so it can't run, and the large run used the default 0.5 cutoff. Next, get the Lebowski folder from the collaborator. (turn off recaps in /config)