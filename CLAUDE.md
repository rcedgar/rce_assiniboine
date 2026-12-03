# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repo is

A research workspace, not a packaged application. It analyzes circular RNA candidates (viroid-like elements, "VLEs") from the ROD v1.1 contig set (`ROD_v1.1.fa`, about 11.3M contigs) against control sequences. The main threads are:

- **RNAfold MFE and Z-scores.** Sequences are folded, and MFE is compared with a null model binned by length and base composition (`mfe_binning_*`, `predict_*z*`, `rnafold_grid_*`).
- **Circular / rod-like structure features** taken from dot-bracket folds (`dotbracket_*`, `rnafold_label_seq_ss_to_*`, the `vleness` C++ tool). These feed VLE and AVSUN classifiers and discriminator scores.
- **Clustering and annotation** with external tools: `circuclust`, `reorf` (ORFs), `cmscan` (ribozyme CMs in `data/*.cm`), `usearch`, `blastn`, `trf409`, and `dustmasker`.
- **Visualization.** `rce_naview` (C++) draws SVG/PNG structure drawings and thumbnails, and `py/*website*.py` scripts build static HTML galleries.

`doc/` has the feature definitions (ROD features vs. RCE features, the dot-bracket parse algorithm, the naview layout, the base-frequency color scheme). `notes/` holds dated working notes.

## Layout conventions

- `bash/EXPERIMENT_NAME.bash` holds one script per experiment or pipeline step. Most experiments write their results to a top-level directory with the same name, e.g. `bash/explore_VLE_family_classifier.bash` writes to `explore_VLE_family_classifier/`.
- `py/` holds the Python scripts. The shared helpers are `fasta.py` (FASTA/EFA readers) and `fev.py` (reads and writes `.fev` records: a label followed by tab-separated `name=value` fields).
- `big_*` directories are gitignored large data and outputs (`big_data/` is downloaded from `s3://assiniboine` by `bash/download_data.bash`). `tmp*` and `misc/*` are also gitignored.
- `build-*/` directories hold build output only and must be safe to `rm -rf`. Linux binaries go in `build-linux/`.
- `bin/` holds the vendored third-party Linux binaries.

**Working directory varies by script.** Newer scripts `cd "$(dirname "$0")/.."` and run from the repo root. Many older scripts use paths like `../py/...` or `cd ../big_output`, so they must be run from inside `bash/`. Read the script before running it.

## Build and test

C++ is built with plain `g++ -std=c++17` commands in bash scripts (there is no CMake). `vleness/` is the exception and has its own Makefile.

```bash
bash bash/build_rce_naview.bash          # -> build-linux/rce_naview
bash bash/test_rce_naview.bash           # builds, runs unit test binary + CLI output checks
make -C vleness                          # -> vleness/vleness
bash bash/validate_vleness.bash          # vleness regression vs expected TSVs in validate_vleness/
bash bash/build_cpp_generate_fasta_grid.bash
bash bash/run_mfe_binning_pytest.bash    # pytest py/mfe_binning_test.py
```

To run a single pytest test: `/home/bob/miniconda3/envs/std/bin/python -m pytest py/mfe_binning_test.py -k NAME`

`image_ascii/image_ascii.cpp` is shared by `rce_naview` and `avsun_classifier`. `rce_naview/asserta.hpp` is shared by `vleness`.

## Rules (from .cursor/rules)

- **Experiments:** when asked to run an experiment, always create `bash/EXPERIMENT_NAME.bash` to run it. Write outputs directly to their final file under the repo root, not to a temp file that gets renamed, so progress can be watched (e.g. with `wc -l`).
- **Python:** run under WSL. Prefer core Python. If numpy, pandas or similar are needed, use the conda env `std` (`/home/bob/miniconda3/envs/std/bin/python`). The system `python` does not have them.
- **C++:** new code must not use exceptions (`throw`, `try` or `catch`). Avoid STL calls that can throw unless the alternative has a real performance cost. When a call may throw, guard it first with `asserta`, except in hot inner loops.
- **Portability:** code must be portable to Linux and Windows now, and to macOS later.
- **Testing:** run all tests under WSL and build the Linux binary in `build-linux/`, not a Windows exe.

## Repo-specific instructions for Claude

Claude has permission to add, commit and push to the default branch (probably main).
Write plans to `claude_plans/DESCRIPTIVE_NAME.md`.
Write scripts assuming current directory is bash/, so repo paths are ../DIRNAME.