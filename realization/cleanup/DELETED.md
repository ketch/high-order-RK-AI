# Deleted stored data (cleanup of 2026-12-12)

User's instruction (2026-12-12): "Remove everything in items 1-7 (from git and disk)", items 1-7 of a survey of useless stored data. This file lists what was deleted from disk (with `rm`); the realization supervisor records the deletions of tracked files in git. Excluded throughout: `literature/`, `external/`, `lean/.lake/`, `private_backup/`, `.git/`, the folders in active use (`realization/one_more/order14_24_round5_runs/`, `realization/effective_order/seff7_repeated/`, `realization/pair_bound/`, `realization/checks/cgpt_orders39_40_a/`, `realization/checks/cgpt_orders39_40_b/`, `realization/checks/stale_rewrite2/`, `realization/stale_audit/`), and, outside items 2 and 3, all `.md` files, scripts and code, and tableau files. Sizes are apparent sizes (sum of file lengths). "Tracked" = in the git index at the time of deletion.

## Summary

| item | what | entries | tracked files | untracked files | size |
|---|---|---|---|---|---|
| 1 | ChatGPT superseded exact-tableau archives | 6 | 1 | 5 | 378.7 MB |
| 2 | tmp/ folders | 84 | 222 | 1944 | 59.1 MB |
| 3 | copies of ChatGPT sources in check/work folders | 3 | 0 | 553 | 15.5 MB |
| 4 | __pycache__, .DS_Store, LaTeX build files | 52 | 0 | 378 | 57.2 MB |
| 5 | empty (0-byte) tracked files | 204 | 204 | 0 | 0 B |
| 6 | uncited tracked run output (*.out, *.time, queue/done/status markers) | 52 | 52 | 0 | 283.5 KB |
| 7 | uncited tracked log files (*.log, log files in logs/ folders) | 232 | 232 | 0 | 1.0 MB |
| all | | 633 | 711 | 2880 | 511.7 MB |

For folders (items 2, 3 and `__pycache__`), one row per folder; "files" counts every file in it.

## Item 1: ChatGPT superseded exact-tableau archives

Only the large `*-exact.json.gz` archives; the folders' READMEs, scripts, logs and `s*-p*.txt` tableaux are kept.

| path | size | files | tracked files | reason |
|---|---|---|---|---|
| `cgpt/order21/s58-p21-exact.json.gz` | 3.0 MB | 1 | 1 | superseded ChatGPT exact-tableau archive (brief item 1) |
| `cgpt/order21_56/s56-p21-exact.json.gz` | 8.3 MB | 1 | 0 | superseded ChatGPT exact-tableau archive (brief item 1) |
| `cgpt/order22/s62-p22-exact.json.gz` | 7.7 MB | 1 | 0 | superseded ChatGPT exact-tableau archive (brief item 1) |
| `cgpt/order22_60/s60-p22-exact.json.gz` | 142.2 MB | 1 | 0 | superseded ChatGPT exact-tableau archive (brief item 1) |
| `cgpt/order23/s68-p23-exact.json.gz` | 174.9 MB | 1 | 0 | superseded ChatGPT exact-tableau archive (brief item 1) |
| `cgpt/order24/s74-p24-exact.json.gz` | 42.5 MB | 1 | 0 | superseded ChatGPT exact-tableau archive (brief item 1) |

## Item 2: tmp/ folders

All `tmp/` folders (scratch; `tmp/` is in `.gitignore`, but 222 files under `tmp/` were tracked, 209 of them under `realization/dirk/*/tmp/`). Nested `tmp/` folders inside another `tmp/` (in `realization/checks/order17_exact/tmp/copy/`) go with their parent. The `.md` files inside `tmp/` are scratch copies or drafts (copies of D. K. Zhang's notes in `moderate/dirk/tmp/zh/`, `moderate/dirk2/tmp/zh/`, `moderate/explicit/tmp/zhang/`; `one_more/order13_14_opt/tmp/n13/NOTES.md`, identical to the committed version of `one_more/order13_nonlinear/NOTES.md`; drafts `one_more/order15/tmp/sec9*.md`, `nonlinear/build/tmp/sec6.md`; `*_NOTES_copy.md`; see `realization/stale_audit/APPLIED.md`, items O8, O15, M15). Exception: 110 untracked tableau-like files (layout `a i j value` / `b i value`) that have no byte-identical copy outside the deleted folders were left in place (section "Kept").

| path | size | files | tracked files | reason |
|---|---|---|---|---|
| `realization/checks/dirk_order14_nonlinear/tmp` | 1.5 KB | 2 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/dirk_order15/tmp` | 7.2 KB | 4 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/dirk_order17/tmp` | 18.2 KB | 9 | 1 | tmp/ scratch folder (brief item 2) |
| `realization/checks/dirk_upper/tmp` | 0 B | 0 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/nonlinear/tmp` | 17.4 KB | 1 | 0 | tmp/ scratch folder (brief item 2) ; contains .md: realization/checks/nonlinear/tmp/NOTES_copy.md |
| `realization/checks/nonneg_order6/tmp` | 87.0 KB | 2 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/nonneg_order6b/tmp` | 1.6 MB | 13 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/one_more_order12_nonlinear/tmp` | 28.1 KB | 6 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/order13_nonlinear/tmp` | 32.7 KB | 4 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/order14_lower_closed/tmp` | 23.1 KB | 5 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/order14_nonlinear/tmp` | 110.7 KB | 26 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/checks/order15_28/tmp` | 178.3 KB | 2 | 0 | tmp/ scratch folder (brief item 2) ; contains .md: realization/checks/order15_28/tmp/author_NOTES_copy.md |
| `realization/checks/order17_exact/tmp` | 5.0 MB | 556 | 0 | tmp/ scratch folder; everything deleted except 10 tableau-like file(s) kept (see "Kept") |
| `realization/checks/orders18_19_exact/tmp` | 53.8 KB | 1 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/checks/orders20_23_exact/tmp` | 8.3 MB | 43 | 0 | tmp/ scratch folder; everything deleted except 2 tableau-like file(s) kept (see "Kept") |
| `realization/checks/short_proofs_upper/tmp` | 105.4 KB | 1 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/dirk/order14/tmp` | 33.6 KB | 17 | 2 | tmp/ scratch folder; everything deleted except 3 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order14_nonlinear/tmp` | 55.3 KB | 8 | 0 | tmp/ scratch folder; everything deleted except 7 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order15/tmp` | 4.5 MB | 105 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/dirk/order16/tmp` | 36.9 KB | 19 | 16 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order16b/tmp` | 2.7 MB | 28 | 13 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order17/tmp` | 40.8 KB | 28 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order18/tmp` | 102.9 KB | 43 | 42 | tmp/ scratch folder (brief item 2) |
| `realization/dirk/order18b/tmp` | 320.9 KB | 25 | 12 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order20/tmp` | 373.8 KB | 47 | 36 | tmp/ scratch folder (brief item 2) |
| `realization/dirk/order20c/tmp` | 155.8 KB | 59 | 22 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order21/tmp` | 61.5 KB | 24 | 20 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order21b/tmp` | 745.1 KB | 26 | 18 | tmp/ scratch folder; everything deleted except 2 tableau-like file(s) kept (see "Kept") |
| `realization/dirk/order22/tmp` | 25.2 KB | 15 | 14 | tmp/ scratch folder (brief item 2) |
| `realization/dirk/order22b/tmp` | 32.7 KB | 14 | 14 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/effective_order/seff6/tmp` | 53.8 KB | 1 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/cert15/tmp` | 67.1 KB | 5 | 0 | tmp/ scratch folder; everything deleted except 3 tableau-like file(s) kept (see "Kept") |
| `realization/moderate/dirk/tmp` | 5.3 MB | 40 | 0 | tmp/ scratch folder; everything deleted except 2 tableau-like file(s) kept (see "Kept") |
| `realization/moderate/dirk2/tmp` | 42.5 KB | 11 | 1 | tmp/ scratch folder; everything deleted except 2 tableau-like file(s) kept (see "Kept") |
| `realization/moderate/explicit/tmp` | 722.7 KB | 30 | 0 | tmp/ scratch folder (brief item 2) ; contains .md: realization/moderate/explicit/tmp/zhang/erk_nested_four_mark_contrasts_order20_51_20261123.md, realization/moderate/explicit/tmp/zhang/rational.md, realization/moderate/explicit/tmp/zhang/realalg.md, realization/moderate/explicit/tmp/zhang/erk_four_mark_lobatto_order18_42_20261123.md, realization/moderate/explicit/tmp/zhang/CURRENT.md, realization/moderate/explicit/tmp/zhang/f9/README.md |
| `realization/moderate/explicit10/tmp` | 0 B | 0 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit11/tmp` | 3.4 KB | 1 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit12/tmp` | 115.6 KB | 2 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit17to21/tmp` | 101.8 KB | 9 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit18two/tmp` | 25.7 KB | 19 | 3 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit19two/tmp` | 140.2 KB | 15 | 6 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/moderate/explicit20b/tmp` | 105.4 KB | 7 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit20to22/tmp` | 340.5 KB | 12 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/moderate/explicit3/tmp` | 0 B | 0 | 0 | tmp/ scratch folder; everything deleted except 2 tableau-like file(s) kept (see "Kept") |
| `realization/moderate/explicit4/tmp` | 248.3 KB | 7 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/moderate/explicit5/tmp` | 4.6 KB | 7 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit6/tmp` | 3.3 KB | 3 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit7/tmp` | 1.3 KB | 2 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit8/tmp` | 54.8 KB | 25 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/moderate/explicit9/tmp` | 2.3 KB | 3 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/nonlinear/build/tmp` | 84.4 KB | 33 | 0 | tmp/ scratch folder; everything deleted except 40 tableau-like file(s) kept (see "Kept") |
| `realization/nonneg/construct/tmp` | 504.0 KB | 51 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/nonneg/order6b/tmp` | 256.1 KB | 17 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/nonneg/structure/tmp` | 27.1 KB | 22 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order12/tmp` | 32.6 KB | 28 | 0 | tmp/ scratch folder; everything deleted except 2 tableau-like file(s) kept (see "Kept") |
| `realization/one_more/order12_nonlinear/tmp` | 41.5 KB | 20 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/one_more/order12_opt/tmp` | 1.4 KB | 2 | 0 | tmp/ scratch folder; everything deleted except 3 tableau-like file(s) kept (see "Kept") |
| `realization/one_more/order13_14_opt/tmp` | 10.1 MB | 85 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/one_more/order13_nonlinear/tmp` | 70.7 KB | 40 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14/tmp` | 4.6 MB | 93 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_enum/tmp` | 1.1 MB | 5 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_nonlinear/tmp` | 1.2 MB | 20 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_nonlinear2/tmp` | 1.1 MB | 50 | 0 | tmp/ scratch folder; everything deleted except 4 tableau-like file(s) kept (see "Kept") |
| `realization/one_more/order14_proof/tmp` | 2.3 MB | 126 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof10/tmp` | 0 B | 0 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof11/tmp` | 0 B | 0 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof12/tmp` | 94.9 KB | 16 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof2/tmp` | 0 B | 0 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof3/tmp` | 871.4 KB | 24 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof4/tmp` | 830.5 KB | 17 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof5/tmp` | 53.0 KB | 5 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof6/tmp` | 0 B | 0 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof7/tmp` | 0 B | 0 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof8/tmp` | 453 B | 1 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order14_proof9/tmp` | 0 B | 0 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order15/tmp` | 268.9 KB | 28 | 0 | tmp/ scratch folder; everything deleted except 8 tableau-like file(s) kept (see "Kept") |
| `realization/one_more/order16/tmp` | 9.3 KB | 12 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order16_30/tmp` | 1.7 MB | 32 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order16_30b/tmp` | 1.3 MB | 20 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order16_31/tmp` | 101.7 KB | 26 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |
| `realization/one_more/order17/tmp` | 43.0 KB | 17 | 0 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order17b/tmp` | 11.7 KB | 5 | 2 | tmp/ scratch folder (brief item 2) |
| `realization/one_more/order17c/tmp` | 598.4 KB | 24 | 0 | tmp/ scratch folder; everything deleted except 4 tableau-like file(s) kept (see "Kept") |
| `realization/one_more/pattern/tmp` | 88.3 KB | 15 | 0 | tmp/ scratch folder; everything deleted except 1 tableau-like file(s) kept (see "Kept") |

## Item 3: copies of ChatGPT sources in check/work folders

The `src_manifest.sha256` files next to the first two are kept. 242 of 245 files of `o14_round4_a/src/`, all 75 of `o14_round5_a/src/` and 223 of 233 of `order14_24_finish/src/` are byte-identical to files in `cgpt/order14-24/`; the others are earlier versions of files that ChatGPT later changed (`README.md`, `bb/README.md`, `run_all.sh`, `quartic-certificate.md`, `interior/README.md`, `interior/xcrun_db`, `interior/end_checks/README.md`, `interior/last_pair/README.md`, `interior/last_pair/a2_global_norm.py`, `interior/last_pair/a2_norm.c`); their SHA-256 sums for `order14_24_finish/src/` (which had no manifest) are in `order14_24_finish_src_manifest.sha256` in this folder.

| path | size | files | tracked files | reason |
|---|---|---|---|---|
| `realization/checks/o14_round4_a/src` | 6.4 MB | 245 | 0 | copy of ChatGPT sources (originals in cgpt/order14-24; brief item 3) |
| `realization/checks/o14_round5_a/src` | 2.8 MB | 75 | 0 | copy of ChatGPT sources (originals in cgpt/order14-24; brief item 3) |
| `realization/one_more/order14_24_finish/src` | 6.3 MB | 233 | 0 | copy of ChatGPT sources (originals in cgpt/order14-24; brief item 3) |

## Item 4: __pycache__, .DS_Store, LaTeX build files

`__pycache__/` and `.DS_Store` anywhere in the repository (outside the excluded folders); LaTeX build files only under `explainers/` and `writeup/`, only next to a `.tex` file of the same name, and `.log` files only if they start with the TeX engine banner. None of these was tracked.

| path | size | files | tracked files | reason |
|---|---|---|---|---|
| `.DS_Store` | 6.0 KB | 1 | 0 | .DS_Store (macOS Finder metadata) |
| `analysis/__pycache__` | 20.9 KB | 1 | 0 | __pycache__ (Python bytecode) |
| `analysis/case_code/__pycache__` | 22.5 KB | 4 | 0 | __pycache__ (Python bytecode) |
| `analysis/sp912/__pycache__` | 144.5 KB | 4 | 0 | __pycache__ (Python bytecode) |
| `cgpt/__pycache__` | 13.1 KB | 2 | 0 | __pycache__ (Python bytecode) |
| `cgpt/order14-24/__pycache__` | 6.0 KB | 1 | 0 | __pycache__ (Python bytecode) |
| `cgpt/order14-24/bb/__pycache__` | 136.3 KB | 19 | 0 | __pycache__ (Python bytecode) |
| `cgpt/order14-24/interior/__pycache__` | 61.9 KB | 10 | 0 | __pycache__ (Python bytecode) |
| `cgpt/order14-24/interior/end_checks/__pycache__` | 94.3 KB | 15 | 0 | __pycache__ (Python bytecode) |
| `cgpt/order14-24/interior/last_pair/__pycache__` | 107.8 KB | 9 | 0 | __pycache__ (Python bytecode) |
| `cgpt/order14-lobatto/__pycache__` | 28.1 KB | 5 | 0 | __pycache__ (Python bytecode) |
| `cgpt/order14-nine-node/__pycache__` | 21.8 KB | 3 | 0 | __pycache__ (Python bytecode) |
| `explainers/eval.aux` | 5.3 KB | 1 | 0 | LaTeX build file of explainers/eval.tex |
| `explainers/eval.fdb_latexmk` | 28.9 KB | 1 | 0 | LaTeX build file of explainers/eval.tex |
| `explainers/eval.fls` | 29.0 KB | 1 | 0 | LaTeX build file of explainers/eval.tex |
| `explainers/eval.log` | 34.6 KB | 1 | 0 | LaTeX build file of explainers/eval.tex |
| `explainers/eval.out` | 1.3 KB | 1 | 0 | LaTeX build file of explainers/eval.tex |
| `explainers/lowerbound.aux` | 2.6 KB | 1 | 0 | LaTeX build file of explainers/lowerbound.tex |
| `explainers/lowerbound.fdb_latexmk` | 24.2 KB | 1 | 0 | LaTeX build file of explainers/lowerbound.tex |
| `explainers/lowerbound.fls` | 24.9 KB | 1 | 0 | LaTeX build file of explainers/lowerbound.tex |
| `explainers/lowerbound.log` | 30.2 KB | 1 | 0 | LaTeX build file of explainers/lowerbound.tex |
| `explainers/lowerbound.out` | 1.5 KB | 1 | 0 | LaTeX build file of explainers/lowerbound.tex |
| `explainers/search.aux` | 2.9 KB | 1 | 0 | LaTeX build file of explainers/search.tex |
| `explainers/search.fdb_latexmk` | 23.6 KB | 1 | 0 | LaTeX build file of explainers/search.tex |
| `explainers/search.fls` | 24.6 KB | 1 | 0 | LaTeX build file of explainers/search.tex |
| `explainers/search.log` | 29.3 KB | 1 | 0 | LaTeX build file of explainers/search.tex |
| `explainers/search.out` | 799 B | 1 | 0 | LaTeX build file of explainers/search.tex |
| `figures/.DS_Store` | 6.0 KB | 1 | 0 | .DS_Store (macOS Finder metadata) |
| `lean/.DS_Store` | 6.0 KB | 1 | 0 | .DS_Store (macOS Finder metadata) |
| `realization/.DS_Store` | 6.0 KB | 1 | 0 | .DS_Store (macOS Finder metadata) |
| `realization/checks/history_b/__pycache__` | 16.3 KB | 2 | 0 | __pycache__ (Python bytecode) |
| `realization/checks/quadratic_construct/__pycache__` | 6.5 KB | 1 | 0 | __pycache__ (Python bytecode) |
| `realization/dirk/low_c1/__pycache__` | 0 B | 0 | 0 | __pycache__ (Python bytecode) |
| `realization/moderate/explicit3/__pycache__` | 2.1 KB | 1 | 0 | __pycache__ (Python bytecode) |
| `realization/nonlinear/build/__pycache__` | 1.7 MB | 46 | 0 | __pycache__ (Python bytecode) |
| `realization/one_more/order13_nonlinear/__pycache__` | 53.6 MB | 183 | 0 | __pycache__ (Python bytecode) |
| `realization/one_more/order14_nonlinear2/__pycache__` | 649.7 KB | 20 | 0 | __pycache__ (Python bytecode) |
| `search/__pycache__` | 186.3 KB | 17 | 0 | __pycache__ (Python bytecode) |
| `search/quadstruct_ns/__pycache__` | 7.7 KB | 1 | 0 | __pycache__ (Python bytecode) |
| `search/reduced_ns/__pycache__` | 12.6 KB | 3 | 0 | __pycache__ (Python bytecode) |
| `writeup/.DS_Store` | 6.0 KB | 1 | 0 | .DS_Store (macOS Finder metadata) |
| `writeup/edited_version/human_version.aux` | 5.2 KB | 1 | 0 | LaTeX build file of writeup/edited_version/human_version.tex |
| `writeup/edited_version/human_version.bbl` | 2.4 KB | 1 | 0 | LaTeX build file of writeup/edited_version/human_version.tex |
| `writeup/edited_version/human_version.blg` | 1009 B | 1 | 0 | LaTeX build file of writeup/edited_version/human_version.tex |
| `writeup/edited_version/human_version.log` | 28.7 KB | 1 | 0 | LaTeX build file of writeup/edited_version/human_version.tex |
| `writeup/edited_version/human_version.out` | 1.1 KB | 1 | 0 | LaTeX build file of writeup/edited_version/human_version.tex |
| `writeup/proof/proof.aux` | 13.0 KB | 1 | 0 | LaTeX build file of writeup/proof/proof.tex |
| `writeup/proof/proof.bbl` | 0 B | 1 | 0 | LaTeX build file of writeup/proof/proof.tex |
| `writeup/proof/proof.blg` | 939 B | 1 | 0 | LaTeX build file of writeup/proof/proof.tex |
| `writeup/proof/proof.log` | 34.6 KB | 1 | 0 | LaTeX build file of writeup/proof/proof.tex |
| `writeup/proof/proof.out` | 3.2 KB | 1 | 0 | LaTeX build file of writeup/proof/proof.tex |
| `writeup/proof/proof.toc` | 2.3 KB | 1 | 0 | LaTeX build file of writeup/proof/proof.tex |

## Item 5: empty (0-byte) tracked files

Every tracked file of size 0, except: empty `__init__.py` (there were none), the adversarial test input `realization/checks/spancheck_tool_b/adv/empty_file.txt` (read by `code/run_adv.py`), and two empty logs cited by name in a NOTES.md (section "Kept"). The scripts that mention some of these names (`run_ws*.sh`, `seq34.sh`, `ws_job6_cgpt_more.sh`, `ws_rerun_corrections.sh`) write them as output; none tests for their existence.

| path | size | tracked | reason |
|---|---|---|---|
| `analysis/optlib_code/followup/out/s13_p9_reduced/cpu19_julia.stderr` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/optlib_code/followup/out/s13_p9_reduced/cpu22_julia.stderr` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/optlib_code/followup/out/s13_p9_reduced/cpu24_julia.stderr` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/optlib_code/followup/out/s13_p9_reduced/cpu28_julia.stderr` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/optlib_code/followup/out/s13_p9_reduced/cpu29_julia.stderr` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/optlib_code/followup/out/s13_p9_reduced/cpu30_julia.stderr` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/optlib_code/followup/out/s13_p9_reduced/cpu31_julia.stderr` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/type_survey_out/p7_s9_seed22.txt` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/type_survey_out/p8_s11_seed31.txt` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/type_survey_out/p8_s11_seed32.txt` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/type_survey_out/p8_s11_seed33.txt` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `analysis/type_survey_out/p8_s12_seed35.txt` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `lean/scripts/check_p2e_lean_out/p2e_proto_arr_lib.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `lean/scripts/p2e_proto_out/p2e_proto_R1_grind.lean.time` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/block_count_b/logs/ws/job_c40.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk18_30_b/logs/ws/run17.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk18_30_b/logs/ws/run19.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/ctrl_p5s4_inv11_Q_plus.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/ctrl_p5s4_inv11_Q_plus_reduce.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/ctrl_p6s5_a11zero_a55zero_Q_slimgb.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/p5s4_inv11_c2c3zero_Q.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/p5s4_inv11_invb1_Q.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/p5s4_inv11_invb1_Q_plus.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/p5s4_inv11_invb1_Q_plus2.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/p6s5_inv11_Q.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/p6s5_inv11_Q_slimgb.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/q0.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/q0b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/q1.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/q2.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/q3.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs0.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs0b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs0c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs0d.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs1.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs1b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs1c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs1d.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs2.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs2b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs2c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs3.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs3b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs3c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/logs/workstation/qs3d.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/ms/ctrl_p6s5_a11zero_P1000003.gb` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/ms/ctrl_p6s5_a11zero_inva22_P1000003.gb` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_a/ms/ctrl_p6s6_inv11_P1000003.gb` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_free_c2c3_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_free_c2c3_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_c2c3_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_c2c3_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_invass_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_invass_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_invb1_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_invb1_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_invb2_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_invb2_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_invcs1_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p5s4_inv11_invcs1_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p6s5_free_1000000007.gb` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p6s5_free_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p6s5_free_1000000007.time` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p6s5_free_65519.gb` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p6s5_free_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p6s5_free_65519.time` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p6s5_inv11_1000000007.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/ms/p6s5_inv11_65519.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/runs/p8s8_a11_0.3_seed101.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/runs/p8s8_a11_0.3_seed101.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/runs/p8s8_a11_0.3_seed102.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/runs/p8s8_a11_0.3_seed102.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/dirk_low_c1_b/runs/p8s8_a11_0_seed201.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/eff_lower7_b/lie_b.time` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit32_a/run.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob14.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob14b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob15.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob15b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob16.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob16b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob16c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob17.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob17b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob17c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob_jobs15c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob_jobs16d.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/explicit33_a/logs/corejob_jobs17d.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/h1_next_t1_b/logs/job33.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/h1_next_t1_b/logs/job33b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/h1_next_t1_b/logs/job33c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/h1_next_t1_b/logs/job34.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/h1_next_t1_b/logs/job34b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/h1_next_t1_b/logs/job34c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/h1_next_t1_b/logs/job34d.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_conj_b/ws_logs/out/cal/xpol2_cal_k18.txt` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/full_p4_w111.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/full_p4_w211.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/full_p5_w1111.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/full_p5_w11111.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/full_p6_w11111.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/full_p7_w111111.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/note_p6_w11111_P65521.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/ws_full_p4_w211.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/ws_full_p4_w211.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/ws_full_p5_w11111.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/ws_full_p5_w11111.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/ws_full_p7_w111111.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/parallel_p9_b/ms/ws_full_p7_w111111.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/real_certificates_b/logs/cex_explicit_6_7.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/cal87c25_i1.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/cal87free_i1.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/ctest.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/cx77all.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/cx87all_b.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/j77c01.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/j77c025.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/j77c05.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/j77c1.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/j77cm05.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/j77free.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/p77c0001.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/p77c001.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/p77c01.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/p77c025.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/p77c1.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/p77cm05.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/checks/seff7_b/runs/p87cA1.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/c14.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/c14b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/c15.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/c33.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/c34.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n14.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n14b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n14c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n14wait.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n15.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n15b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n15c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n15wait.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n33.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n34.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/n34c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/p8s8_m0_seed12_n.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/wait_n15c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/wait_n34b.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/logs/wait_n34c.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/ms/p4s3_inv11.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/ms/p5s4_inv11.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/ms/p6s5_a11zero.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/ms/p6s5_inv11.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/ms/p6s5_inv11_p1073741789.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/ms/p6s5_inv11_p32003.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p5s4_00.25100.1_seed704.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p6s5_00.25_seed706.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p7s7_00.25280.1_seed703.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p8s8_0-0.4_seed803.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p8s8_00.25_seed802.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p8s8_00.6_seed804.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_0-0.4e20.8540550c101_seed923.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.2520540550c101_seed911.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.25550540c10164125_seed903.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.2590540550c101_seed913.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.25_seed902.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.25e20.5540550c101_seed921.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.25e20.5_seed925.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.25e30.5540550c101_seed922.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.25e40.5540550c101_seed924.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/ns_p9s10_00.6e20.3540550c101_seed926.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p5s4_m0.3_seed501_c_orig2.3.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p5s4_m0.3_seed502_c_orig3.4.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p6s5_m-0.4_seed303_c.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p6s5_m0.25_seed302_c.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p6s5_m0.25_seed306_c_b10_as.s0.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p6s5_m0.25_seed503_c_orig2.3.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p6s5_m0.25_seed504_c_orig3.4.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p6s5_m0.6_seed304_c.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p6s5_mfree_seed305_c.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p8s8_m0.25_seed801_c_orig2.3.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p8s8_m0.25_seed802_c_orig3.4.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p8s8_m0_seed12_n.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p8s8_mfree_seed21_c.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p9s10_m0.25_seed41_c.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/dirk/low_c1/sols/p9s10_m0.25_seed51_cb10as.s0c101b10125.sol` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/erk_dirk_map/sing/dirkO_6_5_endO.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p5_w1111_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p5_w1211_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p5_w1211_P65521.ms.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p5_w2111_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p5_w2111_P65521.ms.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p6_w11111_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p6_w11121_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p6_w11121_P65521.ms.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p6_w21111_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p6_w21111_P65521.ms.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p7_w111111_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p7_w111113_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p7_w111122_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p7_w111122_P65521.ms.out` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |
| `realization/parallel/p9/ms/p7_w112111_P65521.ms.log` | 0 B | yes | empty tracked file, not cited by name in any .md, not a marker used by a script |

## Item 6: uncited tracked run output (*.out, *.time, queue/done/status markers)

Citation search (items 6 and 7). Candidates: tracked files, not empty, outside the excluded folders and outside `tmp/`; item 6: `*.out`, `*.time`, `queue_q*.out`, `sing_queue_core*.txt`, `n*.done`, `status_core*.txt`, `search/projected_ws/ALLDONE`; item 7: `*.log` and the log-like files in `logs/` folders (`*.log`, `*.err`, `*.stderr`, `*.filtered`, `*.diff`, `*.log.N`, `pids*`, `queue*`, `status*`, `done*`, names containing `log`). Corpus: the 614 `.md` files of the working tree (tracked or not; without `tmp/`, the three `src/` copies and the excluded folders). A file counts as cited, and is kept, if any of these holds:
1. its basename (or repository path) occurs in an `.md` file as a whole word (not preceded by a letter, digit, `_` or `-`, not followed by a letter, digit or `_`);
2. a wildcard pattern in an `.md` file matches it: tokens with `*`, `?`, `<...>`, `{a,b}`, `[..]` or ranges like `qr7..qr11` ending in a file extension (or in `/...*`) were turned into regular expressions; a fully generic pattern such as `logs/*.log` or `*.time` counts only if the `.md` file is in the file's own folder or an ancestor below the top-level collections (`realization/`, `realization/checks/`, `realization/dirk/`, `analysis/`, ...); other patterns count from any `.md` file;
3. a backticked pattern without a folder, such as `` `table17*` `` or `` `verify17-*` ``, with at least 3 literal characters before the `*`, matches its basename (from any `.md` file);
4. (doubt, kept) an `.md` file in an ancestor folder (below the top-level collections) refers generically to the subfolder holding it, e.g. `` `logs/` ``, `logs/ws/`, `runs/`, `ms/` followed by a non-name character;
5. (doubt, kept) its name without extension occurs in backticks in any `.md` file, or as a whole word in an `.md` file of an ancestor folder (usually the script that wrote the log).
Only files that pass none of these tests are deleted. Data files in `logs/` folders (`.json`, `.jsonl`, `.txt.gz`, zeros and solution lists) and scripts there were not candidates.

| path | size | tracked | reason |
|---|---|---|---|
| `analysis/case_code/sp_4_4.out` | 66.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/case_code/sp_5_5.out` | 262 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/case_code/sp_6_6.out` | 296 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/check_p2e_lean_out/p2e_proto_R1_chain.out` | 598 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/check_p2e_lean_out/p2e_proto_R1_chain.time` | 1.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/check_p2e_lean_out/p2e_proto_arr_lib.time` | 786 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1_arr.lean.out` | 392 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1_arr.lean.time` | 770 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1_chain.lean.out` | 1.0 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1_chain.lean.time` | 770 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1_grind.lean.out` | 9 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1_lc.lean.out` | 616 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1_lc.lean.time` | 772 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1y_arr.lean.out` | 393 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1y_arr.lean.time` | 769 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1y_lc.lean.out` | 615 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_R1y_lc.lean.time` | 770 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_sparse.lean.out` | 785 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `lean/scripts/p2e_proto_out/p2e_proto_sparse.lean.time` | 769 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/dirk_low_c1_a/logs/ctrl_p6_fixv2_Q.out` | 934 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_conj_b/ws_logs/logs/chain28.out` | 6.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_conj_b/ws_logs/logs/chain28b.out` | 9.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_conj_b/ws_logs/logs/chain28c.out` | 24.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_conj_b/ws_logs/logs/chain29c.out` | 25.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_conj_b/ws_logs/logs/chain29d.out` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_conj_b/ws_logs/logs/spec_gbs10.out` | 5.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_conj_b/ws_logs/logs/spec_gbs12.out` | 4.0 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_conj_b/ws_logs/logs/x2note.out` | 6.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/calB_2468.out` | 118 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/calB_46810.out` | 118 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/ctl13_246810.out` | 6.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/ctl13h.out` | 4.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/ctl4_246810.out` | 6.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/ctl4h.out` | 4.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/hom12a.out` | 6.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/hom12b.out` | 4.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/hom8.out` | 118 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/mpolA.out` | 4.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/mpolC.out` | 4.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/mpolC2.out` | 4.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/mpolG.out` | 4.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/pol12a.out` | 1.1 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/pol12b.out` | 12.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/pol12h.out` | 7.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/polB.out` | 6.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/polB2.out` | 5.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/polB3.out` | 13.0 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/t12_2461012.out` | 6.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/t12_246810.out` | 6.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/t12_2681012.out` | 6.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/conjecture/ws_logs/logs/t12h_2681012.out` | 6.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `search/projected_ws/ALLDONE` | 8 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |

## Item 7: uncited tracked log files (*.log, log files in logs/ folders)

Citation search (items 6 and 7). Candidates: tracked files, not empty, outside the excluded folders and outside `tmp/`; item 6: `*.out`, `*.time`, `queue_q*.out`, `sing_queue_core*.txt`, `n*.done`, `status_core*.txt`, `search/projected_ws/ALLDONE`; item 7: `*.log` and the log-like files in `logs/` folders (`*.log`, `*.err`, `*.stderr`, `*.filtered`, `*.diff`, `*.log.N`, `pids*`, `queue*`, `status*`, `done*`, names containing `log`). Corpus: the 614 `.md` files of the working tree (tracked or not; without `tmp/`, the three `src/` copies and the excluded folders). A file counts as cited, and is kept, if any of these holds:
1. its basename (or repository path) occurs in an `.md` file as a whole word (not preceded by a letter, digit, `_` or `-`, not followed by a letter, digit or `_`);
2. a wildcard pattern in an `.md` file matches it: tokens with `*`, `?`, `<...>`, `{a,b}`, `[..]` or ranges like `qr7..qr11` ending in a file extension (or in `/...*`) were turned into regular expressions; a fully generic pattern such as `logs/*.log` or `*.time` counts only if the `.md` file is in the file's own folder or an ancestor below the top-level collections (`realization/`, `realization/checks/`, `realization/dirk/`, `analysis/`, ...); other patterns count from any `.md` file;
3. a backticked pattern without a folder, such as `` `table17*` `` or `` `verify17-*` ``, with at least 3 literal characters before the `*`, matches its basename (from any `.md` file);
4. (doubt, kept) an `.md` file in an ancestor folder (below the top-level collections) refers generically to the subfolder holding it, e.g. `` `logs/` ``, `logs/ws/`, `runs/`, `ms/` followed by a non-name character;
5. (doubt, kept) its name without extension occurs in backticks in any `.md` file, or as a whole word in an `.md` file of an ancestor folder (usually the script that wrote the log).
Only files that pass none of these tests are deleted. Data files in `logs/` folders (`.json`, `.jsonl`, `.txt.gz`, zeros and solution lists) and scripts there were not candidates.

| path | size | tracked | reason |
|---|---|---|---|
| `analysis/certify18/logs/build_A.log` | 4.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/c1_lob18_k156.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/c1_lob18_k3658.log` | 3.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/c1_lob18_k5673.log` | 3.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/c1_lob18_k7321.log` | 3.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/c1_lob18o123333_k1790.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/c1_lob18o123333_k203.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/c1_lob18o123333_k6978.log` | 3.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/fixsolve_k156_A.log` | 2.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/k156_A_hp4000.log` | 500 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/layer_k156.log` | 1.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/linlayer_k156.log` | 1.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/lll_A1500.log` | 2.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/verify_A.log` | 2.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify18/logs/verify_neg.log` | 2.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c1/c2ranks_k13786.log` | 984 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c1/c2ranks_k15557.log` | 973 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c1/c2ranks_k7050.log` | 982 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c1/charts_k13786.log` | 1.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c1/charts_k7050.log` | 1.1 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c1/levels_k7050.log` | 2.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c3/lll_A_a6,5.log` | 1.0 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c3/lll_A_c7.log` | 1011 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c3/lll_A_c8.log` | 1009 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c3/openproj_k7050.log` | 448 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c3/recog_k7050.log` | 290 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c3/recog_k7050_A.log` | 619 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/c3/recog_k7050_B.log` | 619 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k13786.log` | 2.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k15557.log` | 2.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k15570.log` | 2.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k2909.log` | 2.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k5369.log` | 2.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k5603.log` | 2.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k7050.log` | 2.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k7947.log` | 2.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/certify19/logs/k8941.log` | 2.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/compare_zhang/caterpillar_ineq1/catsan.log` | 474 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `analysis/optlib_code/followup/out/s13_p9_reduced/out_s13_p9_controller.log` | 114 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/certify-28-30/chain28.log` | 157 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/certify-28-30/chain29.log` | 446 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/certify-28-30/chain30.log` | 439 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/certify-28-30/predict30.log` | 678 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/forest18.log` | 194 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/forest19.log` | 201 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/forest20.log` | 210 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/p19.log` | 396 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/p20.log` | 1.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/p24.log` | 143 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/p25.log` | 143 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/p26.log` | 143 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/p28.log` | 144 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/p29.log` | 145 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/p30.log` | 144 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/series18.log` | 635 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/series19.log` | 659 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/exact-stage-gaps/series20.log` | 680 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/order23/predictor-certificate.log` | 250 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/order24/cross-check.log` | 290 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `cgpt/order31/build113.log` | 732 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `figures/structure/final/check_structure_2.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `figures/structure/final/check_structure_3.log` | 1.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `figures/structure/final/check_structure_4.log` | 2.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `figures/structure/final/check_structure_5.log` | 878 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `figures/structure/final/check_structure_6.log` | 829 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/constants_diag_b/logs/strict_a.log` | 1.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/constants_diag_b/logs/strict_b.log` | 1.1 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/dirk_lower2/logs/rules_num_a.log` | 3.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/dirk_lower2/logs/rules_num_b.log` | 3.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/game_search_b/logs/verify_mine1.log` | 2.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/growth12b/logs/A_m7_13.log` | 2.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/growth12b/logs/A_m7_17.log` | 2.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/growth12b/logs/A_m7_19.log` | 3.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/growth12b/logs/A_m7_23.log` | 2.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/growth12b/logs/A_m8_13.log` | 577 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/growth12b/logs/A_m8_17.log` | 581 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/growth12b/logs/A_m8_19.log` | 583 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/o14_round4_b/logs/track_phi0.7.log` | 1.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/o14_round5_a/logs/ws/chain60.log` | 194 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/o14_round5_a/logs/ws/chain61.log` | 103 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/o14_round5_a/logs/ws/fib_test.log` | 450 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/o14_round5_a/logs/ws/fibalg.log` | 4.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/o14_round5_a/logs/ws/fibalg2.log` | 756 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/one_more_order12_nonlinear/supervisor_alltrees_small.log` | 1.0 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order12_opt/supervisor_convergence.log` | 1.1 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/a17_a.log` | 2.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/a17_b.log` | 2.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/a17_c.log` | 2.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/b17_a.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/b17_b.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/b17_c.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/b17_first.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/pivots17_a.log` | 1.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/pivots17_b.log` | 1.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/pivots17_c.log` | 1.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/pivots17_first.log` | 1.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/t17_a.log` | 1.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/t17_b.log` | 1.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/t17_c.log` | 1.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/order17_exact/logs/t17_first.log` | 1.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/checks/parallel_high_order_a/logs/bounds_400.log` | 3.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/dirk/order17_28/logs/build1.log` | 979 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/dirk/upper/dnl_small.log` | 1.1 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10.log` | 835 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s10_B60.log` | 725 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s11_B60.log` | 1.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s12_B60.log` | 1.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s13_B60.log` | 1.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s2_B20.log` | 1.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s3.log` | 1.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s3_B20.log` | 725 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s4_B20.log` | 725 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s5_B20.log` | 726 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s6_B20.log` | 725 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s7_B20.log` | 725 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s8_B20.log` | 726 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift10_s9_B20.log` | 725 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lift8b.log` | 904 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/lifts2.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/seeds10a.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/seeds10b.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/ts9_23.log` | 726.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10.log` | 1001 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s10_B60.log` | 937 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s11_B60.log` | 967 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s12_B60.log` | 980 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s13_B60.log` | 901 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s2_B20.log` | 958 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s4_B20.log` | 898 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s5_B20.log` | 897 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s6_B20.log` | 927 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s7_B20.log` | 896 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s8_B20.log` | 930 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/w10_s9_B20.log` | 894 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm11.log` | 1.1 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm11_B60.log` | 1.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm12.log` | 1.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm12_B60.log` | 1.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm13.log` | 1.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm13_B120.log` | 1.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm13_B60.log` | 1.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm14_B120.log` | 1.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm14_B60.log` | 1.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm15.log` | 1.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm15_B60.log` | 1.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm16.log` | 2.0 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm16_B120.log` | 2.0 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm17.log` | 2.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm17_B60.log` | 2.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm18.log` | 2.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm18_B60.log` | 2.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm19.log` | 2.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm20_B60.log` | 2.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm21.log` | 2.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/game_search2/logs/wm24.log` | 3.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/one_more/order14_24_branches/b1/logs/b1_homog_noX_p.log` | 229 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/one_more/order14_24_branches/b1/logs/post_test.log` | 212 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/one_more/order14_24_branches/b1/logs/s1satA_p1.log` | 140 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/one_more/order14_24_branches/b1/logs/sing_b1_noX.log` | 66 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dp2log_c14.txt` | 581 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dp2log_c15.txt` | 724 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dp2log_c16.txt` | 620 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dp2log_c17.txt` | 661 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dp2log_c19.txt` | 495 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dplog_c14.txt` | 693 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dplog_c15.txt` | 876 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dplog_c16.txt` | 791 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dplog_c17.txt` | 807 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dplog_c19.txt` | 810 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dplog_c20.txt` | 572 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dplog_c21.txt` | 738 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/dplog_c23.txt` | 820 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/log_c14.txt` | 1.1 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/log_c15.txt` | 1.0 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/log_c16.txt` | 955 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/log_c17.txt` | 877 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/log_c19.txt` | 904 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/log_c20.txt` | 798 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/log_c21.txt` | 721 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/log_c23.txt` | 833 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/lwlog_c14.txt` | 632 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/lwlog_c15.txt` | 504 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/lwlog_c16.txt` | 5.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/lwlog_c17.txt` | 4.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/lwlog_c19.txt` | 7.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/psearch/log_p10_w22222222222_geo_nodes_b30_seed2_k0-3000.txt` | 2.1 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/psearch/log_p10_w2222222222_geo_nodes_b30_seed1_k0-3000.txt` | 2.5 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/psearch/log_p11_w222222222222_geo_nodes_b30_seed1_k0-3000.txt` | 270 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/psearch/log_p12_w22222222222222_geo_nodes_b30_seed1_k0-3000.txt` | 128 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/high_order/logs/spancheck_p18_p19.log` | 351 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/truncgbs_check/build_r3.log` | 1.2 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/truncgbs_check/build_r4.log` | 1.6 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/truncgbs_check/build_r5.log` | 2.3 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/truncgbs_check/build_r6.log` | 2.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/parallel/truncgbs_check/build_r7.log` | 3.8 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/batchA.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/batchA2.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/batchA3.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/batchB.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/batchB2.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/batchB3.log` | 110 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L10_k0.1_0.15.log` | 765 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L11_k0.1_0.15.log` | 769 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L12_k0.1_0.15.log` | 766 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L13_k0.1_0.15.log` | 759 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L1_k-0.3_0.5.log` | 790 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L1_k0.1_0.15.log` | 789 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L1_k0.6_-0.2.log` | 788 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L2_k-0.3_0.5.log` | 772 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L2_k0.1_0.15.log` | 771 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L2_k0.6_-0.2.log` | 770 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L3_k-0.3_0.5.log` | 793 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L3_k0.1_0.15.log` | 787 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L3_k0.6_-0.2.log` | 793 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L4_k0.1_0.15.log` | 783 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L5_k0.1_0.15.log` | 769 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L6_k0.1_0.15.log` | 767 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L7_k0.1_0.15.log` | 768 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L8_k0.1_0.15.log` | 775 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/build_L9_k0.1_0.15.log` | 768 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/chk_fam16_L13_k0.1_0.15.log` | 1.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/chk_fam16_L1_k-0.3_0.5.log` | 1.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/chk_fam16_L2_k-0.3_0.5.log` | 1.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/chk_fam16_L3_k0.1_0.15.log` | 1.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/chk_fam16_L8_k0.1_0.15.log` | 1.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/dbg_e2.log` | 1.4 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/dbg_e3.log` | 1.9 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/install.log` | 168 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `realization/real_certificates/logs/test_s19.log` | 2.7 KB | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `writeup/linear_spine/check_scalar.log` | 730 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `writeup/linear_spine/check_scalar_F.log` | 870 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |
| `writeup/linear_spine/check_spine.log` | 721 B | yes | uncited run output (basename and path not in any .md; no matching pattern; folder not referred to generically) |

## Kept for safety

### Tableau-like files inside `tmp/` folders (item 2)

Untracked files in the layout `a i j value` / `b i value` (or tableau-like names) with no byte-identical copy outside the deleted folders. Most are evidently scratch (perturbed tableaux and negative controls `pert*`, `perturbed*`, `control*`, `ctrl*`, `fail*`; intermediate points of continuations such as `nonlinear/build/tmp/o12_*.txt`; higher-precision rebuilds such as `s35_*_300.txt`, `s47_310.txt`, `s60_310.txt`), but the brief says not to touch tableau files, so they are left for the agent that handles methods. Total 5.9 MB.

- `realization/checks/order14_nonlinear/tmp/small240.txt` (79.7 KB)
- `realization/checks/order17_exact/tmp/copy/realization/moderate/explicit20to22/tmp/methods_ws/s22_56_d1_1.txt` (128.3 KB)
- `realization/checks/order17_exact/tmp/copy/realization/one_more/order16_31/tmp/control.txt` (65.0 KB)
- `realization/checks/order17_exact/tmp/copy/realization/one_more/order17c/tmp/fail1.txt` (79.4 KB)
- `realization/checks/order17_exact/tmp/copy/realization/one_more/order17c/tmp/pert_t1.txt` (98.1 KB)
- `realization/checks/order17_exact/tmp/copy/realization/one_more/order17c/tmp/pert_t2.txt` (98.1 KB)
- `realization/checks/order17_exact/tmp/copy/realization/one_more/order17c/tmp/s35_a.txt` (79.4 KB)
- `realization/checks/order17_exact/tmp/s35_a_300.txt` (190.1 KB)
- `realization/checks/order17_exact/tmp/s35_b_300.txt` (189.6 KB)
- `realization/checks/order17_exact/tmp/s35_c_300.txt` (189.8 KB)
- `realization/checks/order17_exact/tmp/s35_first_300.txt` (190.1 KB)
- `realization/checks/orders20_23_exact/tmp/s47_310.txt` (323.4 KB)
- `realization/checks/orders20_23_exact/tmp/s60_310.txt` (519.9 KB)
- `realization/dirk/order14/tmp/lin_a0.txt` (17.4 KB)
- `realization/dirk/order14/tmp/lin_a1.txt` (17.5 KB)
- `realization/dirk/order14/tmp/lin_b0.txt` (17.5 KB)
- `realization/dirk/order14_nonlinear/tmp/second_0.05_0.05.txt` (12.9 KB)
- `realization/dirk/order14_nonlinear/tmp/second_0.1_-0.1.txt` (13.0 KB)
- `realization/dirk/order14_nonlinear/tmp/second_0.2_0.1.txt` (12.9 KB)
- `realization/dirk/order14_nonlinear/tmp/second_c.txt` (15.7 KB)
- `realization/dirk/order14_nonlinear/tmp/z2.txt` (12.9 KB)
- `realization/dirk/order14_nonlinear/tmp/z3.txt` (12.9 KB)
- `realization/dirk/order14_nonlinear/tmp/z4.txt` (12.9 KB)
- `realization/dirk/order16/tmp/control.txt` (54.0 KB)
- `realization/dirk/order16b/tmp/control.txt` (57.6 KB)
- `realization/dirk/order17/tmp/control.txt` (71.9 KB)
- `realization/dirk/order18b/tmp/pert.txt` (87.1 KB)
- `realization/dirk/order20c/tmp/perturbed39.txt` (128.3 KB)
- `realization/dirk/order21/tmp/perturbed_s45.txt` (170.2 KB)
- `realization/dirk/order21b/tmp/perturbed_s43_first.txt` (154.9 KB)
- `realization/dirk/order21b/tmp/perturbed_s43_second.txt` (153.7 KB)
- `realization/dirk/order22b/tmp/perturbed_s47.txt` (184.4 KB)
- `realization/moderate/cert15/tmp/n5.txt` (42.4 KB)
- `realization/moderate/cert15/tmp/o3.txt` (42.6 KB)
- `realization/moderate/cert15/tmp/o5.txt` (42.6 KB)
- `realization/moderate/dirk/tmp/m19_first.txt` (51.0 KB)
- `realization/moderate/dirk/tmp/rebuild19.txt` (51.0 KB)
- `realization/moderate/dirk2/tmp/m20_a.txt` (58.4 KB)
- `realization/moderate/dirk2/tmp/m20_b.txt` (62.7 KB)
- `realization/moderate/explicit19two/tmp/lin_a.txt` (118.0 KB)
- `realization/moderate/explicit20to22/tmp/methods_ws/s22_56_d1_1.txt` (128.3 KB)
- `realization/moderate/explicit3/tmp/pert25.txt` (219.5 KB)
- `realization/moderate/explicit3/tmp/rebuild21.txt` (106.9 KB)
- `realization/moderate/explicit4/tmp/ctrl25_74.txt` (218.3 KB)
- `realization/nonlinear/build/tmp/o12_1000.txt` (14.9 KB)
- `realization/nonlinear/build/tmp/o12_1200.txt` (14.1 KB)
- `realization/nonlinear/build/tmp/o12_200.txt` (12.9 KB)
- `realization/nonlinear/build/tmp/o12_2000.txt` (11.4 KB)
- `realization/nonlinear/build/tmp/o12_2150.txt` (12.6 KB)
- `realization/nonlinear/build/tmp/o12_2300.txt` (12.9 KB)
- `realization/nonlinear/build/tmp/o12_2450.txt` (13.7 KB)
- `realization/nonlinear/build/tmp/o12_2600.txt` (10.9 KB)
- `realization/nonlinear/build/tmp/o12_2750.txt` (9.0 KB)
- `realization/nonlinear/build/tmp/o12_2900.txt` (11.5 KB)
- `realization/nonlinear/build/tmp/o12_3050.txt` (10.6 KB)
- `realization/nonlinear/build/tmp/o12_3200.txt` (10.5 KB)
- `realization/nonlinear/build/tmp/o12_3350.txt` (12.0 KB)
- `realization/nonlinear/build/tmp/o12_3500.txt` (10.3 KB)
- `realization/nonlinear/build/tmp/o12_3650.txt` (13.7 KB)
- `realization/nonlinear/build/tmp/o12_3800.txt` (9.9 KB)
- `realization/nonlinear/build/tmp/o12_3950.txt` (13.7 KB)
- `realization/nonlinear/build/tmp/o12_400.txt` (13.7 KB)
- `realization/nonlinear/build/tmp/o12_4100.txt` (14.7 KB)
- `realization/nonlinear/build/tmp/o12_4250.txt` (12.9 KB)
- `realization/nonlinear/build/tmp/o12_4400.txt` (11.8 KB)
- `realization/nonlinear/build/tmp/o12_4550.txt` (12.3 KB)
- `realization/nonlinear/build/tmp/o12_4700.txt` (11.1 KB)
- `realization/nonlinear/build/tmp/o12_4850.txt` (11.5 KB)
- `realization/nonlinear/build/tmp/o12_5000.txt` (13.6 KB)
- `realization/nonlinear/build/tmp/o12_5150.txt` (10.6 KB)
- `realization/nonlinear/build/tmp/o12_5300.txt` (10.6 KB)
- `realization/nonlinear/build/tmp/o12_5450.txt` (11.9 KB)
- `realization/nonlinear/build/tmp/o12_5600.txt` (10.5 KB)
- `realization/nonlinear/build/tmp/o12_5750.txt` (13.6 KB)
- `realization/nonlinear/build/tmp/o12_5900.txt` (11.7 KB)
- `realization/nonlinear/build/tmp/o12_600.txt` (13.1 KB)
- `realization/nonlinear/build/tmp/o12_6050.txt` (13.9 KB)
- `realization/nonlinear/build/tmp/o12_6200.txt` (13.7 KB)
- `realization/nonlinear/build/tmp/o12_6350.txt` (12.3 KB)
- `realization/nonlinear/build/tmp/o12_6500.txt` (14.3 KB)
- `realization/nonlinear/build/tmp/o12_800.txt` (14.3 KB)
- `realization/nonlinear/build/tmp/o12chk.txt` (10.5 KB)
- `realization/nonlinear/build/tmp/q5.txt` (409 B)
- `realization/nonlinear/build/tmp/q8.txt` (1.1 KB)
- `realization/nonneg/construct/tmp/ssp33.txt` (52 B)
- `realization/one_more/order12/tmp/hp0.txt` (35.2 KB)
- `realization/one_more/order12/tmp/hp1.txt` (20.4 KB)
- `realization/one_more/order12_nonlinear/tmp/cand_double.txt` (4.9 KB)
- `realization/one_more/order12_opt/tmp/feagin12.txt` (22.4 KB)
- `realization/one_more/order12_opt/tmp/ono12.txt` (21.7 KB)
- `realization/one_more/order12_opt/tmp/try1.txt` (22.5 KB)
- `realization/one_more/order13_14_opt/tmp/feagin14.txt` (42.2 KB)
- `realization/one_more/order14_nonlinear2/tmp/ctl.txt` (38.1 KB)
- `realization/one_more/order14_nonlinear2/tmp/lin_a.txt` (37.4 KB)
- `realization/one_more/order14_nonlinear2/tmp/m_13510.txt` (38.1 KB)
- `realization/one_more/order14_nonlinear2/tmp/m_1728.txt` (38.1 KB)
- `realization/one_more/order15/tmp/control.txt` (49.1 KB)
- `realization/one_more/order15/tmp/m28a.txt` (44.4 KB)
- `realization/one_more/order15/tmp/s2.txt` (259 B)
- `realization/one_more/order15/tmp/t1.txt` (25.4 KB)
- `realization/one_more/order15/tmp/t28a.txt` (23.9 KB)
- `realization/one_more/order15/tmp/t28b.txt` (23.9 KB)
- `realization/one_more/order15/tmp/t28c.txt` (23.8 KB)
- `realization/one_more/order15/tmp/t2a.txt` (25.6 KB)
- `realization/one_more/order16_31/tmp/control.txt` (65.0 KB)
- `realization/one_more/order17c/tmp/fail1.txt` (79.4 KB)
- `realization/one_more/order17c/tmp/pert_t1.txt` (98.1 KB)
- `realization/one_more/order17c/tmp/pert_t2.txt` (98.1 KB)
- `realization/one_more/order17c/tmp/s35_a.txt` (79.4 KB)
- `realization/one_more/pattern/tmp/cv.txt` (4.0 KB)

### Other items

- item 4: `writeup/proof/short_proofs.aux`: LaTeX build file of writeup/proof/short_proofs.tex, which is being edited now (built today); left alone
- item 4: `writeup/proof/short_proofs.log`: LaTeX build file of writeup/proof/short_proofs.tex, which is being edited now (built today); left alone
- item 4: `writeup/proof/short_proofs.blg`: LaTeX build file of writeup/proof/short_proofs.tex, which is being edited now (built today); left alone
- item 4: `writeup/proof/short_proofs.out`: LaTeX build file of writeup/proof/short_proofs.tex, which is being edited now (built today); left alone
- item 4: `writeup/proof/short_proofs.bbl`: LaTeX build file of writeup/proof/short_proofs.tex, which is being edited now (built today); left alone
- item 5: `realization/checks/spancheck_tool_b/adv/empty_file.txt`: adversarial test input (empty file) read by code/run_adv.py
- item 5: `realization/checks/tools/spancheck/logs/cgpt_s62_p22_exact_P23.log`: empty, but cited by name in realization/checks/tools/spancheck/NOTES.md, realization/checks/spancheck_tool_b/CHECK.md
- item 5: `realization/parallel/high_order/logs/verifyQ_s57_p16_d16.log`: empty, but cited by name in realization/parallel/high_order/NOTES.md

### Items 6 and 7: candidates kept

Cited by name or by a matching pattern (tests 1-3): 209 files of item 6 and 3133 of item 7 (not listed). Kept as doubtful (tests 4-5) or not log files, by folder:

| folder | item | files | why kept | example |
|---|---|---|---|---|
| `analysis/certify18/logs` | 7 | 2 | name without extension or pattern | `tangent2_k156.log`: uncited by name, but the pattern `tan*.log` in an .md matches it |
| `analysis/certify19/logs/c3` | 7 | 4 | name without extension or pattern | `probe_k13786.log`: uncited by name, but the pattern `probe_*.log` in an .md matches it |
| `analysis/lower_bound/logs/ms` | 7 | 9 | not a log (data or script) | `runms_summary.txt`: in a logs/ folder but not a log (data or script) |
| `analysis/optlib_code/followup/out/s13_p9_reduced` | 7 | 7 | name without extension or pattern | `controller_cpu19.log`: uncited by name, but the pattern `control*.log` in an .md matches it |
| `analysis/sp912/logs/ws` | 7 | 4 | generic folder reference | `d1_7_8.log`: uncited by name, but analysis/sp912/REPORT.md mentions `logs/ws/` generically |
| `analysis/sp912/logs/ws` | 7 | 28 | not a log (data or script) | `cal1_lm.txt`: in a logs/ folder but not a log (data or script) |
| `cgpt/certify-17-20-23` | 7 | 13 | name without extension or pattern | `adjoint23.log`: uncited by name, but `adjoint23` (its name without extension) appears in an .md |
| `cgpt/exact-stage-gaps` | 7 | 1 | name without extension or pattern | `seed19.log`: uncited by name, but its stem `seed19` (script or run name) appears in cgpt/exact-stage-gaps/README.md |
| `cgpt/priority-work` | 7 | 1 | name without extension or pattern | `chain21.log`: uncited by name, but its stem `chain21` (script or run name) appears in cgpt/priority-work/README.md |
| `realization/block_count/logs/ws/r1` | 7 | 4 | generic folder reference | `adv_c44.log`: uncited by name, but realization/block_count/NOTES.md mentions `logs/ws/r1/` generically |
| `realization/cat10_theory` | 7 | 2 | name without extension or pattern | `relaxed_module.log`: uncited by name, but its stem `relaxed_module` (script or run name) appears in realization/cat10_theory/CONSTRAINTS.md |
| `realization/certify28/logs` | 7 | 3 | generic folder reference | `open28.log`: uncited by name, but realization/certify28/NOTES.md mentions `logs/` generically |
| `realization/certify29/logs` | 7 | 1 | generic folder reference | `open29s.log`: uncited by name, but realization/certify29/NOTES.md mentions `logs/` generically |
| `realization/checks/block_count_b/logs/ws` | 7 | 35 | generic folder reference | `B_Fhand_120.log`: uncited by name, but realization/checks/block_count_b/CHECK.md mentions `logs/ws/` generically |
| `realization/checks/cat10/logs` | 7 | 24 | generic folder reference | `IIIIres.log`: uncited by name, but realization/checks/cat10/CHECK_CAT10.md mentions `logs/` generically |
| `realization/checks/cert15` | 7 | 7 | name without extension or pattern | `controls15.log`: uncited by name, but the pattern `control*.log` in an .md matches it |
| `realization/checks/certified_numerics_b/logs` | 6 | 2 | generic folder reference | `run2.out`: uncited by name, but realization/checks/certified_numerics_b/CHECK.md mentions `logs/` generically |
| `realization/checks/certify28_a/logs` | 7 | 1 | generic folder reference | `own_pred_first.log`: uncited by name, but realization/checks/certify28_a/CHECK.md mentions `logs/` generically |
| `realization/checks/certify28_b/logs` | 7 | 3 | generic folder reference | `c28_fixed_try1.log`: uncited by name, but realization/checks/certify28_b/CHECK.md mentions `logs/` generically |
| `realization/checks/certify29_a/logs` | 7 | 5 | generic folder reference | `export_c29s.log`: uncited by name, but realization/checks/certify29_a/CHECK.md mentions `logs/` generically |
| `realization/checks/certify30_a/logs` | 7 | 1 | generic folder reference | `seq34.log`: uncited by name, but realization/checks/certify30_a/CHECK.md mentions `logs/` generically |
| `realization/checks/certify30_b/logs` | 7 | 1 | generic folder reference | `after.log`: uncited by name, but realization/checks/certify30_b/CHECK.md mentions `logs/` generically |
| `realization/checks/certify_strategy_a/logs` | 7 | 7 | generic folder reference | `chk_Y32a_120.log`: uncited by name, but realization/checks/certify_strategy_a/CHECK.md mentions `logs/` generically |
| `realization/checks/cgpt_exact33_34_b/logs` | 6 | 54 | generic folder reference | `claim_A33t_1.time`: uncited by name, but realization/checks/cgpt_exact33_34_b/NOTES.md mentions `logs/` generically |
| `realization/checks/cgpt_exact33_34_b/logs` | 7 | 51 | generic folder reference | `claim_A33t_1.log`: uncited by name, but realization/checks/cgpt_exact33_34_b/NOTES.md mentions `logs/` generically |
| `realization/checks/cgpt_orders33_37_b/logs` | 6 | 68 | generic folder reference | `claim_s127.time`: uncited by name, but realization/checks/cgpt_orders33_37_b/NOTES.md mentions `logs/` generically |
| `realization/checks/cgpt_orders33_37_b/logs` | 7 | 56 | generic folder reference | `claim_s127.log`: uncited by name, but realization/checks/cgpt_orders33_37_b/NOTES.md mentions `logs/` generically |
| `realization/checks/cgpt_records28_32_b/logs` | 6 | 44 | generic folder reference | `claim_Z32s_120.time`: uncited by name, but realization/checks/cgpt_records28_32_b/NOTES.md mentions `logs/` generically |
| `realization/checks/cgpt_records28_32_b/logs` | 7 | 41 | generic folder reference | `claim_Z32s_120.log`: uncited by name, but realization/checks/cgpt_records28_32_b/NOTES.md mentions `logs/` generically |
| `realization/checks/cgpt_reduced33_38_a/logs/workstation` | 6 | 2 | generic folder reference | `status_core60.txt`: uncited by name, but realization/checks/cgpt_reduced33_38_a/NOTES.md mentions `logs/workstation/` generically |
| `realization/checks/cgpt_reduced33_38_a/logs/workstation` | 7 | 2 | generic folder reference | `b2_seed14.log`: uncited by name, but realization/checks/cgpt_reduced33_38_a/NOTES.md mentions `logs/workstation/` generically |
| `realization/checks/cgpt_reduced33_38_a/logs/workstation` | 7 | 2 | not a log (data or script) | `trees_status_core60.txt`: in a logs/ folder but not a log (data or script) |
| `realization/checks/cgpt_reduced33_38_b/logs` | 6 | 67 | generic folder reference | `claim_s126.time`: uncited by name, but realization/checks/cgpt_reduced33_38_b/NOTES.md mentions `logs/` generically |
| `realization/checks/cgpt_reduced33_38_b/logs` | 7 | 57 | generic folder reference | `claimx_s157.log`: uncited by name, but realization/checks/cgpt_reduced33_38_b/NOTES.md mentions `logs/` generically |
| `realization/checks/constants_diag_a/logs` | 7 | 1 | generic folder reference | `ws_l1bound.log`: uncited by name, but realization/checks/constants_diag_a/CHECK.md mentions `logs/` generically |
| `realization/checks/constants_diag_b/logs` | 7 | 1 | name without extension or pattern | `blkhalf.log`: uncited by name, but its stem `blkhalf` (script or run name) appears in realization/checks/constants_diag_b/CHECK.md |
| `realization/checks/dirk18_30_b/logs` | 7 | 1 | not a log (data or script) | `t6.jsonl`: in a logs/ folder but not a log (data or script) |
| `realization/checks/dirk18_30_b/logs/ws` | 7 | 8 | generic folder reference | `dirk_P17.log`: uncited by name, but realization/checks/dirk18_30_b/CHECK.md mentions `logs/ws/` generically |
| `realization/checks/dirk18_30_b/logs/ws` | 7 | 6 | not a log (data or script) | `dirk_P17.jsonl`: in a logs/ folder but not a log (data or script) |
| `realization/checks/dirk_low_c1_b/ms` | 6 | 16 | generic folder reference | `p5s4_free_c2c3_1000000007.time`: uncited by name, but realization/checks/dirk_low_c1_b/CHECK.md mentions `ms/` generically |
| `realization/checks/dirk_lower` | 7 | 6 | name without extension or pattern | `bounds_check.log`: uncited by name, but its stem `bounds_check` (script or run name) appears in realization/checks/dirk_lower/CHECK.md |
| `realization/checks/dirk_lower/singular_logs` | 7 | 55 | generic folder reference | `C4_O_00.log`: uncited by name, but realization/checks/dirk_lower/CHECK.md mentions `singular_logs/` generically |
| `realization/checks/dirk_lower2/logs` | 7 | 4 | name without extension or pattern | `lin16.log`: uncited by name, but its stem `lin16` (script or run name) appears in realization/checks/dirk_lower2/CHECK.md |
| `realization/checks/dirk_lower3a/logs` | 7 | 3 | name without extension or pattern | `cases3a.log`: uncited by name, but its stem `cases3a` (script or run name) appears in realization/checks/dirk_lower3a/CHECK.md |
| `realization/checks/dirk_order14_nonlinear` | 7 | 3 | name without extension or pattern | `certify_second.log`: uncited by name, but the pattern `certify_*.log` in an .md matches it |
| `realization/checks/dirk_order15` | 7 | 2 | name without extension or pattern | `certify_second.log`: uncited by name, but the pattern `certify_*.log` in an .md matches it |
| `realization/checks/dirk_order17_28/logs` | 7 | 1 | name without extension or pattern | `b.log`: uncited by name, but `b` (its name without extension) appears in an .md |
| `realization/checks/dirk_upper` | 7 | 1 | name without extension or pattern | `certify_algebraic.log`: uncited by name, but the pattern `certify_*.log` in an .md matches it |
| `realization/checks/eff_lower7_b` | 6 | 1 | name without extension or pattern | `orbit_b.time`: uncited by name, but `orbit_b` (its name without extension) appears in an .md |
| `realization/checks/effective_order_a` | 7 | 1 | name without extension or pattern | `hcount_check.log`: uncited by name, but its stem `hcount_check` (script or run name) appears in realization/checks/effective_order_a/CHECK.md |
| `realization/checks/erk_dirk_map_a` | 7 | 1 | name without extension or pattern | `symbolic_check.log`: uncited by name, but its stem `symbolic_check` (script or run name) appears in realization/checks/erk_dirk_map_a/CHECK.md |
| `realization/checks/explicit32_a` | 7 | 4 | name without extension or pattern | `forest_a_s23.log`: uncited by name, but the pattern `forest_*` in an .md matches it |
| `realization/checks/explicit33_b/jl/logs` | 7 | 1 | generic folder reference | `svd_rank.log`: uncited by name, but realization/checks/explicit33_b/CHECK.md mentions `jl/logs/` generically |
| `realization/checks/explicit33_b/logs` | 7 | 6 | generic folder reference | `fp_A33t_1d_K16.log`: uncited by name, but realization/checks/explicit33_b/CHECK.md mentions `logs/` generically |
| `realization/checks/explicit34_a/logs/ws` | 6 | 55 | generic folder reference | `forest_ctrl122.time`: uncited by name, but realization/checks/explicit34_a/NOTES.md mentions `logs/ws/` generically |
| `realization/checks/explicit34_a/logs/ws` | 7 | 44 | generic folder reference | `forest_ctrl122.log`: uncited by name, but realization/checks/explicit34_a/NOTES.md mentions `logs/ws/` generically |
| `realization/checks/explicit34_a/logs/ws` | 7 | 5 | not a log (data or script) | `cmp_dumps_e59.txt`: in a logs/ folder but not a log (data or script) |
| `realization/checks/explicit34_b/logs` | 7 | 20 | generic folder reference | `bookkeeping_59d.log`: uncited by name, but realization/checks/explicit34_b/CHECK.md mentions `logs/` generically |
| `realization/checks/extrap_picard_a/logs` | 7 | 2 | generic folder reference | `expansion_q8_control_mixed.log`: uncited by name, but realization/checks/extrap_picard_a/CHECK.md mentions `logs/` generically |
| `realization/checks/game_search2_a/logs` | 7 | 26 | generic folder reference | `chk10_regen.log`: uncited by name, but realization/checks/game_search2_a/CHECK.md mentions `logs/` generically |
| `realization/checks/growth11a/logs` | 7 | 3 | name without extension or pattern | `cases11.log`: uncited by name, but its stem `cases11` (script or run name) appears in realization/checks/growth11a/CHECK.md |
| `realization/checks/growth12a/logs` | 7 | 2 | name without extension or pattern | `cases12.log`: uncited by name, but its stem `cases12` (script or run name) appears in realization/checks/growth12a/CHECK.md |
| `realization/checks/growth9/logs` | 7 | 3 | name without extension or pattern | `exact_fields.log`: uncited by name, but the pattern `exact_*` in an .md matches it |
| `realization/checks/growth_measure_a/logs` | 7 | 86 | generic folder reference | `g_k10_B10_l0.5.log`: uncited by name, but realization/checks/growth_measure_a/CHECK.md mentions `logs/` generically |
| `realization/checks/h1_b/logs` | 7 | 1 | generic folder reference | `lap_own.log`: uncited by name, but realization/checks/h1_b/CHECK.md mentions `logs/` generically |
| `realization/checks/h1_lemmaIprime_b/logs` | 7 | 8 | generic folder reference | `fx_backchain_s11.log`: uncited by name, but realization/checks/h1_lemmaIprime_b/CHECK.md mentions `logs/` generically |
| `realization/checks/h1_next_t1_a/logs` | 7 | 3 | generic folder reference | `cc_formula.log`: uncited by name, but realization/checks/h1_next_t1_a/CHECK.md mentions `logs/` generically |
| `realization/checks/h1_next_t1_b/logs` | 7 | 2 | generic folder reference | `sweep_x1rand.log`: uncited by name, but realization/checks/h1_next_t1_b/CHECK.md mentions `logs/` generically |
| `realization/checks/hankel_b/logs` | 7 | 2 | generic folder reference | `curve_rank_exact.log`: uncited by name, but realization/checks/hankel_b/CHECK.md mentions `logs/` generically |
| `realization/checks/lift_play7_a/logs` | 7 | 8 | generic folder reference | `b10_3r.log`: uncited by name, but realization/checks/lift_play7_a/CHECK.md mentions `logs/` generically |
| `realization/checks/moderate_dirk` | 7 | 1 | name without extension or pattern | `series_test.log`: uncited by name, but the pattern `series_*` in an .md matches it |
| `realization/checks/nonlinear` | 7 | 5 | name without extension or pattern | `grid.log`: uncited by name, but its stem `grid` (script or run name) appears in realization/checks/nonlinear/CHECK.md |
| `realization/checks/nonneg_construct` | 7 | 10 | name without extension or pattern | `certify_own_6.log`: uncited by name, but the pattern `certify_*.log` in an .md matches it |
| `realization/checks/nonneg_order6` | 7 | 11 | name without extension or pattern | `b1_exact.log`: uncited by name, but its stem `b1_exact` (script or run name) appears in realization/checks/nonneg_order6/CHECK.md |
| `realization/checks/o14_branch1_a/logs` | 7 | 4 | generic folder reference | `fresh_modq2.log`: uncited by name, but realization/checks/o14_branch1_a/CHECK.md mentions `logs/` generically |
| `realization/checks/o14_branch1_b/logs` | 7 | 1 | generic folder reference | `ctl_encoding_b56.log`: uncited by name, but realization/checks/o14_branch1_b/CHECK.md mentions `logs/` generically |
| `realization/checks/o14_round4_a/logs` | 7 | 6 | generic folder reference | `rerun_quartic_round3.filtered`: uncited by name, but realization/checks/o14_round4_a/CHECK.md mentions `logs/` generically |
| `realization/checks/o14_round5_b/logs/ws` | 7 | 6 | generic folder reference | `curve_p.log`: uncited by name, but realization/checks/o14_round5_b/CHECK.md mentions `logs/ws/` generically |
| `realization/checks/order10_short/logs` | 7 | 3 | generic folder reference | `construct.log`: uncited by name, but realization/checks/order10_short/CHECK_ORDER10_SHORT.md mentions `logs/` generically |
| `realization/checks/order11/logs` | 7 | 6 | generic folder reference | `closure_controls.log`: uncited by name, but realization/checks/order11/CHECK_ORDER11.md mentions `logs/` generically |
| `realization/checks/order12/logs` | 7 | 10 | generic folder reference | `brute11.log`: uncited by name, but realization/checks/order12/CHECK_ORDER12.md mentions `logs/` generically |
| `realization/checks/order14_nonlinear` | 7 | 1 | name without extension or pattern | `certify_smaller.log`: uncited by name, but the pattern `certify_*.log` in an .md matches it |
| `realization/checks/order17_exact/logs` | 7 | 4 | name without extension or pattern | `a17_first.log`: uncited by name, but its stem `a17_first` (script or run name) appears in realization/checks/order17_exact/CHECK.md |
| `realization/checks/order22_exact/logs` | 7 | 11 | generic folder reference | `b22_controls.log`: uncited by name, but realization/checks/order22_exact/CHECK.md mentions `logs/` generically |
| `realization/checks/order8/logs` | 7 | 6 | generic folder reference | `extremal.log`: uncited by name, but realization/checks/order8/CHECK_ORDER8.md mentions `logs/` generically |
| `realization/checks/order9/logs` | 7 | 7 | generic folder reference | `char139.log`: uncited by name, but realization/checks/order9/CHECK_ORDER9.md mentions `logs/` generically |
| `realization/checks/orders16_21_exact/logs` | 7 | 7 | generic folder reference | `b21.log`: uncited by name, but realization/checks/orders16_21_exact/CHECK.md mentions `logs/` generically |
| `realization/checks/orders18_19_exact/logs` | 7 | 8 | generic folder reference | `audit.log`: uncited by name, but realization/checks/orders18_19_exact/CHECK.md mentions `logs/` generically |
| `realization/checks/orders20_23_exact/logs` | 7 | 18 | generic folder reference | `adj23.log`: uncited by name, but realization/checks/orders20_23_exact/CHECK.md mentions `logs/` generically |
| `realization/checks/orders24_25_exact/logs` | 7 | 14 | generic folder reference | `dump_24.log`: uncited by name, but realization/checks/orders24_25_exact/CHECK.md mentions `logs/` generically |
| `realization/checks/orders26_27_exact/logs` | 7 | 24 | generic folder reference | `authors_identities.log`: uncited by name, but realization/checks/orders26_27_exact/CHECK.md mentions `logs/` generically |
| `realization/checks/parallel_high_order_b/logs` | 7 | 2 | not a log (data or script) | `gbs12_control.txt`: in a logs/ folder but not a log (data or script) |
| `realization/checks/parallel_lower_a/logs` | 7 | 2 | not a log (data or script) | `time1.txt`: in a logs/ folder but not a log (data or script) |
| `realization/checks/parallel_p9_b/logs` | 7 | 4 | generic folder reference | `polish_d10_k0.log`: uncited by name, but realization/checks/parallel_p9_b/CHECK.md mentions `logs/` generically |
| `realization/checks/parallel_p9_b/ms` | 6 | 11 | generic folder reference | `full_p4_w111.out`: uncited by name, but realization/checks/parallel_p9_b/CHECK.md mentions `ms/` generically |
| `realization/checks/parallel_p9_b/ms` | 7 | 10 | generic folder reference | `full_p4_w211.log`: uncited by name, but realization/checks/parallel_p9_b/CHECK.md mentions `ms/` generically |
| `realization/checks/real_certificates_a/logs` | 6 | 1 | generic folder reference | `run_all.out`: uncited by name, but realization/checks/real_certificates_a/CHECK.md mentions `logs/` generically |
| `realization/checks/real_certificates_a/logs` | 7 | 2 | generic folder reference | `count_patterns.log`: uncited by name, but realization/checks/real_certificates_a/CHECK.md mentions `logs/` generically |
| `realization/checks/real_certificates_a/logs/v1` | 7 | 8 | generic folder reference | `cor4_lin16_s25_2_k3.log`: uncited by name, but realization/checks/real_certificates_a/CHECK.md mentions `logs/v1/` generically |
| `realization/checks/real_certificates_b/logs` | 7 | 3 | generic folder reference | `batch2.log`: uncited by name, but realization/checks/real_certificates_b/CHECK.md mentions `logs/` generically |
| `realization/checks/recipe_enum_b/logs` | 7 | 38 | generic folder reference | `batch1.log`: uncited by name, but realization/checks/recipe_enum_b/CHECK.md mentions `logs/` generically |
| `realization/checks/relaxed_games_a/logs` | 7 | 1 | generic folder reference | `run5.log`: uncited by name, but realization/checks/relaxed_games_a/CHECK.md mentions `logs/` generically |
| `realization/checks/relaxed_games_b/logs` | 7 | 8 | generic folder reference | `cex1.log`: uncited by name, but realization/checks/relaxed_games_b/CHECK.md mentions `logs/` generically |
| `realization/checks/relaxed_games_b/logs` | 7 | 4 | not a log (data or script) | `cex1.sh`: in a logs/ folder but not a log (data or script) |
| `realization/checks/rkn_order10_b/logs` | 7 | 27 | generic folder reference | `ref_1250_SE_fix3_shift1e-3.log`: uncited by name, but realization/checks/rkn_order10_b/CHECK.md mentions `logs/` generically |
| `realization/checks/rkn_order7_b/logs` | 7 | 1 | not a log (data or script) | `author_files.txt`: in a logs/ folder but not a log (data or script) |
| `realization/checks/rkn_order8_a/ws` | 7 | 1 | generic folder reference | `sN47k2bb_65521.log`: uncited by name, but realization/checks/rkn_order8_a/CHECK.md mentions `ws/` generically |
| `realization/checks/seff7_a/runs` | 7 | 10 | generic folder reference | `c_control66.log`: uncited by name, but realization/checks/seff7_a/CHECK.md mentions `runs/` generically |
| `realization/checks/seff7_b/runs` | 6 | 20 | generic folder reference | `cref_L3.out`: uncited by name, but realization/checks/seff7_b/CHECK.md mentions `runs/` generically |
| `realization/checks/short_proofs_upper` | 7 | 1 | name without extension or pattern | `test_text.log`: uncited by name, but its stem `test_text` (script or run name) appears in realization/checks/short_proofs_upper/CHECK.md |
| `realization/checks/spancheck_tool_a/logs` | 7 | 2 | generic folder reference | `compare_crt.log`: uncited by name, but realization/checks/spancheck_tool_a/CHECK.md mentions `logs/` generically |
| `realization/checks/subgroup_BD_a` | 7 | 8 | name without extension or pattern | `check_butcher_C_a.log`: uncited by name, but its stem `check_butcher_C_a` (script or run name) appears in realization/checks/subgroup_BD_a/CHECK.md |
| `realization/checks/tools/spancheck/logs` | 6 | 2 | generic folder reference | `bruteforce_all.time`: uncited by name, but realization/checks/tools/spancheck/README.md mentions `logs/` generically |
| `realization/checks/tools/spancheck/logs` | 7 | 1 | generic folder reference | `cgpt_s58_p21_exact_P22.log`: uncited by name, but realization/checks/tools/spancheck/README.md mentions `logs/` generically |
| `realization/checks/tools/spancheck/logs/after_corrections` | 7 | 1 | generic folder reference | `cgpt_s58_p21_exact_P22.log`: uncited by name, but realization/checks/tools/spancheck/README.md mentions `logs/after_corrections/` generically |
| `realization/checks/zhang_review_b/logs` | 7 | 2 | generic folder reference | `dirk_json_scan.log`: uncited by name, but realization/checks/zhang_review_b/CHECK.md mentions `logs/` generically |
| `realization/checks/zhang_review_b/logs` | 7 | 2 | not a log (data or script) | `negctrl_s19_small_a10_3_plus1e-20.txt`: in a logs/ folder but not a log (data or script) |
| `realization/constants_diag/res1` | 7 | 3 | generic folder reference | `scen_all_S80.log`: uncited by name, but realization/constants_diag/NOTES.md mentions `res1/` generically |
| `realization/diag32/logs` | 7 | 12 | generic folder reference | `forest_erk32_115_Z32s_120d.log`: uncited by name, but realization/diag32/NOTES.md mentions `logs/` generically |
| `realization/dirk/low_c1/logs` | 6 | 6 | generic folder reference | `n14c.done`: uncited by name, but realization/dirk/low_c1/NOTES.md mentions `logs/` generically |
| `realization/dirk/low_c1/logs` | 7 | 36 | generic folder reference | `ns_p5s4_00.25100.1_seed704.log`: uncited by name, but realization/dirk/low_c1/NOTES.md mentions `logs/` generically |
| `realization/dirk/order14_nonlinear/logs` | 7 | 4 | generic folder reference | `certify_second.log`: uncited by name, but realization/dirk/order14_nonlinear/NOTES.md mentions `logs/` generically |
| `realization/dirk/order15/logs` | 7 | 7 | generic folder reference | `cat_lin15.log`: uncited by name, but realization/dirk/order15/NOTES.md mentions `logs/` generically |
| `realization/dirk/order16b/logs` | 7 | 2 | generic folder reference | `build_first.log`: uncited by name, but realization/dirk/order16b/NOTES.md mentions `logs/` generically |
| `realization/dirk/order17/logs` | 7 | 2 | generic folder reference | `build_first.log`: uncited by name, but realization/dirk/order17/NOTES.md mentions `logs/` generically |
| `realization/dirk/order17_28/logs` | 7 | 1 | name without extension or pattern | `count_mod.log`: uncited by name, but its stem `count_mod` (script or run name) appears in realization/dirk/order17_28/NOTES.md |
| `realization/dirk/order18/logs` | 7 | 3 | generic folder reference | `series_lin_a.log`: uncited by name, but realization/dirk/order18/NOTES.md mentions `logs/` generically |
| `realization/dirk/order18/logs` | 7 | 2 | not a log (data or script) | `joint_zeros.txt`: in a logs/ folder but not a log (data or script) |
| `realization/dirk/order18_30/logs` | 7 | 2 | not a log (data or script) | `dump_K9_13stages_P17.txt`: in a logs/ folder but not a log (data or script) |
| `realization/dirk/order21/logs` | 7 | 3 | not a log (data or script) | `left_ends_43.txt`: in a logs/ folder but not a log (data or script) |
| `realization/dirk/order21b/logs` | 7 | 5 | generic folder reference | `build_s43_second.log`: uncited by name, but realization/dirk/order21b/NOTES.md mentions `logs/` generically |
| `realization/dirk/order21b/logs` | 7 | 4 | not a log (data or script) | `joint_visible_zeros_43.txt`: in a logs/ folder but not a log (data or script) |
| `realization/dirk/order22/logs` | 7 | 1 | generic folder reference | `visible_left_47.log`: uncited by name, but realization/dirk/order22/NOTES.md mentions `logs/` generically |
| `realization/dirk/order22/logs` | 7 | 2 | not a log (data or script) | `joint_zero_47_first.txt`: in a logs/ folder but not a log (data or script) |
| `realization/dirk/upper` | 7 | 10 | name without extension or pattern | `dbuild.log`: uncited by name, but its stem `dbuild` (script or run name) appears in realization/dirk/upper/NOTES.md |
| `realization/effective_order/hankel/logs` | 7 | 1 | generic folder reference | `exact_checks.log`: uncited by name, but realization/effective_order/hankel/NOTES.md mentions `logs/` generically |
| `realization/explicit33/logs` | 7 | 78 | generic folder reference | `A33a_1.hp0.log`: uncited by name, but realization/explicit33/NOTES.md mentions `logs/` generically |
| `realization/explicit34/logs` | 7 | 35 | generic folder reference | `B34a_1.buildd.log`: uncited by name, but realization/explicit34/NOTES.md mentions `logs/` generically |
| `realization/game_search2/logs` | 7 | 11 | name without extension or pattern | `lift8.log`: uncited by name, but its stem `lift8` (script or run name) appears in realization/game_search2/NOTES.md |
| `realization/growth9/logs` | 7 | 11 | generic folder reference | `closure_test.log`: uncited by name, but realization/growth9/NOTES.md mentions `logs/` generically |
| `realization/h1_t1/logs` | 7 | 4 | generic folder reference | `num_x1d7n3.log`: uncited by name, but realization/h1_t1/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit/candidates` | 7 | 12 | generic folder reference | `run3_7_7.log`: uncited by name, but realization/moderate/explicit/NOTES.md mentions `candidates/` generically |
| `realization/moderate/explicit10/logs` | 7 | 31 | generic folder reference | `P29E_5.log`: uncited by name, but realization/moderate/explicit10/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit11/logs` | 7 | 21 | generic folder reference | `RTt_1.build.log`: uncited by name, but realization/moderate/explicit11/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit12/logs` | 7 | 28 | generic folder reference | `P29E_7.log`: uncited by name, but realization/moderate/explicit12/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit13/logs` | 7 | 4 | generic folder reference | `b28p_1.log`: uncited by name, but realization/moderate/explicit13/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit18two/logs` | 7 | 3 | generic folder reference | `build_s39_first.log`: uncited by name, but realization/moderate/explicit18two/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit19two/logs` | 7 | 2 | generic folder reference | `build_s43_first.log`: uncited by name, but realization/moderate/explicit19two/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit19two/logs` | 7 | 1 | not a log (data or script) | `e8zeros_46.txt`: in a logs/ folder but not a log (data or script) |
| `realization/moderate/explicit2/logs` | 7 | 40 | generic folder reference | `contin49_2.log`: uncited by name, but realization/moderate/explicit2/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit20b/logs` | 7 | 2 | generic folder reference | `forest_s20_47_a.log`: uncited by name, but realization/moderate/explicit20b/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit3/logs` | 7 | 19 | generic folder reference | `build22_a.log`: uncited by name, but realization/moderate/explicit3/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit32/logs` | 7 | 9 | generic folder reference | `Y32a_2.buildd.log`: uncited by name, but realization/moderate/explicit32/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit4/logs` | 7 | 15 | generic folder reference | `build_erk27_86_a.log`: uncited by name, but realization/moderate/explicit4/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit4/logs/search` | 7 | 4 | generic folder reference | `k13a.log`: uncited by name, but realization/moderate/explicit4/NOTES.md mentions `logs/search/` generically |
| `realization/moderate/explicit5/logs` | 7 | 8 | generic folder reference | `forest_erk24_66_a.log`: uncited by name, but realization/moderate/explicit5/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit6/logs` | 7 | 24 | generic folder reference | `forest_erk23_61_a.log`: uncited by name, but realization/moderate/explicit6/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit7/logs` | 7 | 19 | generic folder reference | `chk11c.log`: uncited by name, but realization/moderate/explicit7/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit8/logs` | 7 | 24 | generic folder reference | `A25a_1.build.log`: uncited by name, but realization/moderate/explicit8/NOTES.md mentions `logs/` generically |
| `realization/moderate/explicit9/logs` | 7 | 15 | generic folder reference | `a23a.log`: uncited by name, but realization/moderate/explicit9/NOTES.md mentions `logs/` generically |
| `realization/nonlinear/build` | 7 | 5 | generic folder reference | `build_large2.log`: uncited by name, but realization/nonlinear/COMPARISON.md mentions `build/` generically |
| `realization/one_more/order12_nonlinear/logs` | 7 | 3 | not a log (data or script) | `zeros_nl_a.txt`: in a logs/ folder but not a log (data or script) |
| `realization/one_more/order12_opt/logs` | 7 | 7 | generic folder reference | `mid_2.log`: uncited by name, but realization/one_more/order12_opt/NOTES.md mentions `logs/` generically |
| `realization/one_more/order13_14_opt/logs` | 7 | 6 | generic folder reference | `F4_eval.log`: uncited by name, but realization/one_more/order13_14_opt/NOTES.md mentions `logs/` generically |
| `realization/one_more/order13_14_opt/logs` | 7 | 2 | not a log (data or script) | `z28b.txt`: in a logs/ folder but not a log (data or script) |
| `realization/one_more/order14_24_branches/b1/demo` | 6 | 2 | generic folder reference | `demo_raw.out`: uncited by name, but realization/one_more/order14_24_branches/NOTES.md mentions `b1/demo/` generically |
| `realization/one_more/order14_24_branches/bb/logs` | 7 | 4 | generic folder reference | `check_state_identities.log`: uncited by name, but realization/one_more/order14_24_branches/NOTES.md mentions `bb/logs/` generically |
| `realization/one_more/order14_nonlinear2/logs` | 7 | 8 | generic folder reference | `check_trees_first.log`: uncited by name, but realization/one_more/order14_nonlinear2/NOTES.md mentions `logs/` generically |
| `realization/one_more/order15/logs` | 7 | 2 | name without extension or pattern | `identities29.log`: uncited by name, but its stem `identities29` (script or run name) appears in realization/one_more/order15/NOTES.md |
| `realization/one_more/order16/logs` | 7 | 2 | name without extension or pattern | `linear31_usable.log`: uncited by name, but its stem `linear31_usable` (script or run name) appears in realization/one_more/order16/NOTES.md |
| `realization/one_more/order16_31/logs` | 7 | 1 | generic folder reference | `linear31_usable.log`: uncited by name, but realization/one_more/order16_31/NOTES.md mentions `logs/` generically |
| `realization/one_more/order17c/logs` | 7 | 9 | generic folder reference | `forest_s35_a.log`: uncited by name, but realization/one_more/order17c/NOTES.md mentions `logs/` generically |
| `realization/one_more/pattern` | 7 | 1 | name without extension or pattern | `split_test.log`: uncited by name, but its stem `split_test` (script or run name) appears in realization/one_more/pattern/NOTES.md |
| `realization/parallel/conjecture/ws_logs/logs` | 6 | 3 | name without extension or pattern | `calA.out`: uncited by name, but its stem `calA` (script or run name) appears in realization/parallel/conjecture/NOTES.md |
| `realization/parallel/extrap_picard/logs` | 7 | 1 | generic folder reference | `verify_odd_R8.log`: uncited by name, but realization/parallel/extrap_picard/NOTES.md mentions `logs/` generically |
| `realization/parallel/high_order/logs/testers` | 7 | 12 | generic folder reference | `tst_forest_s51_p15_d15.log`: uncited by name, but realization/parallel/high_order/NOTES.md mentions `logs/testers/` generically |
| `realization/parallel/p9/ms` | 6 | 5 | generic folder reference | `p5_w1111_P65521.ms.out`: uncited by name, but realization/parallel/p9/NOTES.md mentions `ms/` generically |
| `realization/quadratic/construct` | 7 | 10 | name without extension or pattern | `bases.log`: uncited by name, but `bases` (its name without extension) appears in an .md |
| `realization/real_certificates/logs` | 7 | 5 | name without extension or pattern | `batch2.log`: uncited by name, but its stem `batch2` (script or run name) appears in realization/real_certificates/NOTES.md |
| `realization/relaxed_games/logs` | 7 | 8 | generic folder reference | `h1s.log`: uncited by name, but realization/relaxed_games/NOTES.md mentions `logs/` generically |
| `realization/relaxed_games/logs` | 7 | 1 | not a log (data or script) | `slack1.txt`: in a logs/ folder but not a log (data or script) |
| `realization/rkn/order7/logs` | 7 | 10 | generic folder reference | `cert_run1_E12.log`: uncited by name, but realization/rkn/order7/NOTES.md mentions `logs/` generically |
| `search/structured_ns/logs` | 7 | 3 | generic folder reference | `log_nsgeo_stepanov15_p10_k0-1200.txt`: uncited by name, but search/structured_ns/README.md mentions `logs/` generically |
| `writeup/linear_spine` | 7 | 1 | name without extension or pattern | `example.log`: uncited by name, but `example` (its name without extension) appears in an .md |

## Verification after deletion

- 3591 files removed (711 tracked, 2880 untracked), 536,572,606 bytes (511.7 MB) apparent size; no planned path was missing.
- `git ls-files -d` lists 713 files: the 711 above and 2 deleted earlier by someone else (`cgpt/order15-extension-test.py`, `cgpt/order15-stage-replacement.py`).
- No `__pycache__/` or `.DS_Store` remains outside the excluded folders; the 110 kept tableau-like files are still in place (34 `tmp/` folders, counting nested ones, now hold only those).
