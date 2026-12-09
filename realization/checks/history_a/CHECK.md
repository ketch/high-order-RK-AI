# Check of the history-animation data (`figures/history/`), checker a

Date: 2026-12-09. Checked: `events.csv` (526 rows, 133 groups of event/kind/date), `formulas.csv` (18 rows),
`schedule.csv`, `README.md`, `SOURCES.md`, `make_animation.py`. I worked row by row against the cited sources and
did not coordinate with the other checker. I modified no existing file. The exception: running
`make_animation.py --stills-only`, as asked, rewrote `figures/history/stills/*.png`.

## Verdicts by group

| group | rows | how checked | verdict |
|---|---|---|---|
| Classical, primary=yes: Butcher 1964, 1965, 1975, 1985; Shanks 1966; Curtis 1970, 1975; Cooper–Verner 1972; Hairer 1978; Verner 1978; Khashin 2009; Stepanov 2025 | ~140 | read the PDFs in `literature/` (pdftotext) at the cited place: number, order, kind, received date, journal year | all correct (details below) |
| Classical, primary=no: Kutta 1901, Nyström 1925, Huťa 1956, Verner 1969, Ceschino–Kuntzmann 1963, Fehlberg 1968, Verner 1996, s ≥ p | ~37 | secondary sources: Butcher–Wanner 1996 Table 2, Butcher 1964 p. 180, HNW I pp. 178–180, Khashin preprint Sec. 4.4 | all supported by the cited secondary source |
| Ono 2006, Feagin 2009 (low/medium, primary=no) | 2 | — | not checked (no source available to me) |
| arXiv / Zenodo dates (Zhang 2019, Stepanov 2025, Moenius 2026a, b) | 4 + 2 formulas | arXiv abstract pages (v1 times), Zenodo API (`created`) | all four times correct to the second |
| D. K. Zhang (RKResearch) | 48 rows + formula `zhang_b9d675c` | GitHub API (the full clone failed: "early EOF"): commit lists of both READMEs, every version of both tables parsed (`zhang_tables.py`, `zhang_tables.log`) | all hashes, author dates (UTC-8) and table changes correct; `b9d675c` files state ⌈3r/2⌉ from effective order 11 over any nonzero commutative ring; last commit 75bf5a6 = 2026-12-07 23:38 UTC-8 correct |
| high-order-RK-AI (FINDINGS) | 106 distinct (row, commit) citations, all checked by script; item text read for all 70 event groups (all captioned ones and all ChatGPT ones) | `findings_first.py` walks all 202 commits of `FINDINGS.md`; `compare_ours.py`; `item_text.py` → `items_dump*.txt` | 101 correct as cited; 3 cite the commit where the heading changed to an existence proof (items 67, 71, 74), and 1 cites a commit where item 17 changed to 20 stages, all as SOURCES.md states; **2 rows wrong (see below)** |
| `check_zhang11` (commit 6691a04) | 1 | `git show` | correct (comparator accepts Zhang's Lean solution); see note 3 |
| Cited files of our rows | 99 file citations | `cited_files.py` | all exist at the cited commit, except the `hp130` files of item 17 (added 2026-12-03 12:33, d4d3295; the method files themselves exist at 9507b83/298754e), and the text "as drawn in figures/stage_bounds_large.py" (a description, not a path) |
| formulas.csv | 18 | each against the source; evaluated by hand at several orders | correct except `findings_29` (range, see below); see note 2 on `verner1978` |
| Last frame | — | `make_animation.py --stills-only` ran (1.2 s) and passed its final check; my own computation from events.csv (`final_state.py`) | agrees with README.md (orders 9–31, the `*` orders 28–31, exact 94/100/106/116) and `figures/lower_bounds.txt` (12–31); orders 1–8: 1, 2, 3, 4, 6, 7, 9, 11 |
| make_animation.py: no data | — | read in full | no numbers, dates or captions of results; only style constants, layout offsets, legend texts, the display time zone UTC+3, FPS, the 3-s cap on holds and the 0.2-s minimum zoom (both documented in README.md but not in schedule.csv) |

## Rows found wrong or unsupported

1. **`findings_55_2efbafe` (events.csv lines 362–390, 29 rows, orders 3–31; caption and note).** The stage counts are
   exactly `figures/stage_bounds.construction(p)` (`construction_counts.log`). That function asserts 932 stages at p = 100.
   That is the count of item 55 as first committed (a23c558, 2026-12-08T00:57:01+03:00; see also
   `realization/checks/nonlinear/CHECK.md` line 117: "proof ... 932"). Commit 2efbafe (01:57:10) is the one that
   *lowered* the count ("896 instead of 932 stages at p = 100", item 56 addendum). So the note "with the improvement of commit
   2efbafe" and the SOURCES.md sentence "the final counts are used from that commit on" are wrong. Also, the source text
   "FINDINGS item 55 (first in commit 2efbafe)" is wrong: item 55 first appears in a23c558.
   **Correction:** date 2026-12-08T00:57:01+03:00, commit a23c558, keep the values (they are the a23c558 counts).
   Alternatively, keep 01:57 and replace the values with the lowered counts. No checked program computes those here.
   The plot does not change: these general rows are never the minimum at any order. Only the caption appears one hour later.
2. **`findings_29` lower-bound rows at orders 21–31 (events.csv, 11 rows) and formula `findings_29`.** At the cited
   commit 0e60cd3 (2026-12-04T15:53:25+03:00), item 29 proves s ≥ p+4 only for 9 ≤ p ≤ 20 ("so s >= p+4 for 9 <= p <= 20.
   **All n** ... open"). "Every p ≥ 9" first appears in 8cbc119 (2026-12-04T17:49:40+03:00).
   **Correction:** rows for p = 21–31 dated 2026-12-04T17:49:40+03:00, commit 8cbc119; formula `findings_29` with
   p_to = 20 at 15:53 and a second row (p ≥ 9) at 17:49. The formula's own note already says so; the CSV data do not.
   The picture does not change, because at that time the largest order shown is 20.

## Notes (not errors)

1. Shanks 1966: the paper itself says (p. 35) that Formula (20) = (8-12) has its order "in the traditional sense". Formula (19) = (7-9)
   has its order only "from the new viewpoint" (approximate). This supports the row and the decision in SOURCES.md not to use (7-9).
   It is stronger than "coefficients not checked".
2. `verner1978`: the Corollary on p. 776 says "for p > 10"; the text on p. 772 says "for p ≥ 10". At p = 10 Table 2 gives
   s = 20 = (p²−7p+10)/2, so the formula is right either way.
3. `check_zhang11`: the Lean build and axiom check of Zhang's order-11 theorems, with the numerical check of the 17-stage witness,
   were recorded 21 minutes earlier (9bc1b0a, 17:58:25). 6691a04 adds the comparator run. Either date is defensible.
4. HNW I (p. 180) cites Verner (1971) for 9-stage methods of order 7. The row uses Butcher's 1965 announcement, so the
   date is unaffected.
5. Butcher 1965 also covers N(6) = 7 (Thm 1). The rows p+1 for p ≥ 5 include order 6 with 7, correct.
6. README.md lists 0.067 s per frame for the last two segments; schedule.csv says 0.07 and 0.06. Both round to 2 frames at
   30 fps, so the README value is the effective one.

## Not checked

- Ono 2006 and Feagin 2009 (no source available here; both already marked low/medium, primary=no).
- Page numbers of Khashin's CAMQ paper (only the 2010 preprint is available; it links CAMQ vol. 17 no. 3).
- Butcher 2016, Thm 324A (the s ≥ p rows are confirmed by Butcher 1964 p. 180 instead).
- Whether the FINDINGS results themselves are correct; I checked only that the rows match the items and dates.
- The MP4 (not rendered; no ffmpeg on the laptop). Only the stills and the final-state check.

## Files

Scripts and logs in this folder: `findings_first.py` (→ `findings_first.json`), `compare_ours.py` (→ `compare_ours.log`),
`item_text.py` (→ `items_dump.txt`, `items_dump2.txt`), `cited_files.py` (→ `cited_files.log`), `final_state.py`
(→ `final_state.log`), `construction_counts.py` (→ `construction_counts.log`), `zhang_tables.py` (→ `zhang_tables.log`;
it reads the README versions fetched with `gh api repos/dzhang314/RKResearch/contents/...?ref=<sha>` into `ub/` and `lb/`,
kept in the scratchpad only), `commits_upper-bounds.txt`, `commits_lower-bounds.txt`.
