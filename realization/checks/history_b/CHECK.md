# Check B of the history animation (`figures/history/`), 2026-12-09

Independent checker (Claude). I built my own timeline from the sources and only then read `events.csv`. I had
already read `SOURCES.md` for the dating rule, so I was not blind to its summary table of classical results. I
did not read `realization/checks/history_a/`. No existing file was changed.

## Method

1. **Classical literature.** Text extracted from the PDFs in `literature/`; the extracts are kept outside the
   repository because the papers are copyrighted. What I confirmed in each source:
   - Butcher 1964 (received 1963-10-28), p. 180: N(p) = p for p <= 4. A 6-stage order-5 method (Kutta, corrected
     by Nyström); Huťa's 8-stage order-6 methods. The paper proves N(5) > 5 and N(6) <= 7, and N(6) = 6 stays open.
   - Butcher 1965 (received 1964-10-27): Thm 1 gives s >= p+1 for p >= 5, and Thm 2 gives s >= p+2 for p >= 7.
     He announces a 9-stage method of order 7 ("the author has found such a process").
   - Shanks 1966: Formulas (7-9), (8-10) and (8-12). Some of his formulas satisfy the order conditions only
     approximately (Sec. 7). Curtis 1970 (p. 269) cites the 12-evaluation formula of order 8.
   - Curtis 1970 (received 1970-02-19): order 8 with 11 stages.
   - Cooper and Verner 1972 (received 1970-07-02): 11-stage methods of order 8, and 2s <= p^2-7p+14 for p >= 8.
   - Curtis 1975 (received 1974-03-15): order 10 with 18 stages. Its table lists order 7 with 9 stages as
     "Butcher (unpublished)".
   - Butcher 1975 (received 1974-02-05), Thm 1.1: s >= p+n+1 for p >= u_n, with u = 5, 7, 11, 17, 25, 37. At
     order 8 this gives at least 10 stages, and at order 11 between 14 and 29.
   - Hairer 1978 (received 1976-10-18): order 10 with 17 stages.
   - Verner 1978 (received 1976-06-29): Table 1 gives the attained value 14 at order 9 and the lower bound 11.
     p. 776 gives s <= (p^2-7p+10)/2 for p >= 10.
   - Butcher 1985: s >= p+3 for p >= 8, and s_min(8) = 11.
   - Khashin (preprint): a numerical 13-stage method of order 9, against 15 stages before (Verner 1996).
   - Stepanov 2025: order 10 with 15 stages.
   - Butcher and Wanner 1996, Table 2: the sequence of high-order methods, including "Cooper and Verner 1972
     (announced 1969 in J.H. Verner Thesis)".
   - HNW I, p. 178: Ceschino and Kuntzmann 1963, p. 89, answered the 5-stage, order-5 question independently.

   arXiv and Zenodo times (fetched 2026-12-09):
   - Zhang, arXiv:1911.00318v1: 2019-10-30 05:18:24 UTC.
   - Stepanov, arXiv:2504.17329v1: 2025-04-24 07:45:51 UTC.
   - Moenius, Zenodo 23874041: created 2026-11-02T01:53:07 UTC.
   - Moenius, Zenodo 24887326: created 2026-12-06T06:47:57 UTC.

   All four agree with `events.csv` and `formulas.csv`.
2. **Zhang's RKResearch** (cloned 2026-12-09 into the scratchpad, 6418 commits). `zhang_tables.py` walks every
   commit (with `--follow`) of `ai-generated/upper-bounds/README.md` (ERK column) and
   `ai-generated/lower-bounds/README.md` (ERK entry of the ordered-field column). Output: `zhang_tables.log`.
3. **This repository.** `findings_dates.py` gives, for each FINDINGS item, the author date of its first commit and
   of every later change of its heading (`findings_dates.log`). I read the items that change ERK bounds (17-166).
4. **My timeline** is `my_timeline.py`: 111 results, each with a time, a kind (L, E, N), the stages by order, and
   the source. The kinds are L = lower bound, E = exact method (including those stated by Zhang) and
   N = numerical method. It is summarized below.
5. **Comparison.** `compare.py` computes the plotted state from both timelines and compares them at every
   breakpoint of either (`compare.log`). The state is, for each order 1-31, the lower bound (carried up to higher
   orders), the best exact method and the best numerical method (both carried down to lower orders).
   `tables_vs_events.py` (`tables_vs_events.log`) takes every commit of `stage_bounds.md` (108) and `README.md`
   (78) and tests whether the table was ever ahead of the state from `events.csv` at the commit's author time. If
   it were, an event would be dated too late.
6. **Stills.** I copied the script, the three CSV files, `README.md` and `figures/lower_bounds.txt` to the
   scratchpad and ran `make_animation.py --stills-only` there. The script always writes into `stills/` next to
   itself, so I did not run it in place. It ran in 1.2 s, and the comparison with README passed. All 14 PNGs are
   byte-identical to the author's `figures/history/stills/`. I looked at four of them: 1978, 2026-11-24,
   2026-12-08 11:40 and the final frame.

## My timeline (changes of plotted values)

Classical, by publication year:

| year | result |
|---|---|
| 1901 | Lower bound s >= p. Orders 1-4 with p stages; order 5 with 6 (Kutta, corrected by Nyström 1925). |
| 1956 | Order 6 with 8 stages (Huťa, secondary source). |
| 1963 | Order 5 needs 6 (Ceschino and Kuntzmann; HNW only). |
| 1964 | Order 5 needs 6; order 6 with 7 stages (Butcher). |
| 1965 | Lower bounds p+1 for p >= 5 and p+2 for p >= 7; order 7 with 9 stages (announcement). |
| 1966 | Order 8 with 12 stages (Shanks). |
| 1969 | Order 8 with 11 stages (Verner's thesis, secondary source; Curtis 1970). |
| 1972 | (p^2-7p+14)/2 stages for every p >= 8 (Cooper and Verner). |
| 1975 | Order 10 with 18 stages (Curtis). Lower bounds p+3 for p >= 11, p+4 for p >= 17, p+5 for p >= 25 (Butcher). |
| 1978 | Order 10 with 17 stages (Hairer). Order 9 with 14 stages, and (p^2-7p+10)/2 for p >= 10 (Verner). |
| 1985 | Lower bound p+3 for p >= 8 (Butcher). |
| 2006 | Order 12 with 25 stages (Ono; I did not include Feagin 2012). |
| 2009 | Order 9 with 13 stages, numerical (Khashin). Order 14 with 35 stages (Feagin; 2009 or 2012). |
| 2019-10-30 | Order 10 with 16 stages, numerical (Zhang). |
| 2025-04-24 | Order 10 with 15 stages (Stepanov). |
| 2026-11-02 | Order 9 with 13 stages, exact coefficients (Moenius). |

Zhang, author dates in UTC-8:

| date | upper bounds (stated methods) | lower bounds |
|---|---|---|
| 11-23 15:42 | 1, 2, 3, 4, 6, 7, 9, 11, 13, 15, 18, 21, 23, 26, 31, 34, 38, 42, 47, 51 at orders 1-20 | 1, 2, 3, 4, 6, 7, 9, 11, 13, 14, 16, 18, 20, 21, 23, 25, 27, 29, 30, 32 |
| 11-23 17:21 | 46 at order 19 | |
| 11-26 08:51 | | 17 at order 11 |
| 11-29 03:49 | 17 at order 11 | |
| 11-29 10:25 to 11:02 | order 12 went 21 -> 22 -> 21 (not used by events.csv, as SOURCES says) | |
| 11-29 11:37 | | 15 at order 10 |
| 11-30 04:24 | | 19 at order 12 |
| 12-02 11:43 | 20 at order 12 | |
| 12-03 22:01 | | 26 at order 16 |

This project, by FINDINGS item, times in UTC+3:

| date | items |
|---|---|
| 12-03 and 12-04 | 17 (order 11: 21 numerical, then 20), 20 (19 numerical), 25 (18 numerical), 29 (p+4 for p >= 9), 30 (order 11 with 18, exact) |
| 12-07 | 41/42 (15 at order 10, ⌈3p/2⌉), 46/47 (19 at order 12, 22 at order 14, ⌈3p/2⌉+2 for p >= 15), 48 (21 at order 13), 49 (5q-11 for p = 2q, 5q-8 for p = 2q+1) |
| 12-08 01:21 | 56 (exact rational methods at orders 10-14 with 17, 20, 22, 26, 29 stages) |
| 12-08 04:47 to 21:31 | items 66-159 (every upper-bound item; list in `my_timeline.py`) |
| 12-08 18:44 to 12-09 04:02 | lower bounds 151 (30 at order 16), 153, 160, 163, 164 (36 at order 18), 166 (33 at order 17) |
| 12-09 00:37 | 162 (order 31 with 107 stages, numerical) |

The values at 12-09 06:00 are those of `stage_bounds.md` and `README.md`.

## Result of the comparison

**The two timelines give the same plotted state at every breakpoint from 1901 to 2026-12-09 06:00, except at the
points below.** These cover the lower bound, the best exact method and the best numerical method at every order
1-31. Every change in my timeline appears in `events.csv` with the same date: the same year for classical
results, the same minute otherwise. Every row of `events.csv` that changes a plotted value corresponds to a change
in my timeline or to one of the points below. No table of `stage_bounds.md` or `README.md`, at any of their 186
commits, was ahead of the state from `events.csv` at the commit's author time.

The four stills I looked at show the right state at their dates:

- **1978:** lower bounds 10, 11, 12 at orders 8-10; methods with 11, 14, 17 stages; no numerical methods yet.
- **2026-11-24:** Zhang's hollow markers up to order 20, including 46 at order 19 (commit 5c0a3f4). Filled
  markers at 13 (order 9, Moenius) and 15 (order 10, Stepanov). Zhang's lower bounds; "minimum known up to
  order 9".
- **2026-12-08 11:40:** orders shown up to 27 (item 92). Order 16: numerical 31 (item 95), with Zhang's hollow
  34. Order 24: exact 88 by monotonicity, because item 96 (74) comes at 11:41; numerical 67. Lower bounds from
  item 49.
- **Final frame:** agrees with the README table.

### Disagreements and points to fix

1. **Item 55 (general construction): the stage counts do not match their date and label (minor).** The rows
   `findings_55_2efbafe` (dated 2026-12-08 01:57, commit 2efbafe) say in `events.csv` "Stage counts of
   stage_bounds.construction(p), with the improvement of commit 2efbafe". `SOURCES.md` says "the final counts are
   used from that commit on". But the values in the rows equal `figures/stage_bounds.py` `construction(p)`
   (3, 5, 7, 11, ..., 163 at p = 30, 173 at p = 31). That function asserts 932 stages at p = 100, which is the
   count before the improvement: the text that 2efbafe adds to FINDINGS 56 says "896 instead of 932 stages at
   p = 100". The same counts are in `realization/checks/nonlinear/bounds.log`, committed in a23c558 at 00:57.

   So these are the original counts of a23c558 (00:57), not lowered ones. Either date them 00:57 (as
   `formulas.csv` does for the dashed line), or use the lowered counts from 01:57 and fix the note and SOURCES.

   Effect on the picture: the solid exact-method line is affected only at orders 28-30, between 11:53 and 12:56
   on 2026-12-08, where these counts (150, 157, 163) are the best exact values shown. They are valid upper bounds
   either way.
2. **Methods "modulo a prime" of FINDINGS 56 are left out without a note (very minor).** Item 56 (01:21) also
   reports methods built modulo a prime for every order up to 100. Later items cite them as "the best count
   before", for example items 91, 98 and 102 (106 at order 29, 99 at order 28). `events.csv` leaves them out.
   This is defensible: they are not methods over the reals, and for p >= 15 item 56 says "not certified in
   characteristic 0". But neither `SOURCES.md` nor `events.csv` mentions them. Add a sentence to "Results that
   did not change the plot" or to the list of what was not used.
3. **Small points with no visible effect:**
   - Item 29 at 15:53 covered only 9 <= p <= 20, and all p from 17:49. Its rows apply p+4 up to order 31 from
     15:53. `formulas.csv` says this in its note. Orders above 20 were not shown then, and Zhang's lower bounds
     were higher anyway.
   - The Cooper and Verner rows start at order 9. The paper's formula holds for p >= 8 (the value 11 at order 8
     is also a separate row).
   - The `findings_153` formula falls back to 5q-11 = 34 at order 18, while the solid bound from item 153 is 35.
     This is consistent: the label says "5q−9 (p = 2q ≥ 20)".

My first timeline left out Ceschino and Kuntzmann 1963 (order 5 needs 6). HNW I p. 178 supports the row in
`events.csv`; it is from a secondary source only, as SOURCES says. Shanks' Formula (8-10) is correctly not used:
Butcher 1985 shows that no exact 10-stage method of order 8 exists, and Shanks' formulas can be approximate.

The uncertain rows listed in SOURCES.md are consistent with what I found. They are Kutta 1901 / Nyström 1925,
Huťa 1956, Verner 1969, Shanks 1966, Ono 2006 (title only) and Feagin 2009 versus 2012. I could not resolve the
Feagin and Ono dates either, since their papers are not in `literature/`.

## Verdict

**Correct apart from one mislabeled set of rows.** The animation's data agree with the primary sources, Zhang's
git history and this repository's history: every change of a plotted value is present and correctly dated, and no
row claims a change that did not happen. The exception is item 55: its rows carry the original counts but are
dated and described as the improved counts of commit 2efbafe. This is a labeling error with a small, valid effect
on the plot. The undocumented omission of the modulo-prime methods should get one sentence in SOURCES.md. The
stills reproduce exactly and show the right state at the dates I checked.

## Files

- `zhang_tables.py`, `zhang_tables.log`: history of Zhang's ERK tables.
- `findings_dates.py`, `findings_dates.log`: first-commit dates and heading changes of FINDINGS items.
- `my_timeline.py`: my independent timeline (data).
- `compare.py`, `compare.log`: comparison of the plotted state.
- `tables_vs_events.py`, `tables_vs_events.log`: test against the histories of `stage_bounds.md` and `README.md`.
