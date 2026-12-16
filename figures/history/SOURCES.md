# Sources and dates of `events.csv`

Compiled by AI agents (Claude), for the animation made by `make_animation.py`: on 2026-12-09 for the results up to
that day, on 2026-12-16 for those of 2026-12-09 to 2026-12-15 and for orders 42 to 100. Not checked by a
person. Every row of `events.csv` names its source; this file says how the dates were found and what is uncertain.

## What a row means

- `kind`: `lower_bound` (a proof that order `order` needs at least `stages` stages), `exact_method` (a method of
  order `order` with `stages` stages and exact coefficients, or a proof that one exists), `numerical_method`
  (coefficients found numerically, existence not proved), `check` (a method stated by someone else was checked in
  high-order-RK-AI; it only changes the marker from hollow to filled), `note` (caption only, no data).
  These are the categories of `figures/stage_bounds.svg`. The minimum ("exact value") is not a row of its own: the
  script derives it wherever the lower bound meets the best method.
- A result stated by a formula, such as Butcher's s >= p+2 for p >= 7, has one row per order up to 31 (the
  largest order shown until 2026-12-10); the formula is in the column `rule`. Orders 32 to 41 come into view only
  from 2026-12-10 on (FINDINGS 170), orders 42 to 100 from 2026-12-14 19:09 on (FINDINGS 263; row `orders` of
  `schedule.csv`). At orders 32 to 41 only the bounds that were current then are listed: the lower bounds of
  FINDINGS 161 (2026-12-08, unchanged since) and the construction of item 55. Older and smaller lower bounds at these
  orders (items 51 and 160, the classical formulas) are left out; they would change no frame. At orders 42 to 100
  the lower bounds are listed with their history from item 49 on (see below); the construction of item 55 has rows
  up to order 100 (`rule` = construction for 3 <= p <= 100), that of item 268 at orders 3 to 100.
- `general = yes`: a construction for every order (Cooper and Verner 1972, Verner 1978, FINDINGS items 55 and 268).
  Such rows give upper bounds but do not extend the range of orders shown, which ends at the largest order for which
  a specific method is known, or at the order of a row `orders` of `schedule.csv` (100 from 2026-12-14 19:09).
- `primary = yes`: the date and the number were read in the primary source (the paper itself, a git commit, the
  Zenodo record or the arXiv page); `no`: only from secondary sources.
- `marker = hollow`: methods stated by D. K. Zhang and not checked in high-order-RK-AI, as in `stage_bounds.py`.
- The script applies monotonicity in both directions, as `stage_bounds.py` does: a method of order p also has
  every lower order, so lower bounds are carried to higher orders and methods to lower orders.
- `confidence`: high = the source was opened and states the result (or the date comes from a git commit or the
  Zenodo record); medium = only a secondary source was opened (usually Hairer, Nørsett and Wanner or Butcher's
  book); low = sources disagree or the statement is indirect.

## How the dates were found

**Classical literature: the publication year**, used consistently (precision `year`; the frame of year Y shows
every result published in year Y or earlier). For two preprints the arXiv submission time is used instead
(Zhang 2019-10-30, Stepanov 2025-04-24), since that is when the result became known. Two exceptions to
"publication", both announcements by the authors: Butcher's 9-stage method of order 7 is dated 1965, when he wrote
in Math. Comp. 19 that "the author has found such a process" (Curtis 1975 lists it as "Butcher (unpublished)";
Butcher and Wanner 1996, Table 2, say "known since approximately 1968" and cite Butcher's 1987 book); and the
11-stage method of order 8 is dated 1969, from Verner's thesis, following Butcher and Wanner, Table 2 ("announced
1969 in J.H. Verner Thesis"); Curtis found one independently (received 1970-02-19).
Primary sources opened (PDFs in `literature/`, read 2026-12-09): Butcher 1964 (J. Austral. Math. Soc. 4), 1965,
1975 and 1985; Shanks 1966; Curtis 1970 and 1975; Cooper and Verner 1972; Hairer 1978; Verner 1978 and 1996;
Khashin 2009 (preprint); Stepanov 2025; the arXiv pages of Zhang 2019 and Stepanov 2025; and the history by
Butcher and Wanner, Appl. Numer. Math. 22 (1996) 113-151 (Table 2, "Successive derivations of high order
Runge-Kutta methods"). Secondary sources: Hairer, Nørsett, Wanner, Solving ODEs I, 2nd ed.; Butcher, Numerical
Methods for ODEs, 3rd ed. (2016); Zhang's thesis; the bibliography of Ketcheson and bin Waheed, arXiv:1305.6165
(for Ono 2006); the SciML documentation of the Feagin methods.

Earliest known date of each classical result, as used (P = confirmed in the primary source):

| result | year | source | P |
|---|---|---|---|
| s >= p for every explicit method | shown from 1901 | elementary (Butcher 2016, Thm 324A); "the well known result" in Butcher 1964; no date, **assumption** | no |
| orders 1-4 with p stages | 1901 | Kutta, via Butcher and Wanner Table 2 (orders 2-3: Runge 1895, Heun 1900) | no |
| order 5 with 6 stages | 1901 | Kutta, via Butcher and Wanner Table 2 and Butcher 1964 p. 180; Kutta's printed coefficients were wrong, corrected by Nyström 1925 | no |
| order 6 with 8 stages | 1956 | Huťa, via Butcher and Wanner Table 2, Butcher 1964 p. 180, HNW p. 179 | no |
| order 5 needs 6 stages | 1963 | Ceschino and Kuntzmann (HNW p. 178; book not available) | no |
| order 5 needs 6 stages; order 6 with 7 stages | 1964 | Butcher, J. Austral. Math. Soc. 4 (received 1963-10-28); N(6) = 6 still open there | yes |
| s >= p+1 for p >= 5, s >= p+2 for p >= 7; order 7 with 9 stages (announced) | 1965 | Butcher, Math. Comp. 19 (received 1964-10-27), Thms 1, 2 | yes |
| order 8 with 12 stages | 1966 | Shanks, Math. Comp. 20, Formula (8-12); a 12-evaluation formula of order 8 per Curtis 1970 p. 269 and Cooper and Verner 1972 p. 390; coefficients not checked | yes |
| order 8 with 13 stages | 1968 | Fehlberg, NASA TR R-287 (HNW Table 5.3); no longer an improvement | no |
| order 8 with 11 stages | 1969 | Verner's thesis, via Butcher and Wanner Table 2 | no |
| order 8 with 11 stages | 1970 | Curtis, Numer. Math. 16 (received 1970-02-19) | yes |
| order 8 with 11 stages; order p with (p^2-7p+14)/2 stages for every p >= 8 | 1972 | Cooper and Verner, SIAM J. Numer. Anal. 9 (received 1970-07-02), abstract and p. 390 | yes |
| order 10 with 18 stages | 1975 | Curtis, J. Inst. Math. Appl. 16 (received 1974-03-15) | yes |
| s >= p+3 for p >= 11, p+4 for p >= 17, p+5 for p >= 25 | 1975 | Butcher, SIAM J. Numer. Anal. 12, Thm 1.1 | yes |
| order 10 with 17 stages | 1978 | Hairer, J. Inst. Math. Appl. 21 (received 1976-10-18) | yes |
| order 9 with 14 stages; (p^2-7p+10)/2 stages for p >= 10 | 1978 | Verner, SIAM J. Numer. Anal. 15 (received 1976-06-29), Table 1 and p. 776 | yes |
| s >= p+3 for p >= 8 | 1985 | Butcher, BIT 25 (received January 1985) | yes |
| order 9 with 15 stages | 1996 | Verner, as stated by Khashin 2009; no longer an improvement | no |
| order 12 with 25 stages | 2006 | Ono, Trans. JSIAM 16(3), from the title only (Feagin 2012 has the same count) | no |
| order 9 with 13 stages, numerical | 2009 | Khashin, CAMQ 17(3) | yes |
| order 14 with 35 stages | 2009 | Feagin (**low confidence**, see below) | no |
| order 10 with 16 stages, numerical | 2019-10-30 | Zhang, arXiv:1911.00318v1 (published 2024) | yes |
| order 10 with 15 stages | 2025-04-24 | Stepanov, arXiv:2504.17329v1 (ETNA 2025) | yes |
| order 9 with 13 stages, exact coefficients | 2026-11-02 01:53 UTC | Moenius, Zenodo record 23874041 | yes |

Results that did not change the plot are mostly left out (for example Ono 2003 and Feagin 2007, order 10 with 17
stages). Kept although they change nothing: Nyström 1925, Fehlberg 1968, Curtis 1970, Cooper and Verner 1972 at
order 8, Verner 1996, and a few results of high-order-RK-AI.

**D. K. Zhang's repository RKResearch** (https://github.com/dzhang314/RKResearch, cloned 2026-12-09, last commit
75bf5a6 of 2026-12-07 23:38 UTC-8): author dates of the commits that changed the ERK column of
`ai-generated/upper-bounds/README.md` (constructions) or `ai-generated/lower-bounds/README.md` (lower bounds; the
column for ordered fields, which includes the reals, once the table had three columns). The values were read
from every version of the two tables by a script. The first commit (2026-11-23 15:42 UTC-8) is a snapshot of
earlier work (its files carry dates 2026-11-22 and 2026-11-23), so results in it may be older; the commit date is
the earliest date available. Not used: a 37-minute change of the order-12 entry from 21 to 22 and back on
2026-11-29 (commits 61b94f3, 16d1177); Zhang's general lower bound for all orders from 11 on (commit b9d675c),
which matters only above order 20, where the bounds of high-order-RK-AI were larger by the time those orders were
shown; DIRK and SDIRK columns.

**high-order-RK-AI (this repository).** The date of an item of `FINDINGS.md` is the author date of the first commit in which the item
appears (found by walking the history of `FINDINGS.md`). For items whose heading changed from "numerical" to an
existence proof (items 67, 71, 74), the existence proof is dated by the commit in which the heading changed. Two
results are dated by other commits: the check of Zhang's 17-stage method of order 11 (commit 6691a04,
2026-12-04 18:19 UTC+3) and the extension of item 29 from 9 <= p <= 20 (commit 0e60cd3, 15:53) to every p >= 9 (commit 8cbc119,
2026-12-04 17:49 UTC+3). The stage counts of the construction of item 55 are those first committed in a23c558
(2026-12-08 00:57 UTC+3); commit 2efbafe (01:57) later lowered them (896 instead of 932 at p = 100), which is not
shown. Methods of item 56 that exist only modulo a prime are not shown (they are not methods over the reals).
(These three points were corrected or added after the checks `realization/checks/history_a/CHECK.md` and
`realization/checks/history_b/CHECK.md`.)
The history was cleaned on 2026-12-08 (`realization/SUPERVISOR_STATE.md`). The author dates appear to be
preserved: they are spread over 2026-12-02 to 2026-12-09 (515 commits), and every item that writes a date in
its heading has its first commit on that day, except items 23 ("2026-12-03/04", committed 2026-12-04 06:58) and
162 (2026-12-08, committed 2026-12-09 00:37). Spot checks: the method files of items 95, 132, 156 and the proofs
of items 49, 151, 163 were added in the same commit as the item; the files of item 30 one and a half hours
earlier. So the dates are when results were recorded, at most a few hours after they were found. The dates in
`MANAGER_STATE.md`, `realization/SUPERVISOR_STATE.md` and the notes were not needed. Results constructed by
ChatGPT for high-order-RK-AI (`cgpt/`) are dated by their FINDINGS items like the others. In the animation, results of high-order-RK-AI
are labeled by the AI model, by the user's instruction (2026-12-09): "Astra-6.2" for the results of ChatGPT and
"Opus 5.5" for all others (every commit of high-order-RK-AI is co-authored by Claude Opus 5.5); see `labels.csv`.

**Results of 2026-12-09 to 2026-12-15** (dated by the first commit of their FINDINGS item, as above, UTC+3). Rows
added on 2026-12-16; the plotted orders grow from 31 to 41, then to 100.

| item | first commit | rows | label |
|---|---|---|---|
| 161 | df75ba3, 2026-12-08 22:54 | lower bounds 78, 82, 85, 89, 92, 96, 99, 103, 106, 110 at orders 32-41 (order 41 from `figures/lower_bounds.txt` of the same commit; outside the axes until 2026-12-10); orders 42-100: see below | Opus 5.5 |
| 55 | a23c558, 2026-12-08 00:57 | construction at orders 32-100 (179, 186, ..., 261 at orders 32-41; 932 at order 100), the count of `figures/stage_bounds.py` until 2026-12-15 | Opus 5.5 |
| 170 | 9a63e20, 2026-12-10 04:04 | order 32, 118 stages, numerical | Opus 5.5 |
| 174 | c977745, 2026-12-11 06:04 | order 28, 89 stages, exact | Opus 5.5 |
| 190, 191 | a95af2e, 2c954c5, 2026-12-11 14:42, 14:46 | orders 30 and 29, 100 and 94 stages, exact | Opus 5.5 |
| 193 | 84cb65d, 2026-12-11 15:02 | order 32, 115 stages, numerical | Opus 5.5 |
| 203 | 2c8e21b, 2026-12-11 18:37 | order 33, 122 stages, numerical | Opus 5.5 |
| 218 | 32b0209, 2026-12-12 04:31 | orders 33-37, 127, 143, 158, 174, 191 stages, exact | Astra-6.2 |
| 219 | c317989, 2026-12-12 05:35 | orders 33 and 34, 122 and 131 stages, exact | Astra-6.2 |
| 221 | 69545aa, 2026-12-12 06:36 | orders 35-38, 140, 148, 157, 166 stages, exact | Astra-6.2 |
| 224 | 29118e3, 2026-12-12 07:31 | orders 28, 31, 32, 88, 107, 115 stages, exact | Astra-6.2 |
| 225 | 421d44f, 2026-12-12 08:50 | orders 39 and 40, 172 and 180 stages, exact | Astra-6.2 |
| 227 | e36b4d0, 2026-12-12 17:05 | order 36, 147 stages, exact | Astra-6.2 |
| 228 | 5df3d55, 2026-12-12 20:39 | order 41, 187 stages, exact | Astra-6.2 |
| 263 | 0fe98bc, 2026-12-14 19:09 | order 50, 266 stages, exact (rational); the axes zoom out to order 100 | Astra-6.2 |
| 264 | 84fa117, 2026-12-14 20:00 | order 60, 348 stages, exact (rational) | Astra-6.2 |
| 265 | a055111, 2026-12-14 20:12 | order 14 needs 25 stages | Astra-6.2 & Opus 5.5 |
| 267 | 9497598, 2026-12-15 14:27 | order 100, 769 stages, exact (rational) | Astra-6.2 |
| 268 | 19ecc53, 2026-12-15 16:42 | construction at orders 3-100 with the count of item 268 (`construction(p)` of `figures/stage_bounds.py`; 255, 262 at orders 42, 43, 347 at 51, 737-767 at 88-91, 896 at 100), and formula findings_268, ⌊(2/3)p^{3/2} + 3p⌋, which replaces findings_55 | Astra-6.2 |

Choices made: the proofs of items 174, 190 and 191 were done in this project with ChatGPT's certificate of the
first part (README), so they are labeled Opus 5.5; items 219 and 224 (ChatGPT's proofs that our numerical methods
of orders 28 and 31-34 have exact neighbors) are labeled Astra-6.2, as items 145-149 were. Item 265 is ChatGPT's
case split with the corrections, exclusions and double checks of items 208-262 by this project, so it carries both
labels (`who` = "ChatGPT and high-order-RK-AI"). The 131-stage numerical methods of order 34 first appear in the
commit of item 219 (their search note in 8e24e9e, 06:01), so order 34 appears directly as exact. At orders 32-41 the construction counts
are those of `figures/stage_bounds.py` until 2026-12-15 (the count first committed in a23c558, 932 at p = 100), as at
the other orders; the smaller counts quoted in items 203 and 218 (155 at order 33 from Theorem 3 of
`realization/nonlinear/build/`, and 167, 183, 189, 196 at orders 34-37) were not used in `figures/stage_bounds.py`
and are not shown (whether they are proved at each order was not checked here). They matter only from 2026-12-10 to
2026-12-12, when orders 32 and 33 have no exact method yet: in those frames the exact curve jumps from 116 stages at
order 31 to 179 and 186 at orders 32 and 33. The smaller counts of item 268 (896 instead of 932 at p = 100) were first
written in `realization/nonlinear/PROOF.md` in commit 2efbafe of 2026-12-08 but used in `figures/stage_bounds.py` only
from item 268 on; they are dated by item 268 (their refinement had been read only once before, item 268 (4)) and
labeled Astra-6.2 (ChatGPT's refinement and count). The methods of orders 50, 60 and 100 are labeled Astra-6.2.

**Lower bounds at orders 42 to 100.** Each version below raises the bound at the orders where it is larger than
everything listed before it; only those rows are in `events.csv`, so the bound at each order and date is the largest
row so far (and is carried to higher orders). The last version equals `figures/lower_bounds.txt` (checked when the
rows were made, and by the script at the last frame). None of this is visible before 2026-12-14 19:09.

| event | source, first commit | orders raised |
|---|---|---|
| findings_49 | 5q−11 (p = 2q), 5q−8 (p = 2q+1); 02ce2dd, 2026-12-07 20:13 | 42-100 |
| findings_51 | the values stated in item 51 at orders 50, 60, 80, 100 (127, 164, 238, 326); 2a2ab31, 2026-12-07 21:52 | 50, 60, 80, 100 |
| findings_51_table | `figures/lower_bounds_100.txt`, first table at every order (items 49-51, computed with `realization/superlinear/step_two/count.py`); 73f862c, 2026-12-08 12:22 | 55 orders from 42 to 99 |
| findings_153 | `figures/lower_bounds_100.txt` in 8f5d2e0, 2026-12-08 19:48 | 42-100 |
| findings_160 | `figures/lower_bounds.txt` in 36d2d31, 2026-12-08 21:45 | 42-100 |
| findings_161 | `figures/lower_bounds.txt` in df75ba3, 2026-12-08 22:54 | 42-100 |
| findings_173 | `figures/lower_bounds.txt` in 856a901, 2026-12-10 23:36 | 44 orders from 48 to 100 |
| findings_205 | `figures/lower_bounds.txt` in 3c65960, 2026-12-11 18:48 | 37 orders from 46 to 100 |

Item 50 ((2/3)(q−3)^{3/2} − q/2) is below item 49 at every order from 42 to 100, and items 163, 164, 166, 222 and 265
change nothing there (item 222 concerns orders above 100); they have no rows at these orders. Bounds older than
item 49 (Butcher's, items 29, 42, 47, Zhang's ⌈3p/2⌉) are smaller and not listed at these orders.

**Time zones.** Commit times of high-order-RK-AI are in UTC+3, Zhang's in UTC-8; both are kept as written in
`events.csv`. The animation shows all times in UTC+3.

## Bounds given by formulas (`formulas.csv`, dashed lines)

Each row is a lower bound or a construction for every order in a range, with its date (dated as above), an
expression in p and q = ⌊p/2⌋ (evaluated at integer orders), a label (not shown in the animation, whose legend
says only "global lower bound" or "global upper bound (construction)"), and the ids of the older formulas
it replaces in the picture (formulas that no later formula replaces stay visible, so in the closing picture three dashed lower bounds and two dashed upper bounds are shown). The
script checks at every frame that a dashed lower bound is not above the solid lower bound and that a dashed upper
bound is not below the exact methods, so the two files cannot contradict each other. Curves are drawn only where
they are nonnegative and are clipped to the axes; a curve with no point inside the axes is left out of the legend.

| id | formula | range | first date | source |
|---|---|---|---|---|
| butcher1965 | p+1; p+2 | p ≥ 5; p ≥ 7 | 1965 | Butcher, Math. Comp. 19, Thms 1, 2 |
| butcher1975 | p+n+1 for p ≥ u_n, u = 5, 7, 11, 17, 25 | p ≥ 5 | 1975 | Butcher, SIAM J. Numer. Anal. 12, Thm 1.1 |
| cooper_verner1972 | (p²−7p+14)/2 (upper) | p ≥ 8 | 1972 | Cooper and Verner, SIAM J. Numer. Anal. 9, p. 390 |
| verner1978 | (p²−7p+10)/2 for p ≥ 10, else (p²−7p+14)/2 (upper; replaced by findings_55) | p ≥ 8 | 1978 | Verner, SIAM J. Numer. Anal. 15, p. 776 |
| butcher1985 | p+3, with the 1975 staircase | p ≥ 8 | 1985 | Butcher, BIT 25 |
| zhang_b9d675c | ⌈3p/2⌉ | p ≥ 11 | 2026-11-26 08:51 UTC-8 | RKResearch commit b9d675c |
| findings_29 | p+4 | 9 ≤ p ≤ 20 | 2026-12-04 15:53 UTC+3 | FINDINGS 29 |
| findings_29b | p+4 | p ≥ 9 | 2026-12-04 17:49 UTC+3 | FINDINGS 29 (commit 8cbc119) |
| findings_42 | ⌈3p/2⌉ (separate proof) | p ≥ 11 | 2026-12-07 10:51 | FINDINGS 42 |
| findings_47 | ⌈3p/2⌉, +2 from p = 15 | p ≥ 11 | 2026-12-07 16:15 | FINDINGS 47 |
| findings_49 | 5q−11 (p = 2q), 5q−8 (p = 2q+1) | p ≥ 11 | 2026-12-07 20:13 | FINDINGS 49 |
| findings_50 | (2/3)(q−3)^{3/2} − q/2 | p ≥ 6 (drawn from 12, where ≥ 0) | 2026-12-07 21:11 | FINDINGS 50 |
| moenius_lower | (2/3)q^{3/2} − (3/2)p | all p | 2026-12-06 06:47 UTC | Moenius, Zenodo 24887326, via FINDINGS 54; negative at p ≤ 41 and positive from p = 42, so drawn from 2026-12-14 19:09 on (axes up to order 100) |
| moenius_upper | 201 p^{3/2} | all p | 2026-12-06 06:47 UTC | same; never drawn (row `hidden` of `schedule.csv`): from 2026-12-11 on the y-axis reaches above 201 stages, where the curve would show only as a stub at p = 1; in the closing picture moenius_asym is drawn instead |
| moenius_asym | (4/3)p^{3/2} + O(p^{5/4}) (asymptotic) | all p | 2026-12-06 06:47 UTC | Moenius, Zenodo 24887326; Theorem thm:fourthirds in `literature/Moenius2026_theta_p32.tex` (line 1390, checked by the supervisor); drawn only in the closing picture |
| findings_55 | (2/3)p^{3/2} + 4p (replaces verner1978) | p ≥ 3 | 2026-12-08 00:57 | FINDINGS 55 (as in stage_bounds_large.py) |
| findings_153 | 5q−9, 5q−6 | p ≥ 19 (item 49 below) | 2026-12-08 19:48 | FINDINGS 153 |
| findings_160 | 6q−19, 6q−16 (+1 if q odd) | p ≥ 18 (item 49 below) | 2026-12-08 21:45 | FINDINGS 160 |
| findings_163 | 6q−18; 6q−14 (q even), 6q−15 (q odd) | p ≥ 20 even, p ≥ 19 odd | 2026-12-09 01:08 | FINDINGS 163 |
| findings_164 | 6q−18 from p = 18 | p ≥ 18 (item 49 below) | 2026-12-09 03:24 | FINDINGS 164 |
| findings_268 | ⌊(2/3)p^{3/2} + 3p⌋ (replaces findings_55) | p ≥ 3 | 2026-12-15 16:42 | FINDINGS 268 (ChatGPT; as in stage_bounds_large.py, which draws it without the floor) |

Moenius's (4/3)p^{3/2} + O(p^{5/4}) (`moenius_asym`) is an asymptotic statement: the paper says that the
remainder O(p^{5/4}) is not quantified, so the curve (4/3)p^{3/2} is not an upper bound at each finite p. It is drawn
only in the closing picture (rows `closing_only` and `closing_hide` of `schedule.csv`), labeled with the remainder,
in place of 201 p^{3/2}. The per-frame check that a dashed upper bound is not below the exact methods is applied to
it like to the others (from 2026-12-06 on) and holds at every order ≤ 41, so no exemption was needed.

Not drawn as curves: the bounds for p ≥ 32 of FINDINGS 51, 161, 173 and 205 (their values at orders 32-100 are
rows of `events.csv`). The Richardson extrapolation count p(p−1)/2+1 and Butcher's (3p²−10p+24)/8 (2016, Thm 324C),
for which no first date was found. Moenius's lower bound is quoted as in FINDINGS 54; the TeX file
`literature/Moenius2026_theta_p32.tex` (possibly a later version) states 2/(3√8) d^{3/2} − (5/4) d with
d = ⌊(p−1)/2⌋ instead; neither is positive at p ≤ 41.

## Uncertain rows

- **s >= p from 1901**: no date; the bound is elementary.
- **Kutta 1901, order 5**: Kutta's printed 6-stage scheme does not have order 5; it is dated 1901 as in Butcher and
  Wanner, Table 2, and Butcher 1964 ("originally due to Kutta but corrected by Nystrom"). With the stricter reading
  (a correct method first in 1925) the plot would show orders 1-4 only until 1925.
- **Verner 1978, order 9 with 14 stages**: Verner's Table 1 gives 14 as the attained number of stages at
  order 9 but does not name the method (possibly his 1976 Auckland report, ref. [15] there, not available).
  Verner 1996 (15 stages, as stated by Khashin) is now no improvement.
- **Shanks 1966, order 8 with 12 stages**: Shanks lists Formula (8-12) without derivation, and some of his formulas
  satisfy the order conditions only approximately (his Sec. 7); Curtis (1970) and Cooper and Verner (1972) treat a
  12-stage formula of order 8 as known. The coefficients were not checked. His Formula (7-9) (order 7, 9 stages)
  is not used, since it is not confirmed elsewhere and Butcher's 1965 announcement already gives 9 stages.
- **Order 8 with 11 stages in 1969**: Verner's thesis was not available; the date is from Butcher and Wanner.
- **Feagin, order 14 with 35 stages, 2009**: the SciML documentation and the title of a record in the UHCL
  repository give "An explicit Runge-Kutta method of order fourteen", Numer. Algorithms (2009); Crossref has no
  such entry, and Zhang (2019) cites Feagin's NPSC paper of 2012 for this method. If 2012 is right, orders 13 and 14
  appear three years later and orders 11-13 have the bound 29 (Cooper and Verner) until Ono's 2006 method, which
  does not change.
- **Ono 2006, order 12 with 25 stages**: from the title of the paper only.
- **Cooper and Verner 1972**: the range p >= 8 of (p^2-7p+14)/2 is now confirmed (their p. 390). It sets the
  upper bound at order 9 (16) from 1975 to 1978.
- **Huťa 1956, Ceschino and Kuntzmann 1963, Fehlberg 1968, Verner 1969, Kutta 1901, Nyström 1925**: from secondary
  sources only (Butcher and Wanner 1996, Butcher 1964, HNW); the primary papers were not available.
- **Exact upper bound at orders 32 and 33, 2026-12-10 to 2026-12-12**: the construction count of
  `figures/stage_bounds.py` (179, 186); smaller counts quoted in items 203 and 218 are not used (see above).
- **Lower bounds of item 51 at orders 42-100 other than 50, 60, 80, 100**: dated by the first table of them
  (73f862c, 2026-12-08 12:22), since the program of item 51 at its commit printed only orders 12-40, 50, 60, 62, 80
  and 100. Not visible before 2026-12-14 in any case.
- **Moenius's lower bound comes into view at 2026-12-14 19:09** (it is positive from order 42), so by the rule for
  changes that come into view later it is highlighted, with "Moenius (AI)", in the frame of the order-50 method.
- **Label of FINDINGS 265** ("Astra-6.2 & Opus 5.5"): a choice for a joint result, not covered by the user's instruction.
- **Moenius, 2026-12-06** (growth like p^(3/2)): a caption only; its values at orders <= 31 were not evaluated.
- Order 7 before 1965 and order 8 before 1966: no methods are shown. Shanks (1966) writes that no formulas of order
  higher than 6 seem to exist in the literature before his.

## Papers that were not available (full citations from the bibliographies above)

Downloaded by the user on 2026-12-09 and used: Butcher and Wanner 1996, Butcher 1964, Shanks 1966, Curtis 1970 and
1975, Cooper and Verner 1972, Hairer 1978, Verner 1978. Still not available:

- W. Kutta, Beitrag zur näherungsweisen Integration totaler Differentialgleichungen, Z. Math. Phys. 46 (1901) 435-453.
- E. J. Nyström, Ueber die numerische Integration von Differentialgleichungen, Acta Soc. Sci. Fenn. 50 (1925), No. 13, 1-54.
- A. Huťa, Une amélioration de la méthode de Runge-Kutta-Nyström pour la résolution numérique des équations
  différentielles du premier ordre, Acta Fac. Rerum Natur. Univ. Comenianae (Bratislava) Math. 1 (1956) 201-224.
- F. Ceschino, J. Kuntzmann, Problèmes différentiels de conditions initiales, Dunod, Paris, 1963.
- E. Fehlberg, Classical fifth-, sixth-, seventh-, and eighth order Runge-Kutta formulas with step size control,
  NASA Technical Report R-287 (1968).
- J. H. Verner, Numerical Solution of Differential Equations, PhD thesis, University of Edinburgh (1969).
- J. H. Verner, The derivation of high order Runge-Kutta methods, Dept. of Math. Rep. Ser. no. 93, University of
  Auckland (1976) (probably the source of the 14-stage method of order 9).
- H. Ono, On the 25 stage 12th order explicit Runge-Kutta method, Trans. Japan Soc. Ind. Appl. Math. 16(3) (2006) 177.
- T. Feagin, An explicit Runge-Kutta method of order fourteen, Numer. Algorithms (2009), as cited by SciML; and
  T. Feagin, High-order explicit Runge-Kutta methods using m-symmetry, Neural Parallel Sci. Comput. 20 (2012) 437-458.
