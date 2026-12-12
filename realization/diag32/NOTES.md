# Order 32 with 115 stages: the search Z32s did find zeros, and they give methods of order 32 [N]

Date: 2026-12-11. One agent, reporting to the realization supervisor. Not checked by anyone else.
Labels: [N] numerical; [H] heuristic count; [Q] quoted (file, section).
Notation as in `../recipe_enum/NOTES.md` (R): order p = K + e + 3, total = X1 + K + R0, I = chain length, w1 = number
of marks. "Group j" and "pool j" are those of `popup2.jl` (`../moderate/explicit32/popup2.jl`): the equations of
`redup.jl` are split into nG = 8 groups. pool j holds points that solve groups 1..j (j = 1..7). A zero is a point that
solves all 8 groups.

## 1. The question, and why its premise was wrong

The question was why the cheapest new recipe for order 32 had found no solution. That recipe is 115 = 55 + 15 + 45
stages: first part `k15_s39_1` (K = 15, X1 = 55, six marks, I = 9), then the second part TEPt with e = 14 and R0 = 45. It
was searched as Z32s (R, Sec. 9.5 item 1). R Sec. 7 ("no complete zero yet: its last group pool is empty") and
`../SUPERVISOR_STATE.md` both say it found none.

**The search did find zeros.** The workstation file `data/Z32s.zeros.jsonl` in the search folder of R has 231 lines. All
of them carry the marks of `marks_k15_s39_1.txt` and I = 9 [N]. Zeros per process (from the "zero ..." lines in
`logs/Z32s_c*.log`; there are no "degenerate" lines):

| log | c40 | c36 | c14 | c43 | c44 | c12 | c10 | c35 | total |
|---|---|---|---|---|---|---|---|---|---|
| zeros | 112 | 45 | 21 | 14 | 14 | 12 | 11 | 2 | 231 |
| first zero after (s) | 4,274 | 5,746 | 4,613 | 5,750 | 6,158 | 4,543 | 6,178 | 14,840 | |

The first zero came about 1.2 hours after c40 started (it started at 06:01 workstation time). For comparison, Y32a, the
same word and I with the old first part `k15_S1`, needed 14,447 s for its first zero and found 24 in all
(`../moderate/explicit32/NOTES.md` Sec. 4).

**Source of the misreading.** A status line of `popup2.jl` reads, for example,
`pools [12, 12, 12, 12, 12, 12, 0], ok/tries ... | 11/21517, best ..., zeros 11, 28577 s`. A zero is never stored in a
pool. The program prints it on its own line, beginning "zero r ...", appends it to `NAME.zeros.jsonl`, and counts it in
the field "zeros N" at the end of the status line. Pool 7 shows 0 because its points do not stay there. Each one either
gives zeros or is discarded after TMAX = 40 unsuccessful tries. The ok/tries entries from pool 6 to group 7 (e.g. 54/6721)
and from pool 7 to group 8 (e.g. 11/21517) show that both last steps succeeded.

## 2. High precision and order tests [N]

The tests use the pipeline of R Sec. 7 (`postR.sh Z32s LINE data/k15_s39_1.json search/solutions/s39_p18_realization_first.txt 115 32`, which
runs `hpr.jl` with RED = redup, `build12d.py`, `tools/series_test_own.py`, and `tools/forest_random.py` with seed 4711 and
140 digits). They were run in a copy of the search folder on four single-threaded cores, with a 32 GB cap. Each run took
about 2 minutes.

The 231 zeros fall into 4 clusters (single linkage, distance 0.2). Inside each cluster they vary continuously. The nearest
zero of Y32a is at distance 1.1 or more. I took lines 1, 60 and 120 from the largest cluster (199 points), line 200
(cluster of 13), line 213 (cluster of 17) and line 231 (cluster of 2).

| zero line | `hpr.jl`: rank, residual after it. 1 / 5 / 9 | max a, max b | forest test, orders 1-32 / 33 | series test, three systems, order 32 / 33 |
|---|---|---|---|---|
| 1 | 20 of 20; 4e-13 / 1e-56 / 2e-97 | 5.3e30, 1.3e10 | 1.1e-76 / 2.2e-16 | 1.9e-53, 7.8e-53, 1.9e-46 / 3.7, 3.6, 1.2e6 |
| 60 | 20 of 20; 5e-14 / 5e-62 / 4e-107 | 7.9e31, 3.9e9 | 9.4e-77 / 1.5e-15 | 2.0e-53, 1.5e-52, 6.8e-46 / 9.7, 11, 1.1e6 |
| 120 | 20 of 20; 4e-14 / 7e-62 / 6e-107 | 5.0e26, 2.6e8 | 3.0e-77 / 1.7e-16 | 5.1e-55, 3.6e-54, 6.2e-49 / 0.78, 1.2, 7.3e4 |
| 200 | 20 of 20; 3e-12 / 7e-56 / 1e-98 | 6.6e30, 6.9e8 | 4.3e-76 / 5.0e-13 | 2.5e-58, 1.0e-57, 1.3e-50 / 0.05, 0.33, 1.8e4 |
| 213 | 20 of 20; 6e-14 / 3e-62 / 6e-109 | 2.3e29, 1.3e8 | 1.3e-77 / 1.0e-13 | 1.3e-60, 5.0e-59, 1.7e-54 / 0.013, 0.04, 1.6e3 |
| 231 | 20 of 20; 2e-12 / 2e-57 / 1e-101 | 6.4e27, 1.8e9 | 9.7e-78 / 7.9e-15 | 4.1e-58, 3.8e-57, 6.4e-52 / 0.005, 0.011, 3.2e3 |

At every zero, the 20 equations of `redup.jl` in 56 unknowns are independent. The singular values run from 1e4-1e5 down to
4e-5-9e-5, the same pattern as the zeros of Y32a (smallest 3e-5 to 6e-5 against 1e4-2e5). Newton's method in high
precision converges quadratically. The resulting 115-stage tableaux satisfy the order conditions through order 32 to the
precision of the tests: forest defects 1e-76 or less, series defects 1e-46 or less. They fail at order 33 (the series test
gives defects of order 1 to 1e6). The 118-stage methods `erk32_118_a/b` showed the same picture (`../moderate/explicit32/NOTES.md` Sec. 4).

**So order 32 with 115 stages is reached numerically** (record before: 118). This is six independent zeros from four
clusters of a positive-dimensional solution set. It is not proved that an exact method exists near these decimals, the
same status as the 118-stage methods. The coefficients are smaller than those of the 118-stage method (max a 5e26 to
8e31 against 1.4e35).

Files: `methods/erk32_115_Z32s_231d.txt` (removed 2026-12-12; kept copy `search/solutions/s115_p32_exactZ32s_231.txt`; see realization/cleanup/METHODS.md) and `methods/erk32_115_Z32s_120d.txt` (removed 2026-12-12; kept copy `search/solutions/s115_p32_exactZ32s_120.txt`; see realization/cleanup/METHODS.md) (110 digits; layout "a i j value",
"b i value"; the header names the first part, the seed and the zero). `logs/`: high precision (`Z32s_*.hp0.log`), build
(`*.buildd.log`), series and forest tests, for all six lines. The tableaux for lines 1, 60, 200, 213 are only on the
workstation (`~/rk_diag32/tmp/`). That folder also holds `data/Z32s_LINE.json`, a copy of the zeros file, and `pids.txt`.

## 3. Consequences for the questions asked

1. **The count was not refuted.** The recipe of R Sec. 3 and 9.3 (first part from s39_p18 with K = 15, X1 = 55, w1 = 6,
   plus TEPt with R0 = 45) gives a method with the counted number of stages. The diagnosis steps 2-4 of the brief (rank
   tests at near-solutions, comparison of profiles and marks, control at a smaller order) were not needed: all of them
   assumed that the count had failed. At the zeros the rank of the second-part system is full (20 of 20), as counted.
2. **Recipe counts for orders 33-40.** This result adds one confirmation of the count. The two-part count now gives the
   stored methods at orders 20-32, including 115 at order 32 [N]. It removes no other risk named in R Sec. 9.3 and 9.5,
   and those risks do not depend on this question:
   - Second parts with e >= 15 (TEPEt, TEPTt) have never been built, and the searches for them failed (R Sec. 4).
   - No program exists for l2 = 1 at e >= 14.
   - The first part with K = 16 from s39_p18 has not been found yet.
   - Chains with I = 10 have not been tried.
   - The rule of R Sec. 9.2 for rows above 2v+1 is assumed.

   **I would keep the counts as they are**, as heuristic [H] targets, with the remark that the one recipe below a record
   that was searched to completion with every ingredient programmed (115) worked.
   One observation, not examined further: for the first part from s39_p18 with K = 15, `fpt.jl` counts 29 linear
   equations in 30 unknowns, while `fp6hp.jl` finds that only 9 of them are independent (R Sec. 9.4). If that holds for
   other first parts built from long seeds, the counts for those first parts would leave more freedom than stated. Their
   stage counts would then be upper estimates; they would not be too optimistic. Whether a smaller X1 is possible
   because of this was not checked.
3. **A recipe for order 32 below 118:** yes, the recipe above, with 115 stages, numerically [N].

## 4. Suggested next steps (for the supervisor to decide)

- Two independent checks of the 115-stage tableaux: tree test with own code, and the first-part test already done (R
  Sec. 9.4). Then README / FINDINGS.
- The same second part with the other first part `k15_s39_14` gives an independent problem. It is now expected to work
  too.
- Recipes 2(a)/(b) of R Sec. 9.5 for order 33 (122 and 121 stages) remain the next targets. 2(a) uses the same second
  part TEPt, so Z32s zeros can serve as INIT once a K = 16 first part exists.
- Small correction to R Sec. 7 ("Status, 08:05") and to `SUPERVISOR_STATE.md` (Z32s "no zero"): both should point here.

## Log

- 14:20 (workstation local time): copied the search folder of R (without logs) to `~/rk_diag32`. Ran `postR.sh` on zero
  lines 1, 60, 120, 231, then lines 200, 213. All ended by themselves within about 3 minutes each. No job of mine is running.
