# Check A of `realization/effective_order/seff7_search/NOTES.md` (2026-12-12)

Independent checker A for the realization supervisor. Focus: the formulation encoded by the search code, a recount of
every number in the note, the power argument and the wording. Checker B works separately; no coordination.
Labels: [P] proved here; [X] exact computation; [N] numerical; [H] heuristic or judgment; [Q] quoted (location given).

**Notation** (as in the note). (s, p) = s explicit stages, effective order p. alpha(t) = b^T Phi(t), e(t) = 1/gamma(t),
beta = conjugating character with beta(•) = 0; E(t) = (alpha*beta)(t) - (beta*e)(t), "alpha first, then beta";
res = max over the 85 trees with |t| <= 7 of gamma(t) |E(t)|. c = A1, gap = min_{i<j} |c_i - c_j| (c_1 = 0 included),
max|A,b| = max(|a_ij|, |b_i|). delta, R = the hinge parameters of `eo7.jl` (node-gap barrier, coefficient cap).
Mode d1 = D(1) parametrization (c_s = 1, b from b^T (A + C - I) = 0, sum b = 1); mode full = all a_ij, b_i free.
"Candidate" = Float64 end point with res < 1e-10; "genuine" = refined in 256-bit arithmetic below 1e-60.
For a setting with N (7, 7) starts and no success, q95 = 1 - 0.05^(1/N) (about 3/N) is the one-sided 95% upper bound of
the per-start success rate; the **excluded factor** = (lower end of the 95% Clopper-Pearson interval of the matched
(8, 7) control rate) / q95. A (7, 7) per-start success rate smaller than the control's by more than this factor is
compatible with the data.

## Verdict in brief

- Formulation: **confirmed** [N]. `eo7.jl` computes exactly the effective-order residual for explicit s-stage methods,
  in modes full and d1, real and complex (bilinear), with correct hinge rows, checked against my own composition code
  on random inputs to relative 1e-15 (Section 1). One scope point is not stated where it matters: the node-gap barrier
  also removes **legitimate** methods with a repeated node (c_i = c_j), and such methods exist at (8, 7) (Section 1.4).
- Numbers: all per-run numbers agree with the logs; **three totals are wrong** (calibration 7,526 starts, not 8,128;
  hence about 122,700 and 130,683 instead of "about 123,300" and "about 131,300"), and a few secondary statements
  need correction (Section 5).
- Power: the controls are fairly matched (same code, solver, iteration limit, hinge settings and start distribution;
  only s differs), except B1, which has no matched control. The expected counts ("1,000-1,400", "140", "90", "about
  1,200") are right as point estimates under the stated hypothesis. The basin statement "smaller by a factor of 1e3 or
  more would not necessarily have been [found]" is too strong: at 95% the data exclude a rate smaller than the control's
  by a factor of about 300 in the best setting (A1-A4), 230 for complex d1, and only 15-60 in the other real settings
  and 4 for complex full mode (Section 3).
- K16/K17 (complex (8, 7) controls): K16 (full) 5 genuine of 36 candidates, 579 starts (0.86% per start); K17 (d1, unif)
  37 genuine of the first 80 of 245 candidates, 775 starts (at least 4.8% per start, about 15% if the refined sample is
  representative). Author's `classify.py` and my stricter criterion agree (Section 4).
- Wording: the main negative statement is labeled and worded as search evidence, which is right. It needs the scope
  (gap >= delta, max|A,b| <= R, mostly D(1)) attached in the summary sentences, the corrected power factors, and a
  caveat that the (8, 7) solution sets are 1- to 2-dimensional, so "as easy to find as (8, 7)" is an optimistic premise
  (Section 6).

## 1. Formulation

**1.1 Copied files.** `eob.py`, `eobj.jl`, `refine_b.jl`, `ceref.jl`, `check_method.py` in the author's folder are
byte-identical to `../seff7_b/` [X] (`diff`). Their formulation was checked twice for FINDINGS 200 [Q].

**1.2 Residual of `eo7.jl` against my own code** (`eval_eo7.jl`, `fo_check.py`, output `fo_check_out.txt`).
`eval_eo7.jl` loads the author's `eo7.jl` unchanged except for its `using` line (no ForwardDiff/NonlinearSolve on the
laptop) and evaluates `resid!` and `tableau` at 20 test points: random (A, b, beta) for (s, p) = (7, 7) and (8, 7),
modes full and d1, real and complex; two points with active hinge rows (delta = 0.3, R = 0.8); and the stored (8, 7)
method `s8_p7_eff_p7s8A_1` in modes full and d1. `fo_check.py` is my own code: trees as sorted tuples, elementary
weights, and the composition (chi*psi)(t) = sum over root-containing parent-closed vertex subsets U of a labeled copy
of t of chi(forest t \ U) psi(U), with the empty and the full subset included. It does not use `eob.py` or the JSON
term tables (only the table's tree list, to map row indices to trees). Results [N]:
- my tree count is 1, 1, 2, 4, 9, 20, 48 (85 trees), and the table's 85 rows and 36 beta unknowns (orders 2-6) are
  exactly these trees;
- every row of `eo7.jl` equals gamma(t) ((alpha*beta)(t) - (beta*e)(t)) from my code to at most 6e-11 absolute at row
  sizes up to 1.2e5 (relative 5e-16), in all 16 random cases, real and complex; with the product order reversed the
  difference is of the size of the rows, so the convention is pinned down;
- random values of beta on the 48 order-7 trees change no row by more than 1.5e-11 (relative 1e-16): leaving them out
  is exact, as it must be [P: in every row the term beta(t) occurs once in each product and cancels];
- the complex residual is bilinear (no conjugation): my complex arithmetic gives the same rows;
- mode d1: the returned tableau satisfies b^T (A + C - I) = 0, sum b = 1, c_s = 1 to 3e-16, and A is strictly lower
  triangular (all modes);
- the 49 hinge rows at s = 7 (21 gap pairs including c_1 = 0, 21 + 7 coefficient rows) equal max(0, delta/gap - 1) and
  max(0, |x|/R - 1) to 4e-16, in real and complex (complex modulus) arithmetic;
- stored (8, 7) method: max row 9.1e-15 (full) and 7.7e-13 (d1, b recomputed from A); the note says 1.2e-14 and
  7.7e-13. In 160-digit arithmetic my code gives 2.1e-142, 4.2e-91, 4.3e-129 for `s8_p7_eff_p7s8A_1/3/9`, 9.8e-77 for
  checker B's `s8_p7_eff_chkB_c2q_36`, 4.1e-125 for `s6_p6_eff_p6test_2` at p = 6, and 1e-8 to 4e-7 after changing
  a_32 by 1e-8 (negative control).

**1.3 Why this is exactly "explicit s stages, effective order p".** Effective order p means that some beta in the
Butcher group satisfies alpha*beta = beta*e on all trees with |t| <= p (equivalently beta^-1 alpha beta = e there).
Fixing beta(•) = 0 loses nothing [P]: if alpha*beta = beta*e, put theta = beta(•) and beta' = beta*e^(-theta) (e^theta
= exact flow over time theta, which commutes with e = e^1); then alpha*beta' = beta*e*e^(-theta) = beta*e^(-theta)*e =
beta'*e and beta'(•) = 0. The other product order would be an equally valid formulation (conjugation by beta^-1), but
the code uses one fixed order consistently, and the stored methods were refined in the same convention. The tableau is
explicit (strictly lower triangular A, c = A1, c_1 = 0) with s = 7. So a zero of the 85 rows (with any nodes, distinct or not)
is a 7-stage explicit method of effective order 7 [P, given 1.2].

**1.4 The mode d1 and the hinges restrict the search set** (not stated as a scope restriction in the summary
sentences of the note):
- Mode d1 searches only D(1) methods with c_s = 1. Under D(1), c_s = 1 is forced when b_s != 0 (row s of D(1) reads
  b_s (1 - c_s) = 0), and b_7 != 0 is forced at s = p = 7 [Q: FINDINGS 185]. But D(1) itself is not implied by effective
  order [Q: `../NOTES.md` Section 2, "Not forced"; 4 of 8 refined (6, 6) methods are not D(1)]. Real (7, 7) starts:
  114,249 in mode d1, 16,434 in mode full; complex: 20,622 and 4,054 (`recount.txt`). Supporting evidence for the
  restriction [N]: all 32 genuine (8, 7) controls found in mode full (K1, K2, K7, K15) satisfy D(1) to 1e-59
  (`classify_a_real.txt`).
- The gap barrier delta removes every method with two nodes closer than delta, and **this includes legitimate RK
  methods with a repeated node**, not only the confluent limits (c_1 = c_2 with a_i2 -> infinity), which are not RK
  methods. The note's sentence "a zero of the augmented system is an exact zero of the original one, with no bias" is
  correct in that direction; the converse fails. Such methods exist in the control problem [N]: the genuine control
  `K3.sol.line42` (mode d1, no barrier) has c_2 = c_3 = 0.3595... to 77 digits with different rows
  (a_31 = 0.430, a_32 = -0.0707), my residual 2.7e-76; the only genuine complex control without barrier (K11, start
  149) has c_2 = c_3 = 0.014 + 0.002i to 3 printed decimals (Float64 gap 1.7e-10). Only M4 (1,388 starts, d1) ran
  without barrier. So for (7, 7) methods with a repeated node c_i = c_j ((i, j) != (1, 2)), the power of this search is
  essentially that of M4 and the earlier unbarriered searches of FINDINGS 200, which drift to the confluent limit.
- In mode d1 the D(1) formula for b divides by 1 - c_j, so c_j -> 1 for j < s is a second confluent limit (b_j -> infinity
  unless the numerator vanishes) [P]. The best real near-miss in the d1 / delta 1e-3 pool is at the pair (c_6, c_7),
  not (c_1, c_2): 8.9e-8 (G2) against 9.4e-8 (A1); the best complex one also: 3.95e-8 (X1_3, pair (6, 7))
  (`pairs_by_res.txt`) [N]. Whether these near-misses approach a confluent limit or a repeated-node method is not
  decided by the data [H: max|A,b| at them is 40-100, i.e. growing toward the cap R].
- The cap R = 100 (300 in E1) removes methods with larger coefficients; M4 (no cap) had its best end point at
  max|A,b| = 1.4e4.

**1.5 Other code points** [N, by reading]: the candidate test uses only the 85 effective-order rows, not the hinge rows
(correct); the homotopy (M5) ends with weight 1 on all rows and the residual is recomputed at weight 1; structured
starts invert `tableau` (`zfromtab`), with relative noise noise*(|z| + 0.1); `refine_b.jl` refines the full tableau
(no D(1), no hinge) of a d1 candidate, so a genuine refined point is a zero of the full system; `cont87.jl` drives only
b_8 to zero (k = 8), which at t = 0 leaves a 7-stage method; other stages were not driven out.

## 2. Recount (own parser, `recount.py` -> `recount.txt`; also `cont_recount.txt`, `pairs_by_res.txt`)

All logs on the workstation were copied (read only) and parsed independently of `summarize.py` and `gapbins.py`.
No log has an error line; start numbers run 1..n without gaps; `ok` flags equal res < 1e-10 everywhere; every (7, 7)
`.sol` file (calibration, main, G, X) is empty [N].

| claim in NOTES.md | recount | verdict |
|---|---|---|
| Section 2 K1-K7 table (starts, candidates, genuine, slow, rates, per CPU hour) | identical | confirmed |
| K8 4367 / 2709, K9 2271 / 677 | identical | confirmed |
| (7, 7) calibration table M1-M6 (starts, best res, best interior res, at barrier) | identical per row | confirmed |
| "no candidate in **8,128** starts" (Section 2), "calibration 8,128" (Sections 4, 7) | M1-M6 sum to **7,526** | **wrong** |
| interior end points "stay at res >= 6e-7" | min 6.1e-7 (M2) | confirmed |
| K10 188 / 44, K11 161 / 12 | identical | confirmed |
| Section 4 table: A1-A4 58,818; D1 14,463; B1 14,738; C1 12,739; E1 14,431; total 115,189; 0 candidates; best res | identical | confirmed |
| "best res with gap >= 3e-3" column | 5.84e-7, 1.41e-5 (B1+M3 pool), 3.41e-7 (C1+M2 pool), 1.52e-5 | confirmed (pools not all named) |
| "about **123,300** starts" with calibration | 122,715 | **wrong** (follows from 8,128) |
| best residual by gap: 1e-7, 5e-7, 5e-6, 1.4e-5, 1.6e-4 | holds for the d1 / delta 1e-3 pool; across all real runs the bin [1e-2, 3e-2) has 2.0e-6 (B1) | confirmed for that pool |
| closest pair at res < 1e-5: (1,2) 8,115 of about 10,700; (6,7) 802; (3,4) 576; (5,6) 521 | 8,115 of 10,749 (pool A1-A4, D1, M1; 240 M1 lines have no pair field) | confirmed |
| controls K12 56/3048, K13 30/1584, K14 10/1563 (2 slow, 1 spurious), K15 16/1447; rates, per CPU hour | identical | confirmed |
| "1 of 40-170 starts" (control), "none in 12,700-58,800 starts per setting" | 41-166; 12,739-58,818 | confirmed |
| sample re-checked: residuals 1e-63 to 1e-76, all D(1) | my code on all 183 real genuine controls: residual <= 5.4e-61, D(1) defect <= 2.5e-60 | confirmed |
| continuation: 78 paths (7 stored + 71 control), 19 reach t < 0.1 (down to 2.2e-5), 18 of them with max|A,b| 7.7e2-1e4, K6.sol.line48 stops at t = 0.026, max|A,b| 35, gap 1.4e-2 -> 1.1e-2 | identical; path files agree with the summary; 2 paths had no accepted step (not mentioned) | confirmed |
| G1 starts = 2 end points with t < 0.1 and max|A,b| < 1e3; G2/G3 = 29 with t < 0.5 | 2 and 29 lines in the start files | confirmed |
| K10: 14 genuine, 7.4%, about 56 per CPU hour, "max|Im A, b| **1.2-16**" | 14, 7.45%, 55.8; max|Im A,b| = **1.05-14.2** (1.2-15.8 is max|A,b|) | counts confirmed; range **wrong** |
| K11: 1 genuine | 1, with c_2 = c_3 (Section 1.4) | confirmed |
| Section 6 table: X1 16,646, X2 4,054, X3 3,976, G1 1,798, G2+G3 6,170; best res; 24,676 complex | identical | confirmed |
| complex near-misses: pair (1,2) in about 95% | 13,478 of 14,196 in X1 (94.9%) | confirmed; the best complex near-miss is at (6,7) |
| K16 579 / 36, K17 775 / 245 | identical | confirmed |
| Section 7: real "about **131,300**" | **130,683** (7,526 + 115,189 + 7,968) | **wrong** |
| "2000 iterations per start" (Section 1) | K1 used maxit = 3000 | minor |
| Section 2: "D(1) gives 3-6 times per CPU hour"; "hinge adds little in d1, about 2.5 times in full" | K3/K1 = 5.0, K6/K7 = 3.8, K4/K2 = 1.25; K4/K3 = 0.67, K6/K3 = 1.27, K2/K1 = 2.7 (counts 3-19, wide intervals) | **overstated**: 1.25-5 |

Two observations from the recount that the note does not state but that strengthen it [N]: in all 153,971 (7, 7)
end points with a barrier (real and complex; all runs except M4), none has res < 1e-8 (the floor is 3.2e-8, C1), while
every (8, 7) control has many (e.g. K12: 216 of 3,048); and most starts of both the (7, 7) runs (85-99%) and the (8, 7)
controls (76-98%) stop at the iteration limit, so the two are compared at the same budget.

## 3. Power

**3.1 Are the controls matched?** By the log headers [X]: A1-A4 / K12 and K6 (d1, delta 1e-3, R 100, unif, isc 0.5);
D1 / K13 (d1, normal, isc 1); E1 / K14 (d1, delta 3e-3, R 300, unif, isc 1); C1 / K15 and K7 (full, unif); M1 / K4;
M2 / K2; M4 / K3; X1 / K10; X2 / K16; X3 / K17: same code, solver (NonlinearSolve LM), maxit 2000, tolerances,
hinges and start distributions; only s (and so the number of unknowns) differs. **B1 (and M3) have no matched control**:
K5 has the same delta = 1e-2 but normal starts. G1-G3, M5, M6 are structured and have no control. Time per start (real runs) is
0.73-0.85 s for (7, 7) and 1.1-1.3 s for (8, 7), so per CPU hour the (7, 7) runs made more starts; the note compares
per start, which is the right unit.

**3.2 Expected counts and excluded factors** (`power.py` -> `power.txt`; genuine counts as in the note, which my own
classification confirms):

| setting | (7, 7) starts | q95 | control: genuine / starts | expected (7, 7) genuine at the control rate (95% CI) | excluded factor |
|---|---|---|---|---|---|
| real d1, delta 1e-3, unif (A1-A4) | 58,818 | 5.1e-5 | K12 + K6: 75 / 3,826 (1.96%) | 1,153 (909-1,442) | 300 |
| real d1, delta 1e-3, normal isc 1 (D1) | 14,463 | 2.1e-4 | K13: 30 / 1,584 | 274 (185-389) | 60 |
| real d1, delta 3e-3, R 300 (E1) | 14,431 | 2.1e-4 | K14: 10 / 1,563 | 92 (44-169) | 15 |
| real d1, delta 1e-2, unif (B1 + M3) | 16,143 | 1.9e-4 | none matched | - | - |
| real full, delta 1e-3, unif (C1) | 12,739 | 2.4e-4 | K15 + K7: 21 / 2,152 | 124 (77-190) | 26 |
| real d1, no barrier (M4) | 1,388 | 2.2e-3 | K3: 15 / 822 | 25 (14-42) | 5 |
| complex d1, normal (X1) | 16,646 | 1.8e-4 | K10: 14 / 188 | 1,240 (688-2,027) | 230 |
| complex full (X2) | 4,054 | 7.4e-4 | K16: 5 / 579 | 35 (11-81) | 4 |
| complex d1, unif (X3) | 3,976 | 7.5e-4 | K17: >= 37 / 775 (lower bound) | >= 190 (135-259) | >= 45 |

The note's "1,000-1,400" for the d1 / delta 1e-3 runs (A1-A4 + D1) is below the point estimate 1,355-1,427 (depending
on whether K6 is pooled with K12; 95% range roughly 1,100-1,830); "140" (C1) and "90" (E1) and "about 1,200" (X1) agree.

**3.3 Is the premise fair?** The expected counts answer "if (7, 7) solutions were as easy to find as (8, 7) ones", and
the note says so. Two reasons why that premise is optimistic, which the note should state [H]:
- The (8, 7) solution sets are positive-dimensional: 1 or 2 dimensions at the stored methods (27 D(1) parameters,
  28 conditions in the D(1) subgroup, Jacobian rank 25-26) [Q: `../NOTES.md` Section 2 table]. A (7, 7) D(1) solution
  has 20 parameters for the same 28 conditions; any solution would most likely be isolated or lie on a smaller set, and
  the basin of an isolated solution under LM from random starts can be much smaller than that of a curve or surface of
  solutions. Partial evidence that one dimension less does not change the rate much: with c_2 fixed, (8, 7) was found
  at about 1 per 150 starts [Q: `../seff7_b/CHECK.md` line 43], close to the free rates here (0.6-2.4%).
- Repeated-node (7, 7) methods are excluded by construction in all but 1,388 real starts (Section 1.4).

**3.4 What could have been missed.** At 95%: a (7, 7) solution set whose per-start hit rate in the A1-A4 setting is
below q95 = 5.1e-5 (one success in about 20,000 starts of that distribution), i.e. below about 1/300 of the lower
95% bound of the (8, 7) rate; in the D1, E1 and C1 settings a rate below 1/15-1/60 of the control's; for complex full mode below
1/4. Also missed by construction: methods with a node gap below delta (including repeated nodes), with max|A,b| above
100 (300), and (in the d1 runs) methods that are not D(1). Non-D(1) real methods were searched only in C1, M2, G3 (power
factor at most 26).

## 4. K16 / K17 refinements (12 jobs started 00:48; all ended by 01:01, 2026-12-12)

Outputs copied to `logs/` (`K16_*.sol.crefout`, `K17_*.sol.crefout`). The split input files hold exactly the 36 K16
candidates and the first 80 of the 245 K17 candidates, in order [X]. Classification [N]:

| run | starts | candidates | refined | author's `classify.py` | my criterion (`classify_a.py`) | genuine per start |
|---|---|---|---|---|---|---|
| K16 (complex, full, delta 1e-3, R 100, normal) | 579 | 36 | 36 | 5 genuine, 2 slow, 29 spurious | 5 genuine, 2 slow, 29 other | 0.86% (95% CI 0.28-2.0%), 5 per CPU hour |
| K17 (complex, d1, delta 1e-3, R 100, unif) | 775 | 245 | 80 | 37 genuine, 4 slow, 39 spurious | 37 genuine, 4 slow, 39 other | >= 4.8%; about 15% (11-18%) if the 80 are representative |

My criterion: last residual < 1e-60 and a quadratic phase in the last three steps (log10 r_k <= 1.5 log10 r_(k-1)
with r_(k-1) < 1e-10; the last step alone can fall short because it hits the 256-bit floor near 1e-75), printed nodes
pairwise distinct. All 42 genuine complex (8, 7) points are non-real (max|Im A,b| 0.5-20) with printed node gaps
0.002-0.13. For the real controls my criterion also recomputes the residual of every refined `.ref` file with my own
code (all <= 5.4e-61) and gives the same counts as the note for K1-K15 (`classify_a_real.txt`).

Consequences for the note: the complex full-mode (7, 7) search X2 (4,054 starts) has low power (expected 35, CI 11-81;
excluded factor 4); X3 (3,976 starts) has good power (expected at least 190). The complex statement in Section 6 holds
for the d1 settings; for full mode (non-D(1)) it is weak.

## 5. Corrections (numbered)

1. **Calibration total.** Sections 2, 4, 7: the (7, 7) calibration runs M1-M6 have 7,526 starts, not 8,128. Hence
   "about 123,300" (Section 4) should be 122,715 and "about 131,300" (Section 7) should be 130,683.
2. **Scope of the barrier** (Sections 1, 4, 6, 7). State that the gap barrier excludes all methods with a node gap below
   delta, including legitimate methods with a repeated node, and that such methods occur among genuine (8, 7)
   controls (K3.sol.line42 with c_2 = c_3 exactly; K11 start 149, complex, c_2 = c_3). Only M4 (1,388 starts) searched
   without barrier. The summary sentences ("no candidate", Section 7 totals) should carry "with all node gaps >= delta
   and max|A,b| <= R".
3. **D(1) scope.** 114,249 of the 130,683 real starts and 20,622 of the 24,676 complex starts are restricted to D(1)
   methods with c_s = 1. Say so in the summary, together with the supporting fact that all 32 genuine (8, 7) controls
   found in mode full are D(1).
4. **Basin factor** (Section 4, [H] paragraph). Replace "smaller by a factor of 1e3 or more would not necessarily have
   been" by the per-setting 95% factors: about 300 (A1-A4), 60 (D1), 26 (C1), 15 (E1), 230 (complex X1), 4 (complex
   full X2); B1 has no matched control.
5. **Premise of the power argument.** Add that the (8, 7) solution sets are 1- or 2-dimensional while (7, 7) D(1)
   solutions, if any, would face a deficit of 8 conditions (20 parameters, 28 conditions in H) and are likely isolated,
   so "as easy to find as (8, 7) ones" is optimistic; cite the c_2-fixed (8, 7) rate as partial evidence that it is not
   badly off.
6. **K10 range** (Section 4): max|Im A,b| of the 14 genuine points is 1.05-14.2, not 1.2-16 (1.2-15.8 is the range of
   max|A,b|).
7. **D(1) gain** (Section 2): "3-6 times per CPU hour" should be "1.25-5 times (K4/K2 1.25, K6/K7 3.8, K3/K1 5.0)", and
   the hinge effect in d1 is 0.67-1.27 times; all from 3-19 genuine per run, so these ratios are uncertain by a factor
   of about 2.
8. **Expected count** (Section 4 addendum): for A1-A4 + D1 the point estimate is about 1,350-1,430 (95% range about
   1,100-1,800); "1,000-1,400" is on the low side but harmless.
9. **K16/K17** (Section 6): add the rates of Section 4 above (K16 5/579 = 0.86%; K17 >= 37/775), and qualify the complex
   conclusion: good power in the d1 settings (X1, X3), low power in full mode (X2: expected 35 at the K16 rate).
10. **Status line** (line 4) is stale: the complex search finished (Section 6), and the note is now checked.
11. **Minor.** K1 used 3000 LM iterations, not 2000. B1 is compared with K5, whose starts are normal, not uniform.
    Section 3 is an interim report superseded by Sections 4-6 (its gap-bin table is from partial logs and cannot be
    reproduced from the final logs); mark it as such. "spurious (stall or cycle near 1e-11)": the refinement histories
    of most non-genuine control candidates cycle with jumps up to 1e-2 (damped Gauss-Newton with damping ||r||^2 near a
    singular point), so "not confirmed" is more accurate than "spurious"; counting them as non-genuine makes the control
    rates lower bounds, which is the safe direction for the power argument. The near-misses with the best residuals
    are at the pair (c_6, c_7) as well as (c_1, c_2) (best real d1 8.9e-8 at (6, 7); best complex 3.95e-8 at (6, 7));
    under D(1), c_6 -> 1 = c_7 is a second confluent limit (b_6 has the factor 1/(1 - c_6)). The quoted checker-B
    figure "0 genuine in 190 free starts" was "6 candidates in 190 starts, the 3 refined ones spurious"
    [Q: `../seff7_b/CHECK.md`, C1].

## 6. Are the conclusions worded at the right strength?

- "No 7-stage method of effective order 7 found", labeled [N], with "a failed search proves nothing" and "this is not a
  proof of nonexistence": right strength, provided the scope of corrections 2 and 3 is attached.
- "would have been found many times over" for a basin like the (8, 7) one: supported in the A1-A4, D1 and X1 settings
  (expected 274-1,240, zero found); for C1, E1 (expected 90-124) still well supported; for X2 (expected 35) only
  moderately. The [H] label is right; the premise needs correction 5.
- "smaller by a factor of 1e3 or more would not necessarily have been [found]": as worded it suggests that every factor
  below 1e3 is excluded; replace by correction 4.
- "the data give no sign of complex (7, 7) solutions with node gaps >= 1e-3": correct for D(1) complex methods with
  max|A,b| <= 100; weak for non-D(1) complex methods.
- "This does not decide whether a Groebner basis of the (7, 7) system is [1]": right.

## 7. Files (this folder) and reproduction

- `recount.py` -> `recount.txt`: per-run recount from the logs (own parser). `pairs_by_res.py` -> `pairs_by_res.txt`:
  best residual by closest node pair. `cont_recount.py` -> `cont_recount.txt`: continuation summary against path files.
- `eval_eo7.jl` (runs the author's `eo7.jl` residual; needs only JSON) and `fo_check.py` (own composition, mpmath
  check of stored methods) -> `fo_check_out.txt`.
- `classify_a.py` -> `classify_a_real.txt`, `classify_a_complex.txt`; `classify_author_K16_K17.txt` (author's
  `classify.py` on K16/K17). `power.py` -> `power.txt`. `logs/`: the K16/K17 refinement outputs.
- Reproduce: copy `rk_seff7_search/{runs,cont,starts,tabs}` from the workstation to a directory W (read only), then
  `python3 recount.py W/runs`, `python3 pairs_by_res.py W/runs`,
  `python3 cont_recount.py ../../effective_order/seff7_search/summary/cont_k8.txt W/cont`,
  `julia --project=ENV eval_eo7.jl ../../effective_order/seff7_search/eo7.jl W/tabs W/starts/z87A1.txt out.json`
  (ENV = any environment with JSON.jl), `python3 fo_check.py out.json W/tabs <method files>`,
  `python3 classify_a.py W/runs K1 ... K15`, `python3 classify_a.py --cplx W/runs/cx/K1[67]_*.crefout`,
  `python3 power.py K16=5/579 K17=37/775`. All laptop runs take under 5 s. No workstation computation was run.
