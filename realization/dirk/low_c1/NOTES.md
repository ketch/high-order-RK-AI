# Minimal DIRK methods at orders 5-9 with c_1 != 0 (no explicit first stage)

Checked twice (checks/dirk_low_c1_a, checks/dirk_low_c1_b); corrections applied 2026-12-12.
2026-12-11. One agent, for the realization supervisor. Corrections and additions from the two checks are marked
(A-n) for correction n of `../../checks/dirk_low_c1_a/CHECK.md` Section 4 and (B) for
`../../checks/dirk_low_c1_b/CHECK.md`.
Labels: [P] proved here (short argument, given in full) or from a checked lemma (cited); [X] exact computation;
[M] computation modulo a prime; [N] numerical; [Q] quoted (location given); [H] judgment.

DIRK: A lower triangular, any diagonal, c = A1, classical order p (all rooted trees through order p).
s_min(p) = 4, 5, 7, 8, 10 for p = 5..9 (`../lower/NOTES.md`, Theorem 10 [P, checked]; attained [Q] Zhang's tables).
Theorem 10 is a lower bound on the number of stages for linear order p over every field of characteristic 0, so every
DIRK with s = s_min(p) stages has the fewest stages for linear problems, and Lemma 1 of `../lower/NOTES.md` (which needs
that) applies to it; the qualifications made in FINDINGS 212 (fewest stages for linear problems; the field of the
coefficients) do not arise here (A-1).
c_1 = a_11, since row 1 of a DIRK matrix is (a_11, 0, ..., 0); "a_11 = 0" means a literal zero first row.

## 0. Results

| p | s_min | control c_1 = 0 (found here) | c_1 != 0 (no zero row) | structure of the c_1 != 0 methods / reason |
|---|---|---|---|---|
| 5 | 4 | yes [N]; 272/300 starts | **exists** [N], `methods/s4_p5_a11_3over10.txt`, 1e-50 in both checkers | a_11 != 0 forces b_1 = 0, a_44 = 0, c_4 = 1 and no node 0 (start of type N) [X] (Singular over Q, A-9; also [M] modulo 8 primes: 3 here, 3 in A, 2 in B); every 4-stage order-5 DIRK, whatever a_11 is, has c_2 != 0 and c_3 != 0 [M] (B); weighted nodes = Radau IIA, b_4 = 1/9 [N] |
| 6 | 5 | yes [N]; 334/925 | **none** [X]: order 6 with 5 stages and t a_11 = 1 has Groebner basis (1) over Q (Singular, split a_55 = 0 / a_55 != 0; A-9); {1} also modulo 8 primes [M] (3 here, 3 in A, 2 in B) | so every 5-stage DIRK of order 6 has a zero first row [X]; numerics agree (0 of about 3000 starts) [N]; an exact rational example with a_11 = 0: `methods/s5_p6_rational_a22_2over11_a33_3over13.txt` [X] (A) |
| 7 | 7 | yes [N]; 124/310 | **exists** [N], `methods/s7_p7_a11_1over4.txt`, 2e-59 in both checkers | of 56 solutions, 30 unconstrained ones have b_1 = 0, a_77 = 0 (imposed in the other 26); all 56 have c_7 = 1, b_7 = 1/16, no node 0 (start N, end O) [N] (A-5) |
| 8 | 8 | yes [N]; 47/1640 (Julia), 22/1387 (MINPACK) | **none found** [N]: 0/4209 at a_11 = 0.25 (Julia), 0/2124 at -0.4, 0/2049 at 0.6, 0/1378 free (MINPACK); check B, own search: 0/2996 at a_11 = 0.3 against 69/1471 controls (B) | both ends type O [P, Theorem 10]; with a_11 != 0 the origin row is on stages >= 2, and non-literal when no row is zero [P] |
| 9 | 10 | yes [N]; 16/1500 (Julia), 1/616 (MINPACK); 17 stored in `search/solutions/` | **open; none found** [N]: 0 of 7,311 starts (MINPACK and Julia LM; a_11 = 0.25, -0.4, 0.6; with and without the structure of p = 5, 7 and an explicit stage at 2, 3 or 4) | a start of type N (e.g. no node 0) needs some stage i >= 2 in Gamma_2 with a_ii = 0 [P, F5]; i < s unless Ac lies in span(1, c, c^2) on stages 1..9, and i may be the explicit stage at node 1 (A-3); 7 of the 9 best points of the Julia runs are degenerate (a zero row appears or stage 1 is unused, and two stages merge), the other two (seed923, seed925) have no merging pair [N] (A-7) |

Answer to "does c_1 != 0 force an explicit last stage?": at odd p a minimal method with no node c_i = 0 has an explicit
stage at node 1 (a_kk = 0, c_k = 1) [P, F4(a)]; in every c_1 != 0 method found (p = 5, 7) it is the literal last stage
(a_ss = 0, c_s = 1) [N], and at p = 5 this is forced [X] (A-9). The controls at p = 6, 8, 9 all have an explicit last
stage with c_s = 1 as well (type (O, O); at p = 6 within 3e-4, A-8); at p = 5, 7 controls of type (O, N) also occur.


## 1. Definitions and short facts

Notation from `../lower/NOTES.md`: an *origin row* (start of type O) is a row u != 0 with uA = 0, uC = 0
(C = diag(c)); an *origin column* (end of type O) is a column e != 0 with Ae = 0, Ce = e. Type N: none.

**F1 [P].** A literal zero row at stage z can be moved to position 1: permute stage z to the front and shift stages
1..z-1 back by one. A stays lower triangular (row z is zero, and stages before z do not use stage z), and the
permutation is an equivalence of RK methods for all problems. So "a minimal method with c_1 != 0" is meaningful only
as "a minimal method with no zero row" (no stage with Y_i = y_n); all methods with c_1 != 0 reported below have no
zero row and no node c_i = 0 at all.

**F2 [P].** If a_11 != 0, an origin row u has u_1 = 0 (from (uC)_1 = u_1 c_1 = 0), so it lives on stages >= 2 with
c_i = 0. Its last stage l has a_ll = 0, c_l = 0, and row l of A is a combination of the earlier rows of stages with
c = 0 (proof of Lemma 2 there). If no row is literally zero, the support of u has at least 2 stages ("non-literal
origin row"; example in `../../zhang_review/DIRK.md`, Section 1). Conversely, if no node c_i is 0, the start has type N.

**F3 [P].** If e is an origin column and k is the first stage in its support, then a_kk = 0 and c_k = 1: (Ae)_k = a_kk e_k
because A is lower triangular and e_j = 0 for j < k; (Ce)_k = c_k e_k = e_k. So an end of type O always contains an
*explicit stage at node 1* (a_kk = 0, c_k = 1). It is the literal last stage, with a zero last column, if e = e_s.

**F4 [P, from `../lower/NOTES.md` Theorem 10, table in its proof].** At s = s_min(p):
- p even (6, 8): only the pair (O, O) reaches the count; so both ends have type O.
- p = 2q+1 odd (5, 7, 9): (O, O) and (one O, one N) reach 3q-2; (N, N) needs 3q-1. So at least one end has type O.
Consequences with F2, F3: **(a)** at p = 7, 9 (and 5), a minimal method with no node c_i = 0 (start of type N) has an
explicit stage at node 1 (a_kk = 0, c_k = 1) [P]. **(b)** at p = 6, 8 a minimal method with a_11 != 0 has an origin row
on stages >= 2 with c = 0 [P]; with no zero row it is non-literal (at least two stages with c = 0).
Theorem 10 applies to every DIRK with s = s_min(p) stages, since such a DIRK has the fewest stages for linear problems
(Section 0; A-1).

**F5 [P, from Lemmas 4 and 5 and the table of Theorem 10 in `../lower/NOTES.md`].** Let p = 2q+1, s = 3q-2, and let the
start have type N (for example: no node c_i = 0). Then the end has type O and equality holds in
s >= (q+1) + d_q + dh_q, so d_q = q-1 exactly (type N: d_k >= k-1, type O: dh_k >= k-2). Lemma 5 (Zhang) with
j = q-2 (2j <= p-1, so Gamma_j has j+1 elements) and d_{q-2} >= q-3 (type N) give
q-1 = d_q >= d_{q-2} + (q-1) - |Gamma_{q-2} cap Z| >= (q-3) + (q-1) - |Gamma_{q-2} cap Z|,
so **at least q-3 stages i in Gamma_{q-2} = piv(E_{q-2}) \ piv(F_{q-2}) have a_ii = 0** (Z = stages with a_ii = 0).
For q = 4 (p = 9, s = 10): d_4 = 3, and d_2 = 1 because d_4 >= d_2 + 2 (Lemma 4(d) applied twice; F_2 != 0 in type N)
and d_2 >= 1 (type N) (A-2); so some stage i in Gamma_2 has a_ii = 0. i != 1, since a_11 != 0 in type N (otherwise row 1
is zero and e_1 is an origin row), and also because the column (CA-AC-A^2)1 of F_2 has the entry -a_11^2 != 0 at stage 1,
so 1 is a pivot of F_2 (then piv(F_2) = {1} and Gamma_2 = piv(E_2) \ {1}, with E_2 = span{1, c, c^2, Ac}; A, Section 1).
Corrected conclusion (A-3), what is proved [P]: **some stage i >= 2 in Gamma_2 has a_ii = 0**. Two further statements
are *not* proved:
- *i < s* holds unless s is a pivot of E_2, i.e. unless Ac lies in span(1, c, c^2) on stages 1..s-1 (rows 1..9 of
  [1, c, c^2, Ac] of rank 3). This case is non-generic but not excluded here.
- *i differs from the explicit stage k at node 1 of F3/F4(a)*: nothing excludes k in Gamma_2. It happens in the stored
  p = 5 method: piv(E_2) = {1,2,3,4}, piv(F_2) = {1}, Gamma_2 = {2,3,4}, and the explicit stage at node 1 is stage 4,
  which lies in Gamma_2 cap Z [N, A: `pivots_E2.py`]. (At p = 5 the bound of F5 is empty, so this is not a counterexample
  at p = 9; it shows only that the stage at node 1 can lie in Gamma_2.) If i = k and i < s, then k is an interior
  explicit stage with c_k = 1.
[H] Generically piv(E_2) = {1,2,3,4}, so i is one of the stages 2, 3, 4 (hence interior); it then differs from the
stage at node 1 unless that stage is also one of 2, 3, 4.
For q = 2, 3 (p = 5, 7) the bound is empty, which agrees with the methods found (only the last stage is explicit).
By contrast, a start of type O already contains the explicit origin stage in Gamma_2, and the 10-stage controls at
p = 9 found here have zero diagonal entries only at stages 1 and 10 and satisfy C(2) (d_2 = 0) [N].
So at p = 9 a 10-stage method with c_1 != 0 and no node 0 has a stage i >= 2 in Gamma_2 with a_ii = 0 [P]; that this is
an interior explicit stage (1 < i < s) *in addition to* the explicit stage at node 1 is [H] (generic case only; A-3).
The first searches at p = 9 (below) did not impose this. In the generic case it explains why the structure seen at
p = 5, 7 (only the last stage explicit) cannot simply be repeated; a method whose explicit node-1 stage is one of the
stages 2-4, or one with Ac in span(1, c, c^2) on stages 1..9 and only the last stage explicit, is not excluded by F5
(A-3).

## 2. Methods and how they were found

### p = 5, s = 4

- Control (a_11 = 0): MINPACK 272/300 starts [N]; stored `methods/s4_p5_control_c1zero.txt` (60 digits, residual 1e-58,
  orders <= 5 hold to 8e-50 in both independent checkers, order 6 fails; `logs/check_p5.log`). Its end has type N
  (c_4 = 0.80, a_44 = 0.20): pair (O, N).
- **c_1 != 0 exists [N]:** a_11 = 0.3: 59/300; a_11 = -0.5: 122/300; a_11 free: 78/300 (MINPACK, `logs/p5s4_*.log`).
  All 259 solutions have **b_1 = 0, a_44 = 0, c_4 = 1, no zero row, no node 0** (start of type N), and weighted
  nodes = the 3-point Radau IIA nodes (0.155, 0.645, 1) with b_4 = 1/9 (`classify.py`).
  Stored `methods/s4_p5_a11_3over10.txt`: a_11 = 3/10, b_1 = a_44 = 0 imposed; Gauss-Newton at 60 digits converges
  quadratically, residual 3e-52, the 17 x 11 Jacobian has full rank (isolated point for this a_11); orders <= 5 hold to
  7e-50 in both independent checkers, order 6 fails (1.9e-1; series test 1e-2) [N]. It agrees with the checker's
  refinement `../../checks/zhang_review_b/methods/s4_p5_dirk_a11_3over10_b1_0_a44_0_refined.txt` (same entries to the
  printed digits, e.g. a_21 = -0.0829285639896449...) [N], and replaces the old double-precision
  `../../zhang_review/dirk_methods/s4_p5_c1nonzero.txt` (which sits next to this singular point).
- **Forced structure [X]** (exact over Q since check A, A-9; first found [M]): with t a_11 = 1 added, the order-5
  system for s = 4 together with u b_1 = 1, or v a_44 = 1, or v (c_4 - 1) = 1 has Groebner basis {1} modulo 65521, 32003
  and 1073741789 (msolve, `ms/p5s4_inv11_*`) [M]. So every 4-stage order-5 DIRK with a_11 != 0 has b_1 = 0, a_44 = 0
  and c_4 = 1. The system with t a_11 = 1 alone is not {1} (control).
  Also with t a_11 = 1, the equation c_2 c_3 = 0 gives {1} modulo the same three primes (`ms/p5s4_inv11_c2c3zero*`):
  with c_1 = a_11 != 0 and c_4 = 1, no node is 0, so **a_11 != 0 forces a start of type N at p = 5**.
  Exact over Q (A-9; Singular, own inputs of check A, scripts in `../../checks/dirk_low_c1_a/sing/`, outputs in its
  `logs/workstation/`) [X]: `std` gives (1) for I_5 + (t a_11 - 1, v a_44 - 1) (14 s) and for
  I_5 + (t a_11 - 1, v (c_4 - 1) - 1) (21 s), so a_44 = 0 and c_4 = 1; with a_44 and c_4 - 1 added (no solution lost),
  `std` gives (1) with c_2 c_3 (2 s), and `slimgb` gives (1) with u b_1 - 1 (250 s); independently b_1 reduces to 0
  modulo the 19-element `slimgb` basis of I_5 + (t a_11 - 1, a_44, c_4 - 1). (I_5: order conditions of the 4-stage DIRK
  through order 5.) The earlier remark that Singular `std` over Q did not finish in 60 s was only a time limit.
  Cross-checks [M]: the same {1} results modulo 40009, 1000003, 268435399 with check A's independently generated inputs
  (A, Section 2) and modulo 65519 and 1000000007 with check B's (B, Section 3; control u b_2 - 1: 33-element basis).
- **Addition (B) [M]:** c_2 c_3 = 0 alone (a_11 free) also gives {1} modulo 65519 and 1000000007, so every 4-stage
  order-5 DIRK has c_2 != 0 and c_3 != 0, whatever a_11 is; the statement above is a special case.
- Non-literal origin rows at s = 4 with a_11 = 0.3: none (`orig=2.3`: 0/836, `orig=3.4`: 0/1238). Control for the
  `orig` option: at s = 5 (one more stage) 164/300 starts give methods with c_2 = c_3 = 0, row 3 = alpha row 2,
  alpha in {8.6, 0.85, -0.31, ...}, no zero row: non-literal origin rows exist there.

### p = 6, s = 5

- Control (a_11 = 0): MINPACK 180/599; Julia LM 334/925. All have a zero first row and an explicit last stage with
  c_5 = 1 within 3e-4 (type (O, O), as Theorem 10 requires): 12 of the 514 control solutions (180 + 334)
  have 1e-5 < |a_55| <= 2.5e-4, inaccurate double-precision points next to an explicit last stage (A-8).
- **No method with a_11 != 0 [X]** (exact over Q since check A, A-9; first found [M]): the order-6 system for s = 5 with
  t a_11 - 1 = 0 (21 unknowns, 38 equations) has Groebner basis {1} modulo 65521, 32003 and 1073741789 (msolve 0.11, a
  few seconds; `ms/p6s5_inv11*`) [M]. Controls of the same pipeline: s = 4, p = 5 and s = 3, p = 4 with t a_11 = 1 give
  bases different from {1} (methods exist). The largest coefficient is 720, so the msolve coefficient bug for
  coefficients >= 2^31 cannot apply (A, Section 2).
  Exact over Q (A-9) [X]: Singular `slimgb` gives (1) for I_6 + (t a_11 - 1, a_55) (36 s) and for
  I_6 + (t a_11 - 1, v a_55 - 1) (2 s) (I_6: order conditions of the 5-stage DIRK through order 6); every complex
  solution with a_11 != 0 falls in one of the two cases, so **every 5-stage DIRK of order 6 has a_11 = 0, i.e. a
  literally zero first row** [X] (scripts `../../checks/dirk_low_c1_a/sing/p6s5_inv11_a55*_Q_slimgb.sing`). Without
  the case split, `std` and `slimgb` over Q did not finish (30 and 12 min). Order-6 controls over Q with a_11 = a_55 = 0
  and two diagonal entries fixed to generic values give a basis of 18 linear polynomials (one rational solution).
  Cross-checks [M]: {1} also modulo 40009, 1000003, 268435399 (A, own inputs, with order-6 positive controls at
  a_11 = 0) and modulo 65519, 1000000007 (B, own inputs; B's order-6 control without t a_11 - 1 did not finish in
  1800 s, so B's positive control is the p = 5 system).
- **Exact rational example (A) [X]:** `methods/s5_p6_rational_a22_2over11_a33_3over13.txt` (copied from check A), the
  unique solution with a_11 = a_55 = 0, a_22 = 2/11, a_33 = 3/13; all 37 conditions of order <= 6 hold exactly, order 7
  fails (A: `verify_rational_p6.py`); `../../checks/dirk_order15/supervisor_alltrees_dirk.py` gives 7e-128 through
  order 6 and 0.12 at order 7 [N]. A first choice a_22 = 1/5, a_33 = 1/3 gave (1): that pair is exceptional, so controls
  with fixed values must use generic values (A).
- Numerical agreement [N]: a_11 = 0.25: 0/508 (MINPACK), 0/611 (Julia); -0.4: 0/514; 0.6: 0/540; free: 0/246;
  0.25 with b_1 = a_55 = 0 imposed: 0/576; non-literal origin rows `orig=2.3` 0/436, `orig=3.4` 0/426. The best
  residuals (1e-9 to 1e-5) belong to points running off to infinity (e.g. best Julia point: max|x| = 284, b_4 = -b_5 = 284,
  rows 4 and 5 nearly equal), not to solutions.
- At s = 6 (one more stage) with a_11 = 0.25 and `orig=2.3`, 13/360 starts converge, all with alpha -> 0 (a literal
  zero row at stage 3); no non-literal origin row was found at order 6 even with an extra stage [N].

### p = 7, s = 7

- Control (a_11 = 0): MINPACK 38/175 (`c` starts), Julia LM 124/310. Both end types occur (13 of 38 have an explicit
  last stage with c_7 = 1, 25 have type N at the end). Stored `methods/s7_p7_control_c1zero.txt` (70 digits, residual
  2e-69; end of type N: c_7 = 0.699, a_77 = 0.301).
- **c_1 != 0 exists [N]:** a_11 = 0.25: 7/157 (MINPACK), 23/210 (Julia); a_11 = 0.25 and -0.5 with b_1 = a_77 = 0
  imposed: 10/170, 16/178. All 56 solutions have **b_1 = 0, a_77 = 0, c_7 = 1, b_7 = 1/16, no zero row, no node 0**
  (start of type N), but b_1 = a_77 = 0 was imposed in 26 of them (the runs `*_b10_as.s0`); b_1 = 0 and a_77 = 0 are
  observed in the 30 unconstrained ones (32 with the 2 of the interior-explicit run below); c_7 = 1 and b_7 = 1/16 are
  observed in all 56 (A-5). The weighted nodes are not always Radau: in 26 of them three weights vanish (stages 1-3 or 1,2,4) and
  the 4 weighted nodes are the Radau IIA nodes (0.0886, 0.4095, 0.7877, 1); 5 have two zero weights; 25 have only
  b_1 = 0 and 6 distinct weighted nodes. A node near 0.787 appears in most of them; b_7 = 1/16 in all.
- Stored `methods/s7_p7_a11_1over4.txt`: a_11 = 1/4, b_1 = a_77 = 0 imposed; quadratic convergence at 70 digits to
  residual 2e-70; 2 singular values of the 85 x 32 Jacobian are 0 (a family of dimension >= 2 for fixed a_11, if the
  rank is locally constant); nodes c = (0.25, 0.1056, 0.5865, 0.4244, 0.0341, 0.7860, 1). Orders <= 7 hold to 2e-59 in
  both independent checkers, order 8 fails (1.8e-1) (`logs/check_p7.log`) [N].
- b_1 != 0 with a_11 != 0: a_11 = 0.25, b_1 = 0.1 fixed: 0/203 (Julia; best residual 1e-7 at max|x| = 1.4e3), and at
  p = 5: 0/1155 [N]; at p = 5 this is the [X] statement above. Pattern [N]: b_s = 1/(q+1)^2 (1/9, 1/16 at p = 5, 7),
  the weight of node 1 in the (q+1)-point Radau IIA rule, also when the other weighted nodes are not Radau nodes.
- The c_1 != 0 family does not continue smoothly to a_11 = 0 (`cont.py` from the stored method, b_1 = a_77 = 0 held:
  residual 2e-15 down to a_11 = 0.1, then 1e-7 to 4e-6 for 0.001 <= a_11 <= 0.05, i.e. no solution reached, and a
  control at a_11 = 0; `logs/cont_p7_back.log`), and continuation from 14 controls with b_1 = 0 to a_11 = 0.25 reached
  a solution in 2 of the 14 paths (`logs/cont_p7_from_b1ctrl.log`) [N].
- With an additional interior explicit stage (stage 3 explicit with c_3 = 0.5, a_11 = 0.25): 2/151 (Julia, laptop) [N].

### p = 8, s = 8

- Control (a_11 = 0): MINPACK 22/1387 (30 min, one core), Julia LM 47/1640 (15 min). All 69 have a zero first row
  and an explicit last stage with c_8 = 1 (type (O, O)). Stored `methods/s8_p8_control_c1zero.txt` (50 digits,
  a_88 = b_2 = 0 imposed, both seen at 1e-7 / 1e-49 in the unconstrained polish; residual 1e-49; orders <= 8 hold to
  9e-40 in both independent checkers, order 9 fails (0.26); `logs/check_p8_control.log`) [N]. Zhang's exact 8-stage
  method (`external/RKResearch/ai-generated/lean/evidence/reviewed-native-dirk-eight-sharp/tableau.json`, entries
  a + b sqrt(21)) also has a zero first row [Q]; `dirk_eval.py` gives residual 3e-15 through order 8 for it [N].
- **Theorem 10 [P]:** both ends have type O; by F2 a method with a_11 != 0 has an origin row on stages >= 2 with c = 0.
- **No method with a_11 != 0 found [N]:** Julia LM with a_11 = 0.25: 0/4209 starts (40 min); MINPACK with a_11
  free (penalty near 0): 0/1378 (60 min); non-literal origin rows `orig=2.3`, `orig=3.4` with a_11 = 0.25: 0/56,
  0/55 (laptop, weak); Julia LM with a_11 = -0.4: 0/2124, a_11 = 0.6: 0/2049 (20 min each). The best points (residual
  4e-10) are degenerate: stages 7 and 8 nearly equal (within 2e-3 to 5e-3), with weights of size 30 to 91 and opposite
  sign (two stages merging), and b_1 = b_2 = 0 (b_1 ~ 1e-10; A, Section 3).
  Check B's own search (B, Section 4; own numba Jacobian, MINPACK, own start distribution) [N]: 0/2996 starts at
  a_11 = 0.3 (best ||r||_2 = 1.5e-5) against 69/1471 controls at a_11 = 0; all 69 controls have a zero first row and an
  explicit last stage at node 1 (2 of them only to about 1e-5).
  [H] (A-6) With the control's success rate (2.9%) about 120 successes would be expected in the 4209 starts if such
  methods were as easy to reach as the controls (check B: about 140 in its 2996 starts). This is weaker evidence than
  it looks: a method with a_11 != 0 and no zero row must have a non-literal origin row (F4(b): at least two stages with c = 0, the last
  with a zero diagonal entry and a row that is a combination of the other rows with c = 0), a special structure whose
  basins of attraction need not be comparable to the controls'; the `orig` searches that impose it had only 56 and 55
  starts (best residual 1e-2), with a positive control only at p = 5, s = 5. So the control rates do not calibrate the
  searches for these methods. The only calibration of the negative numerics is p = 6, where the same kind of search
  (0 of about 3000 starts) agrees with the [X] result. "None found [N]" itself is the right strength.
- No msolve computation: the order-8 system (45 unknowns, 200 equations of degree up to 8) was too large to even
  write out with sympy within the laptop limits; not attempted on the workstation.

### p = 9, s = 10

- Control (a_11 = 0): MINPACK 1/616 (60 min), Julia LM 16/1500 (60 min). All 17 have a zero first row, an explicit
  last stage with c_10 = 1 (type (O, O)), C(2) (|Ac - c^2/2| < 3e-12) and zero diagonal entries only at stages 1 and 10.
  All 17 are stored in `search/solutions/s10_p9_dirklowc1_ctrl_*.txt` (double precision, residual <= 5e-12). One of
  them polished at 40 digits (a_10,10 = 0 imposed): `methods/s10_p9_control_c1zero.txt` (also
  `search/solutions/s10_p9_dirklowc1_ctrl_polished40.txt`), quadratic convergence to 6e-33, 5 zero singular values of
  the 486 x 63 Jacobian; orders <= 9 hold to 4e-28 in both independent checkers, order 10 fails (0.28)
  (`logs/check_p9_control.log`) [N]. Zhang's exact 10-stage method (`.../reviewed-native-dirk-nine-sharp-c35/
  tableau.json`, all 8 real conjugates) gives residual <= 1e-10 in `dirk_eval.py` [N]; it has a zero first row [Q].
- **Necessary condition [P] (F5, corrected per A-3):** a 10-stage order-9 method with no node 0 has a stage i >= 2 in
  Gamma_2 with a_ii = 0, and an explicit stage k at node 1 (F4(a)). i < s unless Ac lies in span(1, c, c^2) on stages
  1..9; i may equal k (as the node-1 stage 4 lies in Gamma_2 cap Z in the stored p = 5 method). That i is interior and
  distinct from k is [H]: when piv(E_2) = {1,2,3,4} (the generic case) i is one of stages 2-4, so interior, and distinct
  from k unless k is also one of stages 2-4.
- **Searches with a_11 != 0, all with 0 successes [N]:**

| solver | constraints (besides a_11) | a_11 | starts | best residual (max abs entry) |
|---|---|---|---|---|
| MINPACK | none | 0.25 | 626 | 6e-5 |
| MINPACK | b_1 = a_10,10 = 0, c_10 = 1, b_10 = 1/25 | 0.25 | 630 | 2e-6 |
| Julia LM | none | 0.25 | 1495 | 2e-8 (39) |
| Julia LM | b_1 = a_10,10 = 0, c_10 = 1, b_10 = 1/25 (stopped after 9 min) | 0.25 | not recorded | 2e-6 (8) |
| Julia LM | a_22 = 0, b_1 = a_10,10 = 0, c_10 = 1 (stopped after 20 min) | 0.25 | not recorded | 4e-10 (195) |
| Julia LM | stage 2 explicit with c_2 = 0.5 (a_22 = 0, a_21 = 0.5), b_1 = a_10,10 = 0, c_10 = 1 | 0.25 | 748 | 1e-7 (435) |
| Julia LM | stage 2 explicit with c_2 = 0.5, nothing else | 0.25 | 771 | 3e-4 |
| Julia LM | stage 2 explicit with c_2 = 0.8, b_1 = a_10,10 = 0, c_10 = 1 | -0.4 | 757 | 4e-7 (12) |
| Julia LM | stage 3 explicit with c_3 = 0.5, b_1 = a_10,10 = 0, c_10 = 1 | 0.25 | 770 | 4e-9 (20) |
| Julia LM | stage 4 explicit with c_4 = 0.5, b_1 = a_10,10 = 0, c_10 = 1 | 0.25 | 762 | 6e-9 (10) |
| Julia LM | stage 2 explicit with c_2 = 0.3, b_1 = a_10,10 = 0, c_10 = 1 | 0.6 | 752 | 8e-7 (392) |

Total: 7,311 recorded starts with a_11 != 0 at p = 9 (plus two runs stopped early), 0 successes. Logs
`logs/ns_p9s10_*.log`, `logs/p9s10_*.log`; best points `sols/*.best`.

  [H] (A-6) With the control's success rate (16/1500 = 1.1% per start for Julia LM) about 16 successes would be
  expected in the 1495 unconstrained starts at a_11 = 0.25 if such methods were as easy to reach as the controls; at
  p = 7 the ratio of the two rates was about 1/3.5 (23/210 vs 124/310). This overstates the evidence: a c_1 != 0 method
  whose start has type N (e.g. no node 0) needs a zero diagonal entry in Gamma_2 and an explicit node-1 stage (F5), and
  one whose start has type O (which needs a node 0) a non-literal origin row (F2); this is a special structure whose basins of attraction need not be comparable to the controls';
  the constrained searches cover only stages 2, 3, 4 at one or two node values each. So the control rates do not
  calibrate these searches; the only calibration of the negative numerics is p = 6 (agreement with the [X] result).
  **7 of the 9 best points of the Julia runs are degenerate in the same way** (A-7): stage 1 is unused or a stage
  becomes a nearly zero row (max-norm 6e-10 to 9e-5; so c_1 = 0 after reordering, F1), and two other stages merge
  (nearly equal rows, distance 7e-5 to 5e-2, weights of opposite sign and size 20 to 200). The other two have no merging
  pair: `ns_p9s10_0-0.4e20.8540550c101_seed923` (residual 4e-7; row 3 has max-norm 1.2e-4) and
  `ns_p9s10_00.25e20.5_seed925` (residual 3e-4; no row below 1.4e-2), with smallest row distances 0.15 and 0.14 and
  weights of the same sign (A, `best_struct.py`). In the 7, the searches try to reach a c_1 = 0 method with one stage
  spent on a merged pair. [H] This suggests that at p = 9 a 10-stage method without a zero row does not exist, but
  nothing here proves it; the searches with an explicit stage at 2, 3 or 4 (the generic case of F5) cover only a few
  node values.



## 3. Reproduce

Code (Python 3 with numpy, scipy, numba, mpmath, sympy; Julia 1.10 with NonlinearSolve.jl; msolve 0.11):
- `dirk_eval.py`: residuals gamma(t) b.Phi(t) - 1 for all rooted trees through order p and their exact Jacobian,
  numba, forward mode with triangular sparsity, trees by Butcher product (Zhang's instruction-table idea, as in
  `search/rkjit.py`, which handles only strictly lower triangular A, hence a new kernel). `python3 dirk_eval.py`
  compares with finite differences and with a direct recursion on child lists.
- `search.py p s MODE nstart seed tlimit outprefix [init [options]]`: random starts + MINPACK LM (scipy), MODE = 0
  (a_11 = 0, control), a value (a_11 fixed), or `free` (a_11 free with a penalty near 0, then re-solved with a_11 fixed
  at the value reached). Options fix entries, weights, nodes, or impose a non-literal origin row `orig=k.l`
  (c_k = 0, row l = alpha row k). Successes (residual 2-norm < 1e-11, |x| < 1e3) are written to `sols/*.sol`.
- `ns_dirk.jl TABLE s SPEC nstart seed tlimit outprefix`: the same search with NonlinearSolve.jl
  `LevenbergMarquardt()` (geodesic acceleration; project default), the same kernel ported to Julia, tree tables from
  `write_table.py` (`tables/`); SPEC fixes entries (`i=v`, 0-based index in x), nodes (`c<k>=v`) or makes stage k
  explicit with node v (`e<k>=v`: a_kk = 0, a_k1 = v - sum_{1<m<k} a_km). Writes `.sol` and the best point `.best`.
  On the p = 7 control it had 124/310 successes in 40 s against 38/175 in 50 s for MINPACK (about 3.6 times as many
  successes per second); it was used for all later runs at p = 8, 9.
- `classify.py s files`: structure of the solutions (zero rows, zero weights, nodes 0, explicit stages at node 1,
  weighted nodes).
- `polish.py`: Gauss-Newton at 60-70 digits with minimum-norm steps from the SVD; writes `methods/*.txt`.
- `make_ms.py`: msolve input (all trees, expanded, no parentheses), option `inv11` adds t a_11 - 1; inputs, bases
  (`.gb`) and Singular scripts (`ms2sing.py`) in `ms/`. Run: `msolve -g 2 -t 1 -f IN -o OUT`.
  Correction (A-4): on 2026-12-11 `make_ms.py` wrote the characteristic line `0`, while the stored `ms/*.ms` files have
  65521 there, and the extra equations of the four `ms/p5s4_inv11_*` variants were appended by hand; `msolve -g 2` on a
  file with characteristic 0 works modulo one random prime of msolve's choosing. `make_ms.py` now takes the
  characteristic (`P=<int>`, default 65521; `P=0` is refused) and the options `invb1`, `inva44`, `invc4m1`, `c2c3zero`,
  and reproduces all eight stored `.ms` files byte for byte (checked with `cmp`, 2026-12-12); the commands are in
  `ms/README.txt`. The runs modulo 32003 and 1073741789 replaced line 2 (equivalent to `P=32003`, `P=1073741789`).
- Exact computations over Q (A-9) were made by check A with its own inputs: `../../checks/dirk_low_c1_a/sing/`
  (`Singular -q FILE.sing`), outputs and timings in `../../checks/dirk_low_c1_a/logs/workstation/`.
- `cont.py`: continuation in a_11. `sol2files.py`: writes `.sol` entries as tableau files (used for `search/solutions/`).
- `run_core.sh`, `launch.sh` (MINPACK), `run_ns.sh`, `launch_ns.sh`, `wait_launch.sh` (Julia): workstation runs (one
  pinned core each, 8 GB cap, nohup setsid, PIDs in `pids.txt` in the workstation folder). Laptop runs: at most two at a
  time, under 1 minute each. All logs in `logs/`, all solutions found in `sols/` (one x per line: lower triangle of A
  by rows including the diagonal, then b; `#` header with source and residual).
- Independent checks of each stored method: `realization/checks/dirk_order15/supervisor_alltrees_dirk.py FILE s p`
  (fixed-point integer arithmetic at 130 digits on the decimal entries, all trees through order p+1) and
  `realization/checks/tools/series_test_own.py FILE s p` (power series of numerical and exact solutions of three
  nonlinear systems); logs `logs/check_*.log`.

Runs stopped early by hand (logs end with a termination trace, no summary line): `ns_p9s10_*_seed903` (9 min),
`*_seed911` (20 min; a_22 = 0 let stage 2 become a zero row, so replaced by the `e<k>` runs), `*_seed913` (18 s,
started by mistake), the MINPACK run `p8s8_m0_seed12_n` (a few minutes; superseded). `logs/workstation_pids.txt` is the
PID record of the workstation runs. All workstation jobs have finished; raw outputs are also kept in the workstation
folder `dirk_low_c1`.

## 4. Open

- p = 9: existence of a 10-stage method with no zero row. Next steps: Julia LM runs with an explicit stage at each
  position 2..9 and several node values, b_1 = 0 and an explicit last stage at node 1, many more starts; or an
  algebraic approach on the structure forced by F5 (d_2 = 1, d_4 = 3, dh_4 = 2).
- p = 9 (A, Section 6): whether the zero-diagonal stage of F5 can be the last stage (Ac in span(1, c, c^2) on stages
  1..9) or the explicit stage at node 1 (A-3).
- p = 8: [M] or [P] for "no method with a_11 != 0"; the msolve system is large (45 unknowns, degree 8; not attempted
  by either check).
- The statements at p = 5, 6 are now exact over Q [X] (A-9); the earlier item "certificates over Q" is closed. Open:
  why b_1 = 0 and b_s = 1/(q+1)^2 at odd p (seen at p = 5, 7; b_1 = 0 [X] at p = 5, b_4 = 1/9 only [N]).
