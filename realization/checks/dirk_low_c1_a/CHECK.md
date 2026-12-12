# Check A of `realization/dirk/low_c1/NOTES.md` (minimal DIRK methods with c_1 != 0, orders 5-9)

2026-12-12. Independent checker A (arguments, labels, msolve inputs). One AI agent; I did not look at check B's folder.
Labels: [P] proved, [X] exact computation, [M] modulo a prime, [N] numerical, [H] heuristic, [Q] quoted.
Notation as in the author's note: DIRK = A lower triangular, any diagonal, c = A1, classical order p (all rooted
trees); Z = stages with a_ii = 0; origin row u: uA = 0, uC = 0; origin column x: Ax = 0, Cx = x; E_k, F_k, d_k, Gamma_k
as in `realization/dirk/lower/NOTES.md` (columns built from eta = 1; Gamma_j = piv(E_j) \ piv(F_j)).

## Verdicts

| claim in NOTES.md | verdict |
|---|---|
| F1 (a literal zero row can be moved to stage 1) | **correct [P]** |
| F2 (a_11 != 0: an origin row lives on stages >= 2 with c = 0; non-literal if no zero row; no node 0 implies type N) | **correct [P]** |
| F3 (end of type O contains a stage with a_kk = 0, c_k = 1) | **correct [P]** |
| F4 (types at s_min from Theorem 10; (a) odd p, no node 0: explicit stage at node 1; (b) p = 6, 8, a_11 != 0: non-literal origin row) | **correct [P]**; one sentence on applicability should be added (correction 1) |
| F5, first part (p = 2q+1, s = 3q-2, start N: d_q = q-1 and at least q-3 stages of Gamma_(q-2) in Z) | **correct [P]**; uses Lemma 4(d) for d_2 = 1 at q = 4 without saying so (correction 2) |
| F5, conclusion at p = 9 ("needs an *interior* explicit stage, *in addition to* the stage at node 1") | **not proved as stated** (correction 3); what is proved: some stage i >= 2 of Gamma_2 has a_ii = 0, and i < s unless Ac lies in span(1, c, c^2) on stages 1..s-1 |
| p = 5: c_1 != 0 exists | **confirmed [N]** (own evaluator, own tree enumeration: orders <= 5 to 5e-51) |
| p = 5: a_11 != 0 forces b_1 = 0, a_44 = 0, c_4 = 1, no node 0 | **confirmed [M]**, label correct; msolve inputs identical to an independent generator; rerun with own inputs modulo 3 other primes: {1}. **New: all four are exact over Q [X]** (Singular, Section 2); the label can be upgraded (correction 9) |
| p = 6: impossible | **confirmed [M]**, label correct; same as above. **New: exact over Q [X]** (case split a_55 = 0 / a_55 != 0, Singular `slimgb`; correction 9) |
| p = 7: c_1 != 0 exists | **confirmed [N]**; wording "all 56 solutions have b_1 = 0, a_77 = 0" needs a qualifier (correction 5) |
| p = 8, 9: none found | **wording "none found [N]" is right**; the expected-count remarks should be labeled [H] and weakened (correction 6); one description of the best points is too strong (correction 7) |
| reproduction of the msolve runs | the stored .ms files are not what `make_ms.py` writes (correction 4) |

Summary: the arguments F1-F4 and the first part of F5 are correct; the p = 9 conclusion of F5 claims more than the
argument gives. The msolve inputs encode exactly the stated systems; the [M] results at p = 5 and 6 are reproduced with
independently generated inputs modulo three further primes, with positive controls at orders 4, 5 and 6, and are now
also exact over Q [X] (Singular; new). The numerical claims are confirmed and mostly worded at the right strength.

## 1. The arguments

**F1.** Let row z be zero (a_zj = 0 for all j, including a_zz). Order the stages z, 1, ..., z-1, z+1, ..., s. Stage z uses
nothing; stages i < z use only stages j <= i < z; stages i > z keep their relative order. So the permuted A is lower
triangular, and a permutation of stages is an equivalence for all problems. Correct [P].

**F2.** (uC)_i = u_i c_i = 0 for all i, so supp(u) is contained in {i: c_i = 0}; with c_1 = a_11 != 0, u_1 = 0. For the
last stage l of supp(u), (uA)_l = u_l a_ll because A is lower triangular, so a_ll = 0; (uA) = 0 writes u_l (row l) as a
combination of the rows of the other stages of supp(u), all with c = 0. If |supp(u)| = 1, row l is zero. If no c_i is 0,
no origin row exists (type N). All correct [P]. The example of FINDINGS 212 (A = [[1/3,0,0],[1,-1,0],[2,-2,0]]) is an
instance of a non-literal origin row with c_1 != 0, so F2 is consistent with the origin-row caveat there.

**F3.** (Ae)_k = a_kk e_k and (Ce)_k = c_k e_k at the first stage k of supp(e). Correct [P]. Dually to F1, a stage
whose column of A is zero can be moved to the last position.

**F4.** The table of Theorem 10 (`../../dirk/lower/NOTES.md`): p = 2q >= 6: (O,O), (O,N), (N,N) need 3q-4, 3q-3, 3q-3;
p = 2q+1 >= 5: 3q-2, 3q-2, 3q-1. At s = 4, 5, 7, 8, 10 (p = 5..9) this gives (O,O) at p = 6, 8 and "at least one O"
at p = 5, 7, 9. (a) follows with F2 (converse) and F3; (b) with F2. Correct [P].
Applicability: Theorem 10 is stated for tableaux with the fewest stages for linear problems (Lemma 1 of that note gives the
spanning of the words only for such tableaux; FINDINGS 212, A-2). Here s equals Theorem 10's lower bound, which holds for
every tableau of linear order p over every field of characteristic 0, so every s-stage DIRK of order p is such a tableau
and the classical-versus-linear and field qualifications of FINDINGS 212 do not arise. The note does not say this
(correction 1).

**F5, first part.** At p = 2q+1, s = 3q-2, start N: the count (q+1) + d_q + dh_q <= s with d_q >= q-1 (type N) and
dh_q >= q-2 (type O, n >= 2) forces d_q = q-1 and dh_q = q-2. Lemma 5 with j = q-2 (2j <= p-1; Gamma_(q-2) has q-1
elements by Lemma 3(a)) and d_(q-2) >= q-3 gives |Gamma_(q-2) cap Z| >= q-3. Correct [P] (for q >= 3; for q = 2 the
bound is empty anyway). At q = 4: d_2 = 1 needs d_4 >= d_2 + 2, i.e. Lemma 4(d) twice (F_2 != 0 in type N); the note
writes "d_2 = 1" without this step (correction 2). 1 is not in Z because a_11 != 0 (a type-N start has a_11 != 0:
otherwise row 1 is zero and e_1 is an origin row); the extra argument via (CA-AC-A^2)1 is also correct (and shows
piv(F_2) = {1}, so Gamma_2 = piv(E_2) \ {1}, with E_2 = span{1, c, c^2, Ac}).

**F5, conclusion at p = 9 (gap).** The note concludes [P] that a 10-stage order-9 method with no node 0 "needs an interior
explicit stage (a_ii = 0 for some 1 < i < s, in addition to the explicit stage at node 1 of F4(a))", and repeats it in
the p = 9 section ("an explicit stage in Gamma_2 other than stage 1, in addition to the explicit stage at node 1").
The argument gives a stage i in Gamma_2 cap Z, i >= 2. Two things are not shown:
- *i < s.* s is in piv(E_2) exactly when the rows 1..s-1 of [1, c, c^2, Ac] have rank 3, i.e. Ac lies in span(1, c, c^2)
  on stages 1..s-1. This is non-generic but not excluded by anything in the note.
- *i differs from the stage k at node 1 (F3/F4(a)).* Nothing excludes k in Gamma_2. It happens in the stored p = 5 method:
  piv(E_2) = {1,2,3,4}, piv(F_2) = {1}, Gamma_2 = {2,3,4}, and the explicit stage at node 1 is stage 4, in Gamma_2 cap Z
  [N, `pivots_E2.py`, `logs/pivots_E2.log`]. (At p = 5 the count of F5 is empty, so this is not a counterexample to the
  p = 9 statement; it shows that the stage at node 1 can lie in Gamma_2.)
What is proved [P]: some stage i >= 2 with a_ii = 0 lies in Gamma_2; it is an interior stage (i < s) unless Ac is in
span(1, c, c^2) on stages 1..9; it may coincide with the stage k at node 1 (if moreover i < s, then k is an interior
explicit stage with c_k = 1). Generically (piv(E_2) = {1,2,3,4}) i is one of the stages 2, 3, 4 [H, as the note says].
So "the method has an explicit stage among 2..s-1" is proved only outside the non-generic case, and "two distinct
explicit stages (one in Gamma_2, one at node 1)" is not proved.

**Theorem 10 and Lemmas 4, 5 are quoted correctly** (statements compared with `../../dirk/lower/NOTES.md` Sections 1-3).

## 2. The msolve inputs

`my_ms.py` (written for this check; it does not import the author's code) enumerates rooted trees as canonical nested
tuples (counts 1, 1, 2, 4, 9, 20, 48, 115 for orders 1..8 asserted against OEIS A000081), builds Phi(t) = prod over children of
A Phi(child) with Phi(leaf) = 1 (so c = A1), gamma(t) = |t| prod gamma(children), and the polynomials
gamma(t) b.Phi(t) - 1 with sympy. The extra equations (t a_11 - 1, u b_1 - 1, v a_44 - 1, v (c_4 - 1) - 1, c_2 c_3) are
written independently.

Result (`logs/compare_ms.log`) [X]: for all seven inputs used for the [M] statements and the controls
(`p4s3_inv11`, `p5s4_inv11`, `p5s4_inv11_invb1`, `_inva44`, `_invc4m1`, `_c2c3zero`, `p6s5_inv11`), the set of
polynomials in the author's file equals my set exactly (no missing, extra or duplicate polynomial; the variable lists
agree). So the inputs encode exactly "s-stage DIRK of order p, all rooted trees through order p, with t a_11 = 1" (plus
the stated extra equation). No parenthesis occurs in any file (asserted while parsing); the largest coefficient is 720
(p = 6), 120 (p = 5), far below 2^31 and below every prime used, so the msolve coefficient bug (CLAUDE.md) cannot apply.

Reproduction detail: `make_ms.py` writes the characteristic line `0`, but every stored .ms file has `65521` there, and
`make_ms.py` has no options for the extra equations of the `_invb1`, `_inva44`, `_invc4m1`, `_c2c3zero` files (they were
appended by hand). `msolve -g 2` on the output of `make_ms.py` as written would run in "characteristic 0", i.e. modulo a
single random prime chosen by msolve (CLAUDE.md caveat). The stored files and the README are right; the script and the
"Run:" line in NOTES Section 3 are not what was run (correction 4).

Own reruns (workstation, msolve f5216f9 build, one core, 16 GB cap), own inputs with coefficients reduced modulo
P = 40009, 1000003, 268435399 (different from the author's 65521, 32003, 1073741789) [M]:

| system | P = 40009 | 1000003 | 268435399 | expected |
|---|---|---|---|---|
| p = 6, s = 5, t a_11 = 1 | {1} | {1} | {1} | {1} (claim) |
| p = 5, s = 4, t a_11 = 1, u b_1 = 1 | {1} | {1} | {1} | {1} |
| ... v a_44 = 1 | {1} | {1} | {1} | {1} |
| ... v (c_4 - 1) = 1 | {1} | {1} | {1} | {1} |
| ... c_2 c_3 = 0 | {1} | {1} | {1} | {1} |
| control p = 5, s = 4, t a_11 = 1 | 33 elements | 33 | 33 | not {1} (methods exist) |
| control p = 5, s = 4, t a_11 = 1, w b_4 = 1 | | 33 elements | | not {1} (b_4 = 1/9) |
| control p = 4, s = 3, t a_11 = 1 | | 43 elements | | not {1} |

Order-6 positive controls (same generator, P = 1000003, methods with a_11 = 0 exist):
- p = 6, s = 5, a_11 = 0, a_55 = 0, a_22 = 271828, a_33 = 314159 (two coordinates of the control family fixed; the
  Jacobian of the 37 order conditions in the 19 variables at six of the author's control solutions has two singular
  values near 1e-15 and one near 1e-8, the last from the nearly singular direction a_55 -> 0; `ctrl_dim.py`,
  `logs/ctrl_dim.log`): basis of 18 linear polynomials, i.e. exactly one point over the algebraic closure of F_P (it has
  a_21 = a_22) [M]; under 1 s.
- the same with only a_22 fixed: basis of 76 elements, not {1} [M]; under 1 s.
- p = 6, s = 5, a_11 = 0 with no other constraint: not finished in 10 min (2.8 GB). The same with w a_22 = 1, and
  p = 6, s = 6, t a_11 = 1 (a positive-dimensional control with a_11 != 0): stopped by hand after 19 min (7.0 and 13.2 GB),
  since the controls above had finished. (Positive-dimensional systems of this size are much harder for msolve than
  the empty one.)
So at order 6 the pipeline returns bases different from {1} when solutions exist; the claimed {1} for t a_11 = 1 at
s = 5 is not an artifact of the generator or of the size of the system.

Are the controls meaningful? The p = 4 and p = 5 controls show that the pipeline (generator, t a_11 = 1, msolve) does not
return {1} when solutions with a_11 != 0 exist, and the control with w b_4 = 1 shows that adding one inverse equation for
a variable that is nonzero on the solutions does not produce {1}. The order-6 controls show the same for the 5-stage
order-6 system itself (with a_11 = 0, where methods exist). The author's controls (p = 4, 5 only; the order-6 control
`p6s5_a11zero` did not finish) are meaningful but smaller than the claimed system; with the order-6 controls here, two
independent generators and six primes, a wrong {1} at p = 6 is unlikely. Modulo primes the statements are [M]; see
below for what is now exact. In the p = 5 basis modulo each prime, b_2 + b_3 + b_4 - 1 is the first element, so b_1 lies
in the ideal modulo P (with b_1 + ... + b_4 - 1 in the ideal).

**Exact results over Q (new, Singular 4 `std`, ordering dp, exact rational arithmetic; own inputs; workstation, one
core, 8 GB cap)** [X]:
- I_5 + (t a_11 - 1, v a_44 - 1) = (1) over Q (14 s): **every 4-stage order-5 DIRK with a_11 != 0 has a_44 = 0** [X].
- I_5 + (t a_11 - 1, v (c_4 - 1) - 1) = (1) over Q (21 s): **... has c_4 = 1** [X].
- I_5 + (t a_11 - 1, a_44, c_4 - 1, c_2 c_3) = (1) over Q (2 s). Since a_44 = 0 and c_4 = 1 hold on every solution with
  a_11 != 0 (the two lines above), adding them loses no solution, so **every such method has c_2 c_3 != 0, hence no node
  0 and a start of type N** [X].
- I_5 + (t a_11 - 1, u b_1 - 1) with `std`: not finished in 15 min (3.1 GB); with a_44 and c_4 - 1 added, `std`: not
  finished in 15 min. With a_44 and c_4 - 1 added and Singular's `slimgb` (also an exact Groebner basis over Q):
  (1) in 250 s. So **every such method has b_1 = 0** [X]. Independently, `slimgb` of I_5 + (t a_11 - 1, a_44, c_4 - 1)
  (26 s) has 19 elements (not (1): methods exist), and b_1 reduces to 0 modulo it, so b_1 lies in this ideal over Q [X].
- controls over Q: I_4 + (t a_11 - 1) (order 4, 3 stages): 43 elements with `std` and with `slimgb`, not (1); the
  19-element basis just mentioned is a control at p = 5 (solutions with a_11 != 0 exist and the basis is not (1)).
- p = 6: I_6 + (t a_11 - 1) over Q directly: `std` not finished in 30 min (6.2 GB), `slimgb` stopped after 12 min. Split
  into the cases a_55 = 0 and a_55 != 0: I_6 + (t a_11 - 1, a_55) = (1) (`slimgb`, 36 s) and I_6 + (t a_11 - 1,
  v a_55 - 1) = (1) (`slimgb`, 2 s). Every complex solution with a_11 != 0 falls in one of the two cases, so there is
  none: **every 5-stage DIRK of order 6 has a_11 = 0, i.e. a literally zero first row** [X] (over C, hence over R).
- order-6 controls over Q (`slimgb`; a_11 = 0, a_55 = 0, two diagonal entries fixed): a_22 = 2/11, a_33 = 3/13 and
  a_22 = 1/7, a_33 = 4/17 each give a basis of 18 linear polynomials (dimension 0, exactly one complex solution, which is
  rational); the first is stored as `methods/s5_p6_rational_a22_2over11_a33_3over13.txt` and satisfies all 37 conditions
  of order <= 6 exactly (48 of order 7 fail; `verify_rational_p6.py`, `logs/verify_rational_p6.log`) [X]. A first
  choice, a_22 = 1/5, a_33 = 1/3, gave (1) both over Q and modulo 1000003: that pair is exceptional (outside the image of
  the two-parameter family). This is a reminder that a control with fixed values must use generic values; the
  controls reported above all have a non-(1) basis.
(I_p denotes the ideal of the order conditions of the s-stage DIRK, s = 4 for p = 5, s = 5 for p = 6.) The author wrote
that Singular over Q "did not finish within 60 s" (and did not try p = 6); with more time, `slimgb`, and a case split at
p = 6, all [M] statements of the note are exact [X].

## 3. The numerical statements

Own evaluator (`check_methods.py`: mpmath, 80 digits, own trees through order p+1):

| file | orders <= p (max residual) | order p+1 | structure |
|---|---|---|---|
| `s4_p5_a11_3over10.txt` | 5e-51 | 1.7e-3 | a_11 = 0.3, b_1 = 0, a_44 = 0, c_4 = 1, b_4 = 1/9 (to 20 digits), no zero row, no node 0; origin-row space 0, origin-column space 1 |
| `s7_p7_a11_1over4.txt` | 6e-61 | 9.7e-5 | a_11 = 0.25, b_1 = 0, a_77 = 0, c_7 = 1, b_7 = 1/16 (to 20 digits), no zero row, no node 0; origin rows 0, origin columns 1 |
| `s4_p5_control_c1zero.txt` | 7e-51 | 2.2e-3 | zero row 1, a_44 = 0.199, c_4 = 0.801: type (O, N) as stated |
| `s7_p7_control_c1zero.txt` | 1e-59 | 7.2e-5 | zero row 1, c_7 = 0.699, a_77 = 0.301: type (O, N) as stated |

(The order p+1 residuals here are |b.Phi - 1/gamma|, so they differ from the author's gamma-weighted numbers; both show
that order p+1 fails.) So the existence claims at p = 5 and 7 are confirmed [N], and F1's remark (no zero row, no node 0)
holds for the stored methods and for all 259 + 56 solutions in the `.sol` files (`struct_sols.py`, `logs/struct_sols.log`).

*p = 5 structure.* All 259 solutions (59 + 122 + 78, none with constraints imposed) have b_1 ~ 0, a_44 ~ 0, c_4 ~ 1,
b_4 = 1/9 to 1e-6 [N]; the [M] statements (exact over Q [X] after this check) cover the first three. Labels correct.

*p = 7 structure.* The 56 solutions are 7 + 23 unconstrained ones and 10 + 16 with b_1 = a_77 = 0 imposed
(`p7s7_*_b10_as.s0.sol`). In all 56, b_1 ~ 0, a_77 ~ 0, c_7 ~ 1, b_7 = 1/16 [N]; but for 26 of them b_1 = a_77 = 0 is a
constraint, not an observation, so the evidence that b_1 = 0 and a_77 = 0 come out by themselves rests on 30 solutions
(plus 2 with an interior explicit stage, also unconstrained in b_1, a_77). c_7 = 1 and b_7 = 1/16 are observed in all 56
(correction 5).

*Controls at p = 6.* "All have ... an explicit last stage with c_5 = 1": 12 of the 514 control solutions have
1e-5 < |a_55| <= 2.5e-4 (`odd_ctrl.py`, `logs/odd_ctrl.log`); in all of them the smallest singular value of [A; C - I] is
about |a_55| and its null vector is about e_5, i.e. they are inaccurate double-precision points next to an explicit last
stage, and one (|a_55| = 2.5e-4) is outside the 1e-4 tolerance of `classify.py`. Harmless; "all, within 3e-4".

*p = 9 controls.* All 17 have zero diagonal entries only at stages 1 and 10 and |Ac - c^2/2| <= 2.5e-12 [N] (`p9ctrl.py`, `logs/p9ctrl.log`).
Confirmed.

*p = 8, 9, "none found".* The counts in the tables agree with the summary lines of the logs (p = 9: 626 + 630 + 1495 +
748 + 771 + 757 + 770 + 762 + 752 = 7,311; p = 8: 4209, 2124, 2049, 1378, 56, 55). "None found [N]" is the right
strength. The expected-count sentences ("about 120 successes would be expected", "about 16 successes would be expected
... if such methods were as easy to reach as the controls") are conditional and not wrong as written, but they are
heuristics and should carry [H]; they also overstate the evidence, for two reasons:
(i) the ratio of success rates c_1 != 0 : control was already 1/3.5 at p = 7, and at p = 8 a method with a_11 != 0 must
have a non-literal origin row (F4(b)): at least two stages with c = 0, the last with a zero diagonal entry and a row that
is a combination of the other rows with c = 0. Solutions with this structure (if any) need not have basins of attraction
comparable to the controls'; the `orig` searches that impose it had 56 and 55 starts (best residual 1e-2) and a positive
control only at p = 5, s = 5;
(ii) at p = 9 (F5) a c_1 != 0 method without node 0 needs a zero diagonal entry in Gamma_2 and an explicit stage at node 1,
and with node 0 a non-literal origin row; the constrained searches cover only stages 2, 3, 4 at one or two node values each.
At p = 6 the same kind of search (0 of 2995 starts) agrees with the [M] result (now [X]), which is the only calibration of the
negative numerics; it does not transfer to p = 8, 9 (correction 6).

*Best points at p = 9.* "Every best point is degenerate in the same way: ... a stage becomes a literal zero row ... and
two other stages merge": there are 9 `.best` files of Julia runs with a_11 != 0 at p = 9. In 7 of them a row has
max-norm <= 1e-4 (6e-10 to 9e-5; in seed902 stage 1 is also unused) and a pair of rows is close (distance 7e-5 to 5e-2)
with large weights of opposite sign. In `ns_p9s10_0-0.4e20.8...seed923.best` (residual 4e-7; row 3 has max-norm 1.2e-4)
and `ns_p9s10_00.25e20.5_seed925.best` (residual 3e-4; no row below 1.4e-2) no two rows are close (smallest distances 0.15
and 0.14, weights of the same sign)
(`best_struct.py`, `logs/best_struct.log`). Replace "every" by "7 of the 9" (correction 7). p = 8: confirmed (rows 7 and 8 within 2e-3 to 5e-3, weights +-30 to +-91, b_1 ~ 1e-10).

## 4. Numbered corrections

1. F4 (and Section 0): add that Theorem 10 is a lower bound for linear order over every field of characteristic 0, so
   every DIRK with s = s_min(p) stages (s_min = Theorem 10's count at p = 5..9) has the fewest stages for linear problems
   and Lemma 1 of `../lower/NOTES.md` applies; the qualifications of FINDINGS 212 (A-1, A-2) do not arise.
2. F5: "d_2 = 1" uses d_4 >= d_2 + 2 (Lemma 4(d) twice; F_2 != 0 in type N). Say so.
3. F5 conclusion, Section 0 table (p = 9 row, "needs an interior explicit stage") and Section 2 p = 9 ("Necessary
   condition [P] (F5): ... an explicit stage in Gamma_2 other than stage 1, in addition to the explicit stage at node 1"):
   not proved as stated. Replace by: [P] some stage i >= 2 in Gamma_2 has a_ii = 0; i < s unless Ac lies in
   span(1, c, c^2) on stages 1..s-1; i may be the stage at node 1 (then, if i < s, that stage is interior). [H] generically i is one of
   stages 2, 3, 4 and differs from the stage at node 1. Mention the p = 5 method, where the stage at node 1 (stage 4) lies in
   Gamma_2 cap Z. The sentence "it explains why the structure seen at p = 5, 7 cannot simply be repeated" holds only in the
   generic case: a method whose explicit node-1 stage is one of stages 2-4 (or with Ac in span(1, c, c^2) on stages 1..9 and
   only the last stage explicit) is not excluded by F5.
4. Reproduction: `make_ms.py` writes characteristic 0 and has no option for the extra equations of the four
   `p5s4_inv11_*` variants; the stored files have 65521 and hand-appended equations. Either make `make_ms.py` take the prime
   and the extra equations, or say in NOTES Section 3 / `ms/README.txt` how the stored files were made; the "Run:" line
   with an input of characteristic 0 would give msolve's single-random-prime answer.
5. p = 7: "All 56 solutions: b_1 = 0, a_77 = 0, ..." should say that b_1 = a_77 = 0 was imposed in 26 of them (the runs
   `*_b10_as.s0`); b_1 = 0 and a_77 = 0 are observed in the 30 unconstrained ones (32 with the 2 of the interior-explicit run);
   c_7 = 1 and b_7 = 1/16 in all 56.
6. p = 8 and p = 9: label the expected-count remarks [H], and add that the c_1 != 0 methods would have a special structure
   (non-literal origin row at p = 8; zero diagonal entry in Gamma_2 and explicit node-1 stage, or a non-literal origin row,
   at p = 9), so the control rates are not a calibration for them; the only calibration of the negative numerics is p = 6
   (agreement with the [M] result, now [X]). "None found [N]" itself is correctly worded.
7. p = 9: "Every best point is degenerate in the same way" is not true for the runs seed923 and seed925 (no merging pair;
   residuals 4e-7, 3e-4; 7 of the 9 Julia `.best` files fit the description). Say "7 of the 9 best points of the Julia runs are degenerate in the same way; the other two (seed923, seed925) have
   no merging pair".
8. Minor: p = 6 controls, "all have an explicit last stage with c_5 = 1": 12 of 514 have 1e-5 < |a_55| <= 2.5e-4 (inaccurate
   points next to it). Add "within 3e-4".
9. Upgrade (new result of this check): the four p = 5 statements (a_11 != 0 forces a_44 = 0, c_4 = 1, b_1 = 0, c_2 c_3 != 0)
   hold exactly over Q [X]: Singular `std` over Q gives (1) for t a_11 = 1 with v a_44 = 1 (14 s) and with v (c_4 - 1) = 1
   (21 s); with a_44 = 0 and c_4 = 1 added (allowed by the first two), `std` gives (1) with c_2 c_3 = 0 (2 s) and `slimgb`
   gives (1) with u b_1 = 1 (250 s). p = 6: with t a_11 = 1, both a_55 = 0 and v a_55 = 1 give (1) over Q (`slimgb`, 36 s
   and 2 s), so no 5-stage order-6 DIRK has a_11 != 0 [X]. Scripts in `sing/`, outputs in `logs/workstation/`. Replace
   "[M, 3 primes]" / "[M]" and "not certified over Q" in the p = 5 and p = 6 lines (Section 0 table, Section 2, Section 4
   "Open") by [X], keeping the msolve runs as a cross-check.

## 5. Files

- `my_ms.py`: own tree enumeration and order conditions; `compare` mode (author's .ms vs own) and `write` mode (msolve input,
  coefficients reduced modulo P). `logs/compare_ms.log`.
- `ms/`: own msolve inputs (three primes, and the controls). Outputs are in the workstation folder `dirk_low_c1_check_a`
  (copied into `ms/` as `.gb`).
- `run_ms_queue.sh`, `run_sing_queue.sh`: workstation queues (one core, memory cap, timeout).
- `sing/`: Singular scripts (std or slimgb over Q, ordering dp; one modulo 1000003) made from own inputs (`*_Q.ms`, char 0;
  `logs/compare_own_Q.log` checks them against the own polynomials). Outputs: `logs/workstation/*.out`, timings and peak
  memory `*.time`, exit status of each job `queue_records.txt` (exit 124 = stopped at the time limit; jobs missing
  there were stopped by hand once they were no longer needed, as stated in Section 2).
- `methods/s5_p6_rational_a22_2over11_a33_3over13.txt`: exact rational 5-stage order-6 DIRK found as a control;
  `verify_rational_p6.py`.
- `ctrl_dim.py` (`logs/ctrl_dim.log`): local dimension of the p = 6 control family.
- `check_methods.py` (`logs/check_methods.log`), `struct_sols.py` (`logs/struct_sols.log`), `odd_ctrl.py`
  (`logs/odd_ctrl.log`), `p9ctrl.py` (`logs/p9ctrl.log`), `best_struct.py` (`logs/best_struct.log`), `pivots_E2.py`
  (`logs/pivots_E2.log`).

## 6. How to reproduce, and what is open

- Compare the author's inputs: `python3 my_ms.py compare 6 5 ../../dirk/low_c1/ms/p6s5_inv11.ms inv11` (and the lines in
  `logs/compare_ms.log`); about 15 s for p = 6 on the laptop.
- Write own inputs: `python3 my_ms.py write P S OUT CHAR [inv11 invb1 inva44 invc4m1 c2c3zero inv_<var> <var>zero
  fix_<var>=<int>]`; msolve: `msolve -g 2 -t 1 -f IN -o OUT` with the prime on line 2; Singular: `Singular -q FILE.sing`.
  Run them with `run_ms_queue.sh CORE TIMEOUT files...` / `run_sing_queue.sh CORE TIMEOUT SINGULAR files...` on the
  workstation (each job pinned to one core, memory capped, under nohup setsid).
- Numerical checks: `python3 check_methods.py FILE s p`, `python3 struct_sols.py s FILES`, `python3 odd_ctrl.py 5 FILES`,
  `python3 p9ctrl.py FILES`, `python3 best_struct.py s FILES`, `python3 pivots_E2.py FILE s`, `python3 ctrl_dim.py SOL 6`,
  `python3 verify_rational_p6.py`; each under 1 minute on the laptop.
- Open: (a) whether the explicit stage of F5 at p = 9 can be the last stage or the stage at node 1 (correction 3);
  (b) existence of 8-stage order-8 and 10-stage order-9 DIRKs without a zero row (only [N] evidence; the order-8 system
  with t a_11 = 1 was not attempted here either).
