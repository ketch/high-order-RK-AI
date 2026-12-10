# Independent check of `realization/effective_order/` (NOTES.md, methods/)

Checker session, 2026-12-10. No code of the author was imported or read before writing mine.
Everything ran on the laptop in under 1 minute and 1 GB each; the workstation was not needed.

## Scripts (this folder)
- `effv.py`: verifier written from scratch. Rooted trees as nested sorted tuples; elementary weights
  alpha(t) = b^T Phi(t); root-containing-subtree cuts; product (chi*psi)(t) = sum over root-containing subtrees R
  (including empty and t) of chi(forest t\R) psi(R); beta solved order by order (beta(.) = 0, Butcher 2016
  Lemma 388A; orders 2..p, beta at order n-1 from the order-n equations by least squares, iterative refinement in
  mpmath at 100 digits with an exactly integer L_n). Effective order p means: residual of
  (alpha*beta)(t) - (beta*e)(t) is zero (< 1e-60 in gamma-weighted max norm) for all |t| <= p; "fails at p+1" means the
  order-(p+1) residual after the least-squares beta (unique, since L_n has full column rank) is not zero.
  Linear problems: restriction to caterpillars (see 1.4).
- `calib.py` (calibration), `check_methods.py` (one file), `run_all.py` (all 96 files; log `run_all.log`,
  summary `summary.txt`), `proof_check.py` (+ `proof_check.log`), `count_check.py`, `hcount_check.py` (+ `.log`).

## 1. Numerical claims [N]

### 1.1 Calibration (`calib.py`)
- Product convention: product of two random RK methods (composed 7-stage tableau) equals my cut formula on all trees
  of order <= 7, error 3e-51 (50 digits). e*e = 2^|t| e (4e-50). Associativity (4e-50). Tree counts 1,1,2,4,9,20,48,115,286
  (order 10: 719); caterpillars 2^(n-2).
- Butcher 1969 effective-order-5 method (tableau in LITERATURE.md): residuals 0 / 1e-51 through order 5, order 6
  residual 1.0, so effective order exactly 5. beta on orders 2,3 is 0, on order 4 it is +-1/960 and +-1/480 (printed
  1.0416667e-3, 2.0833333e-3, -1.0416667e-3, -2.0833333e-3), as stated in NOTES.
- RK4: effective order exactly 4 (order-5 residual 1.0).
- Butcher's 7-stage classical order-6 method (tableau from memory; I verified classical order 6 exactly: alpha = e through
  order 6, error 3e-51, fails at 7): effective order 6 (residuals 1e-51), fails at 7 (3.3).

### 1.2 All files in `methods/` (96 files; `summary.txt`). Columns: (s, p, family, trees used): files, number passing
(all residuals through order p < 1e-60 and order p+1 residual > 1e-20), max residual through p, min residual at p+1.

| s | p | claim | files | pass | max resid <= p | min resid at p+1 |
|---|---|---|---|---|---|---|
| 6 | 6 | all trees | 8 | 8 | 3.5e-91 | 1.0 |
| 8 | 7 | all trees | 3 | 3 | 1.1e-90 | 0.52 |
| 10 | 8 | all trees | 5 | 5 | 2.3e-95 | 0.96 |
| 11 | 8 | all trees | 2 | 2 | 1.7e-99 | 0.36 |
| 12 | 9 | all trees (p9s12G_4) | 1 | 1 | 4.5e-99 | 0.28 |
| 13 | 9 | all trees | 4 | 4 | 8.1e-93 | 0.29 |
| 7 | 7 | linear (caterpillars) | 30 | 30 | 4.1e-96 | 1.0 |
| 9 | 8 | linear | 36 | 36 | 5.9e-94 | 0.12 |
| 12 | 9 | linear (d1cat) | 7 | 7 | 1.1e-97 | 0.21 |

All smallest-stage nonlinear methods, and all linear ones, are confirmed. The linear-only methods (s7, s9_p8, s12 d1cat)
all fail with all trees already at order 5 (residual up to 6e4), so they are genuinely linear-only. The (12, 9) nonlinear
method fails at order 10 (0.28), as do the others one order above their claim. Residuals through p are at the 1e-91..1e-99 level,
consistent with the 480-bit files.
The 8 (6,6) files: 4 pass the D(1)-type defect tests, 4 do not (see 2.7), as NOTES says.

### 1.3 What I did not check
Lower bounds (p <= S_eff(p), "7 stages / 8 stages not found") and the claims of non-existence by search; beta(.) = 0 is
taken from Lemma 388A, not re-derived; the residual at p+1 is for the beta with beta(.) = 0 only.

### 1.4 Definition for linear problems
For y' = M(t) y, written autonomously as (y, tau)' = (M(tau) y, 1): the leaf elementary differential has a y-part and a
tau-part 1; a non-leaf child has zero tau-part; f is linear in y. So f^(k)(F(c_1),...,F(c_k)) is nonzero only if at
most one child is a non-leaf: the surviving trees are the caterpillars (non-leaf vertices form a path from the root).
Cuts of a caterpillar give caterpillars, so the equations close on caterpillars. This agrees with NOTES (caterpillars, 2^(n-2)
of order n). By hand; independence of the caterpillar differentials for general M(t) not tested.

## 2. Proof check of NOTES Section 2
Numerical tests (`proof_check.py`, 60 digits): all hold to 1e-60.
- Lemma 1 on random characters (all trees, chi(.) arbitrary), |v| <= 6: error 1.2e-60.
- Corollary 2: random chi, psi in H (constructed by solving delta = 0): product and inverse in H (delta 1e-60); e in H (delta 0).
- Theorem 3, (<=): beta in H random, alpha = beta e beta^{-1}: delta_alpha = 0 (1e-60). Generic beta (beta(.) = 0): alpha violates 16 of the 17 defect
  relations for |v| <= 5, as stated in NOTES.
- Theorem 3 on actual methods: for the (6,6), (7,8), (8,10), (8,11), (9,12) files, max |delta_alpha| (|v| <= p-1) and max
  |delta_beta| (|v| <= p-2) are both 1e-60 or both of size 1e-2 (files 3,4,5,7 of p6test, exactly the non-D(1) ones, d up to 3.5). Never one without the other.

Statement by statement:
1. **Defect formula for RK, d^T = b^T(A + C - I)**: correct (Phi([v]) = A Phi(v), Phi(v o .) = c .* Phi(v)). Complete.
2. **"Conversely alpha in H_m gives d = 0 when the stage vectors span K^s"**: correct as a conditional, but the
   span hypothesis is not proved and fails for methods with redundant stages (e.g. split a stage into two identical ones;
   alpha is unchanged, d != 0). It also needs the number of trees of order <= m to be >= s. For the files I tested, the span of
   Phi(v), |v| <= p-1, has full rank s (table in `proof_check.log`). So "alpha in H iff D(1)" is not a theorem for all
   methods; GAP (minor; the label [P] should say "under the span assumption"). Nothing later depends on the converse
   except the sentence that D(1) is the natural parametrization.
3. **e in H**: complete and correct (gamma([v]) = m gamma(v), gamma(v o .) = m gamma(v)/|v|).
4. **Lemma 1**: proof read line by line, including the v = . case; correct and complete.
5. **Corollary 2**: complete (closure by Lemma 1, inverse by induction on |v| through chi * chi^{-1} = 1). The identity of the
   group (delta_1 = 0) is implicit.
6. **Theorem 3**: complete. (*) follows from Lemma 1 for both products since delta_e = 0; (<=) clear; (=>) induction with
   leaf cuts. The rank argument for N(v,u) is right, with one clarification: removing a root-leaf of u o . also returns u,
   so the diagonal entry is 1 + (number of leaf children of the root of u) >= 1; the other entries (non-root leaves) are at
   trees of strictly larger root degree. The proof's phrase "has a nonzero entry at u" is correct; the diagonal is not
   always 1. Base case m = 1 correct (gives beta([.]) = 0).
7. **Counting inside H**: the dimension h_n = T_n - T_{n-1} is correct (relations are independent because each contains
   its own single-child tree [v] and v o . has >= 2 root children for |v| >= 2). The step "the T_{n-1} defect combinations hold
   automatically and beta in h_{n-1} enters through the injective L_n, leaving h_n - h_{n-1} conditions" is only sketched:
   it needs (a) the defect combinations vanish identically on the order-n equations (follows from (*)), and (b) L_n maps
   the defect-satisfying beta into the kernel D of the defect functionals. (b) is not argued. I tested it:
   for n = 3..9, D L x = 0 to 1e-15 for x in h_{n-1}, dim ker D = h_n = 1, 2, 5, 11, 28, 67, 171
   (`hcount_check.py`). So the count is correct, the proof has this gap (verified numerically for n <= 9, not proved for all n).
   Also the count is a count of equations; independence of these conditions as functions of the tableau is not claimed or tested.
   Total through p: h_p + 1 = 6, 12, 29, 68, 172 (p = 5..9) agrees with NOTES; the "+1" is sum b = 1, as order 2 is automatic in H.
8. **D(1) parameter count** s(s-1)/2 - 1 (b by back substitution, c_s = 1, sum b = 1): correct. Table entries 14/11, 20/16, 27/28,
   27/32, 54/67 recomputed: correct. (Division by c_j = 1 in the back substitution is assumed nonzero; unstated.)

## 3. Condition counts
`count_check.py`: for n = 3..10 rank L_n = T_{n-1} (full column rank; my L built independently from one-leaf cuts;
floating-point SVD rank of an integer matrix with an obvious gap; for n <= 10, i.e. one order beyond the NOTES' n <= 9).
Conditions per order T_n - T_{n-1} = 1, 2, 5, 11, 28, 67, 171, 433 (n = 3..10). Caterpillars: rank = c_{n-1}, conditions 2^{n-3}
for n = 3..10. All as in NOTES. (The same full-rank assertion is also executed inside `solve_beta` for every method checked, up to order 10.)

## Verdicts
- Claims 1 [N] (6/6, 7/8, 8/10, 9/12; linear 7/7, 8/9, 9/12): **confirmed**, residuals 1e-91..1e-99, failure at p+1 shown for every file.
- Calibration: confirmed (Butcher 1969, RK4, classical order 6).
- Section 2: Lemma 1, Cor. 2, e in H, Theorem 3: **proved, no errors**. Gaps: (i) the converse "alpha in H implies D(1)" needs the
  stage-span hypothesis, not proved (false for redundant-stage methods); (ii) the counting inside H leaves out why L_n maps h_{n-1}
  into the kernel of the defect functionals (numerically verified n <= 9). Minor: diagonal of N is 1 + (#root leaves).
- Counts T_n - T_{n-1}, 2^{n-3}: **confirmed** n <= 10.
- Errors found: none.
