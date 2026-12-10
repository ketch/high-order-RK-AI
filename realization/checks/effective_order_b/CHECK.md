# Second independent check (checker b) of `realization/effective_order/NOTES.md`

Started 2026-12-10. Checker b did not read `../effective_order_a/CHECK.md` before writing Sections 1-4 below.
Sections A-E were written before reading checker a; Section F compares. Finished 2026-12-10.

Labels: [P] proved here, [X] exact computation (rational, or rank modulo a prime as stated), [N] numerical,
[Q] quoted, [H] hypothesis.

## A. Own code and calibration (written before reading the author's scripts)

`eob.py` (trees as sorted tuples of children; root-keeping admissible cuts by recursion; composition
(chi*psi)(t) = chi(t) + sum_c chi(P_c) psi(R_c), "chi first"; RK elementary weights; effective-order test).
Effective-order test: with beta(•) = 0, the order-n conditions E_n(t) = (alpha*beta)(t) - (beta*e)(t), |t| = n,
are solved for beta on order n-1 using only the rows t = u∘• (u of order n-1), which form a square triangular
subsystem with nonzero diagonal (asserted in the code for n = 3..10, full and caterpillar). So beta on orders
2..p is unique, and the remaining rows give the residual. "Effective order exactly p" = all residuals through
order p at the working-precision floor and a residual of order 1 at order p+1 (no beta can fix it, by uniqueness).

`calibrate.py`, log `calibrate.log` (mpmath, 60 digits):
- T_n = 1, 1, 2, 4, 9, 20, 48, 115, 286, 719; caterpillars 1, 1, 2, 4, 8, ..., 256 (= 2^{n-2}).
- e*e = e^2 through order 8 (error 3e-59); composition of two random RK methods equals the concatenated
  tableau through order 8 (error 5e-61; the reverse order differs by 0.68), so the convention "first chi, then
  psi" is right.
- rank L_n = T_{n-1} for n = 3..10 (rank modulo 2^61-1 and 10^9+7, equal to the number of columns, hence full
  column rank over Q) [X]; for caterpillars rank = 2^{n-3} = number of caterpillars of order n-1, n = 3..10 [X].
  This confirms NOTES Section 1 (there n <= 9) and extends it to n = 10.
- RK4: residuals 0 through order 4, max |gamma E| = 1.0 at order 5: effective order exactly 4 [N, exact zeros].
- Butcher 1969 (lambda = 1/5, mu = 1/2): residual < 1e-60 through order 5, max |gamma E| = 1.0 at order 6:
  effective order exactly 5. beta = 0 on orders 2, 3; order 4 values 1/960, 1/480, -1/960, -1/480 (on
  [[[•]]], [[•,•]], [•,[•]], [•,•,•]), as stated in NOTES Section 1.

## B. The 96 method files (all checked)

`check_methods.py`, log `methods_all.log` (60 digits; files read at their full printed precision and rounded
to 60 digits). For files with `cat` in the name only caterpillar trees (linear problems) are used, as
README.md says. Result: **all 96 files pass**: max |gamma(t) E(t)| over |t| <= p between 5e-60 and 2e-54
(precision floor, growing with the coefficient size), and between 0.21 and 143 at order p+1. So every file
has effective order exactly p (full or linear-problem, as labeled) [N]. The beta stored in each file agrees with
the unique beta computed here on orders 2..p-1 to 2e-58 or better.

| group | files | effective order | classical order | D(1), c_s = 1 |
|---|---|---|---|---|
| (6,6) full | 8 | exactly 6, all | 2 or 3 | 4 yes (files 1, 2, 6, 8), 4 no (3, 4, 5, 7) |
| (7,7) linear | 30 | exactly 7 on caterpillars, all | 3 (caterpillars) | all |
| (7,8) full | 3 | exactly 7, all | 4 | all |
| (8,9) linear | 36 | exactly 8 on caterpillars, all | 3 or 4 (caterpillars) | all |
| (8,10) full | 5 | exactly 8, all | 5 | all |
| (8,11) full | 2 | exactly 8, all | 4 | all |
| (9,12) linear | 7 | exactly 9 on caterpillars, all | 3-5 (caterpillars) | all |
| (9,12) full | 1 | exactly 9 | 5 | yes |
| (9,13) full | 4 | exactly 9, all | 5 | all |

The headline (least-stage) methods are thus confirmed: (6,6), (7,8), (8,10), (9,12) for all trees and
(7,7), (8,9), (9,12) for linear problems. `extra_checks.py` (log `extra_checks.log`): every linear-only file
has full (all-tree) effective order exactly 4, so none of them is a counterexample to the "not found" entries.

Structure claims of NOTES Section 4 (`extra_checks.log`):
- (8,10), all five: b_2 = b_3 = 0, C(2) and C(3) for stages 4..10, q = Ac - c^2/2 nonzero only at stages 2, 3,
  (Aq)_i = 0 for i >= 4, classical order 5, max coefficient 5.76 to 153: as stated.
- (9,12): b_2 = b_3 = b_4 = 0, C(2), C(3) for stages 5..12, c_2, c_3, c_6 = 0.0093, 0.0045, 0.0056,
  c_8 = c_10 = 0.6783, max coefficient 208, classical order 5: as stated.
- (9,13): three files (ar1, ar3, br3) have the K = 3 pattern. **`s13_p9_eff_c3k3_p9s13_ar2_1.txt` does not**:
  it has b_2 = b_3 = b_4 = 0 (to 1e-96) and C(2), C(3) only from stage 5 on; at stage 4 the C(2) and C(3)
  defects are 6.1e-11 and 9.6e-13 (not zero), and the entries a_{i2}, a_{i3} of the later stages are about 1e-7.
  So it has the K = 4 pattern, with stage 4 close to (not on) C(2) ([H] likely because the refinement
  imposes only the effective-order conditions, so the K = 3 residuals of the search need not survive it; I did
  not read `refine.jl`). NOTES says "The four (9, 13) methods (K = 3 imposed) have the K = 3 pattern": correct for 3 of 4.
- (6,6) without D(1) (Section 2, "Not forced"): D(1) defects max|d| = 0.061, 1.68, 0.028, 3.46 (files 3, 4, 5, 7)
  and c_6 = 0.864, 0.420, 0.914, 0.398. **NOTES says "c_6 between 0.4 and 0.42": wrong for files 3 and 5**
  (c_6 = 0.864 and 0.914); files 4 and 7 have 0.420 and 0.398.

## C. Section 2 (the subgroup H and the D(1) structure), line by line

Notation as in NOTES: [v] = one-vertex root with the single child v; v∘• = v with a new leaf at the root;
delta_chi(v) = chi([v]) + chi(v∘•) - chi(•) chi(v); E(t) = (alpha*beta)(t) - (beta*e)(t).
Checks in `section2_checks.py` (log `section2_checks.log`, exact rational arithmetic) and `dims_b.py`
(logs `dims_66.log`, `dims_b1.log`).

1. **Definition of delta and H, H_m.** Correct. [v] = •∘v, so delta = 0 is the symplecticity relation with
   u = •. For v = •, [•] = •∘• and delta(•) = 2 chi([•]) - chi(•)^2; the definition is still consistent.
2. **delta_alpha(v) = d^T Phi(v), d^T = b^T(A + C - I), sum b = 1.** Correct: Phi([v]) = A Phi(v) and
   Phi(v∘•) = C Phi(v) componentwise. D(1) => alpha in H: correct. The converse (with the checker's note
   already in NOTES): correct as now worded (conditional on the span hypothesis, not used later).
3. **e in H.** Correct: gamma([v]) = m gamma(v), gamma(v∘•) = m gamma(v)/|v|, m = |v| + 1.
4. **Lemma 1.** Correct, every line. I re-derived both expansions: the root-keeping cuts of [v] are "cut the root
   edge" (chi(v) psi(•)) or a root-keeping cut c of v with the root edge kept (chi(P_c) psi([R_c])); those of
   v∘• are a root-keeping cut c of v times "cut / keep the new leaf" (chi(P_c) chi(•) psi(R_c) or
   chi(P_c) psi(R_c∘•)). The cancellation is as written, and the remark on v = • is right (both expansions
   describe the same tree, so their sum is twice its value). Lemma 1 holds for arbitrary characters (no
   normalization of chi(•), psi(•) is used). Exact check: 3 pairs of random rational characters (not in H),
   all v with |v| <= 6: no failure [X].
5. **Corollary 2.** Correct. In the inverse step the term delta_chi(v) vanishes because chi is in H, which
   the text uses implicitly; the base case v = • is the same argument (only the empty cut). Exact check:
   products and inverses of random rational characters in H_6 are in H_6 [X].
6. **Theorem 3.** Correct, including the induction and the full column rank of N. Details checked:
   - Applying Lemma 1 to both sides is legitimate for |v| <= p-1 because delta at v only involves trees of
     order <= |v| + 1 <= p, where alpha*beta = beta*e.
   - (=>): the terms with |R_c| = m are exactly the single-leaf cuts (P_c = {•}); terms with |R_c| < m
     vanish by the induction hypothesis; the empty cut cancels. So N^T-type relations sum_u N(v,u)
     delta_beta(u) = 0 for all v of order m+1.
   - N(u∘•, u) = 1 + (number of leaf children of the root of u) (removing any leaf child of the root of
     u∘• gives a tree isomorphic to u; removing a deeper leaf l gives (u - l)∘•, with root degree
     deg(u) + 1). So the corrected diagonal entry in NOTES is right, and the triangular structure holds.
     u -> u∘• is injective, so the square submatrix is well defined.
   - The hypothesis beta(•) = 0 is not needed in the proof (harmless).
   - Numerical confirmation at the method files (`dims_b.py`): every D(1) method has max |delta_beta| over
     |v| <= p-2 below 1e-88 (90 digits); the four non-D(1) (6,6) methods have max |delta_beta| = 0.019 to 0.028,
     as Theorem 3 predicts.
   - The same triangularity gives more than NOTES claims (see item 8).
7. **"Counting inside H".** The statement is correct, and the gap flagged by checker a in the NOTES text
   ("L_n maps h_{n-1} into the kernel of the defect functionals" not argued) **can be closed** [P]:
   Let xi be a vector of values on the trees of order n-1 with xi([w]) + xi(w∘•) = 0 for |w| = n-2 (for n = 3:
   xi([•]) = 0); call this space h_{n-1}. Let beta' be the character equal to xi on order n-1 and 0 elsewhere
   (including •). Then beta' is in H (every defect vanishes: at |w| = n-2 by the choice of xi, elsewhere all
   terms are 0). Take alpha = e. Directly from the cut sums: E(t) = 0 for |t| <= n-1 and E(t) = (L_n xi)(t) for
   |t| = n. By Corollary 2, e*beta' and beta'*e are in H, so for |v| = n-1,
   0 = delta_{e*beta'}(v) - delta_{beta'*e}(v) = E([v]) + E(v∘•) - [1 * (e*beta')(v) - 1 * (beta'*e)(v)]
     = (L_n xi)([v]) + (L_n xi)(v∘•),
   since E(v) = 0. So L_n maps h_{n-1} into V_n = {x : x([v]) + x(v∘•) = 0 for |v| = n-1}. Exact integer check
   of the same statement for n = 3..10, full and caterpillar: no violation [X] (`section2_checks.log` (c)).
   An alternative closing: for an effective-order pair, Lemma 1 gives
   E([v]) + E(v∘•) = delta_alpha(v) + sum_{c: P_c nonempty} alpha(P_c) delta_beta(R_c) when E(•) = E(v) = 0, in
   which beta on order n cancels; so the "automatic" defect combinations need only alpha in H_{n-1} and beta in
   H_{n-2}, not a choice of beta on order n.
   Other details in this paragraph:
   - "h_n" is used without definition (H is not a linear space: the relations are affine, with the term
     chi(•)chi(v)). It should be defined as above (the space of order-n tangent directions, equivalently
     the degree-n part of the Lie algebra of H). With that definition dim h_n = T_n - T_{n-1}: correct, and
     the independence argument ("each relation contains [v], no other does") is right for n >= 3 ([v] has
     root degree 1, every w∘• with |w| >= 2 has root degree >= 2); n = 2 is the single relation 2 chi([•]) =
     chi(•)^2. Values h_1..h_9 = 1, 0, 1, 2, 5, 11, 28, 67, 171 correct.
   - Total T_p - T_{p-1} + 1 = sum over n = 3..p of (h_n - h_{n-1}) + 1 (order 1) + 0 (order 2 is automatic in H):
     correct; values 6, 12, 29, 68, 172 for p = 5..9 correct. Caterpillars: 2^{p-3} + 1 correct (caterpillars
     are closed under the cuts and under v -> [v], v -> v∘•, so Lemma 1, Corollary 2, Theorem 3 and the count
     restrict to them).
   - Restricting beta to H loses nothing, by Theorem 3 (=>): worth one sentence in NOTES.
8. **Strengthening available (not an error):** the rows t = u∘• (|u| = n-1 >= 2) of L_n coincide with the rows
   of N (u∘• has root degree >= 2, so it is never of the form [u']), and that square submatrix is triangular with
   nonzero diagonal (Theorem 3's argument). Hence **rank L_n = T_{n-1} for every n >= 3** [P], not only for
   n <= 9 [X]; likewise for caterpillars. So the counts T_p + 1 (all trees) and 2^{p-2} + 1 (caterpillars) in
   Section 1 hold for all p [P]. My code relies on exactly this square subsystem and asserts its triangularity
   for n <= 10.
9. **D(1) parameter count** s(s-1)/2 - 1: correct, with a small gap: back substitution
   b_j (1 - c_j) = sum_{i>j} b_i a_ij needs c_j != 1 for j < s (true for all stored methods; generically true).
   Also b_s != 0 forces c_s = 1 under D(1), so c_s = 1 is no restriction for methods that use all stages.
10. **Table of dimensions.** Arithmetic correct (14/11/3, 20/16/4, 27/28, 27/32, 54/67). My Jacobian ranks
    (central differences at 90 digits, rank gap 1e44 or more) agree with every "dim observed" entry:
    (6,6) D(1) files 1, 2, 6, 8: dimension 3 both in the D(1) parametrization (rank 11 of 14) and in the full
    parametrization (rank 18 of 21), so "same without the D(1) ansatz" is confirmed; (7,7) linear files 1-3:
    4 (rank 16 of 20; full 24 of 28); (7,8): 2, 2, 1 (D(1) rank 25, 25, 26); (8,11): 9 and 5 (D(1) rank 45, 49).
    Also (8,9) linear files 1, 2, 14: 4, 4, 3 (Section 4 says 3-4). [N]
11. **"Not forced".** The four non-D(1) (6,6) solutions: local dimension 1 confirmed (rank 20 of 21 in my
    parametrization (A, b); NOTES says "rank 19 of 20", presumably with sum b = 1 eliminated; same dimension).
    "c_6 between 0.4 and 0.42" is **wrong** for two of the four (see B). Random conjugates: exactly 1 of the 17
    defect relations through order 6 holds (delta(•) = 0), for 3 random rational beta [X]: confirmed. "No other
    symplecticity relation holds": for u = [•], [[•]], [•,•] the relation holds only for the few v with
    |u| + |v| <= classical order of the method, and fails for the rest, at all full-tree files (`symp_b.log`) [N].
12. **Section 0 wording:** "alpha is in H iff beta is in H" should say "alpha in H_{p-1} iff beta in H_{p-2}"
    (beta on orders >= p is not determined). Minor.

**Verdict on Section 2:** no wrong statement in the definitions, Lemma 1, Corollary 2 or Theorem 3. The counting
paragraph is correct; its one gap can be closed (item 7) and its [P, N] label can become [P]. One numerical
detail is wrong (c_6 range). Item 8 upgrades a Section 1 [X] claim to [P] for all n.

## D. Sections 0, 1 and 3

**Section 1.**
- Tree counts, composition convention, e*e = e^2: correct (A).
- Normalization beta(•) = 0 via beta -> beta*e^theta: correct (e^theta commutes with e). beta on order p cancels
  from the order-p conditions (beta(t) enters both alpha*beta and beta*e with coefficient 1): correct.
- Order-n conditions linear in beta on order n-1 with an integer matrix L_n independent of alpha (given
  alpha(•) = 1, beta(•) = 0): correct; I derived L_n(t,u) = N(t,u) - [t = [u]] from the cut sums.
- rank L_n = T_{n-1}: confirmed [X] for n = 3..10 (NOTES: n <= 9), and true for all n >= 3 [P] by C.8.
  Counts T_n - T_{n-1} per order and T_p + 1 in total (10, 21, 49, 116, 287): correct. Caterpillars:
  2^{n-3} per order, 2^{p-2} + 1 in total: correct (confirmed n <= 10, proved for all n by the same argument).
- Butcher 1969 check: confirmed (A).
- The [H] remark on the free Lie algebra: I did not check it beyond the arithmetic in 3.1. Butcher and
  Sanz-Serna 1996 (doi:10.1016/S0168-9274(96)00028-1) would settle whether the count is known; not available.

**Section 3.1.**
1. Stability function: correct [P]. chi -> R_chi(z) = 1 + sum_k chi(chain_k) z^k is a homomorphism (the cuts
   of a chain give the convolution), the target is commutative, so R_alpha R_beta = R_beta e^z mod z^{p+1}
   and R_beta is invertible: R_alpha = e^z mod z^{p+1}; an explicit s-stage method has deg R <= s, so s >= p.
   Abelianization numbers 1, 1, 1, 2, 3, 8 (degrees 1..6): the arithmetic from
   1/(1 - V(x)) = sum T_{n+1} x^n is confirmed (`section2_checks.log` (e); continues 16, 41); the freeness
   of the Lie algebra is quoted, as labeled [H].
2. Scalar problems y' = lambda(t) y: correct [P]. I re-derived it: the coefficient c_n of h^n in
   log Phi_alpha - int lambda must equal -D(l_{n-1} + D l_{n-2}/2 + ...), so c_n is in the image of D, and
   conversely the l_k can be found order by order because D is injective on differential polynomials of
   positive weight. The count P(n) - P(n-1) and the remark that the linear terms (quadrature conditions
   b c^k = 1/(k+1), k >= 1) are unconstrained are right (D preserves the polynomial degree, so im D splits by
   degree, and lambda^{(k)} = D lambda^{(k-1)}). As stated it is a necessary condition; that is all that is used.
3. First-order perturbation: correct [P], with two notational slips: (i) with M(t) = M0 + eps N e^{i omega t}
   the stage factor is e^{i omega c_j h}, so w = i h omega (not h omega), or use e^{omega t}; (ii) phi as written
   needs B1 entries h g N_ij e^{i omega t} (a factor h). Neither affects the conclusion, since on w = x - y the
   g-term is multiplied by e^{y+w} - e^x = 0. My own computation (`psi_b.py`, log `psi_b.log`): the mixed
   coefficients of log psi vanish through degree p-1 (below 1e-60) and not at degree p for Butcher 1969 (p = 5),
   RK4 (p = 4), (6,6) files 1 and 3, (7,8) file 1, (8,10) file vp_4, (9,12) file G_4 and the linear (7,7)
   file 1 [N]. Counts 21 + 8 = 29 and 36 parameters at p = 8: correct.

**Section 3.2.** Correct as stated. The existence claim for linear (7,7) is confirmed for all 30 files (B);
local dimension 4 confirmed at three files (C.10).

**Section 3.3.** The logical claims are correct given the [N] existence results: a linear-only (7,7) method
means no argument using only caterpillar conditions can give more than 7 at p = 7; the (6,6) methods likewise
at p = 6. I checked only that `writeup/proof/short_proofs.tex` does use quadrature Gram matrices and
row/column cuts (its lines near 443 and 245-314); I did not check items (a), (b) in detail.

**Section 3.4** [H]: the counts are right (20 vs 28, 27 vs 32, 14 vs 11, 20 vs 16).

**Section 0.**
- The table's entries agree with the files and with my checks: p <= S_eff(p) [P]; upper bounds 6, 8, 10, 12
  (all trees) and 7, 9, 12 (linear) [N]; S(p) = 6, 7, 9, 11, 13 agree with `stage_bounds.md`.
- "Main structural finding": every non-(6,6) file and the four (6,6) files 1, 2, 6, 8 satisfy D(1) with
  c_s = 1, and their beta satisfies the defect relations through order p-2 (C.6) [N]. Correct.
- Wording: "alpha is in H iff beta is in H" (see C.12).

**Section 4** (search statistics) is not checkable without the workstation logs. What I could check: the
numbers of stored methods agree with the tables (8, 3, 5, 2, 1, 4 full; 30, 36, 7 linear); the
(8,10), (9,12) structure and the coefficient sizes are as stated except the (9,13) ar2 remark (B); the
tree counts 200 and 486 are right; the [H] arithmetic s(s-1)/2 - 1 >= 2^{p-3} gives 7, 9, 12, 17 at
p = 7, 8, 9, 10: correct.

## E. Lower bounds

- S_eff(6) = 6: the lower bound 6 is proved (stability function, D.3.1.1) and complete. The upper bound rests
  on numerical methods (8 files, each confirmed here at 60 digits with order-1 failure at order 7). It is [N],
  not a proof; a proof would need, e.g., an interval Newton argument on a square subsystem (the solution sets
  have dimension 3 or 1, so 3 or 1 parameters would have to be fixed first). NOTES labels it correctly.
- p = 7, 8, 9: the only lower bound proved is S_eff(p) >= p. Nothing in NOTES claims more, and nothing
  more is proved: S_eff(7) is 7 or 8, S_eff(8) in {8, 9, 10}, S_eff(9) in {9, ..., 12}. The "not found"
  entries are search failures, which NOTES correctly says are not proofs. The linear-problem lower bounds are
  likewise only p.

## F. Comparison with checker a (`../effective_order_a/CHECK.md`, read after A-E were written)

Agreement:
- All 96 files pass in both checks (a: 100 digits, residuals 1e-91..1e-99; b: 60 digits, at the 60-digit floor);
  failure at p+1 for every file in both; linear-only files have full effective order 4 in both.
- Calibration: RK4 exactly 4 and Butcher 1969 exactly 5 with the same beta in both.
- Section 2: both find Lemma 1, Corollary 2, e in H and Theorem 3 correct; both flag the span hypothesis of the
  converse, the corrected diagonal entry of N, the unstated c_j != 1 in the back substitution, and the
  unargued step "L_n maps h_{n-1} into the kernel of the defect functionals".
- rank L_n = T_{n-1} and the caterpillar counts for n <= 10 (a: floating-point SVD; b: rank modulo two primes,
  which is a proof of full column rank over Q).

Differences (no contradiction between the two checks, but b goes further on these points):
1. The gap in "Counting inside H" is closed here by a proof (C.7) and an exact integer check for n = 3..10;
   checker a verified it numerically for n <= 9 and left it open.
2. rank L_n = T_{n-1} for all n >= 3 follows from the triangular argument of Theorem 3 (C.8); checker a had
   n <= 10 numerically.
3. Errors not reported by checker a (who wrote "Errors found: none"):
   (i) "c_6 between 0.4 and 0.42" for the non-D(1) (6,6) solutions is wrong for files 3 and 5 (c_6 = 0.864,
   0.914); (ii) the (9,13) file ar2 does not have the K = 3 pattern claimed for all four (9,13) methods
   (b_4 = 0 as well, stage 4 off C(2) by 6e-11). Checker a did not test these structure claims.
4. Checks done only by b: local dimensions of the solution sets (all "dim observed" entries confirmed, and
   "same without the D(1) ansatz" at (6,6)); the psi invariant of 3.1 item 3 (confirmed at p = 4..9); the
   symplecticity remark; Sections 0, 1, 3 line by line (two notational slips in 3.1 item 3).
5. Checks done only by a: Butcher's 7-stage classical order-6 method (effective order 6), associativity, and a
   check that the stage vectors Phi(v) span K^s at the files.

## G. Verdict and corrections

The notes can be committed after these corrections (none changes a headline claim):
1. Section 2, "Not forced": replace "c_6 between 0.4 and 0.42" by the actual values (0.398, 0.420, 0.864, 0.914).
2. Section 4, (9,13): say that three of the four methods have the K = 3 pattern and that `..._ar2_1.txt` has
   b_2 = b_3 = b_4 = 0 with C(2), C(3) from stage 5 on (K = 4 pattern; stage 4 misses C(2) by 6e-11).
3. Section 2, counting: define h_n (tangent space: x([w]) + x(w∘•) = 0 for |w| = n-1), add the closing argument
   of C.7 (alpha = e, beta' = 1 + xi, Corollary 2), and change the label from [P, N] to [P]. Add that restricting
   beta to H loses nothing by Theorem 3.
4. Section 1: rank L_n = T_{n-1} holds for all n >= 3 [P] (rows u∘• of L_n are rows of N; C.8); the [X] check
   can stay as a confirmation.
5. Section 0: "alpha is in H iff beta is in H" -> "alpha in H_{p-1} iff beta in H_{p-2}".
6. Section 3.1 item 3: w = i h omega (or use e^{omega t}); the B1 entries carry a factor h.
7. Section 2, D(1) count: state the assumption c_j != 1 for j < s.

Labels: lower bounds S_eff(p) >= p are [P] and complete; all upper bounds are [N] (confirmed here at all 96
files); no lower bound above p is proved at p = 7, 8, 9, and the notes do not claim one.

## Files (this folder)
- `eob.py`: library (trees, cuts, composition, RK characters, L_n, triangular solve for beta).
- `calibrate.py` / `calibrate.log`: calibration, ranks of L_n (n = 3..10).
- `check_methods.py` / `methods_all.log`: all 96 files.
- `extra_checks.py` / `extra_checks.log`: full-tree order of the linear files, structure of the (8,10), (9,12),
  (9,13) methods, c_6 and D(1) defects of the (6,6) methods.
- `section2_checks.py` / `section2_checks.log`: exact checks of Lemma 1, Corollary 2, L_n(h_{n-1}) in V_n,
  random conjugates, abelianization numbers.
- `dims_b.py` / `dims_66.log`, `dims_b1.log`: defects of alpha and beta, Jacobian ranks (local dimensions).
- `psi_b.py` / `psi_b.log`: the invariant of Section 3.1 item 3.
- `symp_b.py` / `symp_b.log`: other symplecticity relations.
All runs: laptop, one process at a time, each under 2 minutes and well under 1 GB.
