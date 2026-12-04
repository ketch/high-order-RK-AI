# Independent check of CHAR0.md: does the lower-bound proof hold in characteristic 0?

Char-0 checker, 2026-12-04. Material checked: `analysis/char0/CHAR0.md` (the claim), the main-path proof
(`analysis/proof/NOTES.md` Secs. 0-2c, 8, 10, 11, 12.1, 13; `cgpt/right-cut-proof*.md`;
`analysis/lower_bound/NOTES.md` Lemmas 0, 1 and Sec. 4b), Butcher 1985 (BIT 25, 521-540) and Butcher 1965
(Math. Comp. 19, 408-417). My script: `check_char0_indep.py` (written from scratch; it does not import
`char0_checks.py`; sympy, exact, about 75 s and well under 1 GB on the laptop). Output:
`check_char0_indep_output.txt`. No workstation jobs.

## Notation

- (p,s) = (order, stages); Sp_n(p,s) = spine system with weight (1-t)^n/n!; F(n,p,s) = "every point of
  Sp_n(p,s) has c_s = 1"; (B) = F(n,9,12), (A) = F(m,8,11), (A') = F(n,7,9).
- L_ν(f) = ∫_0^1 (1-t)^ν f dt, so L_ν(t^k) = k!/((ν+1)⋯(ν+k+1)). J f = ∫_0^t f.
- Hk(a,k;ν) = det[L_ν(t^{a+i+j})]_{i,j<k}: the Gram (Hankel) determinant of the fixed measure t^a(1-t)^ν dt
  on polynomials of degree < k.
- P_ν(x) = (ν+5)(ν+6)(ν+7)x³ - 12(ν+5)(ν+6)x² + 36(ν+5)x - 24 (NOTES Sec. 2b; Butcher's p(x) of p. 529 is
  P_{n+1}, checked).
- "Fixed rational" = depends only on the integer weight parameter, not on the tableau.
- K = any field of characteristic 0.

## Verdict

**Confirmed, with minor corrections** (none affects the conclusion). Over every field of characteristic 0,
Sp_n(9,12) = ∅ for every integer n >= 0, so no explicit RK method of order 9 has 12 stages over C, and
s >= p+4 for every p >= 9 — given the non-ordering mathematics already checked in the project's
CHECK_*.md files, which I did not redo (see "Scope").

The principle behind the claim is sound: an ordered-field argument transfers to K when every use of order
or positivity concerns a fixed rational number (it then only proves that this rational is nonzero, a
statement true in every characteristic-0 field). It fails only where positivity is applied to a quantity
depending on the unknown point. I found exactly one such place on the main path, the same one CHAR0.md
found (NOTES Sec. 13 Step 2, case a_76 = 0). Its replacement by resultants is correct and complete.

Corrections to CHAR0.md:
1. **Row 14, third resultant.** With the numerator of D reduced to lowest terms I get
   Res_x(P_{m+1}, num D) = 26873856 (m+2)²(m+3)⁴(m+6)⁴(m+7)², not 26873856 (m+1)³(m+2)²(m+3)⁴(m+6)⁴(m+7)².
   The extra (m+1)³ comes from a factor (m+1) that `char0_checks.py` leaves in the numerator
   (`sp.numer(sp.together(.))` without cancelling), which contributes (m+1)^{deg P} = (m+1)³ to the
   resultant. Both are nonzero at every integer m >= 0, so this is cosmetic. The other two
   resultants agree exactly with mine.
2. **Row 2 is incomplete in its list of places** that use injectivity of the moment map: Sec. 13 Step 2 also
   uses it ("the three exact weights are distinguishable by their moments", needed for the row dimension
   >= 5), with Hk(1,3;m) ≠ 0. Same mechanism, already algebraic.
3. **Butcher 1965 Lemma 13 is not on the main path.** The task statement lists it among the inputs of the
   main theorem; CHAR0.md says (A') is not needed. I agree with CHAR0.md: Sp_n(7,8) = ∅ is used only in the
   reductions of NOTES Sec. 10 (A'). Secs. 11, 13 and the final step use only the Sec. 10 *tail argument*
   (applied inside the given (8,11) tableau), Butcher 1985, and the endpoint F(N,6,7) / Sp_N(6,6) = ∅, which
   come from NOTES Secs. 2a-2b (algebraic, see below), not from 1965. Either way 1965 Lemma 13 is algebraic.
4. **The r = 5 classification in characteristic 0 is only sketched in NOTES** (Sec. 10 step 3 parenthetical;
   Sec. 8 item 5 is stated for r >= 6). It is used by (A) (Steps 1-3: five weights at ν = m+1 and the three
   cubic families). I re-derived it (below); it holds over K. NOTES Sec. 8 should state it explicitly.

## Task 1: my independent scan (done before reading CHAR0.md's table)

Every step on the main path that uses ordering, positivity, reality, conjugation, Cauchy–Schwarz,
"integral of a nonnegative function > 0", or a sign statement:

| # | Place | Use | Type |
|---|---|---|---|
| S1 | NOTES Sec. 1, Lemma Red: "take u ⊥ M" | orthogonal complement | bilinear annihilator; exists over K. Algebraic |
| S2 | Sec. 2 Note (a): injectivity of r -> (∫ r t^i) on (1-t)^n W_g, "positivity: test with t·ḡ" | conjugation | fixed Gram matrix Hk(1,g+1;n). Used in Sec. 11 step 3, Sec. 13 Steps 2, 3 |
| S3 | Sec. 2b: W_1 minors "without roots in ν > -1"; W_2 three-zero patterns; point-mass cubic | signs of rational functions of ν | fixed rationals at integer ν |
| S4 | Sec. 8 item 5 consequences: "Hankel matrix of the positive measure t² dt is nonsingular" | positivity of fixed measure | Hk ≠ 0 |
| S5 | Sec. 11 step 3: singletons {1}, {5} "by positivity" | positivity of fixed measures | Hk(2,4;n), Hk(1,4;n) |
| S6 | Sec. 12.1, Sec. 13 Step 2: "no nonzero (1-t)^m·quadratic admissible at (6,6)" (item 5 + positivity) | positivity of fixed measures | Hk(3,3;m), Hk(2,3;m) |
| S7 | Sec. 13 Step 1: "h/t ⊥ P_2 for t(1-t)^{m+1}, so h = 0"; uniqueness of the orthogonal quadratic (2) | positivity of fixed measure | Hk(1,3;m+1) |
| S8 | **Sec. 13 Step 2, a_76 = 0**: "x a root of the real-rooted orthogonal cubic", "Jh >= 0, so G_2G_3 > 0", "∫(1-t)^m |t-c_8|² Jh = 0, impossible" | reality of x, positivity of a measure depending on x, conjugation of the unknown c_8 | **needs replacement** |
| S9 | Sec. 13 Step 3: monomials excluded with z = (t - c̄_8)(t - ȳ) | conjugation of unknowns | fixed Gram Hk(d,3;m) |
| S10 | Sec. 13 Step 3 row 4 / Step 1: Sp_N(6,6) = ∅, F(N,6,7) ("weight (1-t)^N has all moments positive", CHECK_A) | positivity of fixed moments | nonzero rationals |
| S11 | Sec. 13 Step 4: "none vanishes at a nonnegative integer" (Descartes, P_10 positive coefficients) | signs of polynomials in ν | statements about integers |
| S12 | Sec. 10 tail (reused in Secs. 11, 13): H_2H_3 ≠ 0 "monomials obvious"; cubic via resultants | positivity of fixed integrals | rationals / resultants in n |
| S13 | Sec. 10 step 6 (A' only): q = t - c̄_6; monic orthogonal cubic | conjugation | fixed Gram (A' only) |
| S14 | Final step: division by n+1 | integer | nonzero in char 0 |
| S15 | Butcher 1985 p. 529 "distinct zeros in (0,1)"; p. 530 Descartes and g(7), g(8); case 8 "> 0" | see Task 3 | integers / unused |

Implicit uses I looked for and did **not** find on the main path: "choose a real root" (roots of P_ν enter
only as the multiset of roots of a rational polynomial), "nodes distinct / in (0,1)", "WLOG positive",
division by a quantity nonzero only over R. Every division by a tableau-dependent quantity is justified
by an explicit "≠ 0" case hypothesis (e.g. δ_s ≠ 0, H_3 ≠ 0, b_12 a_{12,11} ≠ 0) or by an integral-domain
argument (σγ² = 0 ⇒ σγ = 0 in Lemma W).

**Comparison with CHAR0.md's table:** every item of my list is in CHAR0.md (S1-S15 ↔ rows 1-18 and its
Butcher sections). The only differences are corrections 2 and 3 above. CHAR0.md also covers (A') rows 7-9,
which are not on the main path.

## Task 2: the replacements

**Gram/Hankel replacements.** For each, I checked that the conjugated object is a vector of coefficients
in a fixed basis, that the original orthogonality conditions are linear in that vector with a matrix of
fixed rationals, and that only the bilinear pairing is needed (no Hermitian form):
- Sec. 10 step 6 / row 8 (h = t^a): the conditions L_n((t-c)t^a q) = 0 for q ∈ {1, t} read
  Hk-matrix(a,2;n)·(-c, 1)^T = 0. Nonsingular ⇒ (-c,1) = 0, impossible. ✓
- Row 9 (monic orthogonal cubic): the difference of two monic cubics orthogonal to P_2 for t(1-t)^n is a
  quadratic in the kernel of the Hk(1,3;n) matrix. ✓ I also checked that monic P_n is orthogonal to
  1, t, t² for t(1-t)^n (symbolic n).
- Row 15 (Sec. 13 Step 3, monomials): (c_8y, -(c_8+y), 1) lies in the kernel of the Hk(d,3;m) matrix. ✓
- Rows 2, 5, 10, 12, 13: "a nonzero q of degree < k orthogonal to P_{k-1} for t^a(1-t)^ν" = kernel of the
  Hk(a,k;ν) matrix. ✓
- Determinants recomputed (output section (1)): every Hk(a,k;ν), a = 0..5, k = 2..4, is a positive integer
  over a product of factors (ν+j), j >= 1, hence nonzero for every integer ν >= 0. My values agree with
  CHAR0.md's (e.g. Hk(1,3;ν) = 24/((ν+1)(ν+2)²(ν+3)³(ν+4)³(ν+5)²(ν+6)), Hk(2,2;ν) = 12/(…)).

**Row 14 (Sec. 13 Step 2, case a_76 = 0) by resultants.** The case analysis over K:
1. u^TA lives on stages 1..5 with nonzero weight J*((1-t)^m q) ∈ (1-t)^{m+1} P_2 (J* is injective). The
   (5,5) block is irreducible (leading block of an irreducible tableau), so by the r = 5 classification
   (re-derived below) the moment support is ⊆ {1,2}, ⊆ {1,4}, or geometric with x = c_5 ≠ 0.
2. For a quadratic weight at ν = m+1 (output section (2)): support ⊆ {1,2} forces the line (ii), whose
   m_1, m_2 are both nonzero; ⊆ {1,4} forces (iii), with m_1, m_4 ≠ 0; three zero moments force q = 0 (all
   five 3×3 minors nonzero); geometric: det[M_2 | -x^j] = -24 x P_ν(x)/(…), so x is a root of P_{m+1}
   and x ≠ 0. These are the only cases.
3. h ∈ tP_2 is annihilated by r, rt, rJ: (ii) ⇒ h ∝ t³; (iii) ⇒ h ∝ t²; geometric ⇒ h(x) = Jh(x) = 0 ⇒
   h ∝ t(t-x)(t-x/2) (∫_0^x t(t-x)(t-y) = x³(2y-x)/12 and x ≠ 0).
4. v' = Av lives on stages 8..11 (because (Av)_7 = a_76 v_6 = 0), polynomial Jh. The Sec. 10 tail has a
   single branch once H'_2H'_3 ≠ 0 (H'_j = L_m(J^{j+1}h)), and ends with L_m((t-c_8) Jh z) = 0 for z ∈ P_2;
   z = 1, t give I_1 = c_8 I_0, I_2 = c_8 I_1, hence D := I_0I_2 - I_1² = 0 (I_j = L_m(t^j Jh)).
   Nothing else is needed.
5. Resultants (output section (3)), with P_{m+1}'s leading coefficient (m+6)(m+7)(m+8) ≠ 0 so the
   symbolic resultant specializes correctly:
   Res(P_{m+1}, num H'_2) = 576(m+3)²(m+4)(m+6)(m+7)²; Res(P_{m+1}, num H'_3) = 576(m+4)²(m+5)²(m+7)(m+8);
   Res(P_{m+1}, num D) = 26873856(m+2)²(m+3)⁴(m+6)⁴(m+7)² (see correction 1). Denominators are products of
   (m+k), k >= 1. For h = t², t³ the three quantities are nonzero rationals (D = 16/(…), 180/(…)).
   So the case a_76 = 0 is impossible over K. ✓ Numerical cross-check at m = 0, 1, 5: D and H'_2 are
   nonzero at all three roots.
- CHAR0.md's alternative (b) (embedding Q(x) -> R, since disc_x P_ν = 5184(ν+2)(ν+3)²(ν+5)²(ν+6) > 0, which
  I recomputed) is also valid.

**The r = 5 classification over K** (re-derived by hand from NOTES Sec. 8 items 1-2, for an irreducible
point of G(ω;5,5), x = c_5, cut relation (j+1) x m_j = (j+1-λ) m_{j+1}, j = 1..3, valid when some m_j ≠ 0
with j >= 2):
- x = 0: m_k ≠ 0 (k = 2,3,4) forces λ = k, so supp ⊆ {1,k}. For k = 3, u = A^Tb has m̃_2 = m_3/3 ≠ 0,
  m̃_3 = 0, so u's own cut relation at j = 2 gives c_4 = 0, then stage 4 of Cb = 3u gives u_4 = 0, and
  last-coordinate injectivity on P W_4 (item 1) gives Pu = 0, contradicting m̃_2 ≠ 0.
- x ≠ 0: the support is a suffix; if its length is >= 2, the four relations (j = 2, 3 for b; j = 1, 2 for u;
  the latter need r >= 5) give c_4 = x and λ̃ = λ - 1, and stage 4 gives λ u_4 = 0 with u_4 ≠ 0, so λ = 0
  and the moments are geometric and all nonzero; length 1 is the singleton {4} ⊂ {1,4}.
- No step uses order: only "= 0 / ≠ 0" and the integral-domain property. ✓

## Task 3: Butcher 1985 and 1965

**1985** (read in full as OCR text, pp. 521-540, for ordering, root choices and divisions):
- Cases A-F, a-c (pp. 522-523), 0-16: every split is "= 0 / ≠ 0". θ_1, θ_2 and φ_1, φ_2 are chosen with
  θ_1θ_2 ≠ 0 from the values 1 - c_i, c_i; this needs only a field with more than 2 elements. ✓
- Case 0, recomputed (output section (6)): with u_0..u_3 as free symbols, Y_1Y_2 - Y_3Y_4 = [1 c_4] M [1 c_6]^T
  with M equal to the printed M (entry 11 is u_0u_1RS); det M = R S²(u_0R + u_1S)(u_0u_1u_3 - 2u_0u_2² + u_1²u_2),
  and with u_k = P/(8+n-k)! + Q/(7+n-k)! the last factor is 2PQ²/((6+n)!(7+n)!(8+n)!) = (3.4)-(3.5). ✓
  "c_4 = c_5, c_6 = c_7" follows from M nonsingular by linear algebra (bilinear). ✓
- (3.12): the 3×4 matrix has rank 3 (3×3 minors -576/(…), -24/(…)) and kills (1, -e_1, e_2, -e_3) of p; so
  {c_4, c_6, -2S/R} is the multiset of roots of p, in any field. **The remark that the zeros are distinct and
  lie in (0,1) is unused.** ✓
- Q/P = -(1-x)/(2+n) (from (3.11)): I checked that α(n+2) - β(1-x) ≡ 0 mod p, where α, β are the
  coefficients of P, Q, and that β ≠ 0 at every root of p (Res = -1536(n+2)²(n+3)(n+7)(n+8)²). So the
  division is legitimate. (CHAR0.md did not check this step; it is field-independent anyway because the
  roots of p are the same numbers in every characteristic-0 field.)
- The quintic: the product form (no division; it also holds when the common coefficient vanishes) equals
  the printed quintic times 4/(…). Res_x(p, quintic) = -13824(n+2)⁴(n+3)²(n+6)³(n+7)⁴(n+8)² g(n),
  g = 17n³ - 5n² - 680n - 1600, g(7) = -774, g(8) = 1344, one real root 7.408. **Descartes' rule is applied
  only to g in the integer n.** The resultant replaces Butcher's Euclidean algorithm rigorously (leading
  coefficients nonzero at integers). ✓
- Case 8: det = 2(N+3)²(N+4), **used only as ≠ 0** (N ∈ {n, n-1} >= -1). ✓ Case 14: dets -72, -24. ✓ Cases 2,
  4: differences 2(n+3)u_0u_1, 2(n+4)u_0u_1. ✓ Case 10: the (5.2)-(5.4) combinations give -2(N+4)P* and
  (N+3)(N+8)Q*; the H_k systems have nonzero 3×3 determinants. ✓ Cases 11, 15: the final linear pairs are
  inconsistent (dets -2(n+7); "n+5 = n+3"). ✓
- Divisions by tableau quantities ("cancel the nonzero factor c_7 - c_6", "c_4R", "(c_6-1)H_0H_3 ≠ 0",
  "S̃ ≠ 0, P ≠ 0") are each justified by a case hypothesis or an earlier "≠ 0" conclusion. ✓
- I did **not** re-derive Table 2.1 (the X/Y entries from the order conditions) or the algebra of cases 9,
  12, 13, 16 beyond reading them for ordering.

**1965** (read pp. 408-417; page image of p. 415 checked where the OCR was unclear):
- Lemma 1 uses only "U^T V singular ⇒ U^T or V singular". Lemma 12's "U or V has rank < 5" is Sylvester's
  inequality. Lemmas 2-8 are identities of elementary weights. "(5) implies c'_3 = 0 when c_2 ≠ 0" holds in
  any integral domain (I checked the two sub-cases). Contradictions "0 = 1/(n+6)!", "0 = 3/(n+6)!" are
  fixed nonzero rationals.
- Fixed matrices recomputed (output section (8)): Lemma 9 leading 2×2: 2/((n+1)(n+2)²(n+3)²(n+4)); Lemma 10
  (weights b(1-c)): 2/(…); Lemma 12 W: 24/(…); the Lemma 13 analogue with weights b(1-c): 24/(…). All
  nonzero for integer n >= 0. I did not recompute every 3×3 "rank 2" block of Lemmas 12-13.
- Conclusion: no ordering; algebraic. (Off the main path anyway; correction 3.)

## Task 4: extension to every field of characteristic 0

- Each Sp_n(p,s) is a finite system of polynomial equations with rational coefficients (n is a fixed
  nonnegative integer; the right-hand sides are rationals such as 1/(n+m)!). A K-point has coordinates
  generating a finitely generated field over Q, which embeds into C; so a K-point gives a C-point.
  Equivalently: no C-point ⇒ 1 ∈ the ideal over C ⇒ 1 ∈ the ideal over Q (membership of 1 is a linear
  system over Q in bounded degree) ⇒ no point over any field containing Q. ✓
- An explicit RK method (A strictly lower triangular, c = A·1) of order 9 with 12 stages over K satisfies
  the spine conditions, i.e. gives a K-point of Sp_0(9,12). ✓
- n, m, N, K, ν are integers used as parameters: they appear only through rational constants. The proof
  divides by integers n+k (k >= 1), (d+1), (j-k) for j ≠ k, factorials and the Hankel/resultant constants
  above, all nonzero in characteristic 0. The integral L is applied K-linearly to polynomials with
  coefficients in K; all integral identities used (∫ω Jf = ∫(J*ω) f, etc.) are polynomial identities over Q.
  ✓ Nothing is claimed in positive characteristic.

## Scope: line by line versus skimmed

- **Line by line (for ordering, root choices, divisions, and the logic of each step where a replacement is
  proposed):** NOTES Secs. 0, 1, 2 (Lemma Rank), 2a-2c (Lemma W proof), 8 items 1-3 and 5, 10, 11, 12.1, 13;
  `cgpt/right-cut-proof.md`, `-A.md`, `-B.md`; `analysis/lower_bound/NOTES.md` Secs. 1, 2, 4b; Butcher 1985
  pp. 521-540 and Butcher 1965 pp. 408-417 for ordering; CHAR0.md in full.
- **Recomputed with my own code:** all items in output sections (1)-(8): Hankel determinants, Sec. 2b
  W_1/W_2 minors and the point-mass conditions, the row-14 resultants, the Sec. 10 resultants, the (B)
  "at most one H_j vanishes" determinants, Sec. 13 Step 1's root-ratio test, Butcher 1985 case 0 (M, det M,
  (3.5), (3.12), quintic, resultant, the (3.11) ratio) and the fixed matrices of cases 2, 4, 8, 10, 11, 14,
  15, Butcher 1965's fixed matrices.
- **Not re-verified (inherited):** the non-ordering mathematics of the proof (Lemma Rank's dimension count,
  the word budgets, the Sec. 11/13 tail case analyses), which CHECK_B.md and CHECK_A.md checked; the symbolic
  elimination of Sec. 13 Step 4 (I only checked that its use of signs is about the integer ν); Butcher's
  Table 2.1 and cases 9, 12, 13, 16 algebra; Butcher 1965's individual rank-2 blocks.
- **Skimmed (keyword search for ordering words):** CHECK_A.md (read its Secs. (3)-(5) on the a_76 = 0 case,
  the tail table and Sp_N(6,6)), CHECK_B.md, CHECK_RIGHTCUT.md, CHECK_RED_RANK.md.
- **Not read:** `explainers/lowerbound.tex`, HAND.md, CHECK_HAND.md, Zhang's repository (so I did not check
  CHAR0.md's statements about Zhang's table; the novelty claim rests on them).
