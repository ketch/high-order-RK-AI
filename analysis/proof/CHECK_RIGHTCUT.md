# Independent check of the right-cut proof of F(n,7,9) (NOTES Sec. 10; `cgpt/right-cut-proof.md`)

Proof checker, 2026-12-04. Same standards and labels as `CHECK_RED_RANK.md`:
- [proved]: I re-derived the step.
- [checked exactly]: sympy, with n symbolic.
- [checked numerically].
- [source].
- [not checked].

Notation as in NOTES:
- L(f) = ∫_0^1 (1-t)^n f, J f = ∫_0^t f, and J* is the adjoint of J (J*f = ∫_t^1 f).
- δ = A^T b - (1-C)b/(n+1).
- K is the kill space of the 7 left words of length <= 2 at stages 6..9, and ρ maps x to the weight r_x.
- v is the right-cut vector, h its exact polynomial, and H_j = L(J^j h).
- P_n(x) = (n+5)(n+6)(n+7)x³ - 12(n+5)(n+6)x² + 36(n+5)x - 24.

Scripts (mine):
- `analysis/proof/check/check_rightcut.py`: exact, with n symbolic; takes 2 s.
- `analysis/proof/check/check_rightcut_num.py`: numerical; runs on the 74 points of Sp_n(7,9), n = 0, 1, 2,
  from `~/rk_lowerbound/cs_out`, copied locally.

No workstation jobs were run.

## Verdict

**The proof is correct. F(n,7,9) holds for every integer n >= 0, in characteristic 0** [proved], given
these inputs:
- Butcher 1965 Lemma 13, Sp_n(7,8) = ∅ for every integer n >= 0 [source, re-read pp. 414-417];
- Lemmas 0, 1, Red and W, and the cut relation of Sec. 8 at r = 5 [all proved, re-derived here].

No mod-p input is needed.

**One claim should be removed or qualified.** The parenthetical in Sec. 10 says F(n,7,9) holds "for every
real n >= 0 except possibly n ≈ 8.408". That is not established:
- the reductions to b_9 ≠ 0 and to an irreducible tableau use Sp_n(7,8) = ∅;
- Butcher (1965, p. 410) defines S_n(p,ν) only for non-negative integers n, and states Lemma 13 only for
  those.

The right-cut argument itself works for every real n > -1 except n = n* ≈ 8.408.

## Step-by-step

**Setting** [proved].
- If b_9 = 0, deleting stage 9 gives a point of Sp_n(7,8).
- A reducible point gives a point of Sp_n(7,8) by Lemma Red.
- (A^Tb)_9 = 0, so δ_9 = -(1-c_9)b_9/(n+1), which is nonzero when c_9 ≠ 1 and b_9 ≠ 0.
- δ has zero weight by Lemma 1, so δ^T w'c = 0 for |w'| <= p-3 = 4.

**Step 1, the right cut** [proved; checked numerically].
- The 7 right words of length <= 2 have images t, t²/2, t², t³/6, t³/3 (word AC), t³/2 (word CA) and t³.
  So h ∈ span{t, t², t³}.
- Suppose the kernel of y ↦ v_{2:5} (C^7 → C^4) lies inside the kernel of y ↦ h. Then each coefficient
  [t^i]h is a linear functional of v_{2:5}. This gives vectors u^(i) on stages 2..5 with
  u^(i)T wc = [t^i](w·t) for all 7 words. Each u^(i) satisfies u^T(wc/λ_w - C^{|w|}c) = 0 for every
  non-pure-C word (here λ_w is the leading coefficient of w·t), so u^(i) ∈ W_4(A_{1:5}).
- The moment vectors (u^T C^{k-1}c)_{k=1..3} are e_i, so the three u^(i) are independent.
- But dim P W_4(A_{1:5}) <= 2. If u ∈ W_4 has u_4 = u_5 = 0, then u restricted to the leading 3-stage block
  lies in W_4(A_{1:3}). That space is zero by Lemma W (q = 4 = 3+1, block irreducible by Red (ii)).
  The bound is about P W_4, because e_1 ∈ W_4 always; the argument only uses stages 2..5, so this is
  consistent.
- I also re-derived Lemma W (induction, base r = 2, and the λ identities λ_{Aw}/λ_w = 1/(|w|+2) = λ_{AC^k}
  and λ_{Cw} = λ_w) [proved].
- Numerical results at all 74 points:
  - dim P W_4(A_{1:5}) = 2, so the bound is attained;
  - the right-cut space has dimension 3 (7 - 4);
  - its h's span exactly one line, so there is a combination with h ≠ 0, and the other two directions give
    h = 0.

**Step 2, case (Z)** [proved].
- If ρ(K) = 0, then K ⊂ ker ρ with dim K >= 3 and dim ker ρ = 4. By Lemma Rank's step (Remark (iii) at
  block (5,5), q = 5 >= 5), P u_x = 0 on K, so dim D_2 <= 1.
- Pδ ≠ 0, so D_2 = span{Pδ}.
- A^Tδ uses the words AA, A, CA, and Cδ uses AC, C, CC. Both are zero-weight elements of L_2, so both lie in
  D_2. Their stage-9 entries give A^Tδ = 0 and Cδ = c_9δ on stages 2..9.
- Then δ^T A x = 0 whenever x_1 = 0, and δ^T C x = c_9 δ^T x. Together with δ^T c = 0, this gives
  δ ⊥ wc for all words, so Pδ = 0 by irreducibility. This is a contradiction.
- The 74 numerical points (all with c_9 = 1) have dim K = 3 and ρ(K) = 0, i.e. they are in case (Z).
  This is consistent: at c_9 = 1 the contradiction disappears because δ = 0.

**Step 3, left cut meets right cut** [proved; checked exactly].
- u_x lives on stages 1..5, and v, Av, Cv live on 6..9. The words have length <= 3 = p-2-k, so
  ∫rh = ∫rth = ∫rJh = 0 for r = r_x ≠ 0.
- The block (stages 1..5, weights u_x) is an irreducible point of G(r;5,5), with r ∈ (1-t)^n W_2.

*Five-weight necessity in characteristic 0.* I re-derived Sec. 8, items 1 and 2 and cases (a) and (b), at
r = 5.
- Case (a): x = c_5 = 0.
  - m_k(k - λ) = 0 for k = 2, 3, 4, so at most one of m2, m3, m4 is nonzero.
  - k = 3 is excluded: the peeled (4,4) point's cut relation gives c_4 = 0, then u_4 = 0, then Pu = 0, which
    is a contradiction.
- Case (b): x ≠ 0.
  - The support is a suffix of {1..4}.
  - A suffix of length >= 2 gives c_4 = x, λ~ = λ - 1, and then λ = 0, so the moments are geometric.
  - If the support is not all of {1..4}, geometric moments force m_1 = 0 and hence all moments to vanish.
    So the only surviving case is the point mass at c_5.
- If P A^T u = 0, the support is contained in {1}.
- Supports of size 1 (three zeros) force q = 0 by the 3×3 determinants of Sec. 2b (`check_weights55.py`).

What remains is (ii), (iii), or a point mass at a root x of P_n (the 4×4 determinant of Sec. 2b). No
mod-p input is used.

*The polynomial h* (exact, n symbolic). The three conditions have a 1-dimensional solution space in each
case:
- (ii): h ∝ t³;
- (iii): h ∝ t²;
- point mass at x ≠ 0 (P_n(0) = -24): the conditions h(x) = 0, x h(x) = 0 and ∫_0^x h = 0 have rank 2, and
  h ∝ t(t-x)(t-x/2). ✓

**Step 4, the tail** [proved; checked exactly].
- For the right-cut combination, H_j = b^T A^j v for j <= 3. The words have length <= 5; checked
  numerically to 5e-17.
- For h = t², t³, H_j > 0.
- For the cubic h, H_j = Q_j(x) / (2(n+1)(n+2)⋯(n+j+4)) **exactly**, with
  Q_j = (n+j+3)(n+j+4)x² - 6(n+j+4)x + 12. The resultants with P_n are:
  - Res_x(P_n, Q_2) = 576(n+2)²(n+3)(n+5)(n+6)²;
  - Res_x(P_n, Q_3) = 576(n+3)²(n+4)²(n+6)(n+7).

  These agree with the manager's values, so H_2 H_3 ≠ 0 for n > -2.
- A³v is supported on stage 9 and equals a_98 a_87 a_76 v_6 there. So H_3 ≠ 0 gives the triangular basis
  v, Av, A²v, A³v of stages 6..9, and a_98 ≠ 0.
- δ^T annihilates wv for |w| <= 2 (total length <= 4). δ^T is nonzero on the tail, so its kernel there is
  span{v, Av, A²v}.
- Cv ∈ kernel, and stage 6 gives the v-coefficient c_6.
- ACv ∈ kernel and δ^T A³v = δ_9 (A³v)_9 ≠ 0, so η = 0.
- CAv vanishes at stage 6, so CAv = c_7 Av + μA²v. ✓

**Step 5, ratios** [proved; checked exactly].
- Identities used, verified for symbolic n and j <= 3:
  - J^j(tf) = tJ^j f - jJ^{j+1}f;
  - L(tG) = L(G) - (n+1)L(JG);
  - hence L(J^j(tf)) = F_j - (n+j+1)F_{j+1}, where F_j = L(J^j f).
- Pairing Cv = c_6v + θAv with b^T A^j (j <= 2, length <= 5) gives (1-c_6)H_j = (θ+n+j+1)H_{j+1}.
- Pairing CAv = c_7Av + μA²v with b^T A^j (j <= 1, length <= 5) gives (1-c_7)H_{j+1} = (μ+n+j+1)H_{j+2}.
- Subtracting gives (1-c_6)Δ = 1 = (1-c_7)Δ, with Δ = H_2/H_3 - H_1/H_2. So c_6 = c_7.
- Stage 7 of the Cv identity then gives θ a_76 v_6 = 0, so θ = 0. ✓
- Numerically, b^T A^j C v = L(J^j(th)) and b^T A^j CAv = L(J^j(tJh)) hold to 4e-17.

**Step 6, quadrature** [proved; checked exactly].
- L(J^j g) = ∫(1-t)^{n+j} g / ((n+1)⋯(n+j)) (checked). So Cv = c_6 v gives ∫(1-t)^n (t-c_6) h q = 0 for
  all q ∈ P_2.
- For h = t^a: take q = t - c̄_6. The integral is ∫(1-t)^n |t-c_6|² t^a > 0. ✓
- For the cubic: a monic cubic orthogonal to P_2 for t(1-t)^n dt is unique, also over C. If two such
  cubics differ by d ∈ P_2, take q = d̄; then ∫ t(1-t)^n |d|² dt = 0, so d = 0.
- L(t P_n t^i) = 0 for i = 0, 1, 2 (checked). So {c_6, x, x/2} are the roots of P_n.
- Res_x(P_n(x), 8P_n(x/2)) = 13824(n+5)³(n+6)²(n+7)(17n³-56n²-619n-942) (checked). The cubic's roots are
  8.4083 and -2.557 ± 0.227i; its values at n = 8 and n = 9 are -774 and 1344. So the resultant is nonzero
  for every integer n >= 0. ✓

## Tests and constructed near-counterexample

- **n = n* ≈ 8.40832** [checked numerically, 30 digits]. P_{n*} has roots 0.0727873, 0.2353375 and
  0.4706751, and the last two are in ratio 2:1. With x = 0.4706751 and c_6 = 0.0727873, the step-6
  integrals vanish (to about 1e-35). So the contradiction in step 6 really depends on n ≠ n*: the argument
  cannot be pushed past this point without integrality. This matches the caveat in Butcher (1985).
- **Consistency with Butcher (1985)** [checked exactly]. Shifting n by one turns the right-cut polynomials
  into Butcher's case 0 (p. 530):
  - 17n³-56n²-619n-942 = g(n-1), where g(n) = 17n³-5n²-680n-1600 is Butcher's polynomial (p. 530);
  - P_{n+1} is his p(x) = (8+n)(7+n)(6+n)x³ - 12(7+n)(6+n)x² + 36(6+n)x - 24 (p. 529).

  This fits Lemma 1: Butcher's Sp_n(8,10) reduces to Sp_{n+1}(7,9). The right-cut proof reproduces his
  case-0 mechanism (two nodes in ratio 2:1 among the Gauss nodes for t(1-t)^{n+1}) one stage lower, and
  his excluded root (between 7 and 8) is n* - 1.
- **Numerical Sp_n(7,9) points** (74 points; n = 0: 37, n = 1: 19, n = 2: 18): all are irreducible
  and all have c_9 = 1. The steps that do not depend on c_9 hold at every point: step 1, the word
  identities, and dim K = 3. No numerical point with c_9 ≠ 1 exists, so steps 4-6 cannot be tested on a
  genuine point. They are tested above as exact identities instead.

## Minor remarks
- NOTES Sec. 10.4: the normalization of H_j is exactly 1/(2(n+1)(n+2)⋯(n+j+4)). "Up to the j-dependent
  normalization" is fine as written.
- Steps 3 and 4 also need P_n(x) = 0 for the point-mass x. That comes from the 4×4 determinant of Sec. 2b,
  which is char-0 linear algebra. It is not a separate assumption.
- The sketch's Descartes-rule statement (one positive root, between 8 and 9) is correct.

## Not checked
- Butcher 1965, Lemmas 9-13, line by line. I re-read pp. 410-417: S_n is defined for integer n >= 0, and the
  pairings are spine-type. NOTES `lower_bound` Sec. 4b records an earlier reading.
