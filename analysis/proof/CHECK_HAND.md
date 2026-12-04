# Independent check of `analysis/proof/HAND.md` Secs. 1-3 (proof checker, 2026-12-04)

Labels as in `CHECK_B.md`. I checked HAND.md as it stood on 2026-12-04, Secs. 1-3 only.

## Verdict

**No errors found.** The conclusion of Sec. 3 holds [proved], given the inputs below. For every integer
n >= 0, an irreducible point of Sp_n(9,12) with b_12 ≠ 0 has c_12 = 1, and then either c_11 = 1 or
D(1)_n holds on stages 2..12. With c_11 = c_12 = 1, Lemma 1 (Butcher's Lemma 6 in spine form) gives a
point of Sp_{n+1}(8,10), which is empty.

**Inputs:**
- (B), from `CHECK_B.md`;
- Steps 1-2 of `cgpt/right-cut-proof-B.md`;
- NOTES Sec. 8, items 1 and 5;
- Lemmas Red, Rank and W;
- Butcher (1985).

**Two remarks:**
1. **Singleton supports.** Step 1 inherits the small gap noted in `CHECK_B.md`. The singleton supports {1}
   and {5} at (6,6) must be excluded by positivity before the table for E applies. If m2 = ... = m5 = 0 or
   m1 = ... = m4 = 0, then a cubic q is zero. Add one sentence.
2. **Values of e.** In the Sec. 1 consequences, the values of e at (5,5) for R = (1-t)^n P_4, and at (4,4)
   for the Sp_n(7,9) claim D_3 = U_3, cannot be read off the moment classification. Injectivity fails
   there: (1-t)^n P_4 is mapped to 4 moments, and (1-t)^n P_3 to 3. The bounds are still right, for the
   following reason. The landing block is the leading block of an irreducible tableau, so it is
   irreducible. By Sec. 8 item 1 (Lemma W), its carried weights have moment vectors in a space of
   dimension <= 1. Adding the 1-dimensional kernel of the moment map on R gives e <= 2. I suggest saying
   this explicitly. The other uses ((7,7), (6,6) with P_2, P_3, and (5,5) with P_3) satisfy injectivity.

## What I checked [proved]

**Orbit lemma.** It is correct.
- P(A^T x) depends only on Px, because row 1 of A is zero. Every wc vanishes at stage 1. So
  x^T (Z w c) = (Z^T x)^T (wc).
- Hence x^T wc = 0 for all words, and Px = 0 by irreducibility.

**Corollary.** It is correct.
- U_{k+1} ⊇ A^T U_k + C U_k, so U_k = U_{k+1} makes U_k invariant.
- Its generators w^T d, with |w| <= k-1 <= p-2-k_0, are orthogonal to c.

**Consequences.**
- Sp_n(9,12) with k = 2, 3, 4 (j = 5, 6, 7) lands at (7,7), (6,6) and (5,5).
  - At (7,7), e = 0: a quadratic with support ⊆ {1,2} or {1,6} has at least 3 vanishing moments in a
    positive Hankel pattern, so it is zero.
  - At (6,6), e <= 1: two lines.
  - At (5,5), e <= 2: see remark 2.
  - So dim D_k <= k. Since U_k(δ) ⊆ D_k and dim U_k >= k (k <= 7), D_k = U_k(δ).
- The bounds for Sp_m(8,11) and Sp_n(7,9) are also correct, with remark 2 applying at (4,4).

**Sec. 2.**
- Using (A) only for the weights b^TA after c_12 = 1 is correct. With c_11 = c_12 = 1, Butcher's
  Lemma 6 is Lemma 1 with γ = c_12, followed by deletion of stage 11, and gives Sp_{n+1}(8,10).
- a_{12,11} ≠ 0, as in (B).
- δ1 has zero weight, since J*J*ω = (1-t)J*ω/(n+2).
- δ1_12 = 0.
- δ1_11 = -(1-c_11) b_12 a_{12,11}/(n+2), because ((A^T)²b)_11 = (A^Tb)_12 a_{12,11} = 0.
- δ_12 = 0 when c_12 = 1.

**Sec. 3, Step 0.**
- δ1 is a zero-weight combination of the words AA, A and AC (the last is C A^T b), so it lies in D_2.
- δ_11 = δ_12 = 0 would force A^Tδ and Cδ to vanish at stage 11 too. ✓

**Steps 1-2.** As in (B), only Pδ ≠ 0 is used. The inequality dim D_3 <= 2 < 3 <= dim U_3 is what is
needed. ✓

**Step 3: setup.**
- The formula for H_j holds with this L, which includes 1/n!.
- The orthogonality conditions δ ⊥ wv for |w| <= 3 hold, since the total length is 1 + 3 + 3 = 7 and
  δ ⊥ w'c for |w'| <= 6.

**Step 3: case H_4 ≠ 0.** It is correct.
- e_i = A^i v is a triangular basis of stages 8..12.
- δ^T e_i = 0 for i <= 3, and δ^T e_4 = δ_12 (e_4)_12 = 0 by direct computation (no length budget needed).
- So δ vanishes on stages 8..12. This contradicts δ_11 ≠ 0.

**Step 3: case H_4 = 0.** It is correct.
- The supports of A^3 v, f = A²v, Af and ACf are as stated.
- H_3 = b_12 κ, where κ = (Af)_12.
- b^T A C A² v = L(J(tJ²h)) = H_3 - (n+2)H_4. The word length is 7, and the identity
  L(J^j(tg)) = G_j - (n+j+1)G_{j+1} is verified symbolically in my `check/check_rightcut.py`; here
  G_j = L(J^j g).
- (X1) follows.
- The two defect equations hold, with word lengths 2 and 3.
- Sub-case c_10 = c_11: then (1-γ)κ = 0, with γ = c_10 = c_11, so c_11 = 1.
- Sub-case c_10 ≠ c_11:
  - The 2×2 Vandermonde system gives δ_10 f_10 = 0 and δ_11 f_11 = 0, so f_11 = 0 and κ = a_{12,10} f_10.
  - Then c_10 = 1 and a_{11,10} = 0, so δ_10 = b_12 a_{12,10}, which is nonzero.
  - This contradicts δ_10 f_10 = 0. ✓

**Your script.** `hand/check_Astar.py` reruns and all its identities hold, for n = 0..6. My
`check/check_B_sym.py` and `check/check_rightcut.py` cover the same identities for symbolic n.

## Not checked
- Sec. 4 of HAND.md (the open D(1) sub-case).
- No numerical test is possible: there are no points of Sp_n(9,12), and the numerical Sp_m(8,11) points
  have c_11 = 1, so δ = 0 there.

## HAND.md Sec. 5: the D(1) sub-case is equivalent to (A) for generic points (checked 2026-12-04, evening)

**Verdict: correct** [proved], with one imprecision in Consequence 1 (below).

Notation: N = n+1, u = A^T b, and L_m(f) = ∫(1-t)^m f/m!.

**Reduction of words** [proved].
- Under D(1)_n on stages 2..12, the definition u = A^T b gives b^T A x = u^T x.
- D(1)_n gives b^T C x = b^T x - N u^T x. At stage 12 this uses u_12 = 0 = (1-c_12) b_12.
- Both identities need x_1 = 0, which holds for every wc.
- The matching weight identities are ∫ω Jg = L_N(g) and L_n(tg) = L_n(g) - N L_N(g).
- By induction, every b^T w c with |w| <= 7 is the same linear combination of b^T c and of u^T w'c
  (|w'| <= 6) as its exact value.
- So, given D(1), Sp_n(9,12) holds if and only if u ∈ Sp_N(8,11) on stages 1..11 (Lemma 0, since u_12 = 0)
  and b^T c = 1/(n+2)!. ✓

**Extension** [proved].
- The formulas give A^T b = u on stages 2..11 and (A^T b)_12 = 0 = u_12. They also give c_12 = 1 and
  b^T c = 1/(n+2)!.
- D(1) holds in all three cases: u_i ≠ 0 (where c_i ≠ 1 by hypothesis), u_i = 0 with c_i ≠ 1, and u_i = 0
  with c_i = 1.
- Irreducibility follows from Lemma Red and Sp_n(9,11) = ∅.
- a_{12,11} = u_11/b_12 is automatically nonzero, because u_11 = 0 would give a point of Sp_N(8,10) = ∅.
  This is worth stating.

**Imprecision in Consequence 1.** "Every point of the D(1) sub-case restricts to such a u" is not quite
right as written.
- At a stage i <= 11 with c_i = 1, D(1) forces u_i = 0 but leaves b_i free. In a genuine D(1) point,
  b_i may be nonzero there.
- Then the nondegeneracy "b_12 ≠ 0", where b_12 is computed from u with the convention b_i := 0, can fail
  for the restriction even though the point exists.
- The correct nondegeneracy is: there exist values b_i (i <= 11, c_i = 1) with
  1/(n+2)! - Σ_{i<=11} b_i c_i ≠ 0, where b_i = N u_i/(1-c_i) at the other stages.
- This condition fails only when no stage i <= 11 has c_i = 1 and the b_12 formula vanishes.
- With this wording the equivalence holds in both directions, and the extension formulas apply unchanged.

**Consequence 2** [proved].
- Under D(1), the left words of length <= 3 applied to b span, on stages 2..12, the span of b plus the
  u-words of length <= 2.
- All u-words vanish at stage 12, and b_12 ≠ 0. So b is not in the span of the u-words, and every element
  of K is a combination of u-words.
- Its weight therefore lies in (1-t)^N P_2. An irreducible (6,6) block carries no nonzero weight of this
  form: Sec. 8 supports plus positivity force three moments of a quadratic to vanish. Hence ρ(K) = 0.
- Lemma Rank then gives dim D_3 <= 6 - 4 = 2.
- The length-2 defect of u, ε = A^T u - (I-C)u/(N+1), has ε_11 = -(1-c_11)u_11/(N+1) ≠ 0. By the orbit
  corollary, dim U_2(ε) >= 2, and U_2(ε) ⊆ D_3.
- Hence D_3 = U_2(ε) has dimension 2. ✓

**Consequence 3** [proved]. It follows from Sec. 3 together with Lemma 6 (c_11 = c_12 = 1 gives
Sp_{n+1}(8,10) = ∅).

**Tests.**
- [checked exactly] `hand/check_extension.py` reruns and passes for (4,5,0), (4,5,1), (5,9,0) and (5,9,2).
  It uses random rational A, with u fitted.
- [checked numerically] `check/check_extension_num.py` applies the Sec. 5 formulas to genuine points:
  - 28 points of Sp_1(5,6) extend to points of Sp_0(6,7);
  - 25 points of Sp_2(5,6) extend to points of Sp_1(6,7).

  All have c_s free, c_i ≠ 1, and |b_7| >= 7e-3. The extended points have c_7 = 1. All spine conditions
  (words of length <= 4) and D(1) on stages 2..7 hold to 3e-15.
