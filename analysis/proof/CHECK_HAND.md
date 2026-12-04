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
