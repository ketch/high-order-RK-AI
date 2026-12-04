# Independent check of `cgpt/right-cut-proof-B.md`: F(n,9,12) for every integer n >= 0

Proof checker, 2026-12-04. The standards and labels are those of `CHECK_RIGHTCUT.md`:
- [proved]: I re-derived the step;
- [checked exactly]: sympy;
- [checked numerically];
- [source];
- [not checked].

**Notation.**
- (p,s) = (9,12). Weights are ω = (1-t)^n/n!, with the 1/n! absorbed, so L(f) = ∫_0^1 (1-t)^n f.
- δ = A^Tb - (1-C)b/(n+1).
- K is the set of combinations of the 15 left words of length <= 3 whose stage vectors vanish on stages
  7..12, and ρ maps a combination x to its exact weight r_x.
- D_3 is the defect space of Lemma Rank, restricted to stages 2..12.
- E is the space of exact polynomials h of combinations of the 15 right words of length <= 3 whose stage
  vectors v vanish on stages 2..6.
- H_j = L(J^j h).
- W_q(A) is the space of weight vectors carried at order q, as in NOTES Sec. 2c.

**Scripts** (mine, in `analysis/proof/check/`):
- `check_B_sym.py`: exact, n symbolic.
- `check_B_witness.py`: exact, on the two (6,6) witnesses.
- `check_B_num.py`: numerical, on 14 stored 13-stage order-9 methods.

No workstation jobs were run.

## Verdict

**The proof is correct, with one small gap that is easy to close (step 3 below). F(n,9,12) holds for
every integer n >= 0, in characteristic 0** [proved]. It uses these inputs:
- Butcher (1985): Sp_m(8,10) = ∅ for every integer m >= 0 [source; read in `CHECK_RED_RANK.md`];
- Lemmas 0, 1, Red, Rank and W [proved; all re-derived in the earlier checks];
- NOTES Sec. 8, items 1, 2, 3 and 5 (the cut relation and the support classification at r = 6), which I
  re-derived here.

No mod-p input is used. In particular, n = 0 gives statement (B): every point of Sp_0(9,12) has c_12 = 1.

**The gap.** Sec. 8 gives supp(m) ⊆ {1,2} or supp(m) ⊆ {1,5}, not "precisely" these supports. The table
for E is right only after the singleton supports {1} and {5} are excluded. If they were not excluded, E
would only be known to lie in span{t², t³, t⁴}, respectively span{t, t², t³}, and the "two adjacent
monomials" step would fail. Both exclusions hold by positivity:
- support {1} means m2 = ... = m5 = 0, so ∫ t²(1-t)^n q t^i = 0 for i = 0..3, so q = 0;
- support {5} means m1 = ... = m4 = 0, so ∫ t(1-t)^n q t^i = 0 for i = 0..3, so q = 0.

The support {2} is harmless: it gives the same E as {1,2}. One sentence in the write-up fixes this.

## Step by step

**(1) Reductions** [proved].
- *Reducible.* Lemma Red gives a point of Sp_n(9,11).
- *b_12 = 0.* Deleting stage 12 gives a point of Sp_n(9,11).
- *Sp_n(9,11) is empty.* By Lemma 1, the leading 10 stages with weights b^TA form a point of
  Sp_{n+1}(8,10), which is empty by Butcher (1985) for the integer n+1 >= 1.
- *a_{12,11} = 0.* Then (b^TA)_11 = b_12 a_{12,11} = 0 and (b^TA)_12 = 0. Lemma 1 and then Lemma 0 put the
  leading 10 stages, with weights b^TA, in Sp_{n+1}(8,10), which is empty.
- *Nonzero defect.* (A^Tb)_12 = 0, so δ_12 = -(1-c_12)b_12/(n+1), which is nonzero.

All the smaller systems invoked are Sp_n(9,11) and Sp_{n+1}(8,10). Both are empty for integer n >= 0 by
Butcher (1985) together with Lemma 1. The proof uses integrality of n only there, through Butcher's g(n)
on p. 530.

**(2) ρ(K) = 0 is impossible** [proved].
- Lemma Rank applies with k = 3 and j = 6, since 9 - 3 >= 12 - 6. Here |L_3| = 15, R = (1-t)^n P_3 has
  dimension 4, and dim K >= 9. The block (stages 1..6) is irreducible by Lemma Red, Remark (ii).
- If ρ(K) = 0, then e = 0 is attained, and dim D_3 <= 6 + 0 - 4 = 2.
- Let V_k be the span of the rows P(δ^T w) for |w| <= k. Each δ^T w with |w| <= 2 is a zero-weight
  combination of left words of length <= 3, so V_2 ⊆ D_3.
- Right multiplication by A and by C is well defined on rows restricted to stages 2..12, because row 1 of
  A is zero.
- The spans satisfy V_{k+1} = V_0 + V_k A + V_k C. So once V_{k+1} = V_k, the chain is constant from then
  on.
- dim V_0 = 1, because δ_12 ≠ 0. If dim V_2 <= 2, then either V_1 = V_0 or V_2 = V_1. In both cases the
  stabilized span S ⊆ V_2 is invariant under A and C.
- Every element of S is a zero-weight combination of words of length <= 3. So it annihilates wc for
  |w| <= 4, and in particular c.
- By invariance, x^T P(wc) = (x^T w) Pc = 0 for every word w. Then Pδ ⊥ every P(wc), which contradicts
  irreducibility because Pδ ≠ 0. ✓

**(3) The left weight and its moment support** [proved].
- Take x ∈ K with r = r_x ≠ 0. Then u_x lives on stages 1..6.
- The adjoint identity holds for right words of length <= p - 2 - k = 4. By Lemma 0, the leading six
  stages lie in G(r;6,6), so the order is 6 and the moments are m_1..m_5.
- r ∈ (1-t)^n P_3. Its moment vector is nonzero by injectivity, since 3 <= p - k - 2 = 4.
- The block is an irreducible diagonal (6,6) point. Sec. 8, item 5 needs only irreducibility and r >= 6,
  and is weight-free, so it applies for every n.
- I re-derived Sec. 8, item 5 at r = 6:
  - Case (a), x = c_6 = 0: at most one of m_2..m_5 is nonzero, and the interior k = 3, 4 are excluded by
    the peeled point's cut relation and item 1.
  - Case (b), x ≠ 0: a suffix support of length >= 2 gives c_5 = x and λ = 0, so the moments are
    geometric. Item 3 excludes geometric moments for r >= 6, by applying the same argument to the
    peeled (5,5) point, which gives λ~ = 0 ≠ -1.
- Together with the positivity exclusions of {1} and {5} (see "The gap"), the possibilities are:
  - support {1,2} with m_2 ≠ 0;
  - support {2};
  - support {1,5} with m_1 m_5 ≠ 0.

**(4) dim E >= 2 and the table** [proved; checked exactly].
- *Codimension bound.* A functional φ on the coefficients of t..t^4 that vanishes on E factors through
  v_{2:6}. This gives u on stages 2..6 with u^T wc = φ(w·t) for all 15 right words. Such a u satisfies
  u^T(wc/λ_w - C^{|w|}c) = 0 for every non-pure-C word with |w| <= 3, where λ_w is the leading coefficient
  of w·t. So u ∈ P W_5(A_{1:6}).
- φ ↦ u is injective, because the words C^k map onto t..t^4.
- If u ∈ W_5(A_{1:6}) and u_5 = u_6 = 0, then u lies in W_5 of the leading 4-stage block, which is zero by
  Lemma W (q = 5 = 4 + 1). So dim P W_5(A_{1:6}) <= 2, and codim E <= 2.
- *Annihilation.* For v with v_{2:6} = 0: the vectors v, Cv and Av are supported on stages 7..12, so u_x
  annihilates them. The word lengths are <= 4 = p - 2 - k, and the budget is 3 + 1 + 3 = 7 = p - 2. So
  ∫rh = ∫rth = ∫rJh = 0. ✓
- *Table* (symbolic, generic nonzero moments):

  | support | E |
  |---|---|
  | {1,2} | ⊆ span{t³, t⁴} |
  | {2} | ⊆ span{t³, t⁴} |
  | {1,5} | ⊆ span{t², t³} |
  | {1} | only ⊆ span{t², t³, t⁴} |
  | {5} | only ⊆ span{t, t², t³} |

  The last two rows are why the singleton exclusion is needed.
- With dim E >= 2, each inclusion is an equality. The combination of the t^d and t^{d+1} representatives
  that kills stage 7 gives h = t^d(u + zt) ≠ 0, with v supported on stages 8..12.
- *Exact test on the two (6,6) witnesses* (`check_B_witness.py`). Both are irreducible and have c_6 = 0.
  For a (6,6) point, "vanishes on stages 2..6" means v = 0.
  - {3,4,5} witness: moments (-1/420, -1/5040, 0, 0, 0), support {1,2}. dim P W_5 = 2, and
    E = span{t³, t⁴} exactly.
  - {2,3,4} witness: moments (-1/1120, 0, 0, 0, 1/28224), support {1,5}. dim P W_5 = 2, and
    E = span{t², t³} exactly.

  So the table and the bound dim P W_5 <= 2 are both attained.

**(5) The tail** [proved; checked exactly].
- *H_j.* H_j = b^T A^j v for j <= 4 (word length j + 3 <= 7). The formula
  H_j = n! d!/(n+d+j+1)! · (u + (d+1)z/(n+d+j+2)) holds for d = 2, 3, j = 0..4, n symbolic.
- *At most one H_j vanishes.* Two vanishing H_j, H_k would give a 2×2 system for (u, z) with determinant
  (d+1)(j-k) ≠ 0.
- *Case H_4 = 0.* A^4 v = a_{12,11}(A³v)_11 e_12, so (A³v)_11 = 0 and A³v = (A³v)_12 e_12. Then
  b^T C A³ v = c_12 H_3, with H_3 ≠ 0 and word length 7. The identity L(tJ³h) = H_3 - (n+1)H_4 is checked
  for symbolic n. So c_12 = 1, a contradiction. ✓
- *Case H_4 ≠ 0: triangular basis.* H_4 = b_12 a_{12,11} a_{11,10} a_{10,9} a_{98} v_8 ≠ 0, so the
  e_i = A^i v form a triangular basis of stages 8..12. A^5 v = 0.
- *Case H_4 ≠ 0: form of C e_i.*
  - δ^T e_m = 0 for m <= 3 (word length m + 3 <= 6 = p - 3), and δ^T e_4 = δ_12 (e_4)_12 ≠ 0.
  - Write C e_i = Σ_{k>=i} γ_k e_k. Then δ^T A^r C e_i = γ_{4-r} δ^T e_4, using A^r e_k = e_{k+r} and
    e_m = 0 for m >= 5. The word length is r + i + 4 <= 6.
  - So γ_4 = ... = γ_{i+2} = 0, and γ_i = c_{8+i} from the diagonal entry. This is the stated form,
    for i = 0, 1, 2. ✓
- *Pairing (1).* Use L(J^j(tf)) = F_j - (n+j+1)F_{j+1} with f = J^i h, where F_j = L(J^j f); this identity
  was checked in `check_rightcut.py`. The word length is j + i + 4 <= 7, so i + j <= 3. ✓
- *Sub-case H_3 = 0.* (i,j) = (0,2) gives c_8 = 1. Then (0,1) gives θ_0 = -n-2, and (0,3) gives
  θ_0 = -n-4. ✓
- *Sub-case H_3 H_4 ≠ 0.*
  - Subtracting the equations with i + j = 2 and i + j = 3 gives (1 - c_{8+i})Δ = 1, with
    Δ = H_3/H_4 - H_2/H_3. This is valid even if H_2 = 0. So c_8 = c_9 = c_10.
  - Stage 9 of C e_0 gives θ_0 (e_1)_9 = 0, and (e_1)_9 = a_98 v_8 ≠ 0. Stage 10 of C e_1 gives θ_1 = 0.
  - (0,3) and (1,2) give θ_1 = θ_0 + 1, a contradiction. ✓

## Numerical tests [checked numerically] (`check_B_num.py`)

I used 14 stored 13-stage order-9 methods, which are points of Sp_0(9,13), with the same cut: left words
of length <= 3, stages 7..13 killed, landing at (6,6).
- The pairing identities b^T A^j C A^i v = L(J^j(tJ^ih)) (i + j <= 3) and H_j = b^T A^j v (j <= 4) hold to
  <= 2e-13 at 13 of the 14 methods.
- δ^T w v = 0 for |w| <= 3 holds to the same accuracy.
- dim P W_5(A_{1:6}) = 1 (bound 2), dim E = 3 (bound >= 2), and dim K = 9.
- ρ(K) = 0 at every method. This is allowed here: with 13 stages, Lemma Rank gives
  dim D_3 <= 7 - 4 = 3, so there is no contradiction.
- The method `s13_p9_hpproj_moenius15_j9` first showed dim ρ(K) = 1, with an identity error of 3e-11. It
  is ill-conditioned: |b_i| reaches 2e3, while b_2, b_3, b_4 are about 1e-81. On closer inspection the
  K-combinations have |u_x| <= 3e-9 on stages 1..6, and the singular values of ρ(K) are at most 1e-8. So
  ρ(K) is zero to rounding error, and the method does not contradict Sec. 8.

No numerical point of Sp_n(9,12) exists (FINDINGS 13), so the case analysis of Sec. 3 can only be checked
as exact identities, as above.

## On the closing remark about (A)
This is a side check, not requested. At (8,11), with k = 2 and j = 5:
- The landing is (6,6) and R = (1-t)^n P_2. Every nonzero r ∈ R is excluded there: the supports allowed
  by Sec. 8 need three zero moments of a quadratic, and positivity then forces q = 0. So e = 0 and
  dim D_2 <= 5 - 3 = 2.
- The orbit argument of (2) shows that dim span{δ, A^Tδ, Cδ} >= 2 when c_11 ≠ 1, b_11 ≠ 0 and the tableau
  is irreducible.

So dim D_2 = 2, as the sketch says [proved].

## Not checked
- Butcher (1985), line by line (see `CHECK_RED_RANK.md` item 3).
- The surrounding final lower-bound argument that uses (B). (A) = F(n+1,8,11) remains open, as the sketch
  says.
