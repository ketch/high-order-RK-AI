# Hand analysis toward Sp_n(9,12) = ∅ (hand analyzer, 2026-12-04)

Notation as in `NOTES.md` (words w in {A, C}; w·t exact image with A -> J, C -> ·t; L(f) = ∫_0^1 (1-t)^n f / n!;
P = restriction to stages 2..s; U, D, K, ρ, W_q as in NOTES Secs. 2, 2c, 8). Status labels: [proved] (argument
written here, not yet independently checked unless said), [checked exactly] (sympy), [open].
Script: `hand/check_Astar.py` (sympy, exact, n = 0..6; all identities below that involve L hold).

## 1. Orbit lemma [proved; agreed by proof analyzer 2]

Let (b,A,c) be irreducible and let U be a subspace of vectors on stages 2..s that is invariant under the
restricted operators A^T and C (P(A^T x) depends only on Px) and whose elements all satisfy x^T c = 0. Then
U = 0. *Proof.* For x ∈ U and any word w, x^T w c = (w^T x)^T c = 0 since w^T x ∈ U; irreducibility gives x = 0. □

**Corollary (growth of the δ-orbit).** Let d be a zero-weight vector of left length k_0 (d ⊥ w c for
|w| <= p-2-k_0) with Pd ≠ 0, and U_k(d) := span{P w^T d : |w| <= k-1}. Then dim U_k(d) >= k for
k <= p-1-k_0. (If U_k = U_{k+1}, U_k is invariant and its generators are ⊥ c.)

**Consequences (exact dimensions of the defect spaces).** With Lemma Rank (NOTES Sec. 2) and e from Sec. 8:
- Sp_n(9,12), irreducible, Pδ ≠ 0 (δ = A^T b - (I-C)b/(n+1)): k = 2, j = 5 lands on the diagonal (7,7)
  block with R = (1-t)^n P_2; Sec. 8 item 5 (supports {1,2} or {1,6}, each needing 4 vanishing moments of
  a quadratic) gives e = 0, so dim D_2 <= 2; k = 3 ((6,6), e <= 1): dim D_3 <= 3; k = 4 ((5,5), R = (1-t)^n P_4,
  e <= 2): dim D_4 <= 4. Hence **D_k = U_k(δ) with dim D_k = k for k = 2, 3, 4.**
  (Where the moment map is not injective on R, e is bounded without the classification: the landing block is
  irreducible and diagonal, so by Sec. 8 item 1 the moments of the weights it carries span <= 1 dimension; e is
  at most that plus dim ker(moment map on R). (5,5) with R = (1-t)^n P_4: kernel 1, e <= 2. (4,4) with
  R = (1-t)^n P_3 for Sp_n(7,9), k = 3, j = 5: kernel 1, e <= 2, dim D_3 <= 5 + 2 - 4 = 3. Point raised by the
  proof checker, CHECK_HAND.md.)
- Sp_m(8,11), irreducible, c_11 ≠ 1, b_11 ≠ 0: k = 2 lands on (6,6) with R = (1-t)^m P_2, e = 0: dim D_2 = 2
  exactly; k = 3 ((5,5), e <= 1): dim D_3 = 3 exactly.
- Sp_n(7,9): D_2 = U_2, D_3 = U_3 (dims 2, 3). Case (Z) of NOTES 9.1 is the special case "U_2 = U_1".

## 2. What (A) is needed for: the statement (A*)

The (9,12) argument (NOTES Sec. 0/4) uses (A_n) only for the weights b^T A of a point of Sp_n(9,12), after
(B) has given c_12 = 1. So it suffices to prove

**(A*)** Every irreducible point of Sp_n(9,12) with b_12 ≠ 0 and c_12 = 1 has c_11 = 1.

(Then Butcher's Lemma 6 with c_11 = c_12 = 1 gives a point of Sp_{n+1}(8,10) = ∅.) In (A*) the original
weights b are available with the full word budget 7, and the length-1 defect δ is still zero-weight
(δ ⊥ w c for |w| <= 6) but now **δ_12 = 0**. Standing facts in (A*): a_{12,11} ≠ 0 (otherwise A^T b is
supported on stages 1..10 and gives a point of Sp_{n+1}(8,10) = ∅, as in the (B) proof), and with
c_11 ≠ 1 the length-2 zero-weight vector
  δ1 := (A^T)^2 b - (I-C) A^T b/(n+2)    [weight J*J*ω - (1-t)J*ω/(n+2) = 0, checked exactly]
has δ1_12 = 0 and δ1_11 = -(1-c_11) b_12 a_{12,11}/(n+2) ≠ 0. (δ1 is the defect of the Sp_{n+1}(8,11)
point A^T b.)

## 3. (A*) when D(1) fails (Pδ ≠ 0) [proved, given (B)'s Steps 1-2, Sec. 8, Lemma Rank, Lemma W]

Assume (A*) setting, c_11 ≠ 1, Pδ ≠ 0. Word budget: |w| <= 7 for b.

**Step 0: δ_11 ≠ 0.** dim U_2(δ) >= 2 by the orbit lemma (Pδ ≠ 0, δ ⊥ c and δ ⊥ Ac; δ_12 = 0 does not matter
here). By Sec. 1, D_2 = U_2(δ) = span{δ, A^Tδ, Cδ} (dim 2), and δ1 ∈ D_2. If δ_11 = 0 then δ
vanishes at 11 and 12, hence so do A^Tδ and Cδ, so all of D_2 vanishes at stage 11, contradicting δ1_11 ≠ 0.

**Step 1 (as in the (B) proof, `cgpt/right-cut-proof-B.md` Sec. 1).** Left words of length <= 3 killing
stages 7..12: if ρ(K) = 0 then dim D_3 <= 2 < 3 = dim U_3(δ). So the irreducible leading block 1..6 carries a
nonzero r = (1-t)^n q, deg q <= 3, at order 6; by Sec. 8 item 5 its moment support is contained in {1,2} or
{1,5}. The singleton supports are excluded by positivity: {1} (m2..m5 = 0) and {5} (m1..m4 = 0) each make q
orthogonal to P_3 for a positive weight, so q = 0. Hence m2 ≠ 0 in the first case and m1 m5 ≠ 0 in the second,
which is what the table of Step 2 uses (point raised by the proof checker).
(Only Pδ ≠ 0 is used here; c_12 plays no role.)

**Step 2 (as in (B) Sec. 2).** The polynomials E of right combinations of length <= 3 vanishing on stages
2..6 satisfy E = span{t^d, t^{d+1}}, d = 3 (support {1,2}) or d = 2 (support {1,5}).

**Step 3.** Take a nontrivial combination of representatives of t^d, t^{d+1} that also vanishes at stage 7:
a vector v supported on stages 8..12 with polynomial h = t^d(u + z t) ≠ 0. Put H_j := b^T A^j v = L(J^j h)
(word length j+3 <= 7 for j <= 4). Exactly (checked):
  H_j = d!/(n+d+j+1)! · (u + (d+1) z/(n+d+j+2)),
so at most one H_j vanishes. δ ⊥ w v for |w| <= 3 (lengths 1+3+3 = 7).

*Case H_4 ≠ 0.* H_4 = b_12 a_{12,11} a_{11,10} a_{10,9} a_{98} v_8, so e_i := A^i v (i = 0..4) is a triangular
basis of stages 8..12. δ^T e_i = 0 for i <= 3, and δ^T e_4 = δ_12 (e_4)_12 = 0. So δ = 0 on stages 8..12, in
particular δ_11 = 0, contradicting Step 0.

*Case H_4 = 0.* Then H_0..H_3 ≠ 0. A^3 v is supported on {11,12} and H_4 = b_12 a_{12,11}(A^3v)_11, so
(A^3 v)_11 = 0. Put f := A^2 v (supported on 10..12); (A^3 v)_11 = a_{11,10} f_10 = 0, and κ := (Af)_12 =
a_{12,10} f_10 + a_{12,11} f_11 satisfies H_3 = b_12 κ ≠ 0. Two exact conditions:
 - b^T A f = b_12 κ = H_3 (word A^3, length 6);
 - b^T A C f = b_12 (a_{12,10} c_10 f_10 + a_{12,11} c_11 f_11) = L(J(t J^2 h)) = H_3 - (n+2) H_4 = H_3
   (word ACA^2, length 7; (ACf)_11 = c_10 a_{11,10} f_10 = 0; identity checked exactly).
 Subtracting: (X1) (1-c_10) a_{12,10} f_10 + (1-c_11) a_{12,11} f_11 = 0.
 Defect conditions (|w| <= 3, δ_12 = 0): δ_10 f_10 + δ_11 f_11 = 0 and c_10 δ_10 f_10 + c_11 δ_11 f_11 = 0.
 - If c_10 = c_11 =: γ, (X1) reads (1-γ)κ = 0, so c_11 = 1: contradiction.
 - If c_10 ≠ c_11, then δ_10 f_10 = δ_11 f_11 = 0; δ_11 ≠ 0 gives f_11 = 0, so κ = a_{12,10} f_10 ≠ 0, and (X1)
   gives c_10 = 1. Also a_{11,10} f_10 = 0 with f_10 ≠ 0 gives a_{11,10} = 0, so δ_10 = (A^Tb)_10 - 0 =
   b_12 a_{12,10} ≠ 0, contradicting δ_10 f_10 = 0.

**Conclusion [proved; independently checked, `CHECK_HAND.md`, no errors].** For every integer n >= 0: every irreducible point of
Sp_n(9,12) with b_12 ≠ 0 has c_12 = 1 (by (B)), and then **either c_11 = 1 or D(1)_n holds on stages 2..12**.
With c_11 = c_12 = 1, Lemma 6 and Sp_{n+1}(8,10) = ∅ exclude the point. So

  **Sp_n(9,12) = ∅ is reduced to the D(1) sub-case:** irreducible, b_12 ≠ 0, a_{12,11} ≠ 0, c_12 = 1,
  A^T b = (I - C) b/(n+1) on stages 2..12, c_11 ≠ 1 (hence b_11 ≠ 0 and δ1_11 ≠ 0).

The general statement (A) = F(n+1,8,11) for arbitrary points of Sp_{n+1}(8,11) is not needed.

## 4. The D(1) sub-case [open]

Here δ = 0, so the length-1 tool is gone; the first defect is δ1 (length 2, δ1 ⊥ w c for |w| <= 5, δ1_12 = 0,
δ1_11 ≠ 0), with D_2 = span{δ1} (Pδ = PA^Tδ = PCδ = 0, and Pε ∝ δ1 since D(1) gives ε = -(n+1)δ1).
- Step 1 needs dim D_3 >= 3, where now D_3 = span{δ1, A^Tδ1, Cδ1, ζ}; the orbit lemma only gives >= 2. [open]
- Step 2 is unchanged (E has dim >= 2, codim <= 2), but without Step 1 E need not be spanned by monomials.
- A right vector on stages 8..12 still exists without Step 1: E (right words <= 3 vanishing on 2..6) has
  codim <= dim W_5(A_{1:6}) <= 2 in tP_3, so dim E >= 2, and killing stage 7 leaves v ≠ 0 on 8..12 with
  h ∈ E \ 0, budget 4 (H_j = b^T A^j v, j <= 4). But h is no longer a two-term monomial combination.
- Step 3 with δ1 kills w v only for |w| <= 2. In Case H_4 ≠ 0 one gets δ1^T e_3 = -(1-c_11) H_4/(n+2) ≠ 0
  (using A^5 v = 0 and A C A^3 v = c_11 A^4 v), so ker δ1 on the tail is span{e_0, e_1, e_2, e_4}, and
  C e_0 = c_8 e_0 + θ_1 e_1 + θ_4 e_4, C e_1 = c_9 e_1 + φ_2 e_2 + φ_4 e_4 (δ1^T C e_0 = δ1^T A C e_0 =
  δ1^T C e_1 = 0). Pairing with b^T A^j (lengths j+k+4 <= 7) and using H_5 = 0:
  (1-c_8) H_j = (θ_1+n+j+1) H_{j+1} (j = 1,2,3), (1-c_9) H_{j+1} = (φ_2+n+j+1) H_{j+2} (j = 1,2).
  If H_2 H_3 H_4 ≠ 0: c_8 = c_9 =: γ, θ_1 = 0 (stage 9 of Ce_0), φ_2 = 1, and (stage 10 of Ce_1)
  c_10 ≠ γ; and **(t - γ) h ⊥ (1-t)^{n+1} P_2**, i.e. ∫(1-t)^{n+j}(t-γ)h = 0 for j = 1, 2, 3.
  The j = 0 pairings only fix θ_4, φ_4 (D(1) on the tail: b^T C x = b^T x - (n+1) b^T A x). [derived; no
  contradiction yet. Further input available: the left cut with words <= 4 at 5|6 lands on (5,5) and has
  dim ρ(K) >= dim D_4 - 2 >= 1, so block 1..5 carries a (5,5)-admissible r ∈ (1-t)^n P_4, and E ⊂ r^⊥.]
- Proof analyzer 2 (message, 2026-12-04): the relaxed D(1) tail system on 8..12 with general h ∈ tP_3 has a
  real solution (the last five stages of the (9,13) method `search/solutions/s13_p9_hpproj_khashin_j1.txt`,
  residuals ~1e-14, c_13 = 1, H_4 ≠ 0). So the tail alone cannot close the D(1) sub-case; the missing input
  is on the left (a left weight or relation restricting h, e.g. Step 1: dim D_3 >= 3 from δ1, ζ). [open]
- Earlier suggested computation (now answered by the above): the relaxed tail system on stages 8..12 (Krylov basis e_i = A^i v, T lower
  triangular with c_12 = 1, ℓ = (H_0..H_4), D(1) as ℓT = ℓ - (n+1)ℓN, δ1 conditions, all b^T w v, |w| <= 4),
  with h ∈ tP_3 symbolic, to see whether it forces c_11 = 1.
D(1) also gives extra relations: b^T A x = b^T (I-C) x/(n+1) for every x with x_1 = 0, so every word with a
leading A reduces to shorter words.

## 5. The D(1) sub-case is equivalent to (A) for generic points [proved; checked, CHECK_HAND.md last section]

Write N = n+1 and L_m(f) = ∫(1-t)^m f/m!. In the D(1) sub-case put u := A^T b = (I-C)b/N (on stages 2..12; u_12 = 0).

**Reduction of words.** For every x with x_1 = 0: b^T A x = u^T x and b^T C x = b^T x - N u^T x (D(1) on stages
2..12, including stage 12 where u_12 = 0 = (1-c_12) b_12). By induction on length, every b-word w^T b
(|w| <= ℓ) is, on stages 2..12, a combination of b and u-words of length <= ℓ-1, and the weights match
(L_n(t g) = L_n(g) - N L_N(g)). Hence, given D(1), **the conditions of Sp_n(9,12) are equivalent to
"u ∈ Sp_N(8,11) on stages 1..11" plus the single condition b^T c = L_n(t) = 1/(n+2)!**.

**Converse (extension).** Let u ∈ Sp_N(8,11) (11 stages), N >= 1, with c_i ≠ 1 wherever u_i ≠ 0 (i = 2..11).
Put b_i := N u_i/(1-c_i) (b_i := 0 if u_i = 0 and c_i = 1), b_12 := 1/(n+2)! - Σ_{i<=11} b_i c_i, and if b_12 ≠ 0
a_{12,i} := (u_i - Σ_{i<j<=11} b_j a_ji)/b_12 (i = 2..11), a_{12,1} := 1 - Σ_{i>=2} a_{12,i}. Then c_12 = 1, A^T b = u =
(I-C)b/N on stages 2..12, and by the reduction above (b,A) ∈ Sp_n(9,12). (If it were reducible, Lemma Red would
give a point of Sp_n(9,11) = ∅; so it is irreducible.)

**Consequences.**
1. Every counterexample u to (A) = F(N,8,11) with c_11 ≠ 1, satisfying the nondegeneracies (u_i = 0 where
   c_i = 1, and **some** choice of the free b_i at stages i <= 11 with c_i = 1 gives 1/(n+2)! - Σ_{i<=11} b_i c_i ≠ 0;
   this can fail only if no stage i <= 11 has c_i = 1), extends to a point of the D(1) sub-case (use that choice
   of b_i in the extension), and conversely every point of the D(1) sub-case restricts to such a u. (Correction
   by the proof checker, CHECK_HAND.md: D(1) forces u_i = 0 at stages with c_i = 1 but leaves b_i free, so the
   earlier wording with b_i := 0 there was too strong. Also a_{12,11} = u_11/b_12 ≠ 0 automatically, since
   u_11 = 0 would give a point of Sp_N(8,10) = ∅.) So **Sp_n(9,12) = ∅ is equivalent to (A) for these generic points of Sp_{n+1}(8,11)**:
   the reduction of Sec. 3 removed only the non-D(1) points, and the remaining work is (A) itself (minus two
   nondegeneracy conditions, which give nothing usable).
2. **Step 1 of Sec. 3 is impossible in the D(1) sub-case** (this answers the target "dim D_3 >= 3"): b-words of
   length <= 3 span b ⊕ (u-words of length <= 2), and only b is nonzero at stage 12 (b_12 ≠ 0). A combination
   vanishing on 7..12 therefore has no b-component, so its weight lies in (1-t)^N P_2, which no irreducible (6,6)
   block carries (Sec. 1). So ρ(K) = 0 at the 6|7 cut, and dim D_3 = 2 (dim ρ(K) >= dim D_3 - 2), i.e. ζ ∈ U_2(ε).
   Every left cut of the D(1) sub-case is a cut of u at the (8,11) level plus the single vector b, which is
   killed by stage 12.
3. Also proved on the way (Sec. 3 + this section): every point of Sp_n(9,12), if one exists, satisfies c_12 = 1,
   c_11 ≠ 1 and D(1)_n on stages 2..12.

[checked exactly] `hand/check_extension.py`: the extension formulas, applied to random rational points u of
Sp_N(p-1,s-1) (all c_i ≠ 1), give points of Sp_n(p,s) with c_s = 1 and D(1)_n satisfying every spine word, for
(p,s,n) = (4,5,0), (4,5,1), (5,9,0), (5,9,2) (each a few seconds).
