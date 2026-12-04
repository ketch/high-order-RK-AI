# Independent check of Lemma Red, Lemma Rank, the Butcher (1985) reading, and the symbolic-ν (5,5) weights

Proof checker, 2026-12-04. Checked: `analysis/proof/NOTES.md` Secs. 0-2b (and, where they apply Lemma Rank,
Secs. 3-4), against `analysis/lower_bound/NOTES.md` Secs. 1-3b. Notation as in those notes: words w in
{A, C}, (w·t) the exact image, J*ω = ∫_t^1 ω, G(ω;p,s), Sp_n(p,s), P = restriction to stages 2..s,
u_w = (b^T Z_1⋯Z_l)^T, w*(ω) = Z_l*⋯Z_1*ω, R, ρ, K, D as in NOTES Sec. 2.
Labels: [proved] (I re-derived every step), [checked numerically], [checked exactly] (exact rational
arithmetic), [computed mod p] (input from FINDINGS 21, not rechecked), [source], [not checked].

Test scripts (mine): `analysis/proof/check/check_red_rank.py`, `check_weights55.py`, `check_kernels.py`.
Numerical points used: `~/rk_lowerbound/cs_out/sol_p{5,6,7,8}_s{6,7,9,11}_n{0,1,2}_*.npy` (copied locally,
up to 12 per (p,s,n,c_s) group, 210 points in total; all runs are on the laptop and take seconds).

## Summary

| Item | Verdict |
|---|---|
| 1. Lemma Red and Remarks (i)-(iv) | **No errors found** [proved; checked exactly] |
| 2. Lemma Rank | **No errors found** in the statement or proof [proved; checked numerically]. Three small corrections to the surrounding text (below). |
| 3. Butcher (1985) covers every n | **Correct for every integer n >= 0** [source]. Caveat: the proof uses integrality of n (p. 530), so it does not give the result for real ν. |
| 4. `weights55_nu.py` | **No errors found**; no missing pattern, chart or degenerate ν [checked exactly], given the FINDINGS 21 classification [computed mod p]. |
| Side result | **Pattern {1,2,3} at (5,5) is nonempty**: exact witness (below). It was listed as undecided in FINDINGS 21 and NOTES Sec. 4. It does not affect 2b or the e <= 2 claim in Sec. 4. |

## 1. Lemma Red

**Proof** [proved]. I re-derived every step:
- An annihilator u (bilinear, u^T v = 0 for v ∈ M) exists whenever dim M < s-1, over any field. If the
  tableau is real, a real u exists. (wc)_m = Σ_{2<=i<m} κ_i (wc)_i follows directly.
- After deleting stage m, A' is still strictly lower triangular (the modified entries have j < m < i), and
  c' = c on the remaining stages by construction of column 1. For i < m the rows are unchanged.
- Induction: (A'v)_i = a'_{i1}v_1 + Σ_{j>=2, j≠m} a'_{ij}v_j. Here v_1 = 0 because every wc vanishes at
  stage 1 (c_1 = 0, row 1 of A is zero). For i > m this gives Σ_{j≠m} a_ij v_j + a_im Σ κ_j v_j = (Av)_i,
  using the relation for v = wc. C is diagonal, so w'c' = wc on the remaining stages for **every** word,
  of any length.
- b'^T w'c' = Σ_{j≠m} b_j (wc)_j + b_m Σ κ_j (wc)_j = b^T wc. This identity does not involve the weight
  ω or a word length. So every spine condition, of every length and for every weight, is preserved.
  The order-1 condition (b^T 1) is not preserved in general, but G omits it, so this does not matter.
- Edge case m = 2 (then (wc)_2 = 0 for all w, κ is empty): the formulas still apply.
- "Irreducible" (M = C^{s-1}) depends only on A (c = A1), not on b. It is a spine notion. It is not
  DJ-irreducibility, and the lemma does not need it to be.

**Remarks** [proved]. (i) V_{k+1} = span{c} + A V_k + C V_k, so the chain stabilizes permanently once
V_{k+1} = V_k. This happens by length s-2. (ii) The vectors wc of a leading block are the restrictions of
those of the full tableau (lower triangularity), so projection preserves spanning. (iii) The block's
vectors {P wc : |w| <= r-2} already span C^{r-1}, and r-2 <= q-2. (iv) This is used correctly. Reducible
top-level points go to Sp_n(p,s-1), and the blocks produced later (two-kill blocks such as Γ_0(α), and
β/γ blocks) are leading blocks of an irreducible tableau, so they are irreducible by (ii). No separate
emptiness of, for example, G(α-t;8,9) is needed.

**Tests** [checked exactly] (`check_red_rank.py` Part 1). These are six 7-stage rational tableaux:
- four reducible because stages 3 and 4 have equal c and stage 5 is an affine combination of them;
- one with c_2 = 0, which exercises m = 2;
- one with a duplicated stage.

In each one, dim M = 5 < 6. I applied the deletion literally as written in the notes. The result is
strictly lower triangular and has c' = A'1. Also w'c' = wc on the kept stages, and b'^T w'c' = b^T wc
exactly for all 511 words of length <= 8. In addition, all 210 numerical spine points are irreducible
(rank 8 for (7,9), and so on).

## 2. Lemma Rank

**Proof** [proved]. Every step checks:
- The adjoint identity u_x^T v c = ∫ r_x (v·t) holds for |v| <= p-2-k. The order of the adjoints is
  right: Z_1* acts first.
- dim K >= |L_k| - j.
- For x ∈ K, Lemma 0 puts the block in G(r_x; p-k, s-j). The set of weights that one fixed block carries
  is linear, so dim ρ(K) <= e.
- dim(K ∩ ker ρ) = dim K - dim ρ(K).
- For x ∈ K ∩ ker ρ, Remark (iii) applies with block size s-j <= q = p-k. This is the only place where
  p-k >= s-j and irreducibility are used.
- dim ker ρ = |L_k| - dim R, because ρ maps onto R.

The proof is linear algebra over C, and positivity enters only through the injectivity hypothesis.

**Corrections to the surrounding text (not to the lemma):**
1. **The injectivity hypothesis is not used in the proof.** It is needed only for Note (b), which turns
   e into a question about the moment classification. It matters there. The (6,6) witness below has a
   2-dimensional ρ(K) whose moment image (m1..m4) is only 1-dimensional, because J*r and t·r have
   proportional moments. Reading e off the moment classification without injectivity would therefore
   understate e. I suggest moving the hypothesis to Note (b), or keeping it and saying it serves Note (b).
2. **Note (c) overstates the case k = 1, e = 0.** Lemma Rank with k = 1, j = 2 needs p-1 >= s-2 and
   irreducibility. Corollary 3 needs neither.
   - Where both apply, Lemma Rank gives the stronger conclusion P δ = 0 (all of D(1)_n), not only
     b_s(1-c_s) = 0.
   - Where p-1 < s-2, Lemma Rank does not apply, and Corollary 3 still does. For example, at (9,12):
     8 < 10.

   Suggested wording: "with k = 1, e = 0, and under p-1 >= s-2 and irreducibility, it strengthens
   Corollary 3 to D(1)_n".
3. **Sec. 2a has two notation slips.**
   - "If G(r;q-1,q-2) has no point" should read G(r;5,5), that is, G(r;p-1,s-2) for (p,s) = (6,7).
   - In Sec. 2b, "c_7 = 1 or u_7 = 0" should read b_7 = 0 for a point of Sp_n(6,7) with weights b, or
     u_7 when the lemma is applied to a block with weights u.

   In Sec. 2b, "e = 1" is really "e <= 1". The proofs use only the upper bound. The lower bound would need
   existence of a block, which holds by the scaling symmetry plus one witness per pattern.

**Applications checked** [proved]. In each case the hypothesis p-k >= s-j holds and dim R, |L_k| and the
bound are as stated:
- Sec. 2a: (6,7), k = 1, j = 2, giving (5,5).
- Sec. 3.1: Sp_1(7,9), k = 2, j = 4, giving (5,5). dim R = 3 and the bound is 2.
- Sec. 4 (B_n): Γ_0(α) with (8,10), k = 2, j = 4, giving (6,6). R = W_3 with dim 4 for α ≠ 1 (dim 3 at
  α = 1). Injectivity holds because g = 3 <= p-k-2 = 4.
- Sec. 4 (A_n): Sp_1(8,11), k = 3, j = 6, giving (5,5). dim ker ρ = 11.

[checked exactly] (`check_kernels.py`): δ and ε of Sec. 3, and d1, d2, d3 of Sec. 4 (ω = α-t), all have
zero weight. The deduction "(A^TC - CA^T - A^TA^T)b = 0 and d3 ∈ span{d1}" from dim D <= 1 with
(d1)_10 ≠ 0 is correct, given the (6,6) input.

**Tests** [checked numerically] (`check_red_rank.py` Part 3): 210 points of Sp_n(p,s) for (p,s) ∈ {(5,6),
(6,7), (7,9), (8,11)}, n ∈ {0,1,2}, with c_s free and with c_s = 1. For every k <= 3 and every j with
p-k >= s-j:
- The adjoint identity holds to relative error <= 6e-16.
- P u_x = 0 on K ∩ ker ρ to <= 3e-11. This is the step that uses Remark (iii).
- dim D <= j + dim ρ(K) - dim R holds at every point, with no violation. The bound is attained in some
  cases (for example (5,6), k = 2, j = 3), so it cannot be lowered by one in general.
- All Sp_n(6,7) points, n = 0, 1, 2 (72 points), satisfy P δ = 0 to <= 1e-13. This agrees with the
  Sec. 2a/2b consequence.
- At Sp_1(7,9), k = 2, j = 4: dim D = 1 at all 19 points, which is within the bound 2. This matches the
  rank-1 observation in Sec. 2a.

[checked exactly] (`check_red_rank.py` Part 2), on the exact (6,6) witness of FINDINGS 22:
- It is irreducible.
- The adjoint identity holds for |w| <= 1 and |v| <= 3.
- With k = 1, j = 1, K = span{A^Tb, Cb}, and Lemma 0 holds exactly for both.

## Side result: pattern {1,2,3} at (5,5) is nonempty [checked exactly]

Take the leading 5×5 block of the (6,6) witness (`analysis/moments/witness_66_234.py`).
- With weights u = (A^Tb)_{1..5} = (-1/1400, 1/35840, -1/1540, 9/4480, -441/281600), it satisfies all 15
  weighted spine conditions of G(J*r;5,5) exactly. The moments (m1..m4) are (0, 0, 0, 1/141120).
- With weights (Cb)_{1..5} (u_6 = 0 because c_6 = 0), the moments are (0, 0, 0, 1/28224).

So the moment pattern {1,2,3} (m1 = m2 = m3 = 0, m4 ≠ 0) occurs at (5,5). FINDINGS 21 and NOTES Sec. 4
list it as undecided (msolve timed out).

Consequences:
- None for Sec. 2b. Any weight (1-t)^ν q with q ∈ W_2 and pattern {1,2,3} is zero, because the 3×3
  determinant is nonzero.
- The bound e <= 2 for R = (1-t)W_3 in Sec. 4 (A_n) still holds. Assuming the rest of the (5,5)
  classification, the admissible set is a union of:
  - the point-mass cone (it contains no 2-dimensional linear subspace);
  - the two planes {m3 = m4 = 0} and {m2 = m3 = 0};
  - the lines (m1,0,0,0), (0,m2,0,0) and (0,0,0,m4).

  A linear subspace inside this union lies in one component, so it has dimension at most 2.

## 3. Butcher (1985) covers every n [source]

I read the whole paper, `literature/Butcher-1985-nonexistence.pdf` (BIT 25 (1985) 521-540, pp. 521-540).
I checked the structure and the role of n. I did not re-derive each manipulation.
- **Statement** (p. 521): "For n a non-negative integer there does not exist an explicit Runge-Kutta
  method with 10+n stages and order 8+n." ✓
- **Reduction** (p. 522): the method is cut to 10 stages, with b^T the first 10 components of b̄^T Ā^n
  (Lemma 1 iterated, in the notes' terms). The proof uses only (1.3):
  b^T Z_{m-1}⋯Z_2 c = z_2⋯z_{m-1}/(n+m)!, m <= 8. I checked that this is exactly Sp_n(8,10). The words
  have length <= 6 = p-2. The right side equals ∫(1-t)^n/n! (w·t), because (w·t) = t^{m-1}∏_{Z_i=A}(1/i)
  and ∫(1-t)^n t^{m-1}/n! = (m-1)!/(n+m)!. The m = 1 condition is not included, as in G. Butcher says
  (p. 522) that the proof derives a contradiction from (1.3) alone.
- All the derived quantities are linear combinations of left and right vectors whose sums are evaluated
  through (1.3): B, D, B̄, D̄ and Table 2.1 (pp. 522-527), the starred quantities B*, D*, R*, S*
  (cases 10, 12), and H_0..H_3 (case 10). ✓
- **n is symbolic** throughout: cases A-F, a-c, u_0, u_1, …, the recurrences, cases 0-16, and N, K ∈
  {n, n-1}. ✓
- **Caveat: integrality of n is used.** On p. 530 (case 0), the Euclidean algorithm leaves a common factor
  only if g(n) = 17n³ - 5n² - 680n - 1600 = 0. Butcher excludes this because g has a single positive root,
  which lies between 7 and 8 (g(7) = -774, g(8) = 1344), so no non-negative integer n is a root. The
  theorem therefore gives Sp_n(8,10) = ∅ for every integer n >= 0, as NOTES Sec. 0 states, but not for
  every real ν > -1. No current use needs real ν.
- **Field.** I saw no step that uses real values of the tableau entries. The positivity statements I
  found are about n, N or K, for example "2(N+3)²(N+4) > 0" in case 8, and the location of the zeros of
  p(x) in (0,1) is not used for the contradiction. Using the result over C (msolve contexts) looks
  justified, but this is [not checked] line by line.
- NOTES Sec. 0 says that only pp. 521-523 were read. That reading is now extended to the full paper, with
  the caveats above.

## 4. Symbolic-ν (5,5) weight list (`weights55_nu.py`)

**Input** [computed mod p, FINDINGS 21]. These are the admissible zero patterns of (m1..m4), m_k = ∫t^k r.
All 16 subsets are accounted for:
- all nonzero: point masses (the closure of the projection);
- {3,4} and {2,3}: occur, with no further relation;
- {2,3,4} and {1,3,4}: occur;
- {1}, {2}, {3}, {4}, {1,2}, {1,3}, {1,4}, {2,4}, {1,2,4}: empty;
- {1,2,3}: undecided in FINDINGS 21, nonempty by the witness above;
- {1,2,3,4}: zero weight.

**Derivation** [checked exactly]. I reran the script (6 s) and checked it independently in
`check_weights55.py`.
- The moments are exact: ∫_0^1 (1-t)^ν t^a = a!/((ν+1)⋯(ν+a+1)). The docstring's "up to Γ(ν+1)" is
  harmless but wrong: there is no extra factor.
- **W_1.** Every 2×2 minor of the 4×2 moment matrix is a positive rational function for ν > -1, so any
  two zero moments force q = 0. This covers {2,3}, {3,4} and every pattern with three or more zeros. The
  one-zero patterns are empty by the input. The point-mass case: all 3×3 minors of [M | -(1,x,x²,x³)] are
  zero ⇔ x = 1 and ν ∈ {-1,-2}. I reproduced the Gröbner basis {(x-1)², (ν+2)(x-1), (ν+1)(ν+2)}. Hence
  there is **no admissible weight in (1-t)^ν W_1 for ν > -1**. ✓
- **W_2.**
  - Every 3×3 minor is nonzero for ν > -1, so all three-zero patterns force q = 0, including {1,2,3}.
  - For {3,4} and {2,3}, the 2×3 submatrices have rank 2 for every ν > -1 (their 2×2 minors have no
    common zero), so q is unique up to scale. The q formulas in Sec. 2b are correct, and their remaining
    moments are nonzero rational functions.
  - Point masses: det = 0 ⇔ (ν+5)(ν+6)(ν+7)x³ - 12(ν+5)(ν+6)x² + 36(ν+5)x - 24 = 0, as stated. The
    discriminant is 5184(ν+2)(ν+3)²(ν+5)²(ν+6) > 0 for ν > -1, so there are three distinct real roots for
    every ν > -1. The constant term is -24 ≠ 0, so x ≠ 0. M has full column rank, so each root gives
    exactly one q.
  - Hence there are **exactly five projective weights for every ν > -1**, and fewer only at ν ∈ {-2, -3,
    -5, -6}. At ν = 1 these are the five weights of FINDINGS 21. ✓
- The minors are positive because their entries ∫ t^{k+i}(1-t)^ν dt come from a totally positive kernel.
  This explains why no minor vanishes.
- **Numerical cross-check** [checked numerically]: quadrature at ν = 0, 1, 2.5. The (ii) and (iii) weights
  have m3 = m4 = 0 and m2 = m3 = 0 respectively (to 1e-17). At each root x, the moment ratios
  m_{k+1}/m_k equal x to 6 digits.
- **Scope.** "Exactly five" needs existence as well as the classification. Only "at most five" (e <= 1)
  is used in the proofs, and that follows from the closure. The whole item is only as reliable as the
  single-prime classification of FINDINGS 21.

## Not checked
- The rest of the (5,5) and (6,6) classifications (msolve, one prime). The Sec. 3 split systems
  (`A79r_*.ms`) and their generator.
- Note 2(d) (the bilinear half). Butcher's Lemma 12 identification in Sec. 2b. The Krylov claims for the
  (6,6) witness.
