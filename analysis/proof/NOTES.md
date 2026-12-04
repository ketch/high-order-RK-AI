# Proof notes: Sp_0(9,12) = ∅ and the bound s >= p+4 (proof analyzer, started 2026-12-04)

Status labels: **[proved]** argument written out here (not yet checked by a second agent unless
said); **[source]** read in a paper; **[mod p]** msolve Gröbner basis modulo one prime (not
certified); **[numerical]**; **[conjecture]**; **[plan]**.
Earlier work: `analysis/lower_bound/NOTES.md` (Lemmas 0-4, Corollaries 3, 5, the F-scheme), FINDINGS
15, 21, 22. Notation as there: words w in {A, C}; (w·t) the exact image (A -> J = ∫_0^t, C -> ·t);
J*ω(t) = ∫_t^1 ω; G(ω;p,s): b^T w c = ∫_0^1 ω (w·t) for |w| <= p-2; Sp_n(p,s) = G((1-t)^n/n!;p,s);
F(n,p,s) = "every point of Sp_n(p,s) has c_s = 1"; P = restriction to stages 2..s; W_d = polynomials of
degree <= d.

## 0. Goal and the general-n reduction

- **Lemma 1 iterated** [proved, NOTES Sec. 2]: Sp_n(p,s) ⇒ Sp_{n+1}(p-1,s-1). Hence if Sp_n(9,12) = ∅
  for every integer n >= 0, then Sp_0(p,p+3) -> Sp_{p-9}(9,12) = ∅ for every p >= 9, i.e. s >= p+4.
- The (9,12) argument for weight n (NOTES Sec. 4 with n in place of 0) needs:
  (A_n) F(n+1,8,11), (B_n) F(n,9,12), Butcher's Lemma 6 (via Lemma 1) and Sp_{n+1}(8,10) = ∅,
  Sp_n(9,11) = ∅ (for b_12 = 0 and for reducible points, Sec. 1).
- **Butcher (1985) covers every integer n >= 0** [source, read 2026-12-04, pp. 521-522; cite it for
  integer n only, since the proof uses the integrality of n (p. 530, found by the independent check)]: the Theorem says that for
  every non-negative integer n there is no explicit method with 10+n stages and order 8+n; the proof
  passes to the 10-stage method with weights the first 10 components of b^T A^n and uses only the
  conditions (1.3) b^T Z_{m-1}⋯Z_2 c = z_2⋯z_{m-1}/(n+m)!, Z_i ∈ {A, C}, with n kept symbolic in all
  the case formulas (cases A-F, a-c, pp. 522-523). These are exactly Sp_n(8,10). So
  **Sp_n(8,10) = ∅ for all integers n >= 0** [source], and then Sp_n(9,11) = ∅ (Lemma 1).
  (I read pp. 521-523, not the whole proof; the statement that only (1.3) is used is Butcher's.)

## 1. Reduction to irreducible tableaux

**Lemma Red** [proved]. Let (b,A,c) ∈ G(ω;p,s), any polynomial ω. Let M ⊂ C^{s-1} be the span of the
vectors P(w c) over all words w. If M ≠ C^{s-1}, then G(ω;p,s-1) has a point.
*Proof.* Take u ⊥ M, u ≠ 0, m = max{i : u_i ≠ 0}, κ_i = -u_i/u_m. Then (wc)_m = Σ_{2<=i<m} κ_i (wc)_i for
every word. Delete stage m: a'_ij = a_ij + a_im κ_j (i > m, 2 <= j < m), other a'_ij = a_ij (j >= 2, j ≠ m),
b'_j = b_j + b_m κ_j (j < m), other b'_j = b_j, and a'_i1 = c_i - Σ_{j>=2, j≠m} a'_ij so that c' = c on the
remaining stages (column 1 enters only through c, because every vector wc vanishes at stage 1). By
induction on |w|, w'c' = wc on the remaining stages: for A, (A'v)_i = Σ_{j≠m} a_ij v_j + a_im Σ κ_j v_j =
(Av)_i, using the relation for v = (w0 c); C is diagonal. Hence b'^T w'c' = b^T wc for every word. □

Remarks. (i) dim M is reached by words of length <= s-2 (the chain span{wc : |w| <= k} grows until it
stops). (ii) If M = C^{s-1} ("irreducible"), every leading block 1..r is irreducible (projection).
(iii) Consequently, for an irreducible point and a leading block 1..r with r <= q: **a vector u
supported on stages 1..r with u^T wc = 0 for all |w| <= q-2 has Pu = 0.** (iv) Reducible points of
Sp_n(p,s) give points of Sp_n(p,s-1), which is empty in every case used below (minimal stage counts).
Lemma Red is the spine analogue of Butcher's Lemma 5 / of DJ-reducibility.

## 2. The rank lemma (joint information on one tableau)

Fix k >= 0. For a word w = Z_1⋯Z_l (|w| <= k) put u_w := (b^T Z_1⋯Z_l)^T and w*(ω) := Z_l*⋯Z_1* ω with
A* = J*, C* = multiplication by t. For x ∈ C^{L_k} (L_k = words of length <= k, |L_k| = 2^{k+1}-1) put
u_x = Σ x_w u_w and r_x = Σ x_w w*(ω). Then u_x^T v c = ∫ r_x (v·t) for |v| <= p-2-k (Lemma 1 of the old
notes, applied letter by letter). Let R = span{w*(ω)}, ρ : x -> r_x, and D := {P u_x : x ∈ ker ρ}
(the **defect space**: zero-weight combinations, e.g. δ = A^T b - (1-C)b/(n+1) for ω = (1-t)^n/n!).

**Lemma Rank** [proved; checked independently, `CHECK_RED_RANK.md`]. Let (b,A,c) ∈ G(ω;p,s) be
irreducible and j >= 0 with p-k >= s-j. Let e be the largest dimension of a linear subspace
V ⊂ R such that one block (A_{1..s-j}) carries every r ∈ V, i.e. G(r;p-k,s-j) has a point with that block
for each r ∈ V (the set of such r is linear for a fixed block). Then
**dim D <= j + e - dim R.**
*Proof.* K = {x : (u_x)_i = 0 for i > s-j} has dim >= |L_k| - j. For x ∈ K the block 1..s-j with weights
u_x lies in G(r_x;p-k,s-j) (Lemma 0), so ρ(K) is a space of the kind bounding e: dim ρ(K) <= e. Hence
dim(K ∩ ker ρ) >= |L_k| - j - e. For x ∈ K ∩ ker ρ, u_x is orthogonal to all wc (|w| <= p-k-2) on the
block, so P u_x = 0 by Sec. 1 (iii). So dim D <= dim ker ρ - (|L_k| - j - e) = j + e - dim R. □

Notes. (a) The lemma itself does not need the moment map r -> (∫ r t^i)_{i=1..p-k-1} to be injective on R.
Injectivity is used only in (b), to read e off the moment classification; it holds when
R ⊂ (1-t)^n W_g with g <= p-k-2 (positivity: test with t·ḡ).
(b) e is a property of the **weight-free** moment classification at (p-k, s-j) (FINDINGS 21-22): the
admissible set is a union of cones in moment space; e is the largest dimension of a linear subspace of
R whose moment image lies in one block's admissible space. A finite set of admissible weights
(projectively) gives e <= 1; no admissible weight gives e = 0.
(c) With k = 1, j = 2, e = 0 the lemma gives D(1)_n (D = span{δ}), the conclusion of Corollary 3. But it
needs more: irreducibility and p-1 >= s-2. Corollary 3 needs neither, so Lemma Rank does not reproduce it
in general.
(d) This is the left-only half of Butcher's rank technique (BUTCHER2009_NOTES.md). The bilinear half:
for left combinations u_x (x ∈ K, vanishing above s-j) and right combinations v_y of right words of
length <= k' on c (vanishing at stages 2..j'+1), u_x^T v_y = ∫ r_x h_y when k+k' <= p-2, and the matrix
[u_x^T v_y] has rank <= s-j-j'-1 (overlap of supports) [proved, routine]. Not used yet.

### 2a. Consequences already available [mod p inputs as stated]

- **Block D(1).** If G(r;5,5) has no point for any nonzero r ∈ (1-t)^n W_1 (inputs at (5,5):
  `ga*_5_5`, (1-t)W_1 and (1-t)^2 W_1 charts, [mod p] for n <= 3), then every irreducible point of
  Sp_n(6,7) satisfies **D(1)_n on stages 2..7**, not only c_7 = 1 (Lemma Rank, k = 1, j = 2, e = 0).
- [numerical check] 19 numerical points of Sp_1(7,9) (`~/rk_lowerbound/cs_out/sol_p7_s9_n1_*`):
  all irreducible (module rank 8), all have c_9 = 1 and δ = 0 to 1e-13; the matrix
  [δ, A^Tδ, Cδ, ε] has numerical rank 1 (consistent with Sec. 3, which predicts <= 2).

### 2b. The (5,5) weight lists for every n (symbolic ν) [proved given the weight-free (5,5) classification, mod p]

`weights55_nu.py` (sympy, exact, seconds): moments of (1-t)^ν t^a are a!/((ν+1)⋯(ν+a+1)) up to a
common factor, so the admissible weights (1-t)^ν q at (5,5) follow from the weight-free list of
FINDINGS 21 by linear algebra in q, for symbolic ν:
- **q ∈ W_1: none, for every ν > -1.** The 2×2 and 3×3 determinants of the sparse patterns are
  nonzero rational functions without roots in ν > -1; the point-mass condition has Gröbner basis
  {(x-1)^2, (ν+2)(x-1), (ν+1)(ν+2)}, so it needs ν ∈ {-1, -2}.
- **q ∈ W_2: exactly five, for every ν > -1**: (ii) q = t^2 - 10t/(ν+7) + 20/((ν+6)(ν+7)) (m3 = m4 = 0),
  (iii) q = t^2 - 8t/(ν+6) + 12/((ν+5)(ν+6)) (m2 = m3 = 0), and three point masses at the roots of
  (ν+5)(ν+6)(ν+7)x^3 - 12(ν+5)(ν+6)x^2 + 36(ν+5)x - 24 (for ν = 1: x = 1/2, 1/2 ± √21/14, matching
  FINDINGS 21). The three-zero patterns need q = 0 for all ν > -1, so pattern {1,2,3} does not matter
  here. (The independent check found {1,2,3} nonempty at (5,5): exact witness = leading 5×5 block of
  the (6,6) witness with weights A^T b, moments (0,0,0,1/141120). The weight lists are unchanged.)
Consequences for every integer n >= 0 (replacing the per-n computations `ga*_5_5`, n <= 3):
**every irreducible point of Sp_n(6,7) satisfies D(1)_n on stages 2..7, hence c_7 = 1 or b_7 = 0**
(Butcher's Lemma 12 for all n, in this framework), and e <= 1 for R = (1-t)^n W_2 at (5,5).

### 2c. Over-determined blocks carry no weights: (4,3) and (5,4) [(4,3) proved; (5,4) mod p]

W(A) := {u : u ⊥ (wc/λ_w - C^|w| c) for all non-pure-C words |w| <= q-2} (the ω-free constraints at
order q). For an irreducible block the moment map is injective on W(A), so a block carries a nonzero
weight with nonzero moments iff W(A) ≠ 0. `gen_W_irred.py q r` writes, for each (r-1)×(r-1) minor of the
module matrix [wc, |w| <= r-2], the system "all (r-1)×(r-1) minors of the constraint matrix vanish, and
z·(module minor) = 1"; W(A) = 0 on irreducible tableaux iff all are empty.
- **(4,3): W(A) = 0 for every irreducible 3-stage tableau** [proved, exact sympy: the 2×2 minors force
  a_32 c_2 = 0 and c_2^2 c_3^2 (c_2 - c_3) = 0, and then every module minor c_2c_3(c_2-c_3), a_32c_2^2,
  a_32c_2^3 vanishes]; msolve agrees (3/3 systems empty).
- **(5,4): W(A) = 0 for every irreducible 4-stage tableau** [mod p: 31/31 systems empty, each < 1 s].
- Controls: (4,4) (RK4 exists): 31/31 systems nonempty, as expected; (5,4) without the saturation line:
  nonempty (58-element basis).
Consequence: at (4,3) and (5,4) a block carries exactly the weights r ∈ R with zero moments, so
e = dim ker(moment map on R) (Lemma Rank does not need injectivity). Applications:
- **(A') = F(n,7,9), k = 3, j = 6** (lands at (4,3); R = (1-t)^n W_3, dim 4; moments m1..m3 have rank 3 on
  R for all ν, so e = 1): **dim D_3 <= 6 + 1 - 4 = 3**, where D_3 is spanned by the 11 zero-weight
  combinations of left words of length <= 3 (δ, A^Tδ, Cδ, ε, (A^T)^2δ, A^TCδ, CA^Tδ, C^2δ, A^Tε, Cε, ζ with
  ζ = A^TC^2b minus its (1-C)·cubic(C)·b counterpart). This contains the k = 2 bound (dim D_2 <= 2) and adds
  relations such as C^2δ, A^TCδ, ζ ∈ a 3-dimensional space.
- **Γ_n(α) = G((1-t)^n(α-t);8,10), k = 3, j = 6** (lands at (5,4); R ⊂ (1-t)^n W_4, dim 5 when α ≠ 1;
  e = 1): **dim D_3 <= 6 + 1 - 5 = 2** for the 10 zero-weight combinations of length <= 3 (together with
  dim D_2 <= 1 from Sec. 4). (dim R = 5 for α ≠ 1 checked with sympy for n = 0, 1, 2.)
- **Lemma W** [proved 2026-12-04, replaces the conjecture; the (4,3) and (5,4) computations agree]. For every
  irreducible r-stage tableau (r >= 2) and every q >= r+1, P W_q(A) = 0 (W always contains e_1, which no condition sees; all statements about W below are about P W).
  *Proof.* W_q ⊂ W_{r+1}, so take q = r+1 (words of length <= r-1). Induction on r. r = 2: irreducible means
  c_2 ≠ 0, and the word A gives u_2(0 - c_2^2) = 0. Step: let u ∈ W_{r+1}(A). Left multiplication maps W
  one order down: A^T u and (c_r I - C)u lie in W_r of the leading (r-1)-stage block (both vanish at stage
  r; the identities are λ_{Aw}/λ_w = 1/(|w|+2) = λ_{AC^k}/λ_{C^k} and λ_{Cw} = λ_w). That block is
  irreducible, so by induction A^T u = 0 and (c_r - C)u = 0 on stages 2..r-1 (and trivially at r). Hence
  u_i ≠ 0 only where c_i = γ := c_r, so m_k = σγ^k with σ = Σ u_i; and u^T A v = 0 for every v with v_1 = 0.
  The words A C^{k-2} (length k-1 <= r-1) give 0 = u^T A C^{k-2} c = λ m_k for k = 2..r, so σγ^2 = 0, so
  m_1 = σγ = 0 too. All moments vanish, so u ⊥ wc for every |w| <= r-2, which span C^{r-1}; so Pu = 0. □
  **Consequence for Lemma Rank:** whenever the landing (p-k, s-j) has p-k >= s-j+1, e = dim ker(moment map
  m_1..m_{p-k-1} on R), with no classification needed. Examples: (A) top level Sp_{n+1}(8,11), k = 3, j = 7
  (lands at (5,4), R = (1-t)^{n+1}W_3, kernel 0): dim D_3 <= 3; (B) top level Sp_n(9,12), k = 3, j = 7 (lands
  at (6,5), R = (1-t)^n W_3, kernel 0): dim D_3 <= 3 for the 11 defect vectors; k = 4, j = 8: dim D_4 <= 4 for 26.

## 3. (A') = F(1,7,9): beta and gamma branches made smaller

Setting: irreducible point of Sp_1(7,9) (reducible: Sp_1(7,8) = ∅, Butcher 1965 Lemma 13 [source]),
b_9 ≠ 0 (else Sp_1(7,8)), c_9 ≠ 1. Vectors on stages 2..9:
δ = A^T b - (1-C)b/2 (zero weight), ε = A^T C b - (1-C)(1+2C)b/6 (zero weight: J*(t(1-t)) =
(1-t)^2(1+2t)/6). δ_9 = -(1-c_9)b_9/2 ≠ 0.

1. **Top-level rank** [proved given the (5,5) five-weight list, FINDINGS 21, mod p]: Lemma Rank with
   k = 2, j = 4, R = (1-t)W_2 (dim 3), e <= 1 (five admissible weights, a finite set): dim D <= 2, where
   D = span{δ, A^Tδ, Cδ, ε} (ker ρ has dim 7-3 = 4; these four have distinct leading words).
2. **Two-kill split** (old Lemma 2): β (u = 2δ + (1-c_9)b, u_8 = u_9 = 0, block 1..7 in Sp_1(6,7)
   scaled by 1-c_9), γ (u = A^T b, a_98 = 0, block in Sp_2(6,7)), generic (empty mod p, FINDINGS 21).
3. **Block D(1)** (Sec. 2a, block irreducible by Sec. 1 (ii)):
   - β: A^Tu - (1-C)u/2 = 0 on 2..7, and also at 8, 9 since u_8 = u_9 = 0. In terms of δ (identity
     checked by sympy in the generator): **2A^Tδ + (C - c_9)δ = 0 on stages 2..9.** Also c_7 = 1 (F(1,6,7)).
   - γ: A^T u - (1-C)u/3 = 0 with u = A^T b, i.e. **6A^Tδ + δ + 2Cδ - 3ε = 0 on stages 2..9**; c_7 = 1.
4. **Splitting the rank condition.** A^Tδ, (C-c_9)δ and ε - ((1+2c_9)/3)δ vanish at stage 9 while δ_9 ≠ 0.
   - β: D = span{δ, Cδ, ε}. β1: ε = λδ + μCδ (new unknowns λ, μ); β2: (C - c_9)δ = 0 on 2..8.
   - γ: D = span{δ, A^Tδ, Cδ}, so rank{A^Tδ, (C-c_9)δ} <= 1 on 2..8. γ1: A^Tδ = μ(C - c_9)δ;
     γ2: (C - c_9)δ = 0 on 2..8.
   Each branch adds 16-18 equations of degree <= 4 to the 63 equations of Sp_1(7,9) (44 unknowns).

Systems: `gen_A79_rank.py` -> `A79r_beta1.ms`, `A79r_beta2.ms`, `A79r_gamma1.ms`, `A79r_gamma2.ms`
(prime 1073741827, saturation by (c_9-1)b_9 via msolve -S). Checks: the generator asserts the two block
identities and u_8 = old E_β symbolically; the 63 base equations vanish (4e-16) at a numerical Sp_1(7,9)
point, and the new equations behave as expected there. No msolve positive control yet for these files
(the c_9 = 1 analogues are positive-dimensional and expensive).
Runs: workstation `~/rk_proof/ms/`, see Sec. 6.

### 3b. The case a_98 = 0, and a swap symmetry [proved, except where "mod p" is said]

- **Every point with a_98 = 0 is in the γ situation.** If a_98 = 0, u = A^T b vanishes at stages 8 and 9,
  so the block 1..7 with weights A^Tb is in Sp_{n+1}(6,7) regardless of the two-kill classification. So
  the γ relation (block D(1)_{n+1}) and the γ1/γ2 split hold for every irreducible point with a_98 = 0,
  c_9 ≠ 1, b_9 ≠ 0.
- **β2 ⊂ {a_98 = 0}.** In β2, A^Tδ = 0 on 2..8; at stage 8 this is a_98 δ_9 = 0. Hence β2 ⊂ γ1 ∪ γ2, and
  γ2 is empty (mod p), so **β2 needs no separate run** (the β2 runs of Sec. 6 are redundant).
- In β1, 2a_98 δ_9 = (c_9 - c_8)δ_8; its part with a_98 = 0 is again in γ, so β1 may be saturated by a_98
  (system `A79r_beta1_nz`).
- **Swap.** If a_98 = 0, exchanging stages 8 and 9 gives another explicit tableau with the same spine
  conditions (both stages use only stages 1..7, and nothing uses them except b). So the swapped point
  is also in Sp_n(7,9) with last node c_8. Split γ1:
  - γ1b: b_8 = 0. Then stage 8 is unused (b_8 = 0, a_98 = 0): a point of Sp_n(7,8) = ∅ [source].
  - γ1a: c_8 = 1 (`A79r_gamma1_a`).
  - c_8 ≠ 1, b_8 ≠ 0: the swapped point is irreducible with c'_9 = c_8 ≠ 1, b'_9 ≠ 0, a'_98 = 0, so it is
    in γ1 (γ2 empty): A^Tδ = μ'(C - c_8)δ on 2..9, besides A^Tδ = μ(C - c_9)δ. At stage 8 (where
    δ_8 = -(1-c_8)b_8/(n+1) ≠ 0 because (A^Tb)_8 = 0) this gives μ(c_8 - c_9) = 0, and at stage 9
    μ'(c_9 - c_8) = 0. Cases: γ1c(i) c_8 ≠ c_9, so μ = μ' = 0, **A^Tδ = 0 on 2..9** (`A79r_gamma1_ci`);
    γ1c(ii) c_8 = c_9 (`A79r_gamma1_cii`).
- **Krylov coordinates do not reach the γ branch**: a_98 = 0 makes the Krylov basis K = [c, Ac, ...,
  A^7c] singular (K_88 = a_98 K_77). They can only serve β1 with a_98 ≠ 0 and the other subdiagonal
  entries nonzero.

## 4. Route for (B) and (A) [plan, with the reasons]

**Why the six-stage reduction failed.** Each two-kill keeps one combination of the left vectors and
discards the rest. G(r;6,6) is nonempty for one cubic (FINDINGS 22), so a chain that ends at a single
six-stage block cannot close (B).

**Recommended route: rank lemma + irreducibility + weight-free moment classifications.**
1. The expensive algebra is the classification of admissible moment vectors at small (q, r) (weight-free,
   done once). Weights enter only through ∫ r t^i, so general n costs one extra symbol ν
   (moments of (1-t)^ν q(t) are rational in ν; work in y = 1-t, where J* is integration from 0).
2. At each level, Lemma Rank turns a classification with small e into exact linear relations
   ("defect relations", generalized D(1)) on the parent tableau. These are low-degree and make the
   parent systems much smaller for Gröbner bases (test: Sec. 3).
3. Valuations: if v(x) = max{i : x_i ≠ 0}, A^T lowers v, and (C - c_v) lowers v. Since δ-type vectors
   have v = s when c_s ≠ 1, b_s ≠ 0, a small dim D forces explicit relations (as in Sec. 3.4).

**(B_n) = F(n,9,12).** Two-kill gives the generic branch Γ_n(α) := G((1-t)^n(α-t);8,10), α ≠ 1 (stops
are Sp_n(8,10), Sp_{n+1}(8,10), empty [source]). On an irreducible point of Γ_0(α), Lemma Rank with
k = 2, j = 4 lands at (6,6) with R ⊂ W_3, dim R = 4, e <= 1 (if the (6,6) classification holds: admissible
cubics are the two lines R_234, R_345, and no block carries two), so **dim D <= 1**. ker ρ (computed with
sympy, ω = α - t):
  d1 = (1-α)b + (α-2)A^Tb + (α-1)Cb + 2(A^T)^2b + A^TCb,
  d2 = (1-α)b + (α-2)A^Tb + (α-1)Cb + 3(A^T)^2b + CA^Tb,
  d3 = (4α-3)b - 4(α-1)A^Tb - 2(2α-1)Cb - 6(A^T)^2b + C^2b.
If α ≠ 1, c_10 ≠ 1, b_10 ≠ 0, then (d1)_10 = (1-α)(1-c_10)b_10 ≠ 0 and d1 - d2 vanishes at stage 10, so
**(A^TC - CA^T - A^TA^T) b = 0 and d3 ∈ span{d1}** on stages 2..10 [proved given the (6,6) inputs]. The
case c_10 = 1 makes all three vanish at stage 10 and needs its own split. Next steps: (i) finish the
(6,6) classification (patterns {3,4,5}, {1,2,3,4}, {1,3,4,5}, {2,3,4,5}: out of memory or running) and
redo it with ν symbolic for the weights (1-t)^ν q; (ii) add these relations (and the β/γ-type splits of
Γ's own two-kill) to Γ_n(α); (iii) if Γ is still too large (10 stages, ~55 unknowns), apply Lemma Rank
with k = 3, j = 6 (lands at (5,4); needs the weight-free (5,4) classification, 4 stages, cheap).
The lift of the {2,3,4} witness (ChatGPT suggestion 2) is a special case of (ii) and is not needed
separately; its Krylov facts (c_6 = 0, etc.) are not checked here.

**(A_n) = F(n+1,8,11).** Same template as Sec. 3 one level up: two-kill (generic G((1-t)(α-t);7,9),
β, γ), block D(1) from F(·,7,9) once (A') holds [needs Lemma Rank at (7,9): k = 1, j = 2 lands at (6,7)],
and the top-level rank lemma with k = 3, j = 6 (lands at (5,5), R = (1-t)W_3, e <= 2 if the full (5,5)
classification holds, pattern {1,2,3} still open): dim D <= 4 out of 11. The decisive missing input is
the **weight-free (6,7) moment classification** (7 stages, 27 unknowns; split by zero pattern as at
(6,6)), which serves both the generic branch of (A) and its block lemmas.

**Not recommended now.** Butcher-style bilinear certificates (Sec. 2 (d)) are the same mechanism with
right vectors; they become useful once the left relations are in place. Lifting single witnesses is
subsumed by the rank lemma.

## 5. Open checks on this file

- Lemma Red and Lemma Rank need an independent check (short proofs above).
- All uses of e depend on single-prime classifications (FINDINGS 21, 22).
- General n: the (5,5) inputs for block D(1) are computed for n <= 3 only.

## 6. Runs (workstation `~/rk_proof/ms/`, CPUs 0-6 of the assigned 0-7, 40-47; msolve -S, prime 1073741827)

| system | meaning | result | time, peak memory |
|---|---|---|---|
| A79r_gamma2 | (A'), n=1, γ2 | **empty mod p** | 4 min, 3.6 GB |
| A79r2_gamma2 (`n2/`) | n=2, γ2 | **empty mod p** | 3.5 min, 3.6 GB |
| gfa67n2_ii, gfa67n2_iii, gfa67n2_pm (`n2/`) | n=2 generic branch G((1-t)^2(α-t);6,7), α≠1, split by the ν=2 weights | **all empty mod p** | 5-10 min, 6.4-8.6 GB |
| ctl55n2_ii, _iii, _pm (`n2/`, plain msolve) | positive controls: G((1-t)^2 q;5,5) for the predicted weights | nonempty (229, 318, 322 elements) as predicted by Sec. 2b | < 10 s |
| ctl55n2_neg_t2 | negative control q = t^2 | empty ([1]) as predicted | < 1 s |
| A79r_beta1, A79r_beta2, A79r_gamma1 (n=1); A79r2_beta1, _beta2, _gamma1 (n=2) | | **out of memory at 32 GB** (exit 137, after 17-72 min) | 32.7-33.5 GB |
| A79r_gamma1_mu0, A79r_gamma1_munz | γ1 split by μ = 0 / μ ≠ 0 | **out of memory at 24 GB** | 27-31 min |
| A79r_beta2_{0,2,3,4,5,6,8} (`gen_A79_beta2_split.py`) | β2 split by the last stage m <= 8 with δ_m ≠ 0 | 0, 5, 6, 8: out of memory at 24 GB; 4: timeout 1.5 h at 18 GB; 3, 2: stopped (redundant: β2 ⊂ γ1, Sec. 3b) | |
| A79r_gamma1_a, _ci, _cii (Sec. 3b swap split) | γ1 with c_8 = 1; c_8 ≠ c_9 (A^Tδ = 0); c_8 = c_9 | **all out of memory at 24 GB** (39-64 min) | 24.8-25.1 GB |
| A79r_beta1_nz | β1 saturated by a_98 | out of memory at 24 GB (68 min) | 23.9 GB |
| A79k1_beta1 (Krylov, Sec. 7) | β1 ∩ Ω_K, relaxed | out of memory at 24 GB (115 min) | 25.0 GB |
| Wirr_43_*, Wirr_44_*, Wirr_54_* (`~/rk_proof/wirr/`) | Sec. 2c | 43: 3/3 empty; 44 (control): 31/31 nonempty; 54: 31/31 empty | < 1 s each |
| K66_ctl | Krylov control, relaxed G(R_234;6,6) | nonempty (11 elements) | < 1 s |

**Status of (A') = F(1,7,9) [mod p]:** generic branch empty (FINDINGS 21); γ2 empty; β2 ⊂ γ1 (Sec. 3b); β1 (a_98 ≠ 0) and γ1 (three swap sub-cases) open: every msolve formulation so far (original or Krylov coordinates, with all derived relations) runs out of memory at 24-32 GB.
**Status of F(2,7,9):** generic branch empty; γ2 empty; β1, β2, γ1 open.
**Assessment** [judgment]: the derived relations made γ2 trivial (4 min) but not the other three
branches. Even β2_0 (δ = 0 on stages 2..8 and a_9j = 0, 14 extra linear-in-b equations) runs out of
memory, so the cost seems to come from the 63 equations of Sp_n(7,9) themselves. Next options:
(i) more relations from Lemma Rank with k = 3 (needs the weight-free (4,3) or (5,4) classification);
(ii) Krylov coordinates (T = K^{-1} C K lower triangular, ℓ = b^T K fixed by the moments) on the
irreducible open set c_2 ∏ a_{i+1,i} ≠ 0, which turn the δ-relations into linear conditions;
(iii) a different engine (Singular / magma-style modular with elimination of the linear b first).

## 7. Krylov coordinates (`krylov.py`) [definitions proved; controls passed]

On Ω_K = {c_2 a_32 a_43 ⋯ a_{s,s-1} ≠ 0}, K = [c, Ac, ..., A^{s-2}c] (stages 2..s) is lower triangular and
invertible; A K = K N (N the lower shift), C K = K T with T lower triangular, diag T = (c_2..c_s), and
ℓ = b^T K, ℓ_j = b^T A^{j-1} c, fixed by the moments for j <= p-1. Every word gives b^T w c = ℓ w(N,T) e_1,
so G(ω;p,s) ∩ Ω_K maps into the **relaxed system** ℓ w(N,T) e_1 = ∫ω(w·t) in the unknowns T and ℓ_j (j >= p).
The relaxed system does not require T to come from a tableau, so its emptiness proves emptiness on Ω_K
only; the complement (some a_{i+1,i} = 0) needs separate cases. Vector relations on stages 2..s become
row relations x^T K: δ^ = ℓN - ℓ(I-T)/(n+1), (A^Tδ)^ = δ^N, (Cδ)^ = δ^T, and "x vanishes on the top m stages"
iff the last m entries of x^ vanish.
- Controls: the (6,6) witness (exact) and the (5,5) point-mass witness (RK4 scaled by x = 1/3 plus a
  fifth stage) satisfy their relaxed systems exactly; a perturbed T does not. The (6,6) witness has T
  subdiagonal (2,3,4,5), T[5,1] = 3024 = -120 m_1 c_2/m_5, c_6 = 0 (confirms ChatGPT item 1 for this
  witness). The base relaxed equations of Sp_1(7,9) vanish (1e-16) at numerical Sp_1(7,9) points.
- msolve control: relaxed G(R_234;6,6) is nonempty (11-element basis, < 1 s): subdiagonal forced to
  2,3,4,5, the other off-diagonal entries 0 except T[5,1], T[5,1]·c_6 = 0, c_2 ∝ T[5,1], and c_3, c_4, c_5 free.
  So on Ω_K with c_2 ≠ 0 the {2,3,4} family has c_6 = 0 [mod p], as ChatGPT claimed; the claimed product
  c_2c_3c_4c_5 = -m_5/m_1 is not implied by the relaxed system (it would need realizability) [not checked].
- (A') β1 ∩ Ω_K: `gen_A79_krylov.py` -> `A79k1_beta1.ms` (40 unknowns, degree <= 5 in T). Running.

## 8. Diagonal (r,r) blocks from Lemma W (ChatGPT review items, checked here) [proved unless noted]

Let (b,A) ∈ G(ω;r,r) be irreducible, m_j = Σ b_i c_i^j.
1. **dim P W_r(A) <= 1**, and u -> u_r is injective on it: for u, u' ∈ W_r, u'_r u - u_r u' vanishes at stage r, so
   it lies in W_r of the leading (r-1)-stage block, which is zero by Lemma W.
2. **Cut relation.** A^Tb and (C - c_r)b vanish at stage r and lie in W_{r-1} of the leading (r-1)-block,
   which has dimension <= 1 by 1. If P A^T b ≠ 0 (true whenever some m_j, j >= 2, is nonzero, since
   (A^Tb)^T C^{j-2} c = m_j/j), then **(C - c_r)b = λ A^T b on stages 2..r**. Pairing with C^{j-1}c
   (word A C^{j-1} has image t^{j+1}/(j+1)) gives **m_{j+1} - c_r m_j = λ m_{j+1}/(j+1), j = 1..r-2**.
3. **All moments nonzero** (checked the ChatGPT argument): the tall word gives b_r a_{r,r-1}⋯a_32 c_2 =
   m_{r-1}/(r-1)! ≠ 0. F_j := (j+1)m_j/m_{j+1} = (j+1-λ)/c_r (c_r = 0 would need λ = j+1 for two j). The
   peeled point A^Tb (moments m_{j+1}/(j+1)) is a diagonal (r-1,r-1) point with F~_j = F_{j+1}; for r >= 5
   two values of j give c_{r-1} = c_r and λ~ = λ - 1; stage r-1 of the cut relation gives 0 = λ b_r a_{r,r-1},
   so λ = 0 and **m_{j+1} = c_r m_j (point mass at c_r)**. This proves over Q the all-nonzero part of
   FINDINGS 21 (at (5,5)). For r >= 6, the peeled (r-1,r-1) point also has λ~ = 0, contradicting λ~ = -1:
   **no irreducible (r,r) point with all moments nonzero for r >= 6** (agrees with `pat66_none` empty mod p).
4. **(6,6) cubic branches force c_6 = 0.** Pattern {3,4,5} (m1, m2 ≠ 0, m3 = m4 = m5 = 0): item 2 with
   j = 2 gives c_6 m_2 = 0, so c_6 = 0, and j = 1 gives λ = 2: **C b = 2 A^T b on stages 2..6**. Pattern
   {2,3,4} (m1, m5 ≠ 0, m2 = m3 = m4 = 0): A^T b ≠ 0 (m5 ≠ 0), and j = 1 gives c_6 m_1 = 0, so **c_6 = 0**.
   Both hold for irreducible points; the {3,4,5} witness of `analysis/moments/witness_66_345.py`
   (verified by the manager) has c_6 = 0. Reducible points: Lemma Red gives a point of G(cubic;6,5); by
   Lemma W an irreducible 5-stage block at order 6 carries only weights with zero moments m1..m5, while a
   nonzero cubic has a nonzero moment vector (injectivity), so G(cubic;6,5) has no irreducible point, and
   repeating the reduction ends at G(cubic;6,1) = ∅. Hence **every point of G(r;6,6), r a nonzero cubic,
   has c_6 = 0** [proved, given that the patterns other than {2,3,4}, {3,4,5} are empty (FINDINGS 22, mod p)].
   For (B), c_6 = 0 refers to stage 6 of the original method (the (6,6) block is the leading block).
   The sparse-pattern recurrences of item 2 (and the stage identity at the break) are a route to a
   characteristic-0 proof of the whole (6,6) classification; not done.
5. **Sparse patterns on the diagonal, r >= 6** (ChatGPT sketch, checked here step by step) [proved].
   For an irreducible point of G(ω;r,r), r >= 6: **supp(m) ⊆ {1,2} or supp(m) ⊆ {1,r-1}**.
   Write x = c_r, u = A^Tb (a diagonal (r-1,r-1) point with moments m~_j = m_{j+1}/(j+1)), and the cut
   relation (item 2, valid when Pu ≠ 0, i.e. some m_j ≠ 0 with j >= 2; otherwise supp ⊆ {1}):
   (j+1) x m_j = (j+1-λ) m_{j+1}, j = 1..r-2.
   (a) x = 0: m_k ≠ 0 (2 <= k <= r-1) forces λ = k, so at most one such k. If 3 <= k <= r-2: m~_{k-1} ≠ 0,
       m~_k = 0, and u's own cut relation at j = k-1 (valid: k-1 <= r-3, and m~_{k-1} ≠ 0 with k-1 >= 2)
       gives c_{r-1} m~_{k-1} = 0, so c_{r-1} = 0; stage r-1 of Cb = k u then gives u_{r-1} = 0, and by
       item 1 (last-coordinate injectivity on W_{r-1}) Pu = 0, contradicting m~_{k-1} ≠ 0.
   (b) x ≠ 0: m_{j+1} = 0 forces m_j = 0, so supp(m) is a contiguous suffix. If it has length >= 2, the
       relations at j = r-3, r-2 for b and at j = r-4, r-3 for u (r >= 5) give, with ρ = (r-1)m_{r-2}/m_{r-1}
       and σ = (r-2)m_{r-3}/m_{r-2}: xρ = r-1-λ, xσ = r-2-λ, c_{r-1}ρ = r-2-λ~, c_{r-1}σ = r-3-λ~; hence
       c_{r-1} = x and λ~ = λ - 1; stage r-1 of the cut relation gives λ u_{r-1} = 0 with u_{r-1} ≠ 0 (item 1),
       so λ = 0, all moments are nonzero and geometric, which item 3 excludes for r >= 6.
   **Consequences** [proved over C, no mod-p input]:
   - (6,6) with a nonzero cubic weight: the supports {1}, {2}, {5} need four vanishing moments of a cubic,
     impossible (Hankel matrix of the positive measure t^2 dt is nonsingular). So only the two cubics
     R_345 (m3 = m4 = m5 = 0) and R_234 (m2 = m3 = m4 = 0) remain, both realized by exact witnesses
     (`witness_66_345.py`, `witness_66_234.py`). **The (6,6) cubic list is exhaustive, and every point has
     c_6 = 0** (case (a); case (b) needs support {5}). This replaces the mod-p input of FINDINGS 22 and of
     item 4.
   - General n: for ω = (1-t)^n q with deg q <= 3, q must be the degree-3 orthogonal polynomial for the
     weight t^3(1-t)^n (support {1,2}) or for t^2(1-t)^n (support {1,5}) [necessity; realization shown
     only at n = 0].
   - At (5,5) the same argument does not reach (r >= 6 is used in (a) via k <= r-2 and in (b) via item 3);
     there the geometric branch is allowed, as in FINDINGS 21.

## 9. Hand derivations for (A') β1 and γ1 (2026-12-04 afternoon) [proved unless noted]

Setting as in Sec. 3: irreducible point of Sp_n(7,9), c_9 ≠ 1, b_9 ≠ 0; K = kill space of the 7 left words of
length <= 2 at stages 6..9 (dim K >= 3), ρ(K) ⊂ (1-t)^n W_2, block = stages 1..5.

**9.1 The diagonal cut relation on the (5,5) block splits (A') by the five weights.** dim ρ(K) <= 1 (Sec. 2b).
- (Z) ρ(K) = 0. Then dim(K ∩ ker ρ) >= 3 and dim D_2 <= 1, so D_2 = span{δ}. In β this gives (C - c_9)δ = 0,
  i.e. β2 ⊂ γ1 (Sec. 3b); in γ it gives A^Tδ = 0 and (C - c_9)δ = 0, i.e. γ2, which is empty (mod p).
  **So (Z) is empty** (mod p, through γ2).
- Otherwise ρ(K) is the line of one of the five weights, and some u_x (x ∈ K) is an irreducible diagonal
  (5,5) point with that weight. Sec. 8 item 2 (cut relation at r = 5, x_0 := c_5):
  - point-mass weights (all moments nonzero): Sec. 8 item 3 gives **c_4 = c_5**, λ = 0, and
    (C - c_5)u_x = 0 on stages 2..5 (u_x lives on the stages with c_i = c_5; the point mass sits at c_5).
  - (ii) m3 = m4 = 0, m1 m2 ≠ 0: j = 2 gives c_5 m_2 = 0, so **c_5 = 0**, and j = 1 gives λ = 2.
  - (iii) m2 = m3 = 0, m1 m4 ≠ 0: j = 1 gives c_5 m_1 = 0, so **c_5 = 0**, and j = 3 gives λ = 4.
  So **every point in β1 ∪ γ1 has c_5 = 0 or c_4 = c_5** (stages of the original 9-stage tableau). Each
  sub-case adds one linear equation in the nodes to β1, γ1 (systems not yet generated; memory is taken by
  the 96/64 GB runs).

**9.2 Valuations and D_3 in β1** (dim D_3 <= 3, Sec. 2c, classification-free; v(x) = last nonzero stage).
In β1 with a_98 ≠ 0: 2(A^Tδ)_8 = 2a_98δ_9 = (c_9 - c_8)δ_8 is nonzero, so c_8 ≠ c_9, δ_8 ≠ 0, v(δ) = 9 and
v(A^Tδ) = v((C - c_9)δ) = 8. ((A^T)^2δ)_7 = a_87((A^Tδ)_8) + a_97·0 = a_87(c_9 - c_8)δ_8/2, so if a_87 ≠ 0 then
v((A^T)^2δ) = 7 and **D_3 = span{δ, A^Tδ, (A^T)^2δ}**: every element of D_3 that vanishes at stages 7, 8, 9 is
zero. Examples (each is an exact vector identity on stages 2..9 with one or two new scalars):
  (C - c_9)(C - c_8)δ = κ (A^T)^2δ,   A^TCδ ∈ span{A^Tδ, (A^T)^2δ} (it vanishes at 9),
  ε, ζ, Cε, A^Tε ∈ span{δ, A^Tδ, (A^T)^2δ}.
With ε = λδ + μCδ (β1) and Cδ = c_9δ - 2A^Tδ, the first identity reads C^2δ - (c_8 + c_9)Cδ + c_8c_9δ =
κ(A^T)^2δ, a three-term recurrence that determines δ_j for j <= 7 from δ_8, δ_9 and the nodes. The
cases a_87 = 0 (then v((A^T)^2δ) <= 6) need their own valuations. [Derivation done; systems not yet run.]

**9.3 γ1.** a_98 = 0, A^Tδ = μ(C - c_9)δ, 6A^Tδ + δ + 2Cδ - 3ε = 0 (n = 1). Valuations: v(δ) = 9 and δ_8 =
-(1-c_8)b_8/2 (since (A^Tb)_8 = 0). In the swap sub-cases: γ1c(i) has A^Tδ = 0, so D_3 ⊇ {δ, Cδ, C^2δ, A^TCδ, ζ}
with ε = (δ + 2Cδ)/3, and dim D_3 <= 3 gives, when δ has at least three distinct nodes on its support,
A^TCδ, ζ ∈ span{δ, Cδ, C^2δ}; with at most two distinct nodes, (C - c_9)(C - c_8)δ = 0 (both c_8, c_9 are on
the support). [Derivation only.] Together with 9.1 (c_5 = 0 or c_4 = c_5) these are the next systems to try.
[numerical check of 9.1] On 8 numerical Sp_1(7,9) points (c_9 = 1, δ = 0): dim K = 3 and ρ(K) = 0, i.e. they
lie in case (Z), which is nonempty when c_9 = 1 (there D_2 = span{ε} has dimension 1). Consistent with 9.1;
no numerical point exists in the c_9 ≠ 1 branches to test the c_5 = 0 / c_4 = c_5 dichotomy directly.
Run at 150 GB (only one, per the user): A79r_gamma1_ci (γ1c(i)), `~/rk_proof/ms/g150/`, CPU 0, msolve PID
3317172, started about 13:20 on 2026-12-04, 12 h timeout.

## 10. F(n,7,9) for every integer n >= 0: the right-cut proof (ChatGPT, `cgpt/right-cut-proof.md`), checked here [proved]

Checked step by step on 2026-12-04; symbolic identities re-derived with sympy for symbolic n (below). Setting:
irreducible point of Sp_n(7,9) (reducible or b_9 = 0: Sp_n(7,8) = ∅, Butcher 1965 Lemma 13 [source]), c_9 ≠ 1,
so δ_9 = -(1-c_9)b_9/(n+1) ≠ 0. L(f) := ∫(1-t)^n f (the 1/n! absorbed).
1. **Right cut.** Among the 7 right words of length <= 2 applied to c there is a combination v with
   v_{2:5} = 0 and exact polynomial h ≠ 0, h ∈ span{t,t^2,t^3}. Otherwise the three coefficient functionals of
   h factor through v_{2:5}, giving three vectors u^(i) on stages 2..5 with u^(i)T wc = [t^i](w·t); these lie
   in P W_4(A_{1:5}) (stage-1 entries are irrelevant, since e_1 ∈ W_4 always) and are independent (distinct
   moment vectors). But dim P W_4(A_{1:5}) <= 2: u ∈ W_4 with u_4 = u_5 = 0 lies in W_4 of the leading 3-stage
   block, so Pu = 0 by Lemma W; hence u -> (u_4, u_5) is injective on P W_4. ✓ [corrected per CHECK_RIGHTCUT.md]
2. **Case (Z) without msolve.** If ρ(K) = 0 then D_2 = span{δ}; A^Tδ, Cδ ∈ D_2 and stage 9 give A^Tδ = 0,
   Cδ = c_9δ, and with δ^Tc = 0 every δ^T wc vanishes, contradicting irreducibility. ✓ (This replaces the
   γ2-based argument of 9.1.)
3. **Left cut meets right cut.** Take x ∈ K with r = r_x ≠ 0; u_x lives on stages 1..5, v, Av, Cv on 6..9, so
   ∫ r h = ∫ r t h = ∫ r Jh = 0 (word lengths <= 3). By the five-weight list (Sec. 2b; in characteristic 0 by
   Sec. 8 at r = 5: cut relation, case (a) with the interior k = 3 excluded, case (b) suffix → singleton or
   geometric; singletons impossible for quadratic q by the 3×3 determinants of 2b), h is: t^3 (m3 = m4 = 0),
   t^2 (m2 = m3 = 0), or t(t-x)(t-x/2) (point mass at x, a root of P_n, x ≠ 0 since P_n(0) = -24). ✓ (Each
   case checked: e.g. point mass gives h(x) = 0 and ∫_0^x h = 0, which with h(0) = 0 fixes h.)
4. **Tail.** H_j := L(J^j h) = b^T A^j v (j <= 3). H_2 H_3 ≠ 0: monomials obvious; for the cubic,
   H_j = Q_j(x)/(2(n+j+1)(n+j+2)(n+j+3)(n+j+4)) up to the j-dependent normalization of L(J^j·), and
   Res(P_n,Q_2) = 576(n+2)^2(n+3)(n+5)(n+6)^2, Res(P_n,Q_3) = 576(n+3)^2(n+4)^2(n+6)(n+7) (sympy, symbolic n).
   b^T A^3 v = b_9 a_98 a_87 a_76 v_6 = H_3 ≠ 0, so v, Av, A^2v, A^3v is a triangular basis of stages 6..9
   (in particular **a_98 ≠ 0: the γ branch is excluded directly**). δ^T kills wv for |w| <= 2 (δ^T w'c = 0
   for |w'| <= 4), and δ^T ≠ 0 on the tail (δ_9 ≠ 0), so its kernel there is span{v, Av, A^2v}. Cv is in it,
   so Cv = c_6 v + θAv + ηA^2v; ACv is in it, and δ^T A^3v = δ_9 (A^3v)_9 ≠ 0, so η = 0. CAv is in it and
   vanishes at stage 6, so CAv = c_7 Av + μA^2v. ✓
5. **Ratios.** Pairing with b^T A^j and using L(J^j(t f)) = F_j - (n+j+1)F_{j+1}:
   (1-c_6)H_j = (θ+n+j+1)H_{j+1} (j = 0,1,2), (1-c_7)H_{j+1} = (μ+n+j+1)H_{j+2} (j = 0,1); word lengths <= 5. ✓
   Differences of consecutive ratios give (1-c_6)(H_2/H_3 - H_1/H_2) = 1 = (1-c_7)(H_2/H_3 - H_1/H_2), so
   c_6 = c_7, and stage 7 of the Cv identity gives θ a_76 v_6 = 0, so θ = 0: **Cv = c_6 v**. ✓
6. **Quadrature.** Then ∫(1-t)^{n+j}(t-c_6)h = 0 for j = 0,1,2, i.e. ∫(1-t)^n (t-c_6) h q = 0 for all q ∈ P_2.
   h = t^2, t^3: q = t - conj(c_6) gives ∫(1-t)^n |t-c_6|^2 h > 0. ✓ h = t(t-x)(t-x/2): (t-c_6)(t-x)(t-x/2) is
   the monic degree-3 orthogonal polynomial of t(1-t)^n dt, which is P_n/((n+5)(n+6)(n+7)) (orthogonality to
   1, t, t^2 checked with symbolic n), so x and x/2 are both roots of P_n; but
   Res_x(P_n(x), 8P_n(x/2)) = 13824(n+5)^3(n+6)^2(n+7)(17n^3-56n^2-619n-942), whose cubic has roots
   8.408, -2.557 ± 0.227i: nonzero for every integer n >= 0. ✓
**Conclusion: F(n,7,9) holds for every integer n >= 0**, in characteristic 0 (integer n is needed because the
reductions use Sp_n(7,8) = ∅ from Butcher 1965). Independently checked: `CHECK_RIGHTCUT.md`. Remark (checker):
17n^3-56n^2-619n-942 = g(n-1) for Butcher's 1985 polynomial g (p. 530) and P_{n+1} is his p(x), so the right cut
reproduces Butcher's case-0 argument one level down; his 1985 paper is the template for extending it to (A), (B). Inputs: Lemmas 0, 1, Red, Rank (only to produce K and case (Z)), W; Sec. 8 at
r = 5; Sp_n(7,8) = ∅ [Butcher 1965]. This closes (A') for all n and makes the msolve branch runs unnecessary.
The 150 GB run of A79r_gamma1_ci was stopped (peak 41.5 GB when stopped).
Checked by the analyzer (logic, symbolic identities) and independently (`CHECK_RIGHTCUT.md`).

## 11. (B) = F(n,9,12) for every integer n >= 0 (ChatGPT, `cgpt/right-cut-proof-B.md`) [proved; independently checked, `CHECK_B.md`, FINDINGS 28]

Setting: point of Sp_n(9,12), c_12 ≠ 1, L(f) = ∫(1-t)^n f (1/n! absorbed into b). Inputs: Lemmas 0, 1, Red, Rank, W;
Sec. 8 items 1, 2, 3, 5; Butcher 1985 (Sp_m(8,10) = ∅, integer m). No mod-p input.
1. **Reductions.** Reducible or b_12 = 0: a point of Sp_n(9,11) = ∅ (Lemma 1 + Butcher 1985 at n+1). a_{12,11} = 0:
   b^TA vanishes at 11, 12, so the leading 10 stages with weights b^TA are in Sp_{n+1}(8,10) = ∅. Hence the tableau
   is irreducible, b_12 a_{12,11} ≠ 0, δ_12 = -(1-c_12)b_12/(n+1) ≠ 0.
2. **Left cut after stage 6 has a nonzero weight.** K = combinations of the 15 left words of length <= 3 vanishing on
   stages 7..12 (dim K >= 9), R = (1-t)^n W_3. If ρ(K) = 0, Lemma Rank (k = 3, j = 6, block (6,6)) gives dim D_3 <= 2;
   but the spans V_k = span{P δ^T w : |w| <= k} (V_2 ⊆ D_3) grow strictly until they stabilize, and a stabilized
   span is invariant under right multiplication by A, C and annihilates c (zero weight, length <= 3), so δ^T wc = 0
   for every word, contradicting irreducibility ("orbit lemma", also used by the hand analyzer). So there is
   r = (1-t)^n q ≠ 0, deg q <= 3, carried by the irreducible (6,6) block 1..6.
3. **Support of r.** Sec. 8 item 5: supp(m) ⊆ {1,2} or ⊆ {1,5}. **Fix (CHECK_B.md):** the singletons are excluded by
   positivity: {1} means ∫t^2(1-t)^n q t^i = 0 (i = 0..3), so q = 0; {5} means ∫t(1-t)^n q t^i = 0 (i = 0..3), so q = 0.
   ({2} ⊂ {1,2} gives the same E below.) So supp(m) = {1,2} or {1,5} exactly (m_1 ≠ 0 or the {2} case).
4. **Right cut after stage 6, two monomials.** E = polynomials h of combinations of right words of length <= 3 whose
   vectors vanish on 2..6; codim E <= dim P W_5(A_{1:6}) <= 2 (Lemma W on the 4-stage block), so dim E >= 2. For h ∈ E,
   ∫ r h = ∫ r t h = ∫ r Jh = 0 (budget 3 + 1 + 3 = 7). Support {1,2}: E = span{t^3, t^4}; {1,5}: E = span{t^2, t^3}.
   A combination also killing stage 7 gives v on stages 8..12 with h = t^d(u + zt), d ∈ {2,3}, (u,z) ≠ 0, and
   H_j = L(J^j h) = n! d!/(n+d+j+1)! · (u + (d+1)z/(n+d+j+2)), so **at most one of H_0..H_4 vanishes**.
5. **Five-stage tail.** H_4 = 0: then A^3v lives on stage 12 (b_12 a_{12,11} ≠ 0), and b^T C A^3 v = c_12 H_3 = L(tJ^3h) =
   H_3 - (n+1)H_4 = H_3 ≠ 0 gives c_12 = 1. H_4 ≠ 0: e_i = A^i v (i <= 4) is a triangular basis of stages 8..12, δ^T kills
   wv for |w| <= 3 and δ^T e_4 ≠ 0, so Ce_i = c_{8+i}e_i + θ_i e_{i+1} (i = 0,1,2), and (1-c_{8+i})H_{i+j} =
   (θ_i+n+j+1)H_{i+j+1} (0 <= j <= 3-i). If H_3 = 0: c_8 = 1 and θ_0 = -n-2 = -n-4. If H_3H_4 ≠ 0: c_8 = c_9 = c_10,
   θ_0 = θ_1 = 0 (stages 9, 10), but (i,j) = (0,3), (1,2) give θ_1 = θ_0 + 1. Contradiction. □
**Conclusion: F(n,9,12) holds for every integer n >= 0** (n = 0 is statement (B)). Only (A_n) = F(n+1,8,11) remains for
Sp_n(9,12) = ∅ and the bound s >= p+4 (Sec. 0).

## 12. (A) = F(m,8,11), m = n+1: what is known (proof analyzer 2 + hand analyzer, 2026-12-04 evening)

Setting: irreducible point of Sp_m(8,11), b_11 ≠ 0, c_11 ≠ 1 (else Sp_m(8,10) = ∅ / Lemma Red), budget |w| <= 6,
δ = A^Tb - (I-C)b/(m+1), δ_11 ≠ 0. U_k := span{P w^Tδ : |w| <= k-1}.
1. **dim D_2 = 2 = dim U_2, dim D_3 = 3 = dim U_3** [proved; hand analyzer, checked here]. Lemma Rank with k = 2, j = 5 lands
   on (6,6) with R = (1-t)^m W_2; Sec. 8 item 5 + positivity: no nonzero (1-t)^m·quadratic is admissible, e = 0, dim D_2 <= 2.
   Orbit lemma (a subspace of P-rows invariant under A^T, C and ⊥ c is 0 on an irreducible tableau) gives dim U_k >= k for
   k <= p-2. Hence A^Tδ and (C - c_11)δ are proportional (both vanish at 11) and ε ∈ U_2; D_3 = U_3 (k = 3, j = 7 lands at (5,4)).
2. **Right cut at 7, nondegenerate case** [proved, given H_2H_3 ≠ 0 for some v below]. V7 = combinations of right words of
   length <= 3 whose vectors vanish on 2..7, E7 = their polynomials (⊂ tP_3, dim >= 1). For v ∈ V7 with H_j = b^TA^jv =
   L(J^jh), H_2H_3 ≠ 0: the Sec. 10 tail argument on stages 8..11 (δ^T kills wv, |w| <= 2; δ^TA^3v ≠ 0) gives Cv = c v with
   c := c_8 = c_9 ≠ 1, CAv = cAv + A^2v (θ_1 = θ_0 + 1 = 1, any m), H_j = H_0(1-c)^j m!/(m+j)!, and
   ∫(1-t)^m (t-c) h q = 0 for q ∈ P_2. With h(0) = 0 this fixes h up to scale: h = h_c, where (t-c)h_c ∈ span{π_3,π_4,π_5}
   (Jacobi polynomials of (1-t)^m) vanishes at 0 and c. Hence E7 = span{h_c} and dim P W_5(A_{1:7}) = 3 (maximal), with
   moment image h_c^⊥ (the annihilator argument of Sec. 10 step 1, run backwards). The 4-stage tail equations (all 15 words)
   are consistent for every c ≠ 1 (sympy, m = 1). [Degenerate cases H_2H_3 = 0 not treated.]
3. **Left cut at 7** [proved under 2]: K = left words <= 2 vanishing on 8..11 (dim >= 3). ρ(K) ≠ 0 (else D_2 would contain no
   vector vanishing on the tail except 0, forcing dim D_2 <= 1); every r ∈ ρ(K) satisfies ∫ r h_c = ∫ r t h_c = ∫ r J h_c = 0,
   and the first two coincide given 2, so ρ(K) = span{r_c}, r_c ⊥ h_c, Jh_c (the 3×3 determinant vanishes identically).
   The block 1..7 is an irreducible point of G(r_c;6,7). **Open: for which c is r_c admissible at (6,7)?** (Lemma Rank does
   not apply: 7 > 6.)
4. **Coupling with the right cut at 5 (hand analyzer's Option 1)** [proved under 2]. E := polynomials of right words <= 3
   vanishing on 2..6 has dim exactly 2 (>= 2 by Lemma W; <= dim E7 + 1). For v1 a right cut of length <= 2 vanishing on 2..5
   (polynomial h1), Av1 and (C - c_6)v1 vanish on 2..6, so E ⊇ span{Jh1, (t-c_6)h1} and h_c ∈ E. If h1 = t^3 or t^2 (left
   (5,5) weight in the planes m3 = m4 = 0 or m2 = m3 = 0) and c_6 ≠ 0, then E = span{t^d, t^{d+1}} and h_c = t^d(a+bt) with
   (t-c)(a+bt) ⊥ P_2 for t^d(1-t)^m: impossible by positivity. So these cases need c_6 = 0.
5. **Tail-only systems cannot close (A)** [computed]. (i) The 6-stage tail 6..11 in Krylov coordinates of v1 (`genT6.py`;
   equations validated at a numerical Sp_1(8,11) point, residual 4e-16): for h1 = t^3, t^2 nonempty mod p (m = 1, 0.1 s),
   every solution has c_6 = 0 and Cv1 = (d+1)Av1 (the transpose of the (6,6) pattern Cb = 2A^Tb, c_6 = 0); adding a second
   cut vector z vanishing on 2..6 with h_z ∉ span{Jh1}: still nonempty (h_z = t gives c_6 = c_7 = 0). (ii) Principle: tail
   systems are local, so tails of longer methods satisfy them; e.g. the last five stages of the (9,13) method
   `s13_p9_hpproj_khashin_j1` satisfy the 5-stage D(1) tail system of the Sp_n(9,12) D(1) sub-case (hand analyzer's (A*))
   with c_12-analog 0.614 (residual 1e-14). The information that distinguishes 11 stages must come from the left block
   restricting h (as the (6,6) weight did in Sec. 11).

## 13. (A) = F(m,8,11) for every integer m >= 0 (ChatGPT, `cgpt/right-cut-proof-A.md`), checked here; symbolic m [proved, given the inputs listed]

The ChatGPT proof is written for symbolic m (its "n") through Step 3 and specializes to m = 1 only in the final
eliminations. Checked step by step by proof analyzer 2 (independent of the checker's CHECK_A.md):
- **Step 1** (a cut of length <= 2 vanishing on 2..6 has h = 0). ρ(K1) ≠ 0 at the 5|6 cut (dim U_3 = 3 > 2) ✓. Five-stage
  tail 7..11 with v of cost 2 has exactly the budget of Sec. 11 step 5 (δ^T A^r C A^i v: 4+r+i <= 6; b^T A^j C A^i v: i+j <= 3) ✓.
  H_3 = 0 ≠ H_4: θ = -m-4 and then H_1 = H_2 = H_3 = 0 whether or not c_7 = 1 ✓, and H_1..H_3 = 0 means h/t ⊥ P_2 for
  t(1-t)^{m+1}, so h = 0 ✓. H_4 = 0, a_{11,10} ≠ 0: A^3v lives on stage 11, (1-c_11)H_3 = 0 ✓. a_{11,10} = 0, H_3 ≠ 0: the only
  nonzero 3-edge paths are (7,8,9,10), (7,8,9,11); inserting C gives c_7 = c_8 = c_9 = 1 (each exact value is H_3 - (m+k)H_4
  = H_3) ✓; then b^TA(I-C) lives on 1..6 with weight ∝ (1-t)^{m+2}, a point of Sp_{m+2}(6,6) = ∅ (Lemma 1 + Sec. 2b) ✓. So
  H_3 = H_4 = 0, h/t ∝ the monic quadratic orthogonal for t(1-t)^{m+3} (formula (2) re-derived with sympy) ✓; the (5,5)
  weight at the 5|6 cut excludes it: sparse supports need a zero coefficient of h; the point-mass case needs roots x, x/2,
  i.e. product = (2/9) sum^2, which gives m+3 = -1 ✓.
- **Step 2.** The 7 left words of length <= 2 give a 5-dimensional row space (3 weights + D_2 = U_2 of dim 2) that restricts
  injectively to stages 7..11 (a row vanishing there is a (6,6) block with weight in (1-t)^m P_2, hence weight 0 by Sec. 8
  item 5 + positivity, hence zero by Remark (iii)) ✓. So u with u_7 = 1, u_{8:11} = 0 exists; its weight (1-t)^m q has q ≠ 0
  because c, Ac, Cc are independent on 2..6 (a dependence is a cut vanishing on 2..6 with h = 0 by Step 1, so a multiple of
  Ac - Cc/2, whose stage-2 entry is -c_2^2/2 ≠ 0), so the right span reaches C^6 on 2..7 by length 4 ✓. Overlap {6,7} and
  tJ - Jt = J^2 give (c_7 - c_6)a_76 u_7 v_6 = 0 ✓ (this is E2 - E3 of Sec. 12; v_6 ≠ 0 by Step 1). a_76 = 0: u^TA lives on
  1..5 with weight in (1-t)^{m+1}P_2, so h ∈ {t^3, t^2, t(t-x)(t-x/2)} with x a root of the real-rooted orthogonal cubic;
  Av is a cost-3 cut on 8..11 with polynomial Jh >= 0, so G_2G_3 > 0 and the Sec. 10 tail gives ∫(1-t)^m |t-c_8|^2 Jh = 0,
  impossible ✓. Hence a_76 ≠ 0 and c_6 = c_7 = y.
- **Step 3.** u^T(C - y) (weight (1-t)^m p, p = (t-y)q) lives on 1..5, (C - y)v (polynomial g = (t-y)h) on 8..11 ✓;
  p(y) = 0 and L(qJ^2h) = 0 (u^TA^2v = 0, = E1 of Sec. 12) ✓. The four tail alternatives are exhaustive and correct
  (G_2 = 0 ≠ G_3: the j = 0..2 recurrences give G_1 = 0; G_3 = 0 with a_{11,10} ≠ 0: last-stage argument; a_{11,10} = 0,
  G_2 ≠ 0: paths through 8, 9, c_8 = c_9 = 1, b^TA(I-C) ∈ Sp_{m+2}(6,7) on 1..7, whose c_7 = 1 or b_7 = 0 (Sec. 2b; b_7 = 0
  and reducibility give Sp_{m+2}(6,6) = ∅), so y = 1) ✓. Monomials h = t^d are excluded (positivity; the Sec. 11 beta
  formula; y = 1 gives G_3 ≠ 0) ✓. The (5,5) classification of p (all cases, incl. the lines inside the planes) leaves the
  three families of the table ✓.
- **Step 4, symbolic m** [computed exactly, sympy, `pa2/symA.py`, results `pa2/symA_results.txt`]. The 12 systems (3 families ×
  4 tail cases) in Q[y, x, ν] with ν = m (moments k!/((ν+1)⋯(ν+k+1)); only factors ν + k, k >= 1, cleared), lex Gröbner basis
  with ν last; the elimination ideal ∩ Q[ν] is generated by:
  | family | G_2G_3 ≠ 0 | G_2 = 0 ≠ G_3 | G_3 = 0, a_{11,10} ≠ 0 | G_3 = 0, a_{11,10} = 0 |
  |---|---|---|---|---|
  | geometric | (ν+1)(ν+2)^2(ν+3) f(ν) g(ν) P_10(ν) | (ν+2)(ν+3) f g | (ν+1)(ν+3)(ν+4) g | (ν+3)(ν+4)(ν+5)^2 |
  | only m_4 | (ν+1)(ν+2) f(ν) | ν+2 | (ν+1)(ν+3) | ν+3 |
  | only m_1 | (ν+1)(ν+2)(1019ν^3+1387ν^2-13031ν-25663) | ν+2 | (ν+1)(ν+3) | ν+3 |
  with f(ν) = 17ν^3-56ν^2-619ν-942 (root 8.408; = g(ν-1)), g(ν) = 17ν^3-5ν^2-680ν-1600 (Butcher 1985's g, root 7.408),
  the 1019-cubic (one positive root, 3.7816), and P_10 of degree 10 with all coefficients positive. **None vanishes at a
  nonnegative integer**, so every system is inconsistent for every integer m >= 0 (the projection of the solution set to
  the ν-line lies in the zero set of the elimination polynomial). Cross-check: the specialized bases are {1} for
  m = 0..10 (`pa2/chkA.py`; m = 1 reproduces the note's computation).
**Conclusion: F(m,8,11) holds for every integer m >= 0**, in characteristic 0 (the only reality used is that the roots of
the orthogonal cubic are real). Inputs: Lemmas 0, 1, Red, Rank, W; Sec. 8 (items 1-3, 5, and the r = 5 cut-relation
classification); Sec. 2b (five weights, Sp_k(6,7) endpoint, Sp_k(5,5) = ∅ hence Sp_k(6,6) = ∅); the orbit lemma and
dim D_2 = 2 (Sec. 12.1); Sec. 10 and 11 tails; Butcher 1985 (Sp_k(8,10) = ∅). Integer m is used only through these
inputs and the elimination polynomials. (Sec. 12's Option 1/2 coupling is consistent with this: its E1-E3 are the same
overlap identities.)

**Consequence: Sp_n(9,12) = ∅ for every integer n >= 0, hence s >= p+4 for every p >= 9** [proved, given Secs. 11, 13 and the
inputs]. For a point of Sp_n(9,12): reducible or b_12 = 0 gives Sp_n(9,11) = ∅; Sec. 11 gives c_12 = 1; Lemma 1 puts b^TA on
stages 1..11 in Sp_{n+1}(8,11), so Sec. 13 gives c_11 = 1; then b^T(I - C) vanishes on stages 11, 12 and has weight
(1-t)(1-t)^n/n! = (n+1)(1-t)^{n+1}/(n+1)!, at one letter's cost, so stages 1..10 with weights b^T(I-C)/(n+1) are a point of
Sp_{n+1}(8,10), empty by Butcher 1985 (this is Butcher's Lemma 6 in spine form). Lemma 1 iterated (Sec. 0) then gives
s >= p+4 for all p >= 9. Independent check of the symbolic Step 4 and of this final paragraph recommended.
