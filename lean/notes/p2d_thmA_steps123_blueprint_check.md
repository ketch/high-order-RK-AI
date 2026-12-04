# Independent check of `p2d_thmA_steps123_blueprint.md` (thm:A setup and Steps 1–3)

Checker: independent agent, 2026-12-04. Sources compared: `writeup/proof/proof.tex` (Section 7 and the
Section 2–5 tools it cites), `RKBound/Defs.lean`, `Peel.lean`, `Main.lean`, `p2c_thmB_blueprint.md` (shared
names). I did not read or reuse `lean/scripts/p2d_steps123.py`. My script is
`lean/scripts/check_p2d_steps123.py` (sympy over ℚ(n) plus random rational tableaux; 8.5 s on the laptop),
log `lean/scripts/check_p2d_steps123.log`: **ALL PASS** (72 checks). Resultants are recomputed as
Sylvester determinants (not `sympy.resultant`); weights q_w are checked by the defining duality
⟨w·t^k⟩_n = ⟨q_w t^k⟩_n instead of by computing J^*; the vector identities are checked on random
0-based rational tableaux.

## Verdict: **pass with fixes** (minor; wording of two remarks only, no node statement needs to change)

## 1. Node statements and indices (0-based vs 1-based)

All node statements in §3 and the tool instances in §2 were compared against proof.tex and the Lean
definitions. Every index translation is right:

- `peelB a 11 b 9 = b 10 * a 10 9` (from the definition of `peelB`), as A0h and A1e use; `peel` gives
  `Cat (n+1) 7 10 a (peelB a 11 b)`.
- T5 (v on stages 7..11 = Lean 6..10, `∀ i ≤ 5, v i = 0`; T5(c) gives `nodes a 6,7,8 = 1` = c_7,c_8,c_9);
  T4 (stages 8..11 = Lean 7..10, `∀ i ≤ 6`; T4(b),(e) give `nodes a 7, 8` = c_8, c_9). Both match lem:T4/T5
  with s = 11.
- T-left (k = 3, j = 6): u vanishes on stages 6..11 = Lean 5..10, order p−k = 5. ✓. T-rightcut (k' = 2,
  r = 5): v vanishes on stages 2..5 = Lean 1..4, dim E ≥ 3 − 2 = 1. ✓
- Step 2(b): stages 7..11 = Lean 6..10; u_7 = `u 6`. Step 2(c): stages 2..6 = Lean 1..5, A_{1:7} uses Lean
  1..6. Step 2(d): a_76 = `a 6 5`, v_6 = `v 5`, c_6 = `nodes a 5`, c_7 = `nodes a 6`. ✓ (random-tableau check:
  u^TA²v = 0, u^TCAv = c_6 a_65 v_5, u^TACv = a_65 c_5 v_5, overlap formula, 0-based.)
- A2c1: `(2Ac − Cc) 1 = −(nodes a 1)^2` and `(Ac) 1 = 0`. ✓
- A2e1/A2e5: with `a 6 5 = 0`, `peelB a 11 u` vanishes on 5..10 and `mulA a v` on 0..6. ✓
- A3b: `v'' 5 = (c_6−y)v 5 = 0`, `v'' 6 = (nodes a 6 − y) v 6 = 0`, so `∀ i ≤ 6, v'' i = 0`. ✓
- Order/word budgets: A0k with o = 5 (k ≤ 3 for v, Cv, Av), o = 6 for A2d (k = 4), A2b (order 8−|w|),
  T-irr(c) with r = 6 (|w| ≤ 4, u has order 6), A2c2 (|w| ≤ 4). All satisfy k + 2 ≤ o. ✓
- A0d/A0e/A0h checked against `dot_mulA`, `peelB`, `catMom_sub`; A0h's identity
  (L_{n+1}(t^k) − L_{n+1}(t^{k+1}))/(n+2) = L_{n+2}(t^k) verified. A0m (`peelPoly`) verified for a generic
  quadratic q, k = 0..5.
- q_w for the seven words (with Lean's list order, `[Z1,Z2]` ↔ b^T Z1 Z2, so `lv [A,C] = mulC (peelB b)`):
  all seven verified for k = 1..7. x_δ, x_{Aδ}, x_{Cδ} give δ, A^Tδ, Cδ (10 random tableaux) and have qcomb = 0. ✓
- A2b6 rank count: dim ker ρ = 4 (q_∅, q_C, q_CC = 1, t, t²), dim Uhat(ker ρ) ≥ 2, ker Uhat ⊆ ker ρ, so
  dim ker Uhat ≤ 2 and range Φ = K^5. The argument is right.
- A1c: unnormalized det = −24/((n+2)(n+3)²(n+4)³(n+5)³(n+6)²(n+7)) ✓; Hankel(1,3;n+1) = +24/(same) ✓.
- A1d: unique solution h0 = 6h2/((n+7)(n+8)), h1 = −6h2/(n+8) ✓; cleared 2×2 determinant −2(n+7)(n+8)
  (rows cleared by (n+4)…(n+7) and (n+5)…(n+8); checked by hand, and the uncleared determinant is a
  nonzero product of (n+ℓ)^{-e} in the script). π of eq:quad is orthogonal to 1, t for t(1−t)^{n+3}. ✓
- A3d: G_j closed form for h = t^d (d = 1..3, j = 0..4) ✓; Hankel(d,3;n) = 24, 576, 34560 over products ✓;
  1 − y_3 = (n+4)/(n+d+5) ✓. Hankel(1,4;n) = 3456/(…) ✓; Hankel(3,2;n) = 144/(…), Hankel(4,2;n) = 2880/(…) ✓.

## 2. Step 2(e) order-free replacements

- **P_{n+1} is the right cubic.** J^*((1−t)^n q) ∈ (1−t)^{n+1}P_2, so prop:weights(d) applies with ν = n+1.
  P_{n+1}(t) = (n+6)(n+7)(n+8)t³ − 12(n+6)(n+7)t² + 36(n+6)t − 24 is orthogonal to 1, t, t² for t(1−t)^{n+1}
  (verified). ✓
- J[t(t−x)(t−x/2)] = t²(t−x)²/4 ✓. (n+2)!L_{n+2}(Jρ) = N₂/D₂ and (n+3)!L_{n+3}(Jρ) = N₃/D₃ exactly as stated ✓.
  Γ = I₀I₂ − I₁² = N_Γ/D_Γ with the stated D_Γ; my N_Γ equals the log's (degree 4 in x) ✓.
- **Resultants (Sylvester determinants, recomputed):**
  Res(P_{n+1}, N₂) = 576(n+3)²(n+4)(n+6)(n+7)², Res(P_{n+1}, N₃) = 576(n+4)²(n+5)²(n+7)(n+8),
  Res(P_{n+1}, N_Γ) = 26873856(n+2)²(n+3)⁴(n+6)⁴(n+7)². All equal the blueprint's values, and each is a
  nonzero integer times powers of (n+ℓ), ℓ ≥ 1 (checked by factorization). ✓
- **Bézout identities** U·P_{n+1} + V·N = Res: verified by expansion for all three (U₂, V₂ from the
  blueprint; U₃, V₃, U_Γ, V_Γ from `p2d_steps123.log` §5). ✓ Cross-check: gcd(P_{n+1}, N) = 1 over ℚ for
  n = 0..40, all three.
- **Monomials:** ⟨J t^a⟩_{n+2}, ⟨J t^a⟩_{n+3} (a = 2,3) are nonzero products (= catMom ratios) ✓; the
  Hankel(a+1,2;n) argument (monic X − c8 orthogonal to P_1 for t^{a+1}(1−t)^n) is valid ✓.
- I₁ = c8 I₀, I₂ = c8 I₁ ⇒ Γ = 0 ✓.
- **Point-mass certificate (A1g):** with (h0,h1,h2) = γ(x²/2, −3x/2, 1), A1d gives γB/2 = 0 and −γA/2 = 0,
  A = 3x(n+8) − 12, B = x²(n+7)(n+8) − 12; 9(n+8)B − (3x(n+8)+12)(n+7)A = 36(n+4) holds identically ✓.
  Gröbner basis {x − 1, n + 4} (lex) agrees with proof.tex's n = −4.

## 3. Misprint and remarks 3–6

- **Remark 1 (misprint) confirmed.** eq:evaluation reads ⟨t p F⟩ = F(x); p is the order (8) there, and
  the statement is false as written. ⟨tψF⟩ = F(x) for F ∈ P_3 follows from ⟨t^jψ⟩ = x^{j−1} (checked). The
  appendix ("Geometric moments", [M_{1+i+j}]a = (1,x,x²,x³)) and the next sentence of Step 5 (evaluation by
  −q for t(1−t)^{n+1}, since ψ = (t−1)q) both use ψ.
- **Remark 3 (R4 wording):** correct. The subcase G_3 = 0, a_{11,10} = 0, G_2 = 0 has the conclusion of (R3)
  but not its label hypothesis a_{11,10} ≠ 0; the interface's R3 (no a_{11,10} condition) is the right reading.
- **Remark 4 (untruncated lem:peel): conclusion right, justification wrong — fix wording.** The remark says
  the second peel "must be untruncated because the (I−C) factor has to see stage 10". The truncated 10-stage
  point (A_{1:10}, (A^Tb)_{1:10}) of Sp_{n+1}(7,10) contains stage 10, and its weight there is
  (A^Tb)_10 = b_11 a_{11,10} = 0, so (I−C)(A^Tb)_{1:10} vanishes at stages 7..10 without any condition on
  c_10. Node A0h itself uses exactly this truncated point (`peel` gives `Cat (n+1) 7 10`), and it is correct.
  What matters is that Step 1 uses the general γ = 1 identity in the first display of lem:peel, not the
  "if c_s = 1" consequence in its last sentence (c_10 need not be 1). Suggested text: "The second use is the
  γ = 1 identity of lem:peel for the peeled point (A_{1:10}, (A^Tb)_{1:10}), not the last sentence of lem:peel
  (which needs c_10 = 1); the stage-10 weight vanishes because b_11 a_{11,10} = 0."
- **Remark 5 (strict-increase form of lem:irr(a)):** correct. dim V₁ = 3 with strict increase gives V₄ = K⁶;
  the min(k+1,·) bound gives only V₅, and order 6 allows only |w| ≤ 4. The proof of lem:irr(a) does state
  strict increase, so the T-irr(a) interface must export it.
- **Remark 6 (x ≠ 0 in sparse families):** correct; x = −β/γ (H2) or −α/β (H4) with both coefficients
  nonzero in the non-monomial case. (Step 4 would not need it anyway: y = kx and y is a Gaussian node, y ≠ 0.)

## 4. Interface `SystemA` / `thmA_reduction` against Steps 4–5

Checked against what Steps 4–5 and the appendix actually consume:

- Families: geo ↔ (1,x,x²,x³), h = t(t−x)(2t−x); m4 ↔ (0,0,0,1), h = t(t−x) (d = 1); m1 ↔ (1,0,0,0),
  h = t²(t−x) (d = 2). Each h satisfies the three lem:hforms conditions for its moments (checked). The
  normalizers (1/m1, 1/m4) are nonzero by the T-hforms branches. ✓
- ψ(y) = 0 and the divided difference a3t² + (a2+a3y)t + (a1+a2y+a3y²) = (ψ(t)−ψ(y))/(t−y) ✓; with
  ψ(y) = 0 it is q (up to the normalizer), so the overlap is Step 4's ∫qF dμ_d with F = J²h/t^d =
  t²/(d+2)(t/(d+3) − x/(d+1)) (checked, d = 1,2) and Step 5's Φ ✓.
- Rows: R1 = G2G3 ≠ 0 and ⟨t^i(t−c8)g⟩ = 0, i < 3; row i equals I_{i+1} − c8 I_i with I_i = B_{i+1} − yB_i
  (checked), which gives both Θ = 0 and Γ = 0 of Step 5, and the orthogonal cubic of Step 4. R2 = G3 ≠ 0,
  G1 = G2 = 0; R3 = G2 = G3 = 0; R4 = y = 1 ∧ G3 = 0. Steps 4–5 use exactly these (Step 4 needs only y = 1 in
  R4; Step 5 needs G3 = 0 with y = 1, and ⟨(t−1)h⟩_{n+3} = −⟨h⟩_{n+4} = −(n+4)⟨t²(t−x)²/2⟩_{n+3}, checked).
- Conventions: Lmom n f = ⟨f⟩_n/n!, so ψ_e = ψ/n! gives ⟨t^jψ_e⟩ = x^{j−1} ✓; (n+j)!G_j = (1−y)U_j − U_{j+1}
  with U_i = ⟨(1−t)^ih⟩_n ✓ (checked); geo Jh = t²(t−x)²/2 ✓; J²h used through `polyJ (polyJ _)` ✓.
- Nothing Steps 4–5 use is missing from `SystemA` (ψ ≠ 0 follows from MomNorm; h ≠ 0 is automatic for the
  representatives). The positivity argument in Step 5's R4 ("real embedding of ℚ(x)") is part e's problem,
  not an interface gap.

## 5. Case splits and nonvanishing

- A1g: T5 branches (H4 ≠ 0 | H4 = 0 ∧ a ≠ 0 | a = 0 ∧ H3 ≠ 0 | a = 0 ∧ H3 = 0) are exhaustive. H1–H5 are
  exhaustive given prop:supp (r = 5) and a nonzero moment vector (all 15 zero patterns enumerated); H1–H4
  together with A1d force h = 0 (checked by solving). lem:hforms solution spaces checked in each pattern,
  including H1 with m1 = 0, and H5's two conditions are independent (minor −x/6).
- A2e: T-wts(d) (i)/(ii)/(iii) exhaustive; A3c: G3 ≠ 0 → (G2 ≠ 0: R1 | G2 = 0: R2); G3 = 0 → (a ≠ 0: R3 |
  a = 0 → (G2 = 0: R3 | G2 ≠ 0: R4)). Exhaustive. A3e: H1, H3 monomial; H2/H4 split on a vanishing
  coefficient (monomial) or not; H5. Exhaustive.
- Every nonzero claim in the table of §5 has an order-free reason: hypotheses, CharZero casts of (n+k),
  factorials, explicit determinants that are nonzero rationals times products of (n+ℓ)^{±e}, Bézout
  certificates, or `catMom_ne_zero`. I found no use of an ordering on K.

## 6. Minor points (no action needed beyond wording)

1. A3d says the differences y_j − y_k have "numerator d+1 or 2(d+1)". Both R2 and R3 compare consecutive j,
   and the numerator is always d+1 (e.g. d = 1: 2/((n+4)(n+5))). The "2(d+1)" case does not occur. Harmless.
2. A2e2 bookkeeping: if the case split is driven by T-hforms, the T-wts(d) disjuncts must also be cross-
   eliminated (e.g. T-wts(iii) against T-hforms H1: m3 = m1x² ≠ 0 vs m3 = 0), and the x of T-wts(iii) must be
   identified with the x of H5 (both equal m2/m1). All such pairs are contradictory or consistent as needed;
   the blueprint mentions only "exclude H2 and H4". Worth one line in the Lean plan.
3. Not checked by me: the §6 note on `analysis/char0/char0_checks.py` (extra factor (m+1)³ for Γ); the
   Section 5 tools themselves (black boxes, other parts).

## Files

- `lean/scripts/check_p2d_steps123.py`, `lean/scripts/check_p2d_steps123.log` (this check)
- `lean/notes/p2d_thmA_steps123_blueprint_check.md` (this report)
