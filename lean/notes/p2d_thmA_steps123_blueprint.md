# Phase II, part d: blueprint of thm:A (proof.tex Section 7), setup and Steps 1–3

Target: `StatementA K : ∀ m, F K m 8 11` (`RKBound/Main.lean`), over `[Field K] [CharZero K]`.
This part covers the setup, Step 1 (eq:star), Step 2 (a)–(e) (c_6 = c_7), and Step 3 (reduction to
eq:system). Steps 4–5 (part e) consume the interface theorem `thmA_reduction` of §4; the assembly
`statementA` is in §4.3.

Script: `lean/scripts/p2d_steps123.py` (sympy + exact rationals, 6 s on the laptop), log
`lean/scripts/p2d_steps123.log` ("ALL CHECKS PASSED"). No workstation job was needed.

## 0. Summary

- Steps 1–3 of proof.tex are correct as far as I checked: every displayed formula and every index and
  word-length budget was recomputed (§6), and no counterexample or wrong formula was found. One
  misprint lies in the interface with Step 5. Some statements need clarifying for Lean (§7).
- The only ordering-dependent argument in Steps 1–3 is Step 2(e), the positivity argument in a real
  embedding of ℚ(x). It is replaced by (i) `catMom_ne_zero` and a 2×2 Gram determinant for the two
  monomial cases, and (ii) for the cubic case, three Bézout certificates
  `U·P_{n+1}(x) + V·N(n,x) = Res(n)` with explicit U, V ∈ ℤ[n][x] (verified). Each Res(n) is a
  positive constant times a product of factors (n+ℓ), ℓ ≥ 1 (§5, item 10). No ordering on K is used.
- The interface for Steps 4–5 (`SystemA`, §4) is a disjunction over 3 families × 4 rows of explicit
  equations in the unknowns x, y, c8 ∈ K and the four coefficients of ψ. It is checked against
  part e's conventions (unnormalized ⟨·⟩, U_j, B_i, Φ).
- Size: about 55 Lean declarations in 6 files. The hard ones are A2b6 (rank count for Step 2(b)),
  A2c2 (dimension chain), A1g (eq:star assembly, 6 branches), A3c and A3e. A2e3/A2e4 (certificates) are
  long but mechanical.

## 1. Conventions

0-based Lean indices: proof.tex stage i is Lean index i−1. With s = 11, p = 8:

| proof.tex | Lean |
|---|---|
| c_11, b_11, a_{11,10} | `nodes a 10`, `b 10`, `a 10 9` |
| c_6, c_7, c_8, c_9 | `nodes a 5`, `nodes a 6`, `nodes a 7`, `nodes a 8` |
| a_76, v_6, u_7 | `a 6 5`, `v 5`, `u 6` |
| "vanishes on stages 2..6" | `∀ i, 1 ≤ i → i ≤ 5 → v i = 0` |
| "supported on stages 7..11" | `∀ i, i ≤ 5 → v i = 0` (indices ≥ 11 are never read by `dot 11`) |
| "supported on stages 1..5" | `∀ i, 5 ≤ i → u i = 0` |
| block A_{1:r} | the same `a` with stage count r (`dot r`, `IsG _ _ r a _`, `Irred a r`) |
| A^T u, C u, (C − yI)u | `peelB a 11 u`, `mulC a u`, `fun i => (nodes a i - y) * u i` |

Normalization: proof.tex writes weights as (1−t)^n q. Here a weight is q·ω_n (ω_n = (1−t)^n/n!), so
`Lmom n f = L_n(f) = ⟨f⟩_n / n!`, where ⟨f⟩_n = ∫_0^1 (1−t)^n f (proof.tex Step 5, Appendix A, part e
scripts). Every condition in Steps 1–3 is homogeneous, so this factor does not matter. The
interface (§4) uses `Lmom`. Part e's ψ is ψ_e = ψ / n!.

## 2. Interfaces assumed from other parts (names aligned with `p2c_thmB_blueprint.md` §1)

Existing Lean: `Tab, Vec, Word, Letter, mulA, mulC, nodes, wvec, lam, dot, IsG, catMom, Cat, F,
StatementA` (`Defs`, `Main`); `peelB, peel, dot_mulA, wvec_cons_A, wvec_cons_C, catMom_succ_div,
catMom_sub, cut, dot_cut` (`Peel`); `B85.butcher1985_holds : Butcher1985 K` (`B85/Main.lean`);
`catMom_ne_zero` (`Gen/Basic`); `gram_det_ne_zero` and related (`Gen/Hankel`).

Shared definitions (owners: Sections 2/5 parts):

| name | meaning | proof.tex |
|---|---|---|
| `Irred a r` | right span of A_{1:r} is all of K^{r−1} | def. irreducible |
| `wordsLe k`, `rcomb a y k`, `rpoly y k` | words of length ≤ k; v_y; h_y | right combinations |
| `Lmom N f` | `f.sum fun i c => c * catMom N i` (= L_N f) | L_N |
| `momR n q` | `fun k => Lmom n (q * X^k)` | m_k(q ω_n) |
| `polyJ : K[X] →ₗ[K] K[X]` | `X^k ↦ X^(k+1)/(k+1)` | J (lem:calc) |

New shared predicate (proposed here; if part c or the right-cut owner defines it, use theirs):
`IsRight a k v h : Prop := ∃ y : Word → K, v = rcomb a y k ∧ h = rpoly y k`.

Instances of Section 5 tools used by thm:A (I state the exact form each node calls):

- **T-red** (lem:red, ω = ω_n): `Cat n 8 11 a b → ¬ Irred a 11 → ∃ a' b', Cat n 8 10 a' b'`.
- **T-irr** (lem:irr): (b) `Irred a s → r ≤ s → 1 ≤ r → Irred a r`; (c) `Irred a r → 2 ≤ r → (∀ w ∈ wordsLe (r-2), dot r u (wvec a w) = 0) → ∀ i, 1 ≤ i → i < r → u i = 0`;
  (d) `Irred a s → 2 ≤ s → nodes a 1 ≠ 0`; (a) chain form used in A2c2:
  with `V r k := span {fun i : Fin (r-1) => wvec a w (i+1) | w ∈ wordsLe k}`,
  `V r (k+1) = V r k → V r k = ⊤` when `Irred a r`, and `V r k ≤ V r (k+1)`.
- **T-left** (cor:leftcut, k = 3, j = 6; uses lem:rank, lem:Rk, lem:orbit, eq:deltazero):
  `Cat n 8 11 a b → Irred a 11 → b 10 ≠ 0 → nodes a 10 ≠ 1 → ∃ u q, q ≠ 0 ∧ q.natDegree ≤ 3 ∧ IsG (momR n q) 5 11 a u ∧ ∀ i, 5 ≤ i → u i = 0`.
  (proof.tex's "carried at order p−k = 5"; the block version `IsG (momR n q) 5 5 a u` follows by A0f.)
- **T-rightcut** (lem:rightcut, k' = 2, r = 5): `Irred a 11 → ∃ v h, IsRight a 2 v h ∧ h ≠ 0 ∧ ∀ i, i ≤ 4 → v i = 0`.
  (dim T_2 − dim E ≤ 5 − 2 − 1 = 2 < 3. Index 0 is automatic, see A0i.)
- **T-orbit** (lem:orbit(b) with k_0 = 1, k = 2, d = δ): with δ := `fun i => peelB a 11 b i - (1 - nodes a i) * b i / (n+1)`,
  `Cat n 8 11 a b → Irred a 11 → δ 10 ≠ 0 →` the vectors `Pδ, P(A^Tδ), P(Cδ)` (restricted to indices 1..10) span a
  subspace of dimension ≥ 2.
- **T-wts** (prop:weights): (a) `Irred a 6 → q.natDegree ≤ 2 → IsG (momR n q) 6 6 a u → q = 0`;
  (d) `Irred a 5 → q.natDegree ≤ 2 → q ≠ 0 → IsG (momR ν q) 5 5 a u →`
  `(m 3 = 0 ∧ m 4 = 0 ∧ m 2 ≠ 0) ∨ (m 2 = 0 ∧ m 3 = 0 ∧ m 1 ≠ 0 ∧ m 4 ≠ 0) ∨ (∃ x, x ≠ 0 ∧ m 1 ≠ 0 ∧ (∀ j, 1 ≤ j → j ≤ 4 → m j = m 1 * x^(j-1)) ∧ Pν ν x = 0)`
  with `m := momR ν q`, `Pν ν x := (ν+5)(ν+6)(ν+7)x³ − 12(ν+5)(ν+6)x² + 36(ν+5)x − 24`.
- **T-hforms** (prop:supp with r = 5, plus lem:hforms), in the moment form used here: for `Irred a 5`,
  `IsG m 5 5 a u`, `(m 1, m 2, m 3, m 4) ≠ 0`, and α, β, γ with
  `α m1 + β m2 + γ m3 = 0`, `α m2 + β m3 + γ m4 = 0`, `α m2/2 + β m3/3 + γ m4/4 = 0`:
  (H1) `m3 = m4 = 0 ∧ m2 ≠ 0 ∧ α = 0 ∧ β = 0`; (H2) `m2 = m3 = m4 = 0 ∧ m1 ≠ 0 ∧ α = 0`;
  (H3) `m2 = m3 = 0 ∧ m1 ≠ 0 ∧ m4 ≠ 0 ∧ α = 0 ∧ γ = 0`; (H4) `m1 = m2 = m3 = 0 ∧ m4 ≠ 0 ∧ γ = 0`;
  (H5) `∃ x ≠ 0, m1 ≠ 0 ∧ (∀ j ∈ [1,4], m j = m1 x^(j−1)) ∧ α = γ x²/2 ∧ β = −3γx/2`.
  (The three conditions are ∫ r h, ∫ r t h and ∫ r Jh for h = αt + βt² + γt³. They are checked in §6.2.)
- **T-hankel** (cor:hankel(a),(b); `Gen/Hankel.lean`): (a) for a polynomial f of degree < k with
  `Lmom N (X^a * X^i * f) = 0` for i < k, f = 0. (b) a = 1: if `natDegree q ≤ d` and
  `momR n q j = 0` for 1 ≤ j ≤ d+1, then q = 0.
- **T-T5** (lem:T5, p = 8, s = 11, k' = 2): for `Cat n 8 11 a b`, `b 10 ≠ 0`, `nodes a 10 ≠ 1`,
  `IsRight a 2 v h`, `∀ i ≤ 5, v i = 0`, with `H j := Lmom (n+j) h`:
  (a) `H 4 ≠ 0 → H 1 = 0 ∧ H 2 = 0 ∧ H 3 = 0`; (b) `H 4 = 0 → a 10 9 ≠ 0 → H 3 = 0`;
  (c) `H 4 = 0 → a 10 9 = 0 → H 3 ≠ 0 → nodes a 6 = 1 ∧ nodes a 7 = 1 ∧ nodes a 8 = 1`.
  Step 1 uses part (c); thm:B does not.
- **T-T4** (lem:T4, p = 8, s = 11, k' = 3): same setting with `IsRight a 3 v h`, `∀ i ≤ 6, v i = 0`:
  (b) `H 2 ≠ 0 → H 3 ≠ 0 → nodes a 7 = nodes a 8 ∧ ∀ i < 3, Lmom n (X^i * (X - C (nodes a 7)) * h) = 0`;
  (c) `H 3 ≠ 0 → H 2 = 0 → H 1 = 0`; (d) `H 3 = 0 → a 10 9 ≠ 0 → H 2 = 0`;
  (e) `H 3 = 0 → a 10 9 = 0 → H 2 ≠ 0 → nodes a 7 = 1 ∧ nodes a 8 = 1`.
- **T-66** (lem:66): (a) `∀ N, ¬ Cat N 6 6 a b`; (b) `∀ N, F K N 6 7`.

## 3. Lean nodes (namespace `RK.ThmA`; `[Field K] [CharZero K]`)

Standing hypotheses of the Step files: `(h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1)`, and the
results of the earlier nodes. "Dep." lists node names and proof.tex labels.

### File `ThmA/Ops.lean`: generic operations (shared with part c if they also need them)

- **A0d `IsG.peelLeft`** (lem:peel, general weight). `IsG m p s a u → 1 ≤ s →`
  `IsG (fun k => m (k+1) / ((k:K)+1)) (p-1) s a (peelB a s u)`.
  Proof: `dot_mulA`, then `peelB a s u (s-1) = 0` (empty filter) to pass from `dot (s-1)` to `dot s`;
  `lam (A::w) = lam w / (|w|+2)`. Dep.: `Peel`.
- **A0e `IsG.shiftC`**. `IsG m p s a u → IsG (fun k => m (k+1) - y * m k) (p-1) s a (fun i => (nodes a i - y) * u i)`.
  Proof: `dot s ((C−y)u) v = dot s u (mulC a v) − y·dot s u v`, word `C :: w`, `lam (C::w) = lam w`.
- **A0f `IsG.trunc`** (lem:trunc). `IsG m p s a u → r ≤ s → (∀ i, r ≤ i → i < s → u i = 0) → IsG m p r a u`.
- **A0g `IsG.add`, `IsG.smul`** (linearity in (m, u)); `IsG.mono` (p' ≤ p).
- **A0i `wvec_zero`**. `wvec a w 0 = 0` (right vectors vanish at stage 1); `rcomb a y k 0 = 0`.
- **A0j `IsRight` closure**. `IsRight a k v h →` (i) `IsRight a (k+1) (mulA a v) (polyJ h)`;
  (ii) `IsRight a (k+1) (mulC a v) (X * h)`; (iii) `IsRight a (k+1) (fun i => (nodes a i - y) * v i) ((X - C y) * h)`;
  (iv) `k ≤ k' → IsRight a k' v h`; (v) sums and scalar multiples.
  Proof: coefficient transport `y' (A::w) := y w`; `lam (A::w) X^(|w|+2) = polyJ (lam w X^(|w|+1))`.
- **A0k `pair_right`** (eq:leftid). `IsG (momR n q) o s a u → IsRight a k v h → k + 2 ≤ o → dot s u v = Lmom n (q * h)`.
  Proof: linearity over `wordsLe k`; per word `lam w * Lmom n (q X^(|w|+1)) = Lmom n (q * (C (lam w) X^(|w|+1)))`.
- **A0l `momR_shift`**. `momR n q (k+1) - y * momR n q k = momR n ((X - C y) * q) k`; `momR n q (k+1) = momR n (X*q) k`.
- **A0m `momR_peel`** (lem:Rk, J^* part). With `peelPoly n q := (∑ j ∈ range (q.natDegree+1), C ((q.comp (1-X)).coeff j * (n+1)/(n+j+1)) * X^j).comp (1 - X)`:
  `momR n q (k+1) / ((k:K)+1) = momR (n+1) (peelPoly n q) k`, `natDegree (peelPoly n q) ≤ natDegree q`,
  `q ≠ 0 → peelPoly n q ≠ 0`. (J^*(ω_n (1−t)^j) = ω_{n+1}(1−t)^j (n+1)/(n+j+1); checked §6.5(i).)
  Proof: on the basis (1−X)^j, from `catMom_succ_div` and `catMom_sub`.
- **A0n `Lmom_J`** (lem:calc(iv)). `Lmom n (polyJ^[j] f) = Lmom (n+j) f`. (Owner: lem:calc part; listed for completeness.)

### File `ThmA/Setup.lean`

- **A0a `cat_8_10_of_b_zero`**. `Cat n 8 11 a b → b 10 = 0 → Cat n 8 10 a b`. (`dot 11 = dot 10 + b 10 * _`.)
- **A0b `irred_11`**. `Cat n 8 11 a b → Irred a 11`. By contradiction: T-red, then `butcher1985_holds`.
- **A0c `b10_ne_zero`**. `Cat n 8 11 a b → b 10 ≠ 0`. By A0a and `butcher1985_holds`.
- **A0c' `delta10_ne_zero`**. With δ as in T-orbit: `δ 10 = -(1 - nodes a 10) * b 10 / (n+1) ≠ 0`
  (`peelB a 11 b 10 = 0`).
- **A0h `two_peel`** (Step 1 third bullet and (R4)). For `6 ≤ r ≤ 9`:
  `Cat n 8 11 a b → b 10 * a 10 9 = 0 → (∀ i, r ≤ i → i ≤ 8 → nodes a i = 1) → Cat (n+2) 6 r a w`, with
  `w i := ((n:K)+2)⁻¹ * ((1 - nodes a i) * peelB a 11 b i)`.
  Proof: `peel` gives `Cat (n+1) 7 10 a b'` (b' = `peelB a 11 b`), and `b' 9 = b 10 * a 10 9 = 0`. For |w| ≤ 4,
  `dot 10 (w-vector) (wvec a w') = (n+2)⁻¹ (dot 10 b' (wvec a w') − dot 10 b' (mulC a (wvec a w')))` (as in
  `dot_oneSubCB`), `catMom_sub` at n+1. The w-vector vanishes at indices r..9, so `dot 10 = dot r` (A0f).
  Instances: r = 6 (Step 1, c_7 = c_8 = c_9 = 1) and r = 7 (R4, c_8 = c_9 = 1). Dep.: `peel`, `catMom_sub`.

### File `ThmA/Star.lean`: Step 1, eq:star

- **A1a `step1_left`**. ∃ u1 q1, `q1 ≠ 0`, `q1.natDegree ≤ 3`, `IsG (momR n q1) 5 11 a u1`, `∀ i ≥ 5, u1 i = 0`,
  hence `IsG (momR n q1) 5 5 a u1` (A0f) and `Irred a 5`. Dep.: T-left, A0b, A0c, T-irr(b).
- **A1b `mom_ne_zero`** (cor:hankel(b), a = 1, d = 3). `q ≠ 0 → q.natDegree ≤ 3 → ¬ ∀ j ∈ [1,4], momR n q j = 0`.
- **A1c `star_H123`** (Step 1, first bullet). For `h = X * (C h0 + C h1 * X + C h2 * X^2)`:
  `Lmom (n+1) h = 0 → Lmom (n+2) h = 0 → Lmom (n+3) h = 0 → h0 = 0 ∧ h1 = 0 ∧ h2 = 0`.
  Proof: a linear 3×3 system with determinant (unnormalized, ⟨·⟩) `−24/((n+2)(n+3)²(n+4)³(n+5)³(n+6)²(n+7))`.
  Equivalent to proof.tex's Hankel(1,3;n+1) = 24/(…) (§6.1). Alternatively use T-hankel(a) with weight
  t(1−t)^{n+1}, k = 3, after `Lmom (n+j) = Lmom (n+1) ((1−X)^{j−1} ·)·const` (`catMom_sub`).
- **A1d `star_pi`** (Step 1, eq:quad). For the same h: `Lmom (n+3) h = 0 → Lmom (n+4) h = 0 →`
  `h0 * ((n+7)*(n+8)) = 6 * h2 ∧ h1 * (n+8) = -6 * h2`. (2×2 system, determinant of the cleared numerators
  `−2(n+7)(n+8)`; §6.1. This says ht = h2·π with π = t² − 6t/(n+8) + 6/((n+7)(n+8)).)
- **A1e `star_c789`** (Step 1, third bullet). `a 10 9 = 0 → nodes a 6 = 1 → nodes a 7 = 1 → nodes a 8 = 1 → False`.
  Proof: A0h with r = 6 gives `Cat (n+2) 6 6 a w`; T-66(a).
- **A1f `star_forms`** (Step 1, last paragraph). If `IsRight a 2 v h`, `∀ i ≤ 5, v i = 0`, and
  `h = α X + β X² + γ X³`, then T-hforms applies with `m := momR n q1` to (α, β, γ).
  Proof: `IsRight` of `v`, `mulC a v`, `mulA a v` with length ≤ 3 (A0j). `dot 11 u1 (·) = 0` by disjoint supports
  (u1 on indices 0..4, the three vectors vanish on 0..5). A0k with o = 5 gives
  `Lmom n (q1 * h) = Lmom n (q1 * X * h) = Lmom n (q1 * polyJ h) = 0`; expand in m1..m4. Dep.: A1a, A1b, A0j, A0k, T-hforms.
- **A1g `star`** (eq:star). `IsRight a 2 v h → (∀ i, 1 ≤ i → i ≤ 5 → v i = 0) → h = 0`.
  Proof: write h = X·(h0 + h1X + h2X²) (h ∈ T_2: `rpoly` has no constant term and degree ≤ 3). Then v vanishes
  on 0..5 (A0i). Suppose h ≠ 0. Case split with T-T5 (H j = `Lmom (n+j) h`):
  1. H 4 ≠ 0: T5(a) and A1c give h = 0. Contradiction.
  2. H 4 = 0, a 10 9 ≠ 0: T5(b) gives H 3 = 0.
  3. H 4 = 0, a 10 9 = 0, H 3 ≠ 0: T5(c) and A1e. Contradiction.
  4. H 4 = 0, a 10 9 = 0, H 3 = 0: as in 2.
  So H 3 = H 4 = 0, and A1d gives `h0 (n+7)(n+8) = 6 h2`, `h1 (n+8) = −6 h2`. Apply A1f (cases H1..H5):
  H1 (α = β = 0, i.e. h0 = h1 = 0), H2 (h0 = 0), H3 (h0 = h2 = 0) and H4 (h2 = 0) each give h2 = 0, then h0 = h1 = 0,
  so h = 0, a contradiction (uses n+7, n+8 ≠ 0). H5: (h0, h1, h2) = γ(x²/2, −3x/2, 1) with γ = h2 ≠ 0. Put
  A := 3x(n+8) − 12 = 0 and B := x²(n+7)(n+8) − 12 = 0 (from A1d after dividing by γ). The identity
  `9(n+8)·B − (3x(n+8)+12)(n+7)·A = 36(n+4)` (§6.1) gives n + 4 = 0. Contradiction (`CharZero`).
  Dep.: A0i, A1c–A1f, T-T5, A0c, hc.

### File `ThmA/LeftS2.lean`: Step 2(b)

Words of length ≤ 2: `w2 : Fin 7 → Word := ![[], [A], [C], [A,A], [A,C], [C,A], [C,C]]`. Left vectors
(`w^T b`; Z₁ acts first): `lv [] = b`, `lv [A] = peelB a 11 b`, `lv [C] = mulC a b`,
`lv [A,A] = peelB a 11 (peelB a 11 b)`, `lv [A,C] = mulC a (peelB a 11 b)`, `lv [C,A] = peelB a 11 (mulC a b)`,
`lv [C,C] = mulC a (mulC a b)`. Weights q_w (w^*ω_n = ω_n q_w; checked §6.3):
q_∅ = 1, q_A = (1−t)/(n+1), q_C = t, q_AA = (1−t)²/((n+1)(n+2)), q_AC = t(1−t)/(n+1),
q_CA = (1−t)((n+1)t+1)/((n+1)(n+2)), q_CC = t².

- **A2b1 `lv_isG`**. `IsG (momR n (qw n w)) (8 - |w|) 11 a (lv w)` for each of the 7 words.
  Proof: A0d/A0e (with y = 0) from `Cat`, then a moment identity (catMom arithmetic).
- **A2b2 `ucomb`**. `ucomb x := ∑ i, x i • lv (w2 i)`, `qcomb x := ∑ i, x i • qw n (w2 i)`;
  `IsG (momR n (qcomb x)) 6 11 a (ucomb x)` and `natDegree (qcomb x) ≤ 2`. (A0g, A0f.)
- **A2b3 `S2_inj`** (first bullet). `(∀ i ∈ [6,10], ucomb x i = 0) → ∀ i ∈ [1,10], ucomb x i = 0`.
  Proof: A0f to 6 stages, `Irred a 6`, T-wts(a) gives `qcomb x = 0`; then `dot 6 u (wvec a w) = 0` for |w| ≤ 4,
  and T-irr(c) with r = 6 gives u = 0 on 1..5.
- **A2b4 `S2_weight`** (second bullet). `(∀ i ∈ [1,10], ucomb x i = 0) → qcomb x = 0`.
  Proof: for k = 1..3, `momR n (qcomb x) k = 0` from the words C^{k−1} (`dot 11 u (wvec) = 0`, since
  `wvec _ _ 0 = 0`), then T-hankel(b) with d = 2.
- **A2b5 `D2_two`**. With `xδ = (−1/(n+1), 1, 1/(n+1), 0,0,0,0)`, `xAδ = (0, −1/(n+1), 0, 1, 0, 1/(n+1), 0)`,
  `xCδ = (0,0,−1/(n+1),0,1,0,1/(n+1))`: `ucomb xδ = δ`, `ucomb xAδ = peelB a 11 δ`, `ucomb xCδ = mulC a δ`, and
  `qcomb = 0` on all three (§6.3). With T-orbit, `Uhat '' ker qcomb` has dimension ≥ 2, where Uhat is
  `x ↦ (i ↦ ucomb x (i+1)) : (Fin 7 → K) →ₗ (Fin 10 → K)`.
- **A2b6 `exists_u7`** (the bijection S_2 → K^5). `∃ x, ucomb x 6 = 1 ∧ ∀ i ∈ [7,10], ucomb x i = 0`.
  Proof (rank–nullity, `LinearMap.finrank_range_add_finrank_ker`): ρ = `qcomb` maps onto P_2
  (q_∅, q_C, q_CC = 1, t, t²), so `finrank ker ρ = 4`. Next, `ker Uhat ≤ ker ρ` (A2b4), so
  `finrank ker Uhat ≤ 4 − 2 = 2` (A2b5). Let `Φ x := (ucomb x (6+i))_{i<5}`. Then `ker Φ = ker Uhat` (A2b3),
  hence `finrank range Φ ≥ 5`, so Φ is onto, and we pick a preimage of `Pi.single 0 1`.
  Output of Step 2(b): `u := ucomb x`, `q := qcomb x` with `IsG (momR n q) 6 11 a u`, `u 6 = 1`,
  `u 7 = … = u 10 = 0`, `natDegree q ≤ 2`.

### File `ThmA/Middle.lean`: Step 2 (a), (c), (d), (e)

- **A2a `step2a`**. `∃ v h, IsRight a 2 v h ∧ h ≠ 0 ∧ (∀ i ≤ 4, v i = 0) ∧ v 5 ≠ 0`.
  T-rightcut; `v 5 ≠ 0` by A1g (if v 5 = 0 then v vanishes on 1..5, so h = 0).
- **A2c1 `indep_c`**. `(∀ i ∈ [1,5], α nodes a i + β mulA a (nodes a) i + γ mulC a (nodes a) i = 0) → α = 0 ∧ β = 0 ∧ γ = 0`.
  Proof: the vector is `rcomb` with polynomial `α X + (β/2 + γ) X²` (`IsRight a 1`), so A1g gives α = 0 and
  β = −2γ. At index 1, `(2Ac − Cc) 1 = −(nodes a 1)²` (since `mulA a (nodes a) 1 = a 1 0 * nodes a 0 = 0`), and
  T-irr(d) gives nodes a 1 ≠ 0. So γ = 0.
- **A2c2 `span7`**. `(∀ w ∈ wordsLe 4, ∑ i ∈ Icc 1 6, z i * wvec a w i = 0) → ∀ i ∈ [1,6], z i = 0`.
  Proof: `V 7 1` contains the restrictions of c, Ac, Cc, independent by A2c1, so `finrank (V 7 1) ≥ 3`. By
  T-irr(a) (chain, `Irred a 7`), `finrank (V 7 k) ≥ min (2 + k) 6`, so `V 7 4 = ⊤`; z is orthogonal to ⊤.
- **A2c `q_ne_zero`** (Step 2(c)). `q ≠ 0`. If q = 0, A2b2 gives `dot 11 u (wvec a w) = 0` for |w| ≤ 4. Since u
  vanishes on 7..10 and `wvec _ _ 0 = 0`, A2c2 gives `u 6 = 0`, contradicting `u 6 = 1`.
- **A2d `overlap`** (Step 2(d), eq:overlap). `(nodes a 6 - nodes a 5) * a 6 5 * v 5 = 0` and
  `Lmom n (q * polyJ (polyJ h)) = 0`.
  Proof: let `z := mulC a (mulA a v) − mulA a (mulC a v) − mulA a (mulA a v)`. Then `IsRight a 4 z (X·Jh − J(Xh) − J²h)`
  (A0j), and lem:calc(ii) says this polynomial is 0. So `dot 11 u z = 0` by A0k (o = 6, 4 + 2 ≤ 6). Directly:
  `mulA a (mulA a v)` vanishes on 0..6 and u on 7..10, so `dot 11 u (A²v) = 0`, whence (A0k)
  `Lmom n (q * J²h) = 0`. Also `dot 11 u (CAv) = nodes a 6 * a 6 5 * v 5` and `dot 11 u (ACv) = a 6 5 * nodes a 5 * v 5`.
  Checked on random rational tableaux, §6.4.
- **A2e1 `peel_u`**. `a 6 5 = 0 →` with `q' := peelPoly n q`, `u' := peelB a 11 u`:
  `IsG (momR (n+1) q') 5 11 a u'`, `∀ i ≥ 5, u' i = 0` (`u' 5 = a 6 5 * u 6 = 0`; above 6, u = 0),
  `q' ≠ 0`, `natDegree q' ≤ 2`, and `Lmom (n+1) (q' * h) = Lmom (n+1) (q' * X * h) = Lmom (n+1) (q' * polyJ h) = 0`.
  Dep.: A0d, A0m, A0f, A0j, A0k, A2c.
- **A2e2 `three_h`**. `a 6 5 = 0 → ∃ γ ≠ 0, h = C γ * X^3 ∨ h = C γ * X^2 ∨ ∃ x, Pν (n+1) x = 0 ∧ h = C γ * (X * (X - C x) * (X - C (x/2)))`.
  Proof: T-wts(d) with ν = n+1 on A2e1 (block of 5, `Irred a 5`). In each case T-hforms (cases H1, H3, H5; the
  T-wts(d) case lists exclude H2 and H4). Note h ≠ 0 (A2a).
- **A2e3 `Hp_ne_zero`** (positivity replaced). For ρ ∈ {X³, X², X(X−x)(X−x/2) with Pν (n+1) x = 0}:
  `Lmom (n+2) (polyJ ρ) ≠ 0` and `Lmom (n+3) (polyJ ρ) ≠ 0`.
  Monomials: `= catMom (n+j) (a+1) / (a+1)`, nonzero by `catMom_ne_zero`.
  Cubic: `(n+2)!·Lmom (n+2) (polyJ ρ) = N₂/D₂` with D₂ = 2(n+3)(n+4)(n+5)(n+6)(n+7) and
  N₂ = n²x² + 13nx² − 6nx + 42x² − 42x + 12. Bézout: U₂·P_{n+1}(x) + V₂·N₂ = 576(n+3)²(n+4)(n+6)(n+7)² with
  U₂ = 12(n+3)(n+6)(n+7)³(n²x + 14nx − 2n + 48x − 24),
  V₂ = −12(n+3)(n+6)²(n+7)²(n³x² + 23n²x² − 8n²x + 176nx² − 120nx + 448x² − 448x + 48).
  Similarly `(n+3)!·Lmom (n+3) (polyJ ρ) = N₃/D₃` with D₃ = 2(n+4)(n+5)(n+6)(n+7)(n+8),
  N₃ = n²x² + 15nx² − 6nx + 56x² − 48x + 12, Res = 576(n+4)²(n+5)²(n+7)(n+8), cofactors in the log (§5 of the log).
  Lean: `linear_combination U * hP + V * hN`, then the right side is a nonzero natural number cast.
- **A2e4 `Gamma_ne_zero`**. For the cubic ρ: `I j := Lmom n (X^j * polyJ ρ)`; `I 0 * I 2 - I 1 ^ 2 ≠ 0`.
  Unnormalized Γ = N_Γ/D_Γ with D_Γ = 4(n+1)(n+2)²(n+3)²(n+4)²(n+5)²(n+6)²(n+7) and N_Γ (degree 4 in x) and
  Res_x(P_{n+1}, N_Γ) = 26873856(n+2)²(n+3)⁴(n+6)⁴(n+7)², with U (degree 3 in x) and V (degree 2) given in the log.
  For the monomials it is not needed (see A2e).
- **A2e5 `tail_Av`**. `a 6 5 = 0 → IsRight a 3 (mulA a v) (polyJ h) ∧ ∀ i ≤ 6, mulA a v i = 0`
  (`mulA a v 6 = a 6 5 * v 5`).
- **A2e `a65_ne_zero`** (Step 2(e)). `a 6 5 ≠ 0`.
  Proof: suppose a 6 5 = 0. By A2e2, h = γρ. T-T4 for v' = Av with H'_j = `Lmom (n+j) (polyJ h)` = γ·(A2e3 quantity) ≠ 0
  for j = 2, 3. T4(b) gives `Lmom n (X^i (X − c8) polyJ h) = 0` for i = 0, 1, with c8 = `nodes a 7`, i.e. I1 = c8 I0 and
  I2 = c8 I1, hence I0 I2 − I1² = 0. Cubic: contradicts A2e4. Monomial t^a: `(X − C c8)` is a monic degree-1
  polynomial orthogonal to P_1 for t^{a+1}(1−t)^n, contradicting T-hankel(a) with k = 2 (Hankel(3,2;n) and
  Hankel(4,2;n) ≠ 0, §6.5). Dep.: A2e1–A2e5, T-T4(b), A0c.
- **A2f `c5_eq_c6`** (Step 2 conclusion). `nodes a 5 = nodes a 6`. From A2d, A2e and `v 5 ≠ 0`.

### File `ThmA/Step3.lean`: Step 3 and the interface

Let y := `nodes a 5` (= `nodes a 6`), ψ := `(X - C y) * q`, g := `(X - C y) * h`, `G j := Lmom (n+j) g`.

- **A3a `step3_left`**. With `u' := fun i => (nodes a i - y) * u i`: `IsG (momR n ψ) 5 11 a u'` (A0e, A0l),
  `∀ i ≥ 5, u' i = 0` (indices 5, 6 by A2f; 7..10 since u = 0), `ψ ≠ 0` (A2c), `ψ.eval y = 0`, `natDegree ψ ≤ 3`,
  and `Lmom n (ψ * h) = Lmom n (ψ * X * h) = Lmom n (ψ * polyJ h) = 0` (A0j, A0k; v, Cv, Av vanish on 0..4).
- **A3b `step3_right`**. `IsRight a 3 v'' g ∧ ∀ i ≤ 6, v'' i = 0` with `v'' := fun i => (nodes a i - y) * v i` (A0j(iii), A2f).
- **A3c `step3_rows`**. `RowCond n g y c8 R1 ∨ RowCond … R2 ∨ RowCond … R3 ∨ RowCond … R4` with c8 := `nodes a 7`
  (definitions in §4). Proof: T-T4 on v'' (case split on G 3, G 2, a 10 9 exactly as (R1)–(R4)). In the subcase
  `G 3 = 0, a 10 9 = 0, G 2 ≠ 0`, T4(e) gives `nodes a 7 = nodes a 8 = 1`, A0h with r = 7 gives `Cat (n+2) 6 7 a w`,
  T-66(b) gives `nodes a 6 = 1`, so y = 1 (R4). The subcase `G 3 = 0, a 10 9 = 0, G 2 = 0` is reported as R3.
- **A3d `not_monomial`**. `γ ≠ 0 → d ∈ {1,2,3} → h = C γ * X^d → ¬ RowCond n g y c8 r` for every row r.
  Proof: `G j = γ·d!/(n+j+d+1)!·((d+1)/(n+d+j+2) − y)` (§6.6). R1: `(X − c8)(X − y)` is monic of degree 2 and
  orthogonal to P_2 for t^d(1−t)^n, contradicting T-hankel(a), k = 3 (Hankel(d,3;n) ≠ 0, §6.6). R2 (G1 = G2 = 0)
  and R3 (G2 = G3 = 0): two different values of y; their difference has numerator d+1 or 2(d+1) ≠ 0. R4: G3 = 0
  gives y = (d+1)/(n+d+5) ≠ 1, since 1 − y = (n+4)/(n+d+5).
- **A3e `families`**. There exist `fam : FamA`, `x ≠ 0` and `κ ≠ 0` such that `h = C κ * hFam x fam` and
  `MomNorm n (C κ' * ψ) x fam` for some `κ' ≠ 0`.
  Proof: A1b for ψ (so `(m1..m4) ≠ 0` with m = `momR n ψ`), `Irred a 5`, A0f, A3a, then T-hforms on (α,β,γ) = coefficients of h.
  H1: α = β = 0, so h = γX³, a monomial, excluded by A3d. H3: h = βX², excluded likewise. H2: h = βX² + γX³. If
  β = 0 or γ = 0 it is a monomial; otherwise h = γ X²(X − x) with x = −β/γ ≠ 0. This is family m1, with
  normalization κ' = 1/m1. H4: h = αX + βX², and in the same way family m4 with κ' = 1/m4. H5: h = γ·X(X−x)(X−x/2)
  = (γ/2)·X(X−x)(2X−x), family geo with κ' = 1/m1.
- **A3 `thmA_reduction`** (the interface theorem, §4.2).

## 4. The interface for Steps 4–5

### 4.1 Definitions (file `ThmA/System.lean`, imported by part e)

```lean
inductive FamA | geo | m4 | m1
inductive RowA | R1 | R2 | R3 | R4

/-- h of each family (proof.tex Step 3 table). -/
def hFam (x : K) : FamA → K[X]
  | .geo => X * (X - C x) * (2 * X - C x)
  | .m4  => X * (X - C x)
  | .m1  => X ^ 2 * (X - C x)

/-- ψ = a0 + a1 t + a2 t² + a3 t³ and its moments `Lmom n (X^j * ψ)`. -/
def psiA (a0 a1 a2 a3 : K) : K[X] := C a0 + C a1 * X + C a2 * X ^ 2 + C a3 * X ^ 3

/-- Normalization of the moments of ψ·ω_n (m_j = Lmom n (X^j ψ), j = 1..4). -/
def MomNorm (n : ℕ) (ψ : K[X]) (x : K) : FamA → Prop
  | .geo => ∀ j, 1 ≤ j → j ≤ 4 → Lmom n (X ^ j * ψ) = x ^ (j - 1)
  | .m4  => Lmom n (X * ψ) = 0 ∧ Lmom n (X^2 * ψ) = 0 ∧ Lmom n (X^3 * ψ) = 0 ∧ Lmom n (X^4 * ψ) = 1
  | .m1  => Lmom n (X * ψ) = 1 ∧ Lmom n (X^2 * ψ) = 0 ∧ Lmom n (X^3 * ψ) = 0 ∧ Lmom n (X^4 * ψ) = 0

/-- Row conditions, with g = (t - y) h and G_j = L_n(J^j g) = Lmom (n+j) g. -/
def RowCond (n : ℕ) (g : K[X]) (y c8 : K) : RowA → Prop
  | .R1 => Lmom (n+2) g ≠ 0 ∧ Lmom (n+3) g ≠ 0 ∧ ∀ i < 3, Lmom n (X ^ i * (X - C c8) * g) = 0
  | .R2 => Lmom (n+3) g ≠ 0 ∧ Lmom (n+1) g = 0 ∧ Lmom (n+2) g = 0
  | .R3 => Lmom (n+2) g = 0 ∧ Lmom (n+3) g = 0
  | .R4 => y = 1 ∧ Lmom (n+3) g = 0

/-- eq:system. The divided difference (ψ(t) − ψ(y))/(t − y) is written out (proof.tex's q and Φ). -/
def SystemA (n : ℕ) (fam : FamA) (row : RowA) (x y c8 a0 a1 a2 a3 : K) : Prop :=
  x ≠ 0 ∧ MomNorm n (psiA a0 a1 a2 a3) x fam ∧
  a0 + a1 * y + a2 * y^2 + a3 * y^3 = 0 ∧
  Lmom n ((C a3 * X^2 + C (a2 + a3*y) * X + C (a1 + a2*y + a3*y^2)) * polyJ (polyJ (hFam x fam))) = 0 ∧
  RowCond n ((X - C y) * hFam x fam) y c8 row
```

### 4.2 The theorem this part delivers

```lean
theorem thmA_reduction {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1) :
    ∃ fam row x y c8 a0 a1 a2 a3, SystemA (K := K) n fam row x y c8 a0 a1 a2 a3
```
Proof: A0b, A0c, A1g, A2a, A2b6, A2c, A2f, A3a–A3e. Choose the normalized ψ (`κ'ψ`) and the representative
`hFam` (homogeneity: every condition is homogeneous of degree 1 in ψ and in h separately; the divided
difference equals q·κ' because ψ(y) = 0; `RowCond` of `C κ * g` ⇔ `RowCond` of g for κ ≠ 0).
y = `nodes a 5`; c8 = `nodes a 7` (only used in R1).

### 4.3 Assembly (consumer: part e)

```lean
theorem systemA_false (n : ℕ) : ∀ fam row (x y c8 a0 a1 a2 a3 : K), ¬ SystemA n fam row x y c8 a0 a1 a2 a3  -- part e
theorem statementA : StatementA K := fun n a b h => by
  by_contra hc; obtain ⟨…, hs⟩ := thmA_reduction h hc; exact systemA_false n _ _ _ _ _ _ _ _ _ hs
```

### 4.4 Correspondence with proof.tex Steps 4–5 and part e's scripts (checked §6.6, §6.8)

- part e uses ⟨F⟩ = ∫(1−t)^n F = n!·`Lmom n F`, and ψ_e with ⟨t^{j+1} ψ_e⟩ = x^j. Hence ψ_e = ψ/n!.
  `SystemA` is homogeneous in ψ, so it can be restated with ψ_e.
- `RowCond`: (n+j)!·G_j = (1−y)U_j − U_{j+1}, U_i = ⟨(1−t)^i h⟩ (Step 5, R2/R3). In R1, `∀ i < 3` gives
  ⟨t^i (t−c8)(t−y) h⟩ = 0, i.e. the kernel vector of [B_{i+j}] (Θ = 0), and I_{i+1} = c8 I_i (Γ = 0).
- The overlap term is exactly Φ(x, y) of Step 5 (divided difference of ψ). In Step 4 it is ∫ q F dμ_d with
  F = J²h/t^d = t²/(d+2)·(t/(d+3) − x/(d+1)).
- The geometric family: Jh = t²(t−x)²/2 (Step 5) for h = t(t−x)(2t−x).
- (R4) in `SystemA` is only the y = 1 subcase (with G_3 = 0); the subcase G_2 = G_3 = 0 is R3.
- Extra facts available but not in `SystemA` (add if part e wants them): ψ ≠ 0 (implied by `MomNorm`),
  c8 = c9 in R1, a_{11,10} ≠ 0 in R3-from-T4(d).

## 5. Case splits and nonvanishing obligations

Case splits (all of them, in order): Irred a 11 or not (A0b); b 10 = 0 or not (A0c); in A1g: T5 branches
(H4 ≠ 0; H4 = 0 ∧ a 10 9 ≠ 0; H4 = 0 ∧ a 10 9 = 0 ∧ H3 ≠ 0; … ∧ H3 = 0) and T-hforms H1–H5; A2e by
contradiction on a 6 5 = 0, with three h-forms; A3c: G3 ≠ 0 / = 0, G2 ≠ 0 / = 0, a 10 9 ≠ 0 / = 0 (four
rows, and R4 has two subcases); A3e: H1–H5 and, within H2/H4, monomial or not.

| # | quantity ≠ 0 | why (no ordering on K) | used in |
|---|---|---|---|
| 1 | 1 − nodes a 10 | hypothesis | T-left, T-T4, T-T5, A0c' |
| 2 | b 10 | A0c (Butcher 1985 at index n) | T-T4, T-T5, A0c' |
| 3 | δ 10 | A0c' = −(1−c11)b11/(n+1) | T-left, T-orbit |
| 4 | (n+k), k ≥ 1; k! ; (n+k)! | `CharZero`, `Nat.cast_add_one_ne_zero`, `catMom_ne_zero` | everywhere |
| 5 | det of A1c, A1d systems | −24/((n+2)(n+3)²(n+4)³(n+5)³(n+6)²(n+7)); −2(n+7)(n+8) | A1c, A1d |
| 6 | n + 4 | `CharZero` (36(n+4) certificate) | A1g H5 |
| 7 | h, v 5 | A2a | A2c1, A2e, A2f |
| 8 | nodes a 1 | T-irr(d) | A2c1 |
| 9 | q; peelPoly n q; ψ | A2c; (n+1)/(n+j+1) ≠ 0; (X−y)·q ≠ 0 | A2e1, A3a |
| 10 | H'_2, H'_3, Γ (cubic h) | Bézout certificates with P_{n+1}: Res = 576(n+3)²(n+4)(n+6)(n+7)², 576(n+4)²(n+5)²(n+7)(n+8), 26873856(n+2)²(n+3)⁴(n+6)⁴(n+7)² | A2e |
| 11 | H'_2, H'_3 (monomials) | `catMom_ne_zero` | A2e |
| 12 | Hankel(a+1,2;n), a = 2,3 | 144/(…), 2880/(…) (§6.5); or `gram_det_ne_zero` | A2e (monomials) |
| 13 | a 6 5 | A2e | A2f |
| 14 | moment vector of ψω_n | Hankel(1,4;n) = 3456/(…) via T-hankel(b) | A3e |
| 15 | m1 or m4 (normalizers), x | T-hforms branches; non-monomial | A3e |
| 16 | Hankel(d,3;n), d = 1,2,3 | 24/(…), 576/(…), 34560/(…) | A3d R1 |
| 17 | y_j − y_k, 1 − y_3 for monomials | numerators d+1, 2(d+1); (n+4)/(n+d+5) | A3d |

## 6. Exact checks (`lean/scripts/p2d_steps123.py`, log `p2d_steps123.log`)

All are asserts over ℚ(n) (sympy) or exact rationals; all pass.

0. lem:calc: L_n(J^j t^k) = L_{n+j}(t^k) (k ≤ 8, j ≤ 4); ⟨(1−t)f⟩_n = ⟨f⟩_{n+1}; tJh − J(th) − J²h = 0.
1. Step 1: the 3×3 determinant of A1c and Hankel(1,3;n+1). π (eq:quad) is orthogonal to 1, t for
   t(1−t)^{n+3}. The 2×2 solve of A1d. Point-mass comparison: the Gröbner basis is {x − 1, n + 4}, i.e.
   n = −4 as proof.tex says. The Lean certificate is `9(n+8)B − (3x(n+8)+12)(n+7)A = 36(n+4)`.
2. lem:hforms forms (point mass: rank 2, kernel t(t−x)(t−x/2); sparse forms as stated);
   J[t(t−x)(t−x/2)] = t²(t−x)²/4.
3. Step 2(b): q_w for the seven words (moments k = 1..6). δ, A^Tδ, Cδ have weight 0, and equal u_x for the
   displayed x (random rational 11-stage tableau, n = 3).
4. Step 2(c),(d): (2Ac − Cc)_2 = −c_2², u^TA²v = 0, and u^T(CA−AC−A²)v = (c_7−c_6)a_76 v_6 on 20 random
   rational tableaux with the stated supports.
5. Step 2(e): J^*(ω_n q) = ω_{n+1} q' formula; P_ν orthogonal to P_2 for t(1−t)^ν (prop:weights); the
   closed forms of H'_2, H'_3, Γ for t², t³; for the cubic, the numerators, resultants, and Bézout cofactors
   (identity `U·P_{n+1} + V·N − Res = 0` verified by expansion); I1 = c8 I0, I2 = c8 I1 ⇒ Γ = 0;
   Hankel(3,2;n), Hankel(4,2;n).
6. Step 3: weight of (C−yI)u is ω_n(t−y)q. Monomial G_j closed form (d = 1,2,3; j = 0..4).
   Hankel(d,3;n). Distinctness of the zeros y_j, and 1 − y_3 = (n+4)/(n+d+5). The three families satisfy
   ∫rh = ∫rth = ∫rJh = 0. (n+j)!G_j = (1−y)U_j − U_{j+1}. Hankel(1,4;n).
7. Index and word-length budgets of every tool application (k, j, k', r, order, support), printed.
8. Interface: divided difference formula. J h and J²h for the three families. Step 4's
   F = J²h/t^d. Recurrence catMom(ν,k+1) = catMom(ν,k)(k+1)/(ν+k+2) (for clearing denominators in A2e3/A2e4).

The Step 2(e) resultants agree with those of `analysis/char0/char0_checks.py` for H'_2 and H'_3. For Γ,
char0_checks reports an extra factor (m+1)³. Its numerator has a different content, and both results are
harmless.

## 7. Errors, gaps and remarks on proof.tex (Section 7, setup and Steps 1–3)

No mathematical error was found in the setup or in Steps 1–3. Remarks, in decreasing importance:

1. **Misprint (Step 5, consumed by the interface).** eq:evaluation reads ⟨t p F⟩ = F(x); it should read
   ⟨t ψ F⟩ = F(x). With ⟨t^j ψ⟩ = x^{j−1} (j = 1..4) the identity holds for F ∈ P_3 (§6.6).
2. **Step 2(e), "belong to ℚ(x), and therefore are nonzero in K".** The argument is valid: every root of
   P_{n+1} is real (it is the orthogonal cubic for t(1−t)^{n+1}, §6.5(ii)), so ℚ(x) ⊂ K embeds into ℝ. But it
   needs field embeddings and real analysis. For Lean, use the Bézout certificates A2e3/A2e4. For the monomials,
   use `catMom_ne_zero` and T-hankel(a) instead of Γ > 0.
3. **(R4) wording.** "G_2 = 0 (covered by (R3))": this subcase has a_{11,10} = 0, so it is not literally (R3),
   whose label includes a_{11,10} ≠ 0. Only the conclusion G_2 = G_3 = 0 is shared. The interface defines R3 as
   G_2 = G_3 = 0 with no condition on a_{11,10}, and R4 as {y = 1, G_3 = 0}. "eq:system … and one row (R1)–(R4)"
   should be read this way.
4. **Step 1, third bullet, "By lem:peel twice".** The second use is the γ = 1 identity of lem:peel for the
   peeled point (A_{1:10}, (A^Tb)_{1:10}), not the last sentence of lem:peel (which needs c_10 = 1); the
   stage-10 weight vanishes because b_11 a_{11,10} = 0. (Wording corrected after the independent check,
   `p2d_thmA_steps123_blueprint_check.md`.) Lean node A0h does this directly.
5. **Step 2(c).** The chain argument for A_{1:7} gives V_4 = K^6 from dim V_1 = 3. This is one more than
   lem:irr(a)'s generic bound dim V_k ≥ min(k+1, ·), which would only give V_5. The proof says so correctly
   ("has dim V_1 = 3"), but the T-irr(a) interface must provide the "strict increase until ⊤" form, not just the
   min bound.
6. **Step 3 table.** In the sparse families x ≠ 0 (h is not a monomial). This is not stated, but it follows,
   and it is recorded in `SystemA`.
7. **Normalization.** Step 3 normalizes "up to a common factor". The normalizing factor is m_1 (geometric
   and only-m_1) or m_4 (only-m_4); each is nonzero by the branch conditions of prop:supp/lem:hforms.

Not checked here (owned by other parts, used as black boxes): the Section 5 tools of §2 themselves.

## 8. Size estimate and file split

| file | nodes | difficulty | imports |
|---|---|---|---|
| `ThmA/Ops.lean` | A0d–A0n (≈ 12, incl. A0j's five parts) | easy; A0m medium (basis (1−X)^j) | `Peel`, `Lmom`/`polyJ` (lem:calc part), `rcomb`/`rpoly` |
| `ThmA/Setup.lean` | A0a–A0c', A0h (5) | easy; A0h medium (index care) | Ops, `B85.Main`, T-red, `Irred` |
| `ThmA/Star.lean` | A1a–A1g (7) | A1c/A1d medium (explicit catMom linear algebra), A1g hard-ish (6 branches) | Setup, T-left, T-T5, T-hforms, T-66, T-hankel |
| `ThmA/LeftS2.lean` | A2b1–A2b6 + 7 `qw` lemmas (≈ 13) | A2b1 medium (7 moment identities), A2b6 hard (rank–nullity, depends on how part b sets up D_k) | Ops, T-wts(a), T-irr(c), T-hankel(b), T-orbit |
| `ThmA/Middle.lean` | A2a, A2c1, A2c2, A2c, A2d, A2e1, A2e2, A2e5, A2e, A2f (10) | A2c2 hard (dimension chain), others easy–medium | Star, LeftS2, T-rightcut, T-irr(a)(d), T-wts(d), T-T4 |
| `ThmA/Cert2e.lean` | A2e3, A2e4 (≈ 6 with helpers) | mechanical; polynomial identities of degree ≤ 7 in n, ≤ 4 in x | Ops |
| `ThmA/Step3.lean` + `System.lean` | A3a–A3e, A3, defs of §4.1 (≈ 8) | A3c, A3e medium (many branches, homogeneity bookkeeping) | Middle, T-T4, T-hforms, T-66(b), T-hankel |

Total ≈ 55–60 declarations. Hardest: A2b6, A2c2, A1g, A3e. Their difficulty depends on the shape of
the shared interfaces (T-irr(a), T-orbit, `rcomb`/`rpoly`). Fix those first.

## 9. Open questions (for the manager and the other parts)

1. Shared names: I used part c's `Irred, wordsLe, rcomb, rpoly, Lmom, momR` and add `IsRight`, `polyJ`,
   `peelPoly`. Whoever owns lem:calc/lem:Rk should confirm `polyJ`, `Lmom_J` (A0n) and `momR_peel` (A0m).
2. T-T5 part (c) and T-T4 parts (b)–(e) are needed in the exact forms of §2, with
   `H j := Lmom (n+j) h` (same convention as part c). T4(b) must return the orthogonality for i < 3
   (or at least i < 2 for A2e plus i < 3 for R1).
3. T-irr(a) must give the "strict increase until ⊤" form (remark 5), and T-orbit the dimension ≥ 2 statement
   for k = 2 in the coordinates of A2b5. If part b proves lem:orbit(b) in general, A2b5 is an instance.
4. T-hforms: I merged prop:supp (r = 5) with lem:hforms into one disjunction H1–H5 with moment information
   in each branch. Step 3 needs the moment information (to normalize ψ). Please state it that way, or
   provide both lemmas.
5. Part e: confirm that `SystemA` (§4.1) is what Steps 4–5 consume, and in particular the conventions of
   §4.4: `Lmom` vs ⟨·⟩, ψ normalization, R3/R4 split, and the divided-difference form of the overlap.
