# Blueprint, part pair (round 2): eq:pair and lem:sep

Files: `lean/RKShort/Pair.lean` (definitions, targets 1–4a), `lean/RKShort/Sep.lean` (Gram fact,
lem:sep). Helper prefix `pair_`. TeX: `writeup/proof/short_proofs.tex` 419–473 (working-tree version of
2026-12-16). Imports: round 1 (`Cut`, `Normalize`, `Algebra.Orth`), `RKBound.P2.Hankel`, `RKBound.P2.Moments`.

**Status (2026-12-16):** statements frozen (accepted by the supervisor); all proofs done, no `sorry`;
`lake build RKShort.Pair RKShort.Sep` passes with no warnings; `#print axioms` of all 41 public
theorems gives `[propext, Classical.choice, Quot.sound]`. About 760 + 250 Lean lines.

## Definitions (Pair.lean; frozen after review)

| Lean | TeX | definition |
|---|---|---|
| `exprLE K ℓ` | "expressions of lengths at most ℓ" (450–451) | `Finsupp.supported K K {w \| w.length ≤ ℓ}` (a submodule of `Word →₀ K`) |
| `colPoly` | Q_w = w(J,t)1 (422–429), extended linearly (440) | `Finsupp.linearCombination K (fun w => RK.wpoly w 1)` |
| `letterStar`, `rpolyAux`, `rpoly` | row polynomial of `b u` (437–439) | `rpolyAux [] P = P`, `rpolyAux (Z :: u) P = rpolyAux u (Z^* P)`, `A^* = Jstar`, `C^* = X * ·`; `rpoly u = rpolyAux u 1` |
| `rowPoly` | (440) | `Finsupp.linearCombination K rpoly` |
| `T.col`, `T.row` | the column / row of an expression | `linearCombination K (fun w => T.word w *ᵥ T.η)`, `linearCombination K (fun u => T.b ᵥ* T.word u)` |
| `muExpr w j`, `muHatExpr j w` | the expressions of `w μ_j η` and `b μ̂_j w` (452–453) | `single (w A C^(j-1)) 1 - (1/j) • single (w C^j) 1`; `single (C^(j-1) A w) 1 - (1/j) • (single w 1 - single (C^j w) 1)` |

Change from the brief: `col`, `row`, `colPoly`, `rowPoly` are `K`-linear maps (`Finsupp.linearCombination`,
whose value is the brief's `∑ w ∈ y.support, y w • …`), and the length condition is the submodule
`exprLE K ℓ`. Then "subtracting two expressions" (TeX 467–468) is `map_sub`, and the characterization
of `E_ℓ` is Mathlib's `Finsupp.mem_span_image_iff_linearCombination`.

## Statements

Pair.lean (all `T : GTab K n`, `K` a field):

1. API: `colPoly_single`, `rowPoly_single`, `col_single`, `row_single`, `rpolyAux_append`,
   `Jstar_one` (`J^* 1 = 1 - t`), `wpoly_replicate_C_one` (`C^a η` has polynomial `t^a`),
   `rpoly_replicate_C` (`b C^a` has row polynomial `t^a`), `single_mem_exprLE`, `exprLE_mono`,
   `natDegree_colPoly_le`, `natDegree_rowPoly_le`, `mem_E_iff`, `mem_Ehat_iff`, `col_mem_E`,
   `row_mem_Ehat`, `col_muExpr`, `row_muHatExpr`, `muExpr_mem`, `muHatExpr_mem`.
2. Target 1 [CharZero]: `wpoly_one_eq` (Q_w = (r/γ) t^(r-1), TeX 425), `ang_wpoly_one` (⟨Q_w⟩ = 1/γ,
   426), `ang_mul_polyJ` (⟨P JQ⟩ = ⟨(J^*P) Q⟩, 434), `ang_rpolyAux_mul` (⟨(rpolyAux u P) Q⟩ = ⟨P u(J,t)Q⟩,
   431–439); `colPoly_muExpr`, `rowPoly_muHatExpr` (residuals have polynomial zero, 452–453; for `j ≥ 1`,
   any field).
3. Target 2 [CharZero]: `HasOrder.eq_pair`: `T.HasOrder p`, `x ∈ exprLE K k`, `y ∈ exprLE K ℓ`,
   `k + ℓ + 1 ≤ p` ⟹ `T.row x ⬝ᵥ T.col y = ang (rowPoly x * colPoly y)`.
4. Target 3 (any field, no order conditions): `col_sub_aeval_mem_F`
   (`T.col y - aeval T.C (colPoly y) *ᵥ T.η ∈ T.F ℓ`), `row_sub_aeval_mem_Fhat`
   (`T.row x - T.b ᵥ* aeval T.C (rowPoly x) ∈ T.Fhat k`), `mem_F_iff`
   (`x ∈ T.F ℓ ↔ ∃ y ∈ exprLE K ℓ, colPoly y = 0 ∧ T.col y = x`), `mem_Fhat_iff` (same for rows).
5. Target 4a: `c_zero_of_eta` (`η₁ ≠ 0 → c₁ = 0`), `col_apply_zero` (`c₁ = 0 →
   (T.col y)₁ = (colPoly y)(0) η₁`), `F_apply_zero` (`c₁ = 0`, `x ∈ F_ℓ` ⟹ `x₁ = 0`). Stage 1 is
   `⟨0, hn⟩`, `hn : 0 < n`.

Sep.lean (`[CharZero K]`):

6. Target 4b: `orthTo_eq_zero i j k : Q.natDegree ≤ k → OrthTo (X^i * (1-X)^j) k Q → Q = 0`.
7. lem:sep, columns (`T.HasOrder p`, `hn : 0 < n`, `T.η ⟨0,hn⟩ ≠ 0`, `2ℓ ≤ p`):
   `HasOrder.colPoly_unique`, `HasOrder.exists_polyE` (∃ linear `φ : E_ℓ → K[X]` with
   `φ (col y) = colPoly y`, `ker φ = F_ℓ` (as `comap (E_ℓ).subtype`), `range φ = degreeLE K ℓ`),
   `HasOrder.finrank_E : finrank (E ℓ) = ℓ + 1 + finrank (F ℓ)`.
8. lem:sep, rows (`T.HasOrder p`, `2k + 1 ≤ p`; no hypothesis on η or n): `HasOrder.rowPoly_unique`,
   `HasOrder.exists_polyEhat`, `HasOrder.finrank_Ehat : finrank (Ehat k) = k + 1 + finrank (Fhat k)`.

## Proof plan

* `ang_mul_polyJ`: first `pair_ang_J_add : ⟨P JQ⟩ + ⟨(JP) Q⟩ = ⟨P⟩⟨Q⟩` by bilinearity
  (`Polynomial.induction_on'` twice; on monomials `1/((b+1)(a+b+2)) + 1/((a+1)(a+b+2)) = 1/((a+1)(b+1))`,
  `field_simp; ring`); then `J^*P = ⟨P⟩ - JP` and `alg_ang_C_mul`.
* `ang_rpolyAux_mul`: induction on `u` generalizing `P`; letter `A` is `ang_mul_polyJ`, letter `C` is `ring`.
* `wpoly_one_eq`: induction on `w` with `polyJ_X_pow`, `gamma_tau_A`, `gamma_tau_C`, `order_tau`;
  `ang_wpoly_one` from it with `alg_ang_C_mul_X_pow`.
* `eq_pair`: for single words `(b u)(w η) = b (u ++ w) η = 1/γ(τ_{uw}) = ⟨wpoly (u++w) 1⟩ =
  ⟨wpoly u (wpoly w 1)⟩ = ⟨rpoly u · wpoly w 1⟩` (`dotProduct_mulVec`, `word_append`,
  `RK.wpoly_append`, `ang_rpolyAux_mul` with `P = 1`); then expand both `linearCombination`s as sums over
  the supports (`Finsupp.linearCombination_apply`, `sum_dotProduct`, `dotProduct_sum`,
  `Finset.sum_mul_sum`, `map_sum`), lengths from `Finsupp.mem_supported`.
* `col_sub_aeval_mem_F`: `exprLE = span (single w 1)` (`Finsupp.supported_eq_span_single`), span induction
  (the map `y ↦ col y - aeval C (colPoly y) η` is additive and homogeneous). Single word: induction on `w`,
  claim `word w η - Q_w(C) η ∈ F_|w|`; `C`-step by `C_mulVec_mem_F`; `A`-step by `A_mulVec_mem_F` plus
  `pair_A_aeval_sub_mem_F : deg P ≤ m → A P(C)η - (JP)(C)η ∈ F_(m+1)` (monomials: `A C^i η -
  C^(i+1) η/(i+1) = μ_(i+1) η`, a generator for `i ≥ 1` and `0` for `i = 0` by `mu_one_eta`), degree from
  `pair_natDegree_wpoly_one_le`; `F_mono`.
* `row_sub_aeval_mem_Fhat`: the same with `List.reverseRecOn` (`b (u ++ [Z]) = (b u) Z`,
  `rpolyAux_append`); `A`-step: `(b P(C)) A - b (J^*P)(C) ∈ F̂_(m+1)` (monomials: `b C^i A -
  b (1 - C^(i+1))/(i+1) = b μ̂_(i+1)`, generator with `w = []`). `aeval (X * R) = aeval R * C`.
* `mem_F_iff` (→): span induction; generators via `muExpr` (`col_muExpr`, `colPoly_muExpr`, `muExpr_mem`).
  (←): `col_sub_aeval_mem_F` with `colPoly y = 0`. Same for rows.
* `col_apply_zero`: single words by cases on `w` (`base_strictLower_mulVec_first`, `C_mulVec`,
  `(polyJ f)(0) = 0`), then linearity.
* `orthTo_eq_zero`: `RK.hankel_a j i (k+1)` applied to `Q`; `momR j Q (i+m) = L_j(Q t^(i+m))` equals
  `⟨(1-t)^j t^i Q t^m⟩ / j!` by `Lmom_one_sub_pow_mul` (n = 0) and `ang = Lmom 0` (`catMom_zero`);
  the hypothesis with `r = t^m`, `m ≤ k`.
* `colPoly_unique`: `y - y'` has zero column; `col_apply_zero` (with `c_zero_of_eta`) and `η₁ ≠ 0` give
  `P(0) = 0`, so `P = t Q` (`X_dvd_iff`), `deg Q ≤ ℓ - 1`; if `ℓ = 0`, `P` is constant and `P = 0`;
  otherwise `eq_pair` with the rows `b C^a` (`a ≤ ℓ-1`, `k = ℓ-1`, `k + ℓ + 1 = 2ℓ ≤ p`) gives
  `⟨t Q t^a⟩ = 0`, and `orthTo_eq_zero 1 0 (ℓ-1)`.
* `rowPoly_unique`: zero row; `eq_pair` with the columns `C^a η`, `a ≤ k`, then `orthTo_eq_zero 0 0 k`.
* `exists_polyE`: `f = col ∘ subtype`, `g = colPoly ∘ subtype` on `exprLE K ℓ`; `ker f ≤ ker g`
  (uniqueness); `φ = (ker f).liftQ g _ ∘ f.quotKerEquivRange.symm ∘ LinearEquiv.ofEq (range f = E ℓ)`
  (`quotKerEquivRange_symm_apply_image`). Kernel: `mem_F_iff` and uniqueness. Range: `natDegree_colPoly_le`
  and `degreeLE_eq_span_X_pow` with `wpoly_replicate_C_one`.
* `finrank_E`: rank–nullity `LinearMap.finrank_range_add_finrank_ker`; `finrank (degreeLE K ℓ) = ℓ + 1`
  (`degreeLT_succ_eq_degreeLE`, `degreeLTEquiv`); `finrank (comap subtype F) = finrank F`
  (`Submodule.comapSubtypeEquivOfLe`, `F_le_E`).

## Gaps in the TeX

None found that affects the statements. Remarks:

* TeX 454–456 (`x - Q(C)η ∈ F_ℓ`, `v - bP(C) ∈ F̂_k`, and the characterization of the residual spaces)
  hold for every generalized tableau over every field, with no order conditions: the factor `1/j` occurs
  identically in `μ_j` and in `J(t^(j-1))`, so no characteristic assumption is needed there.
* TeX 470: "Pairing with the rows `bC^a`, `a ≤ ℓ-1`" needs `ℓ ≥ 1`; for `ℓ = 0` the polynomial is a
  constant and `P(0) = 0` already gives `P = 0` (handled as a separate case).
* lem:sep, rows, does not use `η₁ ≠ 0` or minimality; it holds for every generalized tableau of order `p`
  with `2k + 1 ≤ p`. The column part uses only `η₁ ≠ 0` from minimality (taken as a hypothesis).
* The column part also holds for `p = 0, ℓ = 0` (then `E_0 = span{η}`, and `η ≠ 0`).
