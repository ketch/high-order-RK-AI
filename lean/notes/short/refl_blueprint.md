# Blueprint, part refl: triangular-C remark and `lem:reflection` (items 12–13 of PLAN.md)

TeX: `writeup/proof/short_proofs.tex` (working-tree version of 2026-12-16), lines 580–625
(`lem:reflection`) and 1343–1344 (remark on lower triangular `C`).
Files: `lean/RKShort/Triangular.lean`, `lean/RKShort/Reflect.lean`. Helper prefix `refl_`.
Imports: `RKShort.Pair` (both), `RKShort.Minimal` (Reflect).

Status (2026-12-16): phase 2 done. Statements accepted by the supervisor and unchanged (checked
against the skeleton). Both modules build (`lake build RKShort.Triangular`, `lake build RKShort.Reflect`),
no `sorry`, `axiom`, `native_decide`, `implemented_by`, `unsafe` or `set_option`, no warnings.
`#print axioms` of all 76 theorems of the two files (public and helpers) gives a subset of
`[propext, Classical.choice, Quot.sound]`.

`[CharZero K]`: every public statement that carries it uses it. In `Triangular.lean`, `tri_order`
(and through it `triangular_remark`, `triangular_count_fails`) uses `ang_wpoly_one`, and `tri_not_D1`
uses `1/p ≠ 0`. In `Reflect.lean`, `colPoly_reflExpr` and `rowPoly_reflExpr` use
`refl_polyJ_comp` (char 0 is necessary there, see Section 3); `map_Fhat_refl` uses those two;
`refl_hasOrder` uses `HasOrder.eq_pair`, `rowPoly_reflExpr`, `refl_ang_comp`; `refl_isMinimal`
uses `refl_hasOrder`. None of them has an unused `[CharZero K]`.

Helpers (prefix `refl_`): `Triangular.lean`: `refl_coeff_polyJ_zero`, `refl_coeff_polyJ_succ`,
`refl_sum_shift`, `refl_triCoeff_apply`. `Reflect.lean`: `refl_vec_apply`, `refl_reflVec_reflVec`,
`refl_dot_reflVec`, `refl_tr` (def, `Mᵀ` conjugated by `Π`) with `_apply`, `_mul`, `_one`, `_zero`,
`_add`, `_smul`, `refl_tr_mulVec`, `refl_vecMul_tr`, `refl_wmat` (def, matrix of an expression) with
`_single`, `refl_col_eq`, `refl_row_eq`, `refl_letterR` (def), `refl_reflAppend_A_single`,
`refl_reflAppend_C_single`, `refl_reflExpr_single`, `refl_wmat_reflAppend`, `refl_wmat_reflWord`,
`refl_wmat_reflExpr`, `refl_letter_fwd`, `refl_letter_bwd`, `refl_tr_C`, `refl_reflAppend_mem`,
`refl_reflWord_mem`, `refl_pre` (def, left multiplication by a reflected letter) with `_A_single`,
`_C_single`, `refl_append_pre_comm`, `refl_reflWord_append`, `refl_reflExpr_reflAppend`,
`refl_reflExpr_reflWord`, `refl_comp_comp`, `refl_X_mul_comp`, `refl_derivative_polyJ`,
`refl_eval_one_polyJ`, `refl_polyJ_comp` (`J(f(1-t)) = (J^* f)(1-t)`, by derivatives and the value
at 0), `refl_Jstar_comp`, `refl_ang_comp` (`⟨f(1-t)⟩ = ⟨f⟩`), `refl_wpoly_sub`, `refl_colAt` (def,
column polynomial with start `f`) with `_single`, `refl_colAt_reflAppend_A`, `refl_colAt_reflAppend_C`,
`refl_colAt_reflWord`, `refl_rowPoly_reflAppend_A`, `refl_rowPoly_reflAppend_C`,
`refl_rowPoly_reflWord`.

The proofs follow the plan below, with one change: `rowPoly_reflExpr` is proved directly
(`refl_rowPoly_reflWord`, induction on the word), not from `reflExpr_reflExpr`.

Conventions as in `Defs.lean`: stages `Fin n`, 0-based; rows and columns are both `Fin n → K`;
`v ⬝ᵥ x`, `M *ᵥ x`, `v ᵥ* M`. `D(1)` (`bA = b(I - C)`) is written `T.b ᵥ* T.muHat 1 = 0`, as in
`End.lean` and `Count.lean` (`muHat 1 = A - (1 - C)`).

## 1. Triangular-C remark (`Triangular.lean`)

### Reading of the TeX

TeX 1343–1344: "If `C` is only required to be lower triangular, polynomials modulo `t^p`, with `A = J`
and `C` multiplication by `t`, satisfy all conditions of order `p` in dimension `p`." Formalized
reading: the data `(A, C, η, b)` of a generalized tableau (Definition, TeX 320–324) with `C` lower
triangular instead of diagonal, `η` = the polynomial `1`, `b P = ⟨P⟩`; "all conditions of order `p`"
= `A η = C η` and the caterpillar conditions `b w η = 1/γ(τ_w)` for `|w| ≤ p - 1` (eq. `eq:cat`), as
everywhere in the paper.

### Definitions

* `triWord A C : Word → Matrix m m K`, the word product (`[] ↦ 1`, `Z :: w ↦ Z * triWord w`), for any
  finite index type (pattern of `GTab.word`).
* `triCoeff p : K[X] →ₗ[K] (Fin p → K)`, `P ↦ (P.coeff i)_{i < p}` (coordinates modulo `t^p`).
* `triA p i j = 1/(j+1)` if `i = j + 1`, else `0` (`J`: `t^j ↦ t^(j+1)/(j+1)`).
* `triC p i j = 1` if `i = j + 1`, else `0` (`t ·`). Strictly lower triangular, in particular lower
  triangular; all abscissae (diagonal entries) are `0`.
* `triEta p = e₀` (the polynomial `1`), `triB p j = 1/(j+1)` (`b (t^j) = ⟨t^j⟩`).

### Public statements

| Lean | TeX | content |
|---|---|---|
| `TriangularRemarkStatement K`, `triangular_remark [CharZero K]` | 1343–1344 | `∀ p, ∃ A C η b` (size `p`): `RK.StrictLower A`, `∀ i j, i < j → C i j = 0`, `A *ᵥ η = C *ᵥ η`, `∀ w, w.length + 1 ≤ p → b ⬝ᵥ (triWord A C w *ᵥ η) = 1/γ(τ_w)` |
| `TriangularCountFailsStatement K`, `triangular_count_fails [CharZero K]` | 1344 ("none of the bounds above `p`") | for `p ≥ 5` such data exist with `s = p` stages and `2s + 4 < 3p`, `2s < 3(p-1)` (both bounds of `thm:count` fail) |
| `tri_not_D1 [CharZero K]` | (question of the brief) | for `p ≥ 1`, every `b` satisfying the conditions with `triA p`, `triC p`, `triEta p` has `b ᵥ* triA p ≠ b ᵥ* (1 - triC p)`: `D(1)` fails |
| `triA_mulVec`, `triC_mulVec`, `triEta_eq`, `triB_dot`, `triWord_mulVec` | 1343 ("`A = J`, `C` multiplication by `t`") | `triA p *ᵥ triCoeff p P = triCoeff p (J P)`, `triC p *ᵥ triCoeff p P = triCoeff p (X * P)`, `triEta p = triCoeff p 1`, `triB p ⬝ᵥ triCoeff p P = ⟨P⟩` for `deg P < p`, `triWord … w *ᵥ triEta p = triCoeff p (Q_w)` |
| `triA_strictLower`, `triC_lower`, `triA_mulVec_eta`, `tri_order` | | the four conjuncts for the explicit data |

The statement holds for every `p` (for `p = 0` it is vacuous); the brief's `p ≥ 1` is not needed.

### Proof plan

* `triC_mulVec`: entry `i` of the left side is `∑_j [i = j+1] P_j`, which is `P_(i-1)` for `i ≥ 1` and
  `0` for `i = 0`; `coeff (X * P) i` is the same (`Polynomial.coeff_X_mul`, `coeff_X_mul_zero`). No
  degree condition: truncation is built into `triCoeff`. Sum over `Fin p` with one nonzero term:
  `Finset.sum_eq_single ⟨i - 1, _⟩`.
* `triA_mulVec`: same, with `coeff (polyJ P) (j+1) = P_j/(j+1)` and `coeff (polyJ P) 0 = 0` (from
  `RK.polyJ = lsum (k ↦ (k+1)⁻¹ • monomial (k+1))`; there are lemmas in `RKBound/P2` such as
  `RK.polyJ_X_mul` and `pair_polyJ_C_mul_X_pow`; else prove `refl_coeff_polyJ` by induction on `P`
  with `Polynomial.induction_on'`).
* `triWord_mulVec`: induction on `w` with `RK.wpoly` (`A :: w ↦ polyJ`, `C :: w ↦ X *`).
* `triB_dot`: `∑_{i<p} P_i/(i+1) = ang P` when `deg P < p` (`ang = lsum ((k+1)⁻¹ • id)`,
  `Polynomial.sum_over_range'`).
* `tri_order`: `triWord_mulVec`, `triB_dot` with `pair_natDegree_wpoly_le` (`deg Q_w ≤ |w|`), and
  `ang_wpoly_one` (`⟨Q_w⟩ = 1/γ(τ_w)`, char 0).
* `tri_not_D1`: `triC^k e₀ = e_k` for `k < p` (`triWord_mulVec` with `wpoly (C^k) 1 = X^k`,
  `wpoly_replicate_C_one`), so `b_k = 1/γ(τ_{C^k}) = 1/(k+1)` (`ang_wpoly_one` with
  `wpoly_replicate_C_one`). At index `p - 1`: `(b A)_(p-1) = 0` (column `p-1` of `triA` is zero) and
  `(b (1 - C))_(p-1) = b_(p-1) = 1/p ≠ 0` (char 0).
* `triangular_count_fails`: `s = p` and `omega`.

## 2. `lem:reflection` (`Reflect.lean`)

### Definitions

* `revMat n`: `Π`, `Π i j = 1` iff `i = rev j` (`Π e_j = e_(rev j)`).
* `reflVec n : (Fin n → K) ≃ₗ[K] (Fin n → K)`, `v ↦ v ∘ rev` (`LinearEquiv.funCongrLeft` of
  `Fin.revPerm`); this is `v ↦ Π vᵀ` (rows to columns) and also columns to rows.
* `GTab.refl T hD` (`hD : T.b ᵥ* T.muHat 1 = 0`): `A' = Aᵀ.submatrix rev rev` (`A' i j = A (rev j)
  (rev i)`), `c' i = 1 - c (rev i)`, `η' i = b (rev i)`, `b' i = η (rev i)`. Proof fields (done):
  strictly lower by `Fin.rev_le_rev`; `eta`: entry `i` of `A' η'` is `(b A)(rev i)` after the
  substitution `x ↦ rev x` (`Fintype.sum_equiv Fin.revPerm`), and `D(1)` gives
  `(b A)(rev i) = b(rev i) - b(rev i) c(rev i) = (1 - c(rev i)) η'(i)`.
* `reflAppend Z : (Word →₀ K) →ₗ[K] (Word →₀ K)`: right multiplication by `A' = A`
  (`lmapDomain (· ++ [A])`) or `C' = I - C` (`id - lmapDomain (· ++ [C])`).
* `reflWord : Word → (Word →₀ K)`: `[] ↦ single [] 1`, `Z :: u ↦ reflAppend Z (reflWord u)`; so
  `Z₁ ⋯ Zₗ ↦` the expansion of `Zₗ' ⋯ Z₁'`.
* `reflExpr = linearCombination reflWord`.

### Orientation check (brief)

`bA = b(I - C)` transposes to `Aᵀ bᵀ = (I - C) bᵀ`, so `Ã η̃ = Π Aᵀ Π Π bᵀ = Π (I - C) bᵀ =
Π (I - C) Π Π bᵀ = C̃ η̃`: the TeX's orientation is right (and the `eta` field compiles).
Conversely `b̃ Ã = ηᵀ Aᵀ Π = (C η)ᵀ Π = ηᵀ C Π` and `b̃ (I - C̃) = ηᵀ Π - ηᵀ (I - C) Π = ηᵀ C Π`.

### Public statements

| Lean | TeX | content |
|---|---|---|
| `GTab.refl` | 586–590 (eq:reflection) | definition (needs `D(1)` for its `eta` field) |
| `refl_matrices` | 586–590 | `A' = Π Aᵀ Π`, `C' = Π (1 - C) Π`, `η' = Π *ᵥ b`, `b' = η ᵥ* Π` |
| `reflVec_eq_mulVec` | 597 | `reflVec n v = Π *ᵥ v` |
| `refl_D1` | 596–597, 606–607 | `(T.refl hD).b ᵥ* (T.refl hD).muHat 1 = 0` |
| `col_reflExpr` | 600–601, 609–615 | `(T.refl hD).col (reflExpr x) = reflVec n (T.row x)` |
| `row_reflExpr` | 616–618 ("Conversely") | `T.row (reflExpr y) = reflVec n ((T.refl hD).col y)` |
| `reflExpr_mem_exprLE` | 616–618 | `x ∈ exprLE K k → reflExpr x ∈ exprLE K k` |
| `reflExpr_reflExpr` | | `reflExpr (reflExpr x) = x` |
| `colPoly_reflExpr [CharZero K]` | 600–601, 609–615 | `colPoly (reflExpr x) = (rowPoly x).comp (1 - X)` |
| `rowPoly_reflExpr [CharZero K]` | (converse) | `rowPoly (reflExpr y) = (colPoly y).comp (1 - X)` |
| `map_Ehat_refl` | 598–600, 616–619 | `(T.Ehat k).map (reflVec n) = (T.refl hD).E k` |
| `map_Fhat_refl [CharZero K]` | 598–600, 616–619 | `(T.Fhat k).map (reflVec n) = (T.refl hD).F k` |
| `refl_hasOrder [CharZero K]` | 594–596, 620–624 | `T.HasOrder p → (T.refl hD).HasOrder p` |
| `refl_isMinimal [CharZero K]` | 624–625 | `T.IsMinimal p → (T.refl hD).IsMinimal p` |

`p ≥ 1` is not needed anywhere (`HasOrder 0` is vacuous). Characteristic 0 is used where the TeX uses
polynomials (the paper works over fields of characteristic 0 throughout, TeX 74, 157).

### Proof plan

1. Generic identity `refl_vecMul`: `reflVec n (v ᵥ* M) = Mᵀ.submatrix rev rev *ᵥ reflVec n v`.
   By definition `Ã = Aᵀ.submatrix rev rev`, and since `C` is diagonal,
   `Cᵀ.submatrix rev rev = 1 - C̃` and `(1 - C)ᵀ.submatrix rev rev = C̃`.
   `col_reflExpr`: with `colFrom z y = ∑ y w • (T'.word w *ᵥ z)` (any start `z`), appending a letter on
   the right changes the start: `colFrom z (reflAppend Z y) = colFrom (Z' *ᵥ z) y` (`Z' = Ã` or
   `1 - C̃`; `word_append`, `Finsupp.linearCombination_mapDomain`). Induction on `u`, generalizing `z`:
   `colFrom z (reflWord u) = reflVec n ((reflVec n).symm z ᵥ* T.word u)`. Take `z = η̃ = reflVec n b`
   and extend by linearity.
2. `row_reflExpr`: `T.row (reflAppend Z y) = T.row y ᵥ* Zo` (`Zo = A` or `1 - C`), and by induction
   on `w`, `T.row (reflWord w) = reflVec n (T'.word w *ᵥ η̃)`, using `refl_vecMul` with
   `Zoᵀ.submatrix rev rev = Ã` or `C̃` and `reflVec` involutive.
3. `reflExpr_mem_exprLE`: `reflWord u ∈ exprLE K u.length` by induction (`lmapDomain` raises lengths
   by one, `Finsupp.mapDomain_support`), then `pair_exprLE_induction`.
4. `reflExpr_reflExpr`: by linearity reduce to `reflExpr (reflWord u) = single u 1`; induction with a
   lemma `reflExpr (reflAppend Z y) = (left multiplication by Z') (reflExpr y)` and `C'' = C`.
5. `colPoly_reflExpr`: by linearity, `colPoly (reflWord u) = (rpoly u).comp (1 - X)`. Generalize to
   `rpolyAux u P`: `colPoly`-like map `y ↦ ∑ y w • wpoly w Q` (`refl_colPolyAt Q`) with
   `refl_colPolyAt (P.comp (1-X)) (reflWord u) = (rpolyAux u P).comp (1 - X)`. Letter steps:
   `(Jstar P).comp (1 - X) = polyJ (P.comp (1 - X))` (`refl_Jstar_comp`, char 0; check on monomials
   `X^k`: both sides are `(1 - (1-X)^(k+1))/(k+1)`), and `(X * P).comp (1 - X) = (1 - X) * P.comp (1 - X)`.
6. `rowPoly_reflExpr`: from 4 and 5 (`comp (1 - X)` is an involution: `(1 - X).comp (1 - X) = X`).
7. `map_Ehat_refl`: `⊆` from `mem_Ehat_iff`, `col_reflExpr`, `reflExpr_mem_exprLE`, `mem_E_iff`;
   `⊇` from `mem_E_iff`, `row_reflExpr`, `reflVec` involutive.
8. `map_Fhat_refl`: same with `mem_Fhat_iff`, `mem_F_iff` and 5, 6 (`0.comp _ = 0`).
9. `refl_D1`: entrywise, as in the orientation check; `muHat 1 = A - (1 - C)`.
10. `refl_hasOrder`: for `w` with `|w| + 1 ≤ p`: `b̃ ⬝ (T'.word w *ᵥ η̃) = b̃ ⬝ T'.col (single w 1)
    = b̃ ⬝ reflVec (T.row (reflWord w))` (by 2) `= T.row (reflWord w) ⬝ η = T.row x ⬝ T.col (single [] 1)`
    `= ⟨rowPoly x · 1⟩` (`HasOrder.eq_pair` with `k = |w|`, `ℓ = 0`) `= ⟨(Q_w).comp (1 - X)⟩`
    (by 6) `= ⟨Q_w⟩` (`refl_ang_comp`: `⟨P(1 - t)⟩ = ⟨P⟩`, char 0, on monomials:
    `⟨(1-t)^k⟩ = 1/(k+1)`, binomial sum; or via `ang` = `RK.Lmom 0` and existing lemmas)
    `= 1/γ(τ_w)` (`ang_wpoly_one`).
11. `refl_isMinimal`: `⟨refl_hasOrder hT.1, hT.2⟩` (same `n`).
12. `refl_matrices`, `reflVec_eq_mulVec`: entrywise; `Π *ᵥ v` has one nonzero term
    (`Finset.sum_ite_eq`).

## 3. Gaps in the TeX

None found so far. Remarks:

* The polynomial correspondence of `lem:reflection` (TeX 600–601, 609–615) needs characteristic 0, as
  does the rest of the paper (TeX 74). Example in characteristic 2 (hand computation): the row
  expression `x = C A` (row `b C A`) has `rowPoly x = J^*(t) = ⟨t⟩ - (J t) = 2⁻¹ - 2⁻¹ t² = 0` in
  Lean's convention (`2⁻¹ = 0`), while `reflExpr x = A - A C` has column polynomial
  `J 1 - J t = t - 0 = t`. Hence `[CharZero K]` on `colPoly_reflExpr`, `rowPoly_reflExpr`,
  `map_Fhat_refl`, `refl_hasOrder`, `refl_isMinimal`. Whether those statements fail in positive
  characteristic (other than through Lean's `0⁻¹ = 0`) was not checked.
* Triangular remark: the example does not satisfy `D(1)` (`tri_not_D1`), so it says nothing about
  reflection; the remark does not claim it does.
* The TeX's proof of `lem:reflection` is complete as written; the formal proof follows it (expressions
  for the "induction and linearity", the converse by `row_reflExpr`, and the final computation
  `b̃ Π vᵀ = v η = ⟨P⟩ = ⟨P(1-t)⟩` in `refl_hasOrder`).
