# Blueprint, part eight (round 4; item 16): thm:eight and the opening at the last stages

Files: `lean/RKShort/EndOpening.lean` (lem:opening and cor:g at the last stages, by reflection; used
by parts ninea and nineb), `lean/RKShort/Eight.lean` (thm:eight). Helper prefix `eight_`. TeX:
`writeup/proof/short_proofs.tex` 580–625 (reflection), 663–754 (opening and corollaries), 756–795
(thm:eight), working-tree version of 2026-12-16.

**Status (2026-12-16):** statements accepted and frozen by the supervisor; all proofs done, no
`sorry`. `lake build RKShort.EndOpening` and `lake build RKShort.Eight` pass with no warnings.
`#print axioms` of every public theorem: `[propext, Classical.choice, Quot.sound]`. No forbidden
constructs. Helpers added in the proof phase (all `eight_`): `eight_natDegree_comp_le`,
`eight_orth_comp`, `eight_aeval_C`, `eight_dimS`, `eight_g_comp` (EndOpening.lean).

## Conventions

* TeX stage `i` is index `i - 1`. Reflected stage `i` is original stage `n + 1 - i`, i.e. index
  `i ↦ i.rev` (`Fin.rev`); the reflected node is `1 - c` (`refl_c_apply`, `rfl`).
* "Vanishes on the last five stages" is `SupportedOn v 1 (n - 5)` (supported on TeX stages
  `1, …, n - 5`).
* `ξ'` is the node at TeX stage `n - 3` (index `n - 4`), given as
  `hξ' : ∀ i : Fin n, (i : ℕ) + 4 = n → T.c i = ξ'`, in the same style as `hξ` of `cor_g`
  (`∀ i, (i : ℕ) = 3 → T.c i = ξ`).
* `σ = (1 - X) * (X - C ξ')`, `ω = derivative (σ ^ 2)`.
* `D(1)` is `T.b ᵥ* T.muHat 1 = 0` (as in `End.lean`, `Reflect.lean`).

## Public statements, `EndOpening.lean`

`T : GTab K n`, `[CharZero K]`, `hT : T.IsMinimal p`, `hp : 8 ≤ p`, `hD : T.b ᵥ* T.muHat 1 = 0`,
`hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j`.

1. `orthTo_smul_iff (ha : a ≠ 0) f : OrthTo w k (a • f) ↔ OrthTo w k f`.
2. `orthTo_wt01_comp k f : OrthTo wt01 k f ↔ OrthTo wt01 k (f.comp (1 - X))`.
3. `GTab.refl_c_apply`, `refl_A_apply`, `refl_eta_apply`, `refl_b_apply` (`@[simp]`, `rfl`):
   `c̃ i = 1 - c (rev i)`, `Ã i j = A (rev j) (rev i)`, `η̃ i = b (rev i)`, `b̃ i = η (rev i)`.
4. `GTab.finrank_refl_F k : finrank K ((T.refl hD).F k) = finrank K (T.Fhat k)`;
   `GTab.finrank_refl_E k : finrank K ((T.refl hD).E k) = finrank K (T.Ehat k)`.
5. `GTab.reflVec_vecMul_aeval ω :
   reflVec n (T.b ᵥ* aeval T.C ω) = aeval (T.refl hD).C (ω.comp (1 - X)) *ᵥ (T.refl hD).η`.
6. `IsMinimal.end_opening` (reflected lem:opening, first claim):
   `10 ≤ n ∧ ∃ ξ', ξ' ≠ 1 ∧ ∀ i : Fin n, (i : ℕ) + 4 = n ∨ (i : ℕ) + 5 = n → T.c i = ξ'`.
7. `IsMinimal.end_exists_row`: `∃ v ∈ T.Ehat 3, v ≠ 0 ∧ SupportedOn v 1 (n - 5)`.
8. `IsMinimal.end_row_poly` (reflected cor:g): with `hξ'`, `v ≠ 0`, `SupportedOn v 1 (n - 5)`,
   `ω.natDegree ≤ 3`, `v - T.b ᵥ* aeval T.C ω ∈ T.Fhat 3`:
   `∃ a ≠ 0, ω = a • derivative (((1 - X) * (X - C ξ')) ^ 2)`.

Changes from the brief: (a) `end_row_poly` drops the hypothesis `v ∈ T.Ehat 3`: it is implied by
`hω` and `hvω` (as `x ∈ E₃` in `cor_g`), and an unused hypothesis gives a linter warning; callers
lose nothing. (b) Extra API items 1, 3, 4, 5 (cheap; part nine needs the same transport). The full
`hdim` (all `j ≤ 4`) is kept rather than `dim F̂_4 = 3` alone, to match `opening` and `nine_dims`.

## Public statements, `Eight.lean`

1. `IsMinimal.eight_dims {S : GTab K 10} (hS : S.IsMinimal 8) :
   S.b ᵥ* S.muHat 1 = 0 ∧ ∀ j, 1 ≤ j → j ≤ 4 → finrank K (S.F j) + 1 = j` (helper, public).
2. `IsMinimal.eight_half {S : GTab K 10} (hS : S.IsMinimal 8) :
   OrthTo wt01 2 ((X - C (S.c 3)) * (X - C (S.c 6)) * (X - C ((1 + S.c 6) / 2)))` (helper, public).
3. `IsMinimal.eight {T : GTab K n} (hT : T.IsMinimal 8) : 11 ≤ n` (thm:eight).
4. `HasOrder.eight {T : GTab K s} (hT : T.HasOrder 8) : 11 ≤ s`.
5. `classical_eight (hM : RK.StrictLower M) (h : RK.MCaterpillarOrder M b 8) : 11 ≤ s`.

## Proof plans

* `orthTo_smul_iff`: `ang (w * (a • f) * r) = a * ang (w * f * r)`.
* `orthTo_wt01_comp`: one direction plus the involution `refl_comp_comp`. For `deg r ≤ k`,
  `ang (wt01 * f.comp(1-X) * r) = ang ((wt01 * f * r.comp(1-X)).comp (1-X))` (`wt01.comp (1-X) =
  wt01`, `refl_comp_comp`), `= ang (wt01 * f * r.comp(1-X))` (`refl_ang_comp`), and
  `deg (r.comp (1-X)) ≤ deg r` (`natDegree_comp_le`).
* `finrank_refl_F/E`: `map_Fhat_refl`/`map_Ehat_refl` and `LinearEquiv.finrank_map_eq`.
* `reflVec_vecMul_aeval`: `aeval T.C ω = diagonal (ω.eval ∘ c)` (helper `eight_aeval_C`, induction on
  `ω`); then entrywise: `b (rev i) ω(c (rev i)) = ω(1 - c̃ i) η̃ i`.
* `end_opening`: `S = T.refl hD` is minimal of order `p` (`refl_isMinimal`), with `dim F̃_j = j - 1`
  (`finrank_refl_F`). `S.opening` gives `ξ ≠ 0` with `c̃ i = ξ` at indices 3, 4; index `i` of `T` with
  `i + 4 = n` is `rev 3`, so `T.c i = 1 - c̃ 3 = 1 - ξ =: ξ' ≠ 1`. `10 ≤ n` from `open_ten_le`.
* `end_exists_row`: `S.open_exists_col` gives `x ∈ S.E 3`, `x ≠ 0`, vanishing on stages 1..5;
  `v = reflVec n x` is in `T.Ehat 3` (`map_Ehat_refl`, involution `refl_reflVec_reflVec`), nonzero,
  and `v i = x (rev i) = 0` whenever stage `i + 1 > n - 5`, since then `rev i + 1 ≤ 5`.
* `end_row_poly`: `x = reflVec n v` is nonzero, vanishes on stages 1..5, and
  `x - P(C̃) η̃ ∈ F̃₃` for `P = ω.comp (1 - X)` (`reflVec_vecMul_aeval`, `map_Fhat_refl`),
  `deg P ≤ 3`; `x ∈ Ẽ₃` from these. `S.cor_g` with `ξ = c̃₄ = 1 - ξ'` gives
  `P = a • derivative ((X (X - C (1 - ξ')))²)`, `a ≠ 0`. Compose with `1 - X`:
  `ω = P.comp (1 - X)` and `(derivative ((X (X - C (1-ξ')))²)).comp (1 - X) = - derivative (σ²)`
  (explicit cubic identity), so `ω = (-a) • derivative (σ²)`.
* `eight_dims`: `count_even` (`q = 4`): `7 + dim F₄ + [b μ̂₁ ≠ 0] ≤ 10`; `finrank_F_ge`: `dim F₄ ≥ 3`;
  so `D(1)` and `dim F₄ = 3`. Strict inclusions `F_j < F_{j+1}` (`F_ne_F_succ`, `pair_F_mono`,
  `finrank_lt_finrank_of_lt`) with `dim F_j ≥ j - 1` give `dim F_j = j - 1` for `j ≤ 4`.
* `eight_half`: `D(1)` and `dim F_j` from `eight_dims S`; `dim F̂_j` from `eight_dims (S.refl hD)` and
  `finrank_refl_F`. `end_exists_row`: `v ∈ Ê₃`, `v ≠ 0`, `SupportedOn v 1 5`; `v = row x`,
  `ω = rowPoly x` (`deg ≤ 3`, `row_sub_aeval_mem_Fhat`). `end_row_poly` (`ξ' = c₇`, index 6):
  `ω = a (σ²)'`. `five_stage_orth` (`k = 3`, `ξ = c₄`): `OrthTo (X (X - C ξ)) 2 ω`. Identity
  `X (X - ξ) · (σ²)' = -4 · wt01 · (X - ξ)(X - ξ')(X - (1+ξ')/2)` (TeX 772), and `-4a ≠ 0`.
* `IsMinimal.eight`: `n ≥ 10` (`open_ten_le`); if `n = 10`, `D(1)` from `eight_dims`; `eight_half T`
  and `eight_half (T.refl hD)` (`refl_isMinimal`); the reflected cubic has nodes
  `c̃ 3 = 1 - c 6`, `c̃ 6 = 1 - c 3`; composing with `1 - X` (`orthTo_wt01_comp`) gives
  `-(X - ξ)(X - ξ')(X - ξ/2)` (`orthTo_smul_iff` with `-1`); `order8_closing` closes.
* `HasOrder.eight`: `exists_isMinimal`. `classical_eight`: `hasOrder_classicalTab_iff`.

## Checks of the TeX

* TeX 772: `(σ²)' = 2σσ'`, `σ' = -(2t - 1 - ξ')`, so `(σ²)' = -4 (1-t)(t-ξ')(t - (1+ξ')/2)`. Correct.
* TeX 777–779 (cor:five-stage-orthogonality with `k = 3`): needs `k + 4 ≤ p - 1`, i.e. `7 ≤ 7`.
  `ω · t(t-ξ) = -4 · t(1-t) · (t-ξ)(t-ξ')(t-(1+ξ')/2)`, so the cubic is orthogonal to `ℙ₂` for
  `t(1-t)`. Correct.
* TeX 785–794: the reflected nodes are `(1 - ξ', 1 - ξ)`; substituting `1 - t` turns
  `(t-(1-ξ'))(t-(1-ξ))(t-(2-ξ)/2)` into `-(t-ξ')(t-ξ)(t-ξ/2)`. Cancelling gives `ξ = 1 + ξ'`; the
  root sum `ξ + ξ' + ξ/2 = 3/2 + 5ξ'/2` equals `3/2` (coefficient of `t²` in `π₃` is `-3/2`), so
  `ξ' = 0`, a root of `π₃`, but `π₃(0) = -1/14 ≠ 0`. Correct (and `Order8ClosingStatement` is already
  proved).

## Gaps in the TeX

None found.
