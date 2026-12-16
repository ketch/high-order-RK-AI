# Blueprint, part pre: `lem:prefix` (item 14 of PLAN.md)

TeX: `writeup/proof/short_proofs.tex` (working-tree version of 2026-12-16), lines 627–661 (setting
627–636, lemma 638–642, proof 643–661). File: `lean/RKShort/Prefix.lean`. Helper prefix `pre_`.
Imports `RKShort.Minimal`, `RKShort.Pair`, `RKShort.Support` (all frozen).

Status (2026-12-16): phase 2 done. Statements accepted by the supervisor and unchanged (only the
order of `prefix_next_ne` and `prefix_next` in the file was swapped, since the latter uses the
former). `lake build RKShort.Prefix` succeeds with no `sorry` and no warnings; `#print axioms` of all
6 public theorems gives `[propext, Classical.choice, Quot.sound]`. Helpers: `pre_dot_restrH`,
`pre_restrH_eq`, `pre_eq_zero_of_restrH`, `pre_eq_zero_le` (the case `r ≤ n` of
`prefix_eq_zero`). The proofs follow the plan in §2.

Conventions: `Support.lean` (TeX stage `i` = index `⟨i-1,_⟩`; `SupportedOn v a b`; `restrH`;
`Annihilates`). `H = {x : x₁ = 0}`.

## 1. Public statements (`T : GTab K n`, `[CharZero K]`, `hT : T.IsMinimal p`, any `p`)

| Lean | TeX | statement |
|---|---|---|
| `IsMinimal.prefix_eigen` | 643–650 | `SupportedOn u 2 n`, `Annihilates u (F 2)`, `restrH (u ᵥ* A) = 0`, `restrH (u ᵥ* C) = lam • u` ⟹ `u = 0` |
| `IsMinimal.prefix_eq_zero` | 639 | `SupportedOn u 2 r`, `Annihilates u (F r)` ⟹ `u = 0` (any `r`) |
| `IsMinimal.prefix_surj` | 640 | `∀ y, ∃ x ∈ F r, ∀ i, 2 ≤ i+1 → i+1 ≤ r → x i = y i` (any `r`) |
| `IsMinimal.prefix_next` | 640–641 | `∃ u₀, ∀ u, SupportedOn u 2 (r+1) → Annihilates u (F r) → ∃ a, u = a • u₀` (any `r`) |
| `IsMinimal.prefix_next_ne` | 641 | `r < n`, `SupportedOn u 2 (r+1)`, `Annihilates u (F r)`, `u ≠ 0` ⟹ `u ⟨r,_⟩ ≠ 0` |
| `IsMinimal.prefix_col_eq_zero` | (696) | `finrank K (F r) + 1 = r`, `x ∈ F r`, `x i = 0` at stages `2..r` ⟹ `x = 0` |

Changes from the brief's shape: the bounds `1 ≤ r ≤ n` (2, 3) and `r < n` (4, dimension part) are
dropped because they are not needed (reasons in the docstrings); item 4 is split into two theorems
(`prefix_next`, `prefix_next_ne`) so that each part can be used alone. `prefix_col_eq_zero` is the
extra lemma for part open; it needs the dimension hypothesis but no bound on `r`.

Hypotheses used (tacit in the TeX): `η₁ ≠ 0` (`eta_first_ne`, from minimality, needs `0 < n`, which
holds whenever a nonzero row exists), `c₁ = 0` (`c_first`), `cor:common-eigenvectors`
(`row_eigen_eq_zero`). `CharZero` only for `2 ≠ 0`. No hypothesis on `p` or on `n ≥ 2`.

## 2. Proof plan

### `prefix_eigen` (TeX 643–650)

If `n = 0`, `u = 0` trivially. Otherwise let `e = η₁ ≠ 0`, `c₁ = 0`. Facts:
* `u₁ = 0` (support), so `u ᵥ* C = restrH (u ᵥ* C) = lam • u` (entry 1 is `u₁ c₁ = 0`).
* For `y` with `y₁ = 0`: `u ⬝ (A y) = (u ᵥ* A) ⬝ y = restrH (u ᵥ* A) ⬝ y = 0`
  (helper `pre_dot_restrH`: `v ⬝ y = restrH v ⬝ y` when `y₁ = 0`).
* `Cη` has first entry `c₁ η₁ = 0`. So `u ⬝ (A C η) = 0`.
* `μ₂ η = A C η - ½ C² η ∈ F₂` (generator `w = []`, `j = 2`), so `u ⬝ (C² η) = 2 u ⬝ (A C η) = 0`.
  And `u ⬝ (C² η) = lam (u ⬝ C η)` (from `u ᵥ* C = lam • u`, `dotProduct_mulVec`).
* Hence `u ⬝ C η = 0`: if `lam ≠ 0` divide; if `lam = 0` then `u ᵥ* C = 0`.
Extended row `u' = u - (u ⬝ η / η₁) • Pi.single 0 1`, so `u' ⬝ η = 0`, `u'` agrees with `u` off stage
1. Then:
* `u' ᵥ* A`: entries `j ≥ 2` equal `(u ᵥ* A)_j` (row 1 of `A` is zero) `= 0`; entry 1:
  `(u' ᵥ* A) ⬝ η = u' ⬝ (A η) = u' ⬝ (C η) = u ⬝ (C η) = 0` (as `(Cη)₁ = 0`) and the other entries
  vanish, so `(u' ᵥ* A)₁ η₁ = 0`, entry 1 is zero. So `u' ᵥ* A = 0`.
* `u' ᵥ* C - lam • u'`: entries `j ≥ 2` are `u_j c_j - lam u_j = 0`; entry 1 is `u'₁ c₁ - lam u'₁ =
  -lam u'₁`, and `(u' ᵥ* C - lam • u') ⬝ η = u' ⬝ C η - lam (u' ⬝ η) = 0`, so `lam u'₁ η₁ = 0`,
  entry 1 is zero. So `u' ᵥ* C = lam • u'`.
* `row_eigen_eq_zero` gives `u' = 0`, and `u = restrH u' = 0` (since `u₁ = 0`).

### `prefix_eq_zero` (TeX 652–656)

Core case `pre_eq_zero_le`: `r ≤ n`, by induction on `r`. `r = 0, 1`: `SupportedOn u 2 r` forces
`u = 0`. Step `r + 1` with `r ≥ 1`, `r + 1 ≤ n`, `k = ⟨r, _⟩` (stage `r+1`):
* `v₁ = restrH (u ᵥ* A)` is supported on `2..r` (entry `j` is `∑_i u_i A_ij`, nonzero only if
  `j < i ≤ r+1` (strict lower), i.e. stage `j+1 ≤ r`; entry 1 is cut by `restrH`) and annihilates
  `F_r`: for `x ∈ F_r`, `x₁ = 0` (`F_apply_zero`), so `v₁ ⬝ x = u ⬝ (A x)` and `A x ∈ F_{r+1}`
  (`A_mulVec_mem_F`).
* `v₂ = restrH (u ᵥ* C) - c_k • u` is supported on `2..r` (entry `k` is `u_k (c_k - c_k) = 0`) and
  annihilates `F_r`: `v₂ ⬝ x = u ⬝ (C x) - c_k (u ⬝ x)`, `C x ∈ F_{r+1}` (`C_mulVec_mem_F`), `x ∈ F_r ≤
  F_{r+1}` (`pair_F_mono`).
* By induction `v₁ = v₂ = 0`; `u` annihilates `F₂ ≤ F_{r+1}` (`r + 1 ≥ 2`); `prefix_eigen` with
  `lam = c_k` gives `u = 0`.
General `r > n`: `SupportedOn u 2 n` and `F_n ≤ F_r`; apply the case `r = n`.

### `prefix_surj` (TeX 660, "by duality")

Let `S = {i : 2 ≤ i+1 ≤ r}` and `π` the coordinate projection onto `S` (`x ↦ fun i => if i ∈ S then
x i else 0`), a linear map. Let `W = (F r).map π`. Claim `π y ∈ W`. If not, by
`Submodule.exists_dual_map_eq_bot_of_notMem` there is `f : Dual K (Fin n → K)` with `f (π y) ≠ 0` and
`W.map f = ⊥`. Put `u i = if i ∈ S then f (Pi.single i 1) else 0`; then `u ⬝ x = f (π x)` for all `x`
(expand `π x = ∑_{i ∈ S} x_i e_i`). So `u` is supported on `2..r` and annihilates `F_r`, hence
`u = 0` by `prefix_eq_zero`, contradicting `u ⬝ y = f (π y) ≠ 0`. Then `π y = π x` with `x ∈ F_r`
gives the claim.

### `prefix_next_ne` (TeX 660)

If `u_k = 0` (`k = ⟨r,_⟩`, stage `r+1`), `u` is supported on `2..r`, so `u = 0` by `prefix_eq_zero`.

### `prefix_next` (TeX 660)

Let `V` be the predicate `SupportedOn u 2 (r+1) ∧ Annihilates u (F r)` (closed under `-` and `•`).
If `r ≥ n`: every `u ∈ V` is supported on `2..r`, so zero; take `u₀ = 0`. If `r < n`: if some
`u₀ ∈ V` has `u₀ k ≠ 0`, scale it to `u₀ k = 1`; for `u ∈ V`, `u - u_k • u₀ ∈ V` has entry `0` at
`k`, so it is zero by `prefix_next_ne`'s argument (`prefix_eq_zero`); otherwise every `u ∈ V` has
`u_k = 0` and is zero; take `u₀ = 0`.

### `prefix_col_eq_zero` (TeX 696)

Case `r ≥ n`: `x₁ = 0` (`F_apply_zero`, when `n > 0`), and `x i = 0` at every stage `2..n`, so
`x = 0`. Case `r < n`, so `r ≤ n`: let `S = {i : Fin n // 2 ≤ i+1 ∧ i+1 ≤ r}`, `card S = r - 1`
(`Fintype.card_subtype` / explicit equivalence with `Fin (r-1)`, `i ↦ i - 1`). The linear map
`φ : F_r → (S → K)`, `x ↦ fun i => x i`, is surjective by `prefix_surj`; `finrank (S → K) = r - 1
= finrank F_r`; so `φ` is injective (`LinearMap.injective_iff_surjective_of_finrank_eq_finrank`),
and `φ x = 0` gives `x = 0`.

## 3. Gaps in the TeX

None found so far. Remarks (not errors):
* TeX 646–649: the extension `u'` of `u` with `u' η = 0` is needed before
  `cor:common-eigenvectors` can be applied; the TeX says this ("Extend u to a full row"), and the
  argument that `u' A` and `u' C - λ u'` vanish on `η` uses `u C η = 0`, proved in both cases
  `λ = 0` and `λ ≠ 0`. Correct as written.
* TeX 660 "by duality": the second assertion uses the first with the same `r`; the third uses the
  first with `r` (a row on `2..r+1` with zero entry at `r+1` is on `2..r`). Both are short.
* The range `1 ≤ r ≤ n` of the TeX is not needed (see §1).
