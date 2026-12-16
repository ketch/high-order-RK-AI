# Blueprint, part six: `lem:six`, `cor:surplus`, `eq:fourteen` (item 17 of PLAN.md)

TeX: `writeup/proof/short_proofs.tex` (working-tree version of 2026-12-16), lines 822–841
(`lem:six`), 936–946 (`cor:surplus`, `eq:fourteen`). File: `lean/RKShort/Six.lean`. Helper prefix
`six_`. Imports (frozen): `RKShort.Opening`, `RKShort.OpeningCor`, `RKShort.Prefix`,
`RKShort.Growth`, `RKShort.Count`, `RKShort.Algebra.Differentiation`, `RKShort.Support`.

Status (2026-12-16): phase 2 done. Statements accepted by the supervisor and unchanged.
`lake build RKShort.Six` succeeds with no `sorry` and no warnings; `#print axioms` of the 5 public
theorems and the 2 helpers gives `[propext, Classical.choice, Quot.sound]`. Helpers:
`six_surj_of_rows` (the duality argument of `prefix_surj`, for any subspace `W` and any hypothesis
"rows on stages `2..r` annihilating `W` are zero"; its proof repeats that of `prefix_surj`, which is
stated only for `F_r`), `six_eval_zero` (`X² ∣ P` ⟹ `P(0) = P'(0) = 0`). `six_finrank` uses the
restriction map `F₅ → K⁵`, `x ↦ (x₂, …, x₆)`, made surjective by `six_surj_of_rows`, instead of the
subtype map of §2. The other proofs follow §2.

Conventions: `Support.lean` (TeX stage `i` = index `⟨i-1,_⟩`; `SupportedOn v a b`; `restrH`;
`Annihilates`). "The situation of `lem:opening`" = `hT : T.IsMinimal p`, `hp : 8 ≤ p`,
`hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j`.

## 1. Public statements (`T : GTab K n`, `[CharZero K]`)

| Lean | TeX | statement |
|---|---|---|
| `IsMinimal.six_eq_zero` | 822–824, 826–840 | situation of opening; `SupportedOn v 2 6`, `Annihilates v (F 5)` ⟹ `v = 0` |
| `IsMinimal.six_finrank` | 824–825, 840 | situation of opening ⟹ `5 ≤ finrank K (F 5)` |
| `IsMinimal.surplus` | 936–941 | `IsMinimal p`, `8 ≤ p` ⟹ `5 ≤ finrank (F 5) ∧ ∀ k, 5 ≤ k → k + 1 ≤ p → k ≤ finrank (F k)` |
| `IsMinimal.fourteen_count` | 942–946 | `IsMinimal 10` ⟹ `6 + dim F₅ + dim F̂₄ ≤ n ∧ 5 ≤ dim F₅ ∧ 3 + [b μ̂₁ ≠ 0] ≤ dim F̂₄` |
| `IsMinimal.fourteen` | 942–946 | `IsMinimal 10` ⟹ `14 ≤ n` |

Changes from the brief's shape: none for items 1–4. Added `fourteen_count`, the TeX's form of
eq:fourteen, `n ≥ (6 + 5) + 3 + [b μ̂₁ ≠ 0]`, with the three terms separate, because `thm:ten`
(TeX 958–960) uses the case of equality (`b μ̂₁ = 0`, `dim F̂₄ = 3`), which `14 ≤ n` alone does not
give. `surplus` takes `8 ≤ p` as a hypothesis of both parts (as in the TeX).

## 2. Proof plan

### `six_eq_zero` (TeX 826–840)

1. `n ≥ 10` (`open_ten_le`). `opening` gives `ξ ≠ 0`, `u₄` on stages `2..5` annihilating `F₄`,
   `u₄ P(C) η = P(ξ)` for `P(0) = 0`, `deg P ≤ 4`, and `u₄ ᵥ* C = ξ • u₄`. `u₄ ≠ 0` since
   `u₄ C η = ξ ≠ 0` (`P = X`).
2. `open_ab (r := 4)` with `u = v`, `u' = u₄`: `restrH (v ᵥ* A) = κ • u₄` and
   `v ᵥ* C - c₆ • v = ρ • u₄` (on all of `Kⁿ`; TeX 829–832).
3. For `P` with `deg P ≤ 4`, `X² ∣ P`, put `Q = P'` (`deg Q ≤ 3`, `Q(0) = 0`). Then
   `J Q = P - P(0) = P` (`open_polyJ_derivative`), and `pair_A_aeval_sub_mem_F (m := 3)` gives
   `A Q(C) η - P(C) η ∈ F₄ ⊆ F₅` (TeX 833–834). Hence `v P(C) η = v A Q(C) η = (v ᵥ* A) ⬝ Q(C) η`.
   As `X ∣ Q`, `Q(C) η = C (R(C) η)` has first entry `c₁ (…) = 0`, so this equals
   `restrH (v ᵥ* A) ⬝ Q(C) η = κ u₄ Q(C) η = κ Q(ξ)` (opening, `deg Q ≤ 3`, `Q(0) = 0`).
   Also `u₄ P(C) η = P(ξ)` (`P(0) = 0`).
4. `differentiation K n T.c T.η u₄ v ξ κ c₆ ρ` (`D = C = diagonal c`, `z = η`, `χ = c₆`;
   `v ᵥ* (C - c₆ • 1) = v ᵥ* C - c₆ • v`): `κ = ρ = 0` (TeX 836–837).
5. So `restrH (v ᵥ* A) = 0` and `restrH (v ᵥ* C) = restrH (c₆ • v) = c₆ • v`. `prefix_eigen`
   (with `SupportedOn v 2 n`, `Annihilates v (F 2)` by monotonicity) gives `v = 0` (TeX 838–839).

### `six_finrank` (TeX 840)

Helper `six_finrank_of_rows`: if `W ≤ Kⁿ`, `m ≤ n`, and every row supported on stages `2..m` that
annihilates `W` is zero, then `m - 1 ≤ finrank W`. Proof: restriction map `φ : W → (S → K)`,
`S = {i : 1 ≤ i, i + 1 ≤ m}` (`card S = m - 1`). If `range φ ≠ ⊤`, a nonzero functional `f` on
`S → K` vanishes on the range (`Submodule.exists_le_ker_of_lt_top` or
`exists_dual_map_eq_bot_of_notMem`, as in `prefix_surj`); the row `vᵢ = f (single i 1)` (`i ∈ S`)
is supported on `2..m`, annihilates `W`, so is zero, so `f = 0`: contradiction. Then
`finrank (S → K) = finrank (range φ) ≤ finrank W`. Apply with `W = F₅`, `m = 6 ≤ n`
(`n ≥ 10`) and `six_eq_zero`.

### `surplus` (TeX 938–941)

`dim F₄ ≥ 3` (`finrank_F_ge`, `j = 4`). If `dim F₄ ≥ 4`: `F₄ < F₅` (`F_ne_F_succ`, `j = 4`,
`6 ≤ p`), so `dim F₅ ≥ 5`. If `dim F₄ = 3`: `F₁ = ⊥` (`F_one`) and the strict chain
`F₁ < F₂ < F₃ < F₄` (`F_ne_F_succ`) force `dim F_j = j - 1` for `j ≤ 4`; then `six_finrank`.
Second part: induction on `k ≥ 5` with `F_k < F_{k+1}` for `k + 2 ≤ p`.

### `fourteen_count`, `fourteen` (TeX 942–946)

`cut_E (k := 4) (ℓ := 5)` (`4 + 5 + 1 ≤ 10`): `dim E₅ + dim F̂₄ ≤ n`; `finrank_E (ℓ := 5)`:
`dim E₅ = 6 + dim F₅`; `surplus`: `dim F₅ ≥ 5`; `finrank_Fhat_ge (j := 4)`:
`4 + [b μ̂₁ ≠ 0] ≤ dim F̂₄ + 1`. `fourteen` follows by `omega`.

## 3. Gaps in the TeX

None found. Remarks (no repair needed):
* TeX 840 ("Hence `F₅` takes all values on the five stages `2, …, 6`", i.e. `dim F₅ ≥ 5`) needs
  `n ≥ 6`; it holds since `n ≥ 10` (`thm:count`, as already quoted at TeX 684).
* TeX 833–835: `v P(C) η = v A P'(C) η` uses `F₄ ⊆ F₅`, and `v A P'(C) η = κ u₄ P'(C) η` uses
  `P'(C) η ∈ H` (from `P'(0) = 0` and `c₁ = 0`), which the TeX states as `P'(0) = 0`.
* `cor:surplus`, case `dim F₄ = 3` (TeX 940): deducing `dim F_j = j - 1` for `j ≤ 3` uses the strict
  growth of `lem:growth` and `F₁ = 0`, not stated there but immediate.
