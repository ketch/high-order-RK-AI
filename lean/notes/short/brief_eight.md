# Brief: part eight (round 4; item 16 of PLAN.md): thm:eight, and the opening at the last stages

Files you own: `lean/RKShort/EndOpening.lean` (shared with parts ninea and nineb, see below) and
`lean/RKShort/Eight.lean`; blueprint `lean/notes/short/eight_blueprint.md`. Helper prefix `eight_`.
You import rounds 1–3 (frozen; all proved): in particular `RKShort.Count` (`count_even`), `RKShort.Growth`,
`RKShort.Reflect` (`GTab.refl`, `refl_isMinimal`, `refl_D1`, `map_Ehat_refl`, `map_Fhat_refl`,
`reflExpr`, `colPoly_reflExpr`, `rowPoly_reflExpr`), `RKShort.Opening`, `RKShort.OpeningCor`
(`IsMinimal.opening`, `cor_g`, `five_stage_orth`, `open_exists_col`), `RKShort.Sep`,
`RKShort.Algebra.Order8` (`order8_closing : Order8ClosingStatement K`), `RKShort.Algebra.Orth`
(`pi3`, `OrthTo`, `wt01`). Never edit their files.

TeX: `writeup/proof/short_proofs.tex` 756–795 (thm:eight); read 580–754 (reflection, opening) first.

## 1. `EndOpening.lean`: lem:opening and cor:g at the last stages (by reflection)

Parts ninea and nineb (thm:nine) use this file at the same time, so **state it first, in this shape**
(adjust only with a reason, and report every change). For `T : GTab K n`, `[CharZero K]`,
`hT : T.IsMinimal p`, `hp : 8 ≤ p`, `hD : T.b ᵥ* T.muHat 1 = 0` (D(1)), and the reflected dimension
hypothesis `hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.Fhat j) + 1 = j` (or a weaker sufficient one,
e.g. `finrank K (T.Fhat 4) = 3`, if you can derive the rest; say so):

1. `IsMinimal.end_opening`: `10 ≤ n` and `c` at TeX stages `n-3`, `n-4` (indices `n-4`, `n-5`) are
   equal to some `ξ' ≠ 1` (the reflected `c₄ = c₅ = ξ ≠ 0`; reflected stage `i` is stage `n+1-i`).
2. `IsMinimal.end_exists_row`: there is `v ∈ T.Ehat 3`, `v ≠ 0`, vanishing on the last five stages
   (`SupportedOn v 1 (n-5)`).
3. `IsMinimal.end_row_poly` (reflected cor:g): with `hξ'` fixing `ξ'` as `c` at index `n-4`, every
   `v ∈ T.Ehat 3`, `v ≠ 0`, vanishing on the last five stages, with row polynomial `ω`
   (`ω.natDegree ≤ 3`, `v - T.b ᵥ* aeval T.C ω ∈ T.Fhat 3`) has
   `∃ a ≠ 0, ω = a • derivative (((1 - X) * (X - C ξ'))^2)`.
4. `orthTo_wt01_comp` (or similar): `OrthTo wt01 k f ↔ OrthTo wt01 k (f.comp (1 - X))` (the weight
   `t(1-t)` and `⟨·⟩` are symmetric under `t ↦ 1 - t`).

Add other public lemmas that nine will need if cheap, e.g. how `GTab.refl` acts on `c` and `A`
entries (`(T.refl hD).c i = 1 - T.c i.rev`; these may already be `rfl`).

## 2. `Eight.lean`: thm:eight (TeX 763–795)

* `IsMinimal.eight`: `T.IsMinimal 8 → 11 ≤ n` (over any field of characteristic 0).
* Corollaries as in `Count.lean`: `HasOrder.eight` (`T : GTab K s`, `T.HasOrder 8 → 11 ≤ s`) and
  `classical_eight` (`RK.StrictLower M`, `RK.MCaterpillarOrder M b 8 → 11 ≤ s`).

Suggested route (TeX 768–795): `count_even` with `n = 10` forces D(1) and `dim F_4 = 3`, hence
`dim F_j = j - 1` for `j ≤ 4` (lem:growth); the same for the reflection (`refl_isMinimal`), which
gives the reflected dimension hypothesis. Prove a "half" lemma for any minimal order-8 tableau with
`n = 10`: `OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C ((1 + ξ') / 2)))` with `ξ = c₄`,
`ξ' = c₇` (from `end_row_poly`, `five_stage_orth`, and `X(X-ξ)·(σ²)'` = a multiple of
`t(1-t)` times the cubic). Apply it to `T` and to `T.refl hD` (whose `ξ, ξ'` are `1 - ξ'`, `1 - ξ`),
use `orthTo_wt01_comp`, and close with `order8_closing`. Check the TeX's arithmetic as you go.

## Phases

1. Blueprint + compiling skeleton of both files (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_eight RKShort.EndOpening <cores>` (a `lake build`) and
   `RKShort.Eight`. Report `EndOpening` first and quickly (nine waits for it), then **stop** and
   report all statements (under 250 words); wait for the supervisor's go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem, final report (files,
   what is proved, axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_eight`, cores given in your prompt.
