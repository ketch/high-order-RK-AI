# Brief: part ninea (round 4; item 18 of PLAN.md, first half): thm:nine, Steps 1–3 up to the case split

Files you own: `lean/RKShort/NineSetup.lean`, blueprint `lean/notes/short/ninea_blueprint.md`.
Helper prefix `ninea_`. You import rounds 1–3 (frozen; all proved), in particular `RKShort.Cut`
(`eq:cut-E`, `eq:cut-F`, `finrank_add_finrank_le_of_orth`), `RKShort.Pair` (`HasOrder.eq_pair`),
`RKShort.Sep`, `RKShort.Growth`, `RKShort.Count`, `RKShort.Reflect`, `RKShort.Opening`,
`RKShort.OpeningCor` (`opening`, `cor_g`, `open_exists_col`), `RKShort.Support`; and two round-4 files
written at the same time by other agents: `RKShort/Six.lean` (part six: `IsMinimal.six_eq_zero`,
`IsMinimal.six_finrank`, see `brief_six.md`) and `RKShort/EndOpening.lean` (part eight:
`IsMinimal.end_opening`, `end_exists_row`, `end_row_poly`, `orthTo_wt01_comp`, see `brief_eight.md`).
Until their skeletons are accepted (the supervisor will tell you), use `sorry`'d stand-ins with prefix
`ninea_stand_` of the shape their briefs give; then switch to their names. Never edit their files.

TeX: `writeup/proof/short_proofs.tex` 845–889 (thm:nine through "Both cases are unchanged by the
reflection"); read 580–841 first.

Part nineb (the two cases and the theorem, file `NineCases.lean`) uses your statements at the same
time, so **state them first, in this shape** (adjust only with a reason; report every change). For
`T : GTab K n`, `[CharZero K]`, `hT : T.IsMinimal 9`, `hn : n = 12`:

1. `IsMinimal.nine_D1` (Step 1, TeX 851–857): `T.b ᵥ* T.muHat 1 = 0`.
2. `IsMinimal.nine_dims`: `∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j` and the same for
   `T.Fhat j` (TeX 847–849, 859–860), so that `opening`, `six_eq_zero` and the `end_*` lemmas apply.
3. `IsMinimal.nine_setup` (Steps 2–3, TeX 859–889): there are `ξ ξ' : K` and `x v : Fin 12 → K`
   (or `Fin n`) with: `ξ = c₄ = c₅`, `ξ ≠ 0`; `ξ' = c₈ = c₉`, `ξ' ≠ 1`; `x ∈ E_3`, `x` vanishes on
   stages `1..5`, `x − g(C)η ∈ F_3` with `g = derivative ((X * (X - C ξ))^2)`, `x₆ ≠ 0`;
   `v ∈ Ê_3`, `v` vanishes on stages `8..12`, `v − b ω(C) ∈ F̂_3` with
   `ω = derivative (((1 - X) * (X - C ξ'))^2)`, `v₇ ≠ 0`; and `a₇₆ = 0 ∨ c₆ = c₇` (stages from 1;
   indices one less). Choose the packaging (a structure is fine) and say why.
4. Optional, only if cheap: eq:square (TeX 877–881), `v ⬝ᵥ (A^2 *ᵥ x) = -ang (σ² ϑ²)` and, over `ℝ`,
   that it is negative (`RKShort.Algebra.AngReal.ang_eq_integral`).

Notes from the TeX: Step 1 counts the extra row `e₁ᵀ` in eq:cut-F; Step 3 uses `tJ − Jt = J²` and
`eq:pair` to get `v(CA − AC − A²)x = 0`, then `vA²x = 0` by supports, so only `a₇₆` contributes;
`x₆ ≠ 0` "by reflection" means applying the argument for `v₇ ≠ 0` to the reflected tableau (stage `i`
↦ `13 − i`), or a direct column argument; choose and document.

## Phases

1. Blueprint + compiling skeleton (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_ninea RKShort.NineSetup <cores>` (a `lake build`). Then **stop
   and report** the statements (under 250 words) and wait for the supervisor's go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem (expect `sorryAx` from
   parts six and eight while their proofs are unfinished), final report (files, what is proved,
   axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_ninea`, cores given in your prompt.
