# Brief: part nineb (round 4; item 18 of PLAN.md, second half): thm:nine, the two cases and the theorem

Files you own: `lean/RKShort/NineCases.lean` and `lean/RKShort/Nine.lean`, blueprint
`lean/notes/short/nineb_blueprint.md`. Helper prefix `nineb_`. You import rounds 1–3 (frozen; all
proved), in particular `RKShort.Pair` (`HasOrder.eq_pair`, `rowPoly`, `row_sub_aeval_mem_Fhat`),
`RKShort.Reflect` (`GTab.refl`, `refl_isMinimal`, `refl_D1`), `RKShort.OpeningCor`
(`five_stage_orth`), `RKShort.Algebra.Orth` (`pi3`, `pi4`, `OrthTo`, `wt01`), `RKShort.Algebra.Order9`
(`quartic_fact`, `order9_case_a76 : Order9CaseA76Statement K`, `order9_case_c67 :
Order9CaseC67Statement K`), `RKShort.Bridge`, `RKShort.Minimal` (`exists_isMinimal`); and round-4
files written at the same time by other agents: `RKShort/NineSetup.lean` (part ninea:
`IsMinimal.nine_D1`, `nine_dims`, `nine_setup`, see `brief_ninea.md`) and `RKShort/EndOpening.lean`
(part eight: `orthTo_wt01_comp` and the `end_*` lemmas, see `brief_eight.md`). Until their skeletons
are accepted (the supervisor will tell you), use `sorry`'d stand-ins with prefix `nineb_stand_` of the
shape their briefs give; then switch to their names. Never edit their files.

TeX: `writeup/proof/short_proofs.tex` 889–925 (the two cases); read 580–889 first.

## Targets

1. **A "half" lemma for each case** (for any `T` with the conclusions of `nine_setup`; `hT :
   T.IsMinimal 9`, `n = 12`):
   * case `a₇₆ = 0` (TeX 898–904): `vA ∈ Ê_4` is supported on stages `1..5` with row polynomial
     `J^*ω = −σ²`, so by `five_stage_orth` (k = 4):
     `OrthTo wt01 2 ((X - 1) * (X - C ξ')^2 * (X - C ξ))`;
   * case `c₆ = c₇ = z` (TeX 906–925): `v(C − zI) ∈ Ê_4` is supported on stages `1..5` with row
     polynomial `(t − z)ω`, so
     `OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C z) * (X - C ((1 + ξ') / 2)))`.
   Check the constant factors (`X(X−ξ)·(σ²)'` versus `wt01` times the quartic).
2. **Reflection** (TeX 889, "Both cases are unchanged by the reflection"): apply the half lemma to
   `T.refl hD` (D(1) from `nine_D1`; minimal by `refl_isMinimal`), whose data are `(1 − ξ', 1 − ξ)`,
   `ã₇₆ = a₇₆`, `c̃₆ = 1 − c₇`, `c̃₇ = 1 − c₆`; substitute `t ↦ 1 − t` (`orthTo_wt01_comp`) to get
   the second polynomial of each case (`t(t−ξ)²(t−ξ')`, resp. `(t−ξ)(t−ξ')(t−z)(t−ξ/2)`, up to sign).
   Note that `nine_setup` for the reflection gives *some* `x̃, ṽ`; its `ξ̃, ξ̃'` are determined by the
   `c` entries, so they equal `1 − ξ'`, `1 − ξ`.
3. **`IsMinimal.nine`** (thm:nine): `T.IsMinimal 9 → 13 ≤ n` over any field of characteristic 0
   (`count_odd` gives `n ≥ 12`; for `n = 12` close with `order9_case_a76` / `order9_case_c67`).
   Corollaries as in `Count.lean`: `HasOrder.nine` (`T.HasOrder 9 → 13 ≤ s`) and `classical_nine`
   (`RK.StrictLower M`, `RK.MCaterpillarOrder M b 9 → 13 ≤ s`).

## Phases

1. Blueprint + compiling skeleton (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_nineb RKShort.Nine <cores>` (a `lake build`). Then **stop and
   report** the statements (under 250 words) and wait for the supervisor's go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem (expect `sorryAx` from
   the other round-4 parts while their proofs are unfinished), final report (files, what is proved,
   axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_nineb`, cores given in your prompt.
