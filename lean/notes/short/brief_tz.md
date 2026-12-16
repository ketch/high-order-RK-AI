# Brief: part tz (round 5; items 19–20 of PLAN.md, part): lem:typezero, thm:general, thm:higher

Files you own: `lean/RKShort/TypeZero.lean`, `lean/RKShort/General.lean` (thm:general) and
`lean/RKShort/Higher.lean` (thm:higher); blueprint `lean/notes/short/tz_blueprint.md`. Helper prefix
`tz_`.

You import rounds 1–4 (frozen; all proved) — in particular `Count`, `Growth`, `End` (lem:end),
`Reflect`, `EndOpening` (`finrank_refl_F`), `Six` (`surplus`), `Opening`/`OpeningCor`/`Prefix` (the
template for lem:typezero), `Algebra.Differentiation` — and round-5 files written at the same time by
other agents, whose statements are fixed in their briefs: `SitMin.lean`, `SitNoEig.lean` (part sit:
`IsMinimal.exists_sit`, `IsMinimal.exists_sit_noEig`, see `brief_sit.md`), `SitEig.lean` (part sit2:
`IsMinimal.exists_sit_eig`, `brief_sit2.md`), `Two.lean` (part two: `Sit.two`, `brief_two.md`), and
the frozen `Situation.lean` (supervisor). Until their skeletons are accepted (the supervisor will tell
you), use `sorry`'d stand-ins with prefix `tz_stand_` of the shapes in those briefs; then switch.
Never edit files you do not own.

TeX: `writeup/proof/short_proofs.tex` 1076–1126 (thm:general, lem:typezero), 1128–1149 and 1318–1325
(thm:higher and its count); read 580–946 first.

## Targets (state first, in this shape; report every change)

For `T : GTab K n`, `[CharZero K]`:

1. `IsMinimal.typezero` (lem:typezero, TeX 1094–1126): `hT : T.IsMinimal p`, `hp : 9 ≤ p`,
   `hb : T.b ᵥ* T.muHat 1 ≠ 0`, `hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0` ⊢
   `5 ≤ finrank K (T.Fhat 4)`. The TeX proof is lem:opening + lem:six with indices lowered by one, in
   transposed and reversed coordinates (situation (iii)); you may work in those coordinates (using
   `exists_sit_noEig` or your own construction) or directly with rows of `T`; choose and say why.
2. `IsMinimal.general` (thm:general, TeX 1080–1092): `hT : T.IsMinimal p`, `hp : 11 ≤ p` ⊢
   `(3 * p + 1) / 2 ≤ n` (that is, `⌈3p/2⌉ ≤ n`). Corollaries `HasOrder.general` and
   `classical_general` as in `Count.lean`.
3. `IsMinimal.higher_even` (thm:higher, p = 2q ≥ 12): `5 * q ≤ n + 11`; `IsMinimal.higher_odd`
   (p = 2q + 1 ≥ 11): `5 * q ≤ n + 8`. Corollaries `HasOrder.higher_*`, `classical_higher_*`.
   The count (TeX 1318–1325): `dim F_k ≥ 2k − 5` and `dim F̂_k ≥ 2k − 5` (`≥ 2k − 4` in situation
   (iii)) for `5 ≤ k ≤ q`, from `surplus` (k = 5; via the reflection when `b μ̂₁ = 0`), `typezero`,
   `Fhat_ne_Fhat_succ`, and `Sit.two` in the situation that fits (`exists_sit` for `T` or its
   reflection, `exists_sit_eig`, `exists_sit_noEig`); then `eq:cut-E`, `lem:sep`, `lem:end`.

## Phases

1. Blueprint + compiling skeletons (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_tz RKShort.Higher <cores>` (and the other two modules). Then
   **stop and report** the statements (under 250 words) and wait for the go-ahead.
2. After the go-ahead: proofs (start with `typezero`, which depends on nothing new), build,
   `#print axioms` of every public theorem (expect `sorryAx` from parts still in progress), final
   report (files, what is proved, axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_tz`, cores given in your prompt.
