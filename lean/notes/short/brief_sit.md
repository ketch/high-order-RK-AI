# Brief: part sit (round 5; item 20 of PLAN.md, part): situations (i) and (iii)

Files you own: `lean/RKShort/SitMin.lean` (situation (i)) and `lean/RKShort/SitNoEig.lean`
(situation (iii)); blueprint `lean/notes/short/sit_blueprint.md`. Helper prefix `sit_`.

You import rounds 1–4 (frozen; all proved) and the shared, frozen `lean/RKShort/Situation.lean`
(supervisor): `structure Sit K n` with the data `A d z F p s0` and the facts of TeX 1151–1203 as
fields, `restrFrom`, `relAnn`. Read it first. Never edit it or any file you do not own.

TeX: `writeup/proof/short_proofs.tex` 1151–1179 (situations and facts (a)–(d)); read 1092–1126
(lem:typezero, whose part (a) is fact (b) in situation (iii)) and 580–754 for reflection and prefix.

Other agents use your statements at the same time, so **state them first, in this shape** (adjust
only with a reason; report every change). Since `Sit` has proof fields, write the constructions as
existence theorems (no `sorry` in definitions):

1. `IsMinimal.exists_sit` (situation (i)): `[CharZero K]`, `T : GTab K n`, `hT : T.IsMinimal p`
   (add `hp : 2 ≤ p` or similar only if needed) ⊢
   `∃ S : Sit K n, S.p = p ∧ S.s0 = 1 ∧ S.A = T.A ∧ S.d = T.c ∧ S.z = T.η ∧ ∀ k, S.F k = T.F k`.
   Facts: (a) `col_eigen_eq_zero` and `eq_pair` (b annihilates `F_k`, `k ≤ p - 1`);
   (b) `prefix_eigen` (`restrFrom 1 = restrH`); (c) pairing with `b`; (d) the rows `b C^a`,
   `a ≤ 3`, with their first entry set to zero (`lem:sep` for independence: needs `p ≥ 7`, which
   `k + 5 ≤ p`, `5 ≤ k` give); growth `F_ne_F_succ`; `resid` from `μ_{j+1} η ∈ F_{j+1}`;
   `delta` is `A η - C η = 0`.
2. `IsMinimal.exists_sit_noEig` (situation (iii)): `[CharZero K]`, `hT : T.IsMinimal p`,
   `hb : T.b ᵥ* T.muHat 1 ≠ 0`, `hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0` ⊢
   `∃ S : Sit K n, S.p = p ∧ S.s0 = 0 ∧ ∀ k, finrank K (S.F k) = finrank K (T.Fhat k)`.
   Use `A' = Π Aᵀ Π` (`T.Aᵀ.submatrix Fin.rev Fin.rev`, as in `GTab.refl`), `d = 1 - c ∘ rev`,
   `z = b ∘ rev`, `F k = (T.Fhat k).map (reflVec n)`. Facts: (a) via `row_eigen_eq_zero` and pairing
   `F̂_k` with `η`; (b) as in part (a) of the proof of lem:typezero (TeX 1104): `u δ = 0` gives
   `d_r`-type alternatives, then `hker` or `col_eigen_eq_zero`; (c) pairing with `η`; (d) rows
   `ηᵀ C^a Π`, `a ≤ 3`; growth `Fhat_ne_Fhat_succ`; `resid` from the row identity
   `(j+1) b (I-C)^j A - b (I-C)^(j+1) ∈ F̂_{j+1}` (row polynomial zero, `mem_Fhat_iff`); `delta` is
   `b μ̂₁ ∈ F̂_1` reflected. Expose more in the conclusion if part tz needs it (e.g. the explicit
   `S.A`, `S.d`, `S.z`, `S.F`); ask the supervisor first.

## Phases

1. Blueprint + compiling skeletons (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_sit RKShort.SitMin <cores>` and `RKShort.SitNoEig` (`lake
   build`). Then **stop and report** the statements (under 250 words) and wait for the go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem, final report (files,
   what is proved, axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_sit`, cores given in your prompt.
