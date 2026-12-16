# Brief: part sit2 (round 5; item 20 of PLAN.md, part): situation (ii)

Files you own: `lean/RKShort/SitEig.lean` (split off a `MoveStage.lean` for the change of coordinates
if it grows), blueprint `lean/notes/short/sit2_blueprint.md`. Helper prefix `sit2_`.

You import rounds 1–4 (frozen; all proved) — in particular `RKShort.Delete` (`GTab.conj`,
`conj_word`, `conj_dot_word`), `RKShort.Minimal`, `RKShort.End` (`cnt_Fhat_orth_eigen`, `end_b`),
`RKShort.Reflect` — and the shared, frozen `lean/RKShort/Situation.lean` (supervisor): `structure Sit
K n`, `restrFrom`, `relAnn`. Read it first. Never edit it or any file you do not own.

TeX: `writeup/proof/short_proofs.tex` 1151–1179, especially situation (ii) (1156–1157) and "The first
stage" (1166); read 1092–1126 and 335–414 (minimal tableaux, change of coordinates) first.

## Target (state first, in this shape; adjust only with a reason and report every change)

`IsMinimal.exists_sit_eig` (situation (ii)): `[CharZero K]`, `T : GTab K n`, `hT : T.IsMinimal p`,
`hb : T.b ᵥ* T.muHat 1 ≠ 0`, `x ≠ 0`, `T.A *ᵥ x = 0`, `T.C *ᵥ x = x` ⊢
`∃ S : Sit K n, S.p = p ∧ S.s0 = 1 ∧ ∀ k, finrank K (S.F k) = finrank K (T.Fhat k)`.

Route (TeX 1156–1157): let `j` be the first index with `x j ≠ 0`; the matrix `M` = identity with
column `j` replaced by `x` is lower triangular, invertible and commutes with `C` (all stages where `x`
is nonzero have node 1); conjugate (`A ↦ M⁻¹ A M`, `η ↦ M⁻¹ η`, `b ↦ b M`): column `j` of the new `A`
is zero, so moving stage `j` to the end (the other stages in order) keeps `A` strictly lower
triangular. The result `T'` is a `GTab K n` with `HasOrder p` (hence minimal: same `n`), the same
`finrank (Fhat k)` for all `k`, `b' μ̂₁' ≠ 0`, and `A' e_n = 0`, `C' e_n = e_n`. Then transpose and
reverse `T'` as in situation (iii) (`A'' = Π A'ᵀ Π`, `d = 1 - c' ∘ rev`, `z = b' ∘ rev`,
`F k = (T'.Fhat k).map (reflVec n)`), with `s0 = 1`: `d_1 = 1 - c'_n = 0`, `z_1 = b'_n ≠ 0`
(`b_last_ne`), and the columns of `F k` vanish at stage 1 because the rows of `F̂'_k` annihilate
`e_n` (`cnt_Fhat_orth_eigen`). Fact (b) is the (i)/(ii) argument of TeX 1176: the columns
`w(A'', D) z` with `|w| ≥ 1` span `{y : y₁ = 0}` (from `span_rows` of `T'`). Facts (a), (c), (d),
growth, `resid`, `delta` as in situation (iii) (see `brief_sit.md`, item 2; part sit proves that one
in `SitNoEig.lean` at the same time — you may not import its proofs, but you may ask the supervisor to
have shared lemmas made public there).

Expose intermediate results as public lemmas if they are natural (e.g. the moved tableau `T'` with
its properties as an existence theorem), with docstrings and TeX lines.

## Phases

1. Blueprint + compiling skeleton (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_sit2 RKShort.SitEig <cores>` (a `lake build`). Then **stop and
   report** the statements (under 250 words) and wait for the go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem, final report (files,
   what is proved, axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_sit2`, cores given in your prompt.
