# Brief: part open (round 3; item 15 of PLAN.md): lem:opening, cor:g, cor:five-stage-orthogonality

Files you own: `lean/RKShort/Opening.lean` (split into `Opening.lean` and `OpeningCor.lean` if it
grows past about 600 lines), blueprint `lean/notes/short/open_blueprint.md`. Helper prefix `open_`.
You import rounds 1–2 (frozen; all proved): `RKShort.Minimal`, `RKShort.Pair`
(`colPoly`, `rowPoly`, `col_sub_aeval_mem_F`, `row_sub_aeval_mem_Fhat`, `mem_F_iff`, `mem_Fhat_iff`,
`HasOrder.eq_pair`, `F_apply_zero`), `RKShort.Sep` (`colPoly_unique`, `exists_polyE`, `finrank_E`,
`exists_polyEhat`), `RKShort.Count` (`IsMinimal.count_even`, giving `n ≥ 10` for `p ≥ 8`), the shared
definitions `lean/RKShort/Support.lean` (frozen: `SupportedOn v a b` with TeX stage numbers from 1,
`restrH`, `Annihilates`), and `lean/RKShort/Prefix.lean` (part pre, running at the same time; see
below). Never edit those files.

TeX: `writeup/proof/short_proofs.tex` 627–754 (read 335–473 for minimal tableaux, `eq:pair` and
`lem:sep`). This is the hardest item of the round: plan the proof in small lemmas (one per Step of
the TeX proof, and one for `eq:ab`, `eq:diag`, `eq:nu`, `eq:two`).

## `lem:prefix` (part pre)

Part pre states, in `RKShort/Prefix.lean` (`T : GTab K n`, `[CharZero K]`, `hT : T.IsMinimal p`):
`IsMinimal.prefix_eigen` (a row with first entry zero annihilating `F_2`, with `restrH (u ᵥ* A) = 0`
and `restrH (u ᵥ* C) = lam • u`, is zero), `IsMinimal.prefix_eq_zero` (a row on stages `2..r`
annihilating `F_r` is zero, `1 ≤ r ≤ n`), `IsMinimal.prefix_surj` (`F_r` attains every assignment
at stages `2..r`), `IsMinimal.prefix_next` (rows on stages `2..r+1` annihilating `F_r` form a space of
dimension ≤ 1; a nonzero one is nonzero at stage `r+1`), and possibly a lemma that, when
`dim F_r = r − 1`, a column of `F_r` vanishing at stages `2..r` is zero. Until its skeleton compiles
(the supervisor will tell you), write what you need as `sorry`'d stand-ins in your own file, prefix
`open_stand_`, with the same shape; then switch to part pre's names and delete the stand-ins. Report
any statement you need that part pre does not provide.

## Targets (`T : GTab K n`, `[CharZero K]`, `hT : T.IsMinimal p`, `8 ≤ p`, `dim F_j = j − 1` for `1 ≤ j ≤ 4`)

1. **`lem:opening`** (666–720): `c_4 = c_5 =: ξ ≠ 0` (indices `⟨3,_⟩`, `⟨4,_⟩`; `n ≥ 10` from
   `count_even`, or state `5 ≤ n` as a derived fact); rows `u₄` supported on stages `2..5`
   annihilating `F_4`, and `u₃` on stages `2..4` annihilating `F_3`, each unique up to a factor
   (every row with the same support and annihilation property is a multiple); after scaling, for
   every polynomial `P` with `P(0) = 0`: `u₄ ⬝ᵥ (aeval T.C P *ᵥ T.η) = P.eval ξ` (`deg P ≤ 4`) and
   `u₃ ⬝ᵥ (aeval T.C P *ᵥ T.η) = (RK.polyJ P).eval ξ` (`deg P ≤ 3`; `RK.polyJ P` is `∫₀ᵗ P`); and
   `u₄ ᵥ* T.C = ξ • u₄`. Choose how to package the "after scaling" existence (e.g. `∃ ξ u₄ u₃, …`)
   and the dimension hypotheses (natural subtraction: `finrank K (T.F j) + 1 = j`).
2. **`cor:g`** (722–734): a nonzero `x ∈ T.E 3` vanishing on stages `1..5` has, up to a nonzero
   factor, the polynomial `g = (ϑ²)'`, `ϑ = t(t − ξ)`: for every `P` with `natDegree ≤ 3` and
   `x − aeval T.C P *ᵥ T.η ∈ T.F 3`, `∃ a ≠ 0, P = a • derivative ((X * (X - C ξ))^2)`.
3. **`cor:five-stage-orthogonality`** (736–754): for `v ∈ T.Ehat k` supported on stages `1..5`
   with row polynomial `ω` (`natDegree ω ≤ k` and `v − b ω(...) ∈ F̂_k` in the form of
   `row_sub_aeval_mem_Fhat`), if `k + 4 ≤ p − 1`, then `ang (ω * (X * (X - C ξ)) * r) = 0` for all
   `r` with `natDegree r ≤ 2`.

Where the statements mention ξ, it must be the same ξ as in `lem:opening` (state the corollaries with
the conclusion of `lem:opening` as hypotheses, or inside one theorem; your choice, with a reason).
Rows "on `H`" (TeX 630): products such as `u_j A` on `H` are `restrH (u ᵥ* T.A)`.

## Phases

1. Blueprint + compiling skeleton (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_open RKShort.Opening <cores>`. Then **stop and report** the
   statements (under 250 words) and wait for the supervisor's go-ahead.
2. After the go-ahead: sync part pre's `Prefix.lean` from the local tree when the supervisor says it
   is ready, then proofs, build, `#print axioms` of every public theorem (expect `sorryAx` from part
   pre while its proofs are unfinished), final report (files, what is proved, axioms, gaps in the
   TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_open`, cores given in your prompt.
