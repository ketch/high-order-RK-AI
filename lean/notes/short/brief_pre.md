# Brief: part pre (round 3; item 14 of PLAN.md): lem:prefix

Files you own: `lean/RKShort/Prefix.lean`, blueprint `lean/notes/short/pre_blueprint.md`. Helper
prefix `pre_`. You import rounds 1–2 (frozen; all proved), in particular `RKShort.Minimal`
(`IsMinimal`, `eta_first_ne`, `c_first`, `row_eigen_eq_zero` = cor:common-eigenvectors,
`second_stage`, `mu_two_second` = eq:second-stage), `RKShort.Pair` (`F_apply_zero`, `pair_F_mono`,
`mem_F_iff`), `RKShort.Cut` (closure of `F` under `A`, `C`), `RKShort.Count`; and the shared
definitions `lean/RKShort/Support.lean` (frozen: `SupportedOn v a b` with TeX stage numbers from 1,
`restrH`, `Annihilates`). Never edit those files.

TeX: `writeup/proof/short_proofs.tex` 627–661 (read 335–414 for minimal tableaux).

Part open (`lem:opening`, `cor:g`, `cor:five-stage-orthogonality`, file `Opening.lean`) runs at the
same time and uses your statements, so **state them first, in this shape** (rename or adjust only with
a reason; report any change):

For `T : GTab K n`, `[CharZero K]`, `hT : T.IsMinimal p`:

1. `IsMinimal.prefix_eigen` (TeX 642–650, first paragraph of the proof, used again in
   `lem:opening` Step 2): `u` with `SupportedOn u 2 n` (first entry zero), `Annihilates u (T.F 2)`,
   `restrH (u ᵥ* T.A) = 0`, `restrH (u ᵥ* T.C) = lam • u` ⟹ `u = 0`.
2. `IsMinimal.prefix_eq_zero` (TeX 639): for `1 ≤ r ≤ n`, `SupportedOn u 2 r` and
   `Annihilates u (T.F r)` ⟹ `u = 0`.
3. `IsMinimal.prefix_surj` (TeX 640): for `1 ≤ r ≤ n`, every assignment of values at stages
   `2, …, r` is attained by a column of `F_r`:
   `∀ y : Fin n → K, ∃ x ∈ T.F r, ∀ i : Fin n, 2 ≤ (i : ℕ) + 1 → (i : ℕ) + 1 ≤ r → x i = y i`.
4. `IsMinimal.prefix_next` (TeX 640–641): for `r < n`, the rows supported on stages `2, …, r+1` that
   annihilate `F_r` form a space of dimension at most one (state: `∃ u₀, ∀ u, SupportedOn u 2 (r+1)
   → Annihilates u (T.F r) → ∃ a : K, u = a • u₀`), and a nonzero one has a nonzero entry at stage
   `r + 1` (index `⟨r, _⟩`).

Also useful for part open (add if cheap, as public lemmas): a column `x ∈ T.F r` with `1 ≤ r ≤ n`
that vanishes at stages `2, …, r` is zero... **only if true**: check this against the TeX first (TeX
696 uses "a column in `F_4` is determined by its entries at stages 2,3,4" when `dim F_4 = 3`; with
`dim F_r = r - 1` this follows from (3) by counting dimensions). State it with the hypothesis
`finrank K (T.F r) = r - 1` (or `+ 1` form) if that is what it needs.

Check which hypotheses the TeX uses tacitly (`p ≥ ?`, `n ≥ 2`, `η₁ ≠ 0`, `c₁ = 0`); keep only what the
proof needs and document each in the docstring.

## Phases

1. Blueprint + compiling skeleton (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_pre RKShort.Prefix <cores>` (a `lake build`, so part open can
   import your `.olean`). Then **stop and report** the statements (under 250 words) and wait for the
   supervisor's go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem, final report (files,
   what is proved, axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_pre`, cores given in your prompt.
