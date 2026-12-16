# Brief: part six (round 4; item 17 of PLAN.md): lem:six, cor:surplus, eq:fourteen

Files you own: `lean/RKShort/Six.lean`, blueprint `lean/notes/short/six_blueprint.md`. Helper prefix
`six_`. You import rounds 1–3 (frozen; all proved): `RKShort.Opening`, `RKShort.OpeningCor`
(`IsMinimal.opening`), `RKShort.Prefix` (`prefix_eigen`, `prefix_surj`, ...), `RKShort.Growth`,
`RKShort.Count`, `RKShort.Algebra.Differentiation` (`differentiation : DifferentiationStatement K`,
which is lem:differentiation, TeX 803–820), `RKShort.Support`. Never edit their files.

TeX: `writeup/proof/short_proofs.tex` 822–841 (lem:six), 936–946 (cor:surplus, eq:fourteen); read
627–754 (prefix, opening) first.

Parts ninea and nineb (thm:nine) use your statements at the same time, so **state them first, in this
shape** (adjust only with a reason, and report every change). For `T : GTab K n`, `[CharZero K]`,
`hT : T.IsMinimal p`:

1. `IsMinimal.six_eq_zero` (lem:six, first sentence): with `hp : 8 ≤ p` and
   `hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j` (the hypotheses of `IsMinimal.opening`),
   a row `v` with `SupportedOn v 2 6` and `Annihilates v (T.F 5)` is zero.
2. `IsMinimal.six_finrank` (lem:six, second sentence): under the same hypotheses,
   `5 ≤ finrank K (T.F 5)`. (Check whether the TeX's "so" needs `n ≥ 6`; `n ≥ 10` holds by
   `count_even`.)
3. `IsMinimal.surplus` (cor:surplus): `8 ≤ p → 5 ≤ finrank K (T.F 5)`, and
   `∀ k, 5 ≤ k → k + 1 ≤ p → k ≤ finrank K (T.F k)`.
4. `IsMinimal.fourteen` (eq:fourteen, TeX 942–946): `T.IsMinimal 10 → 14 ≤ n`.

The proof of lem:six (TeX 826–840): on `H`, `restrH (v ᵥ* A) = κ • u₄` and
`v ᵥ* C - c₆ • v = ρ • u₄` (rows on stages `2..5` annihilating `F_4`, so multiples of `u₄` by the
uniqueness in `opening`); `P(C)η - A P'(C)η ∈ F_4` for `P ∈ t²ℙ₂`; then `differentiation` with
`D = C`, `z = η`; then `prefix_eigen`.

## Phases

1. Blueprint + compiling skeleton (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_six RKShort.Six <cores>` (a `lake build`). Then **stop and
   report** the statements (under 250 words) and wait for the supervisor's go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem, final report (files,
   what is proved, axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_six`, cores given in your prompt.
