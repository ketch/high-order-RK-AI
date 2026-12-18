# Blueprint: DIRK lower bounds in Lean (FINDINGS 58)

Date: 2026-12-18. Source: `writeup/proof/dirk_bounds.tex` (TeX line numbers below), checked in
`realization/checks/dirk_note/` and `realization/checks/dirk_lower/CHECK.md`. Lean folder: `lean/RKShort/Dirk/`
(library `RKShort`, namespace `RKShort`, structure `DTab`, helper prefix `dk_`). Field: every field `K` of
characteristic 0. Stages are `Fin n`, 0-based (the TeX's stage 1 is index `0`).

Targets (public, frozen after the check):

| Lean | TeX |
|---|---|
| `DTab.HasOrder.main_even`: `p = 2q ≥ 12 → 5q ≤ n + 15` | `thm:main` (49–51) |
| `DTab.HasOrder.main_odd`: `p = 2q + 1 ≥ 13 → 5q ≤ n + 12` | `thm:main` |
| `DTab.HasOrder.low_odd` (`3q ≤ n + 2`, `p = 2q+1`, `q ≥ 2`), `low_even` (`3q ≤ n + 4`, `p = 2q`, `q ≥ 3`), `low_small` (`n ≥ 1, 1, 2, 3` for `p = 1..4`) | `thm:low` (45–47) |
| `dirk_main_even`, `dirk_main_odd`, `dirk_low_odd`, `dirk_low_even`, `dirk_low_small`: the same for `M` with `RK.LowerTri M`, `c = M𝟙`, and `RK.MCaterpillarOrder M b p`; `dk_mHasOrder_cat` gives them from `RK.MHasOrder` | |

`thm:super` (p^{3/2}), `thm:quad` (Zhang) and `rem:zeros` are not targets of this brief.

## A. Definitions (`Defs.lean`, compiled, no sorry)

* `RK.LowerTri M := ∀ i j, i < j → M i j = 0` (stated in `Dirk/Defs.lean` in namespace `RK`, next to the use;
  `RK.StrictLower.lowerTri`). I may not edit `RKBound/Matrix.lean`; the supervisor can move it there later.
* `DTab K n`: fields `A, c, η, b, lowerTri`. **No `A η = C η`** (TeX 93). `C = diagonal c`, `letter`, `word`, `col`
  copied from `GTab`. `HasOrder p`: `b w η = 1/γ(τ_w)` for `|w| + 1 ≤ p` (same as `GTab.HasOrder`).
* `E k = span {w η : |w| ≤ k}`. **`F k = col (exprLE K k ⊓ ker colPoly)`**: exactly the TeX's definition (columns with an
  expression of length ≤ k with polynomial zero), using RKShort's tableau-independent `exprLE`, `colPoly` (`Pair.lean`).
  The explicit case used `span {w μ_j η : j ≥ 2}`; here `j = 1` would be needed (`F_1 = ⟨Aη - Cη⟩`), and the kernel
  form avoids proving the two equal.
* `refl`: `(Sᵀ A S, 1 - c∘rev, b∘rev, η∘rev)`; no hypothesis (in RKShort `GTab.refl` needs `D(1)`).
* `Ehat k = span {b w}`; **`Fhat k = map reflVec (refl.F k)`** (TeX 99 defines `F̂_k` this way). So `d̂_k = dim refl.F k`
  (`finrank_Fhat`), and every column statement applied to `T.refl` is the row statement.
* `IsMinimal p` (minimal among all `DTab` of order `p` over `K`), `HasFirstRow` (`ι = 1`), `iota` (`0` or `1`),
  `Normalized` (if `ι = 1`, row 0 of `A` and `c 0` are zero), `Relevant u` (`u i = 0` for `i < ι`), `dirkTab M hM b`.

## B. Spaces and orthogonality (`Basic.lean`; TeX 93–106)

| Lean | proof plan | reuse |
|---|---|---|
| `mem_F_iff`, `F_mono`, `E_mono`, `F_le_E` | unfold; `exprLE_mono` | `exprLE_mono` |
| `resid_mem_F` (eq:resid) | expression `(j+1)·[A C^j] - [C^{j+1}]`, polynomial `(j+1) J(t^j) - t^{j+1} = 0` | `wpoly_replicate_C_one`, `RK.polyJ_X_pow`, `colPoly_muExpr` pattern |
| `A_mulVec_mem_F`, `C_mulVec_mem_F` | prepend the letter: `Finsupp.mapDomain (List.cons Z)`; `colPoly` becomes `J ·` or `X ·` | as in `Superlinear/Instances.lean` (`A_mem`, `C_mem`) |
| `E_eq_F_sup` | `[w] - c_w [C^{|w|}] ∈ ker colPoly` since `wpoly w 1 = c_w t^{|w|}` | `wpoly_one_eq` |
| `HasOrder.Ehat_orth_F` | `(b u)(col y) = ⟨wpoly u (colPoly y)⟩ = 0` | `ang_wpoly_one`, `RK.wpoly_append`, `pair_single_pair` (port) |
| `refl_refl`, `HasOrder.refl` | port of `Reflect.lean` (`reflExpr`, `col_reflExpr`, `refl_Jstar_comp`) with `GTab` replaced by `DTab`; no `D(1)` | `Reflect.lean` (tableau-independent parts reused directly) |
| `HasOrder.Fhat_orth_E`, `finrank_Fhat`, `refl_hasFirstRow_iff` | reflection of `Ehat_orth_F`; `LinearEquiv.finrank_map_eq`; transpose | |

## C. Minimality and normalization (`Minimal.lean`; TeX 108–127)

* `exists_isMinimal`: `Nat.find` (copy of RKShort).
* `IsMinimal.refl`: `refl_refl` + `HasOrder.refl`.
* `IsMinimal.span_cols`, `span_rows` (`lem:min`): port of RKShort `Minimal.lean` (the row `v` used there is
  automatically a common eigenrow of `A` and `C`, `v A = a_jj v`, `v C = c_j v`, so the change of coordinates is
  lower triangular and commutes with `C`, as CHECK-blueprint asks) (`eq_zero_of_orth_cols/rows`,
  `span_cols/rows`, lines 92–343). **Diagonal change** (TeX 112): if `x` has its first nonzero entry at `i`, `A x`
  vanishes before `i` and has `a_ii x_i` at `i`, so the reduced matrix is lower triangular (not strictly), and its
  diagonal entries are among the old ones; `A η = C η` is dropped. Only minimality among all DIRK tableaux is
  needed; the "finite list" version (TeX 109) is for `thm:quad`, not a target.
* `IsMinimal.exists_normalized` (TeX 123–125). Plan: a general transport lemma `dk_transport` for an invertible `P`
  with `P A P⁻¹` lower triangular and `P C P⁻¹ = diagonal c'`: the new tableau `(PAP⁻¹, c', Pη, bP⁻¹)` has
  `word' w = P word w P⁻¹`, the same order conditions and `n`, `F' k = map P (F k)`, `Fhat' k ≅ Fhat k`, the same
  `ι` (`u ↦ u P⁻¹`) and `ι̂` (`x ↦ P x`). Then `P = σ Z`: `Z` = identity with row `l` replaced by `u` (`l` = last
  nonzero entry of `u`; lower triangular, invertible since `u_l ≠ 0`, commutes with `C` since `c_i = 0` wherever
  `u_i ≠ 0`), and `σ` moves stage `l` to the front (lower triangularity is kept because row `l` of `ZAZ⁻¹` is
  zero). The dimensions are invariant, so dimension-only statements (`F_ge`, `two`, `notthrice_*`, `dims`) are stated
  without `Normalized` and proved through this lemma.

## D. `lem:facts` (`Facts.lean`; TeX 129–154)

* (a) `F_eigen`: `b w y = κ^a λ^b (b y)`, `b y = 0` (`Ehat_orth_F` with the empty word); `span_rows` ⇒ `y = 0`.
* (b) `row_eigen` (*eigenrow rule*): TeX 141–147 verbatim with `h = u C^ι η` and `resid_mem_F` at `j = ι, ι + 1`
  (both in `F_{ι+2}`, `F_mono`); the field computation `(ι+1)(ι+2)κ² = (ι+1)²κ²` ⇒ `κ = 0` (`CharZero`). For `ι = 1`
  the columns `w η`, `|w| ≥ 1`, span `{y : y₀ = 0}` (from `span_cols` and `Normalized`). **New for DIRK** (replaces the
  nilpotency of `A` used in RKShort).
* (c) `not_monomial`: `b ⬝ col y = ⟨colPoly y⟩ = 1/(l+1) ≠ 0` (`HasOrder` + `ang_wpoly_one` by linearity).
* (d) `F_succ`: if `d_{k+1} = d_k` then `F_k = F_{k+1}` (`Submodule.eq_of_le_of_finrank_eq`), invariant under `A`, `C`,
  orthogonal to `b`; induction on words gives `b w U = 0`; `span_rows` ⇒ `U = 0`.
* (e) `F_ge`: normalize; if `ι = 1`, `n ≥ 2` (a single stage with `a₁₁ = c₁ = 0` has `b C η = 0 ≠ 1/2`); the unit row
  of the first relevant stage is an eigenrow, so `F_{ι+2} ≠ 0` by (b); then (d) by induction on `k`.

## E. `lem:sep` and the counts (`Facts.lean`; TeX 156–183)

* `finrank_E` (a): port of RKShort `Sep.lean` (`colPoly_unique`, `exists_polyE`, `finrank_E`; uses tableau-independent
  `orthTo_eq_zero`). For `ι = 1`: first entry of `col y` is `P(0) η₀` (port `col_apply_zero`, needs `Normalized`),
  so `P = t Q` with `deg Q ≤ k - 1`, and `⟨t^a · t Q⟩ = 0` for `a ≤ k - 1` gives `Q = 0` (`orthTo_eq_zero` with weight
  `t`).
* `finrank_E_even` (b): the kernel of `colPoly` restricted to `{y : col y = 0}` ... more precisely: the polynomials of
  expressions in `exprLE q` with zero column are orthogonal to `ℙ_{q-1}`, a space of dimension ≤ 1
  (`orthTo_eq_zero` applied to a combination with zero leading coefficient); rank-nullity on
  `exprLE q → (Fin n → K) × K[X]`.
* `end_x` (c): port of RKShort `End.lean` `end_b` (`cnt_C_pow_mulVec`, `cnt_Fhat_orth_eigen`), with `Fhat` via the
  reflection.
* `count_odd`, `count_even`: `finrank_add_finrank_le_of_orth` (`Cut.lean`, tableau-independent) with `Fhat_orth_E`;
  `cnt_finrank_sup_span` (`End.lean`, reused directly) for the extra column `x`.
* `low_odd`, `low_even`, `low_small`: arithmetic (TeX 180–182) after `exists_normalized`, with `F_ge` for `T` and
  `T.refl`. Note for `p = 4`: `d₂ ≥ 1` if `ι = 0` is `F_ge` at `k = 2`.

## F. Section 4: one step (`Ladder.lean`, then new files `Rows.lean`, `Step.lean`, `Two.lean`; TeX 199–445)

* `onestep` (`lem:onestep`): port of RKShort `OneStep.lean` with two changes (TeX 205): use `(A - a_ττ) y` instead of
  `A y` and `u (A - a_ii)` instead of `u A`; RKShort's eigen facts replaced by `F_eigen`, `row_eigen`.
* `exists_rows` (TeX 208–215): let `W_t` = relevant rows orthogonal to `F_{k+1}` supported on indices `≤ t`. By
  `onestep`, `F_{k+1}` restricted to indices `≤ t` (for `t ≥ ι + d_k`) is injective, so
  `dim W_t = (t + 1 - ι) - (d_k + 1)`; hence one new row per stage. `n ≥ ι + d_k + 5`: the restrictions of
  `b, bC, …, bC⁴` to the relevant stages span ≥ 4 dimensions (`finrank_E` for `T.refl`, `2·4 ≤ p - 1`) and lie in
  `W_{n-1}` (`Ehat_orth_F`, `4 + (k+1) ≤ p - 1`). `r 0` similarly from `F_k`.
* Row-level tools (to be stated in `Rows.lean`): *ladder* `eq:ladder` (`r_i A - κ_i r_i`, `r_i C - λ_i r_i` in
  the span of `r_1..r_{i-1}`: they are orthogonal to `F_k` and end before `m + i`); *diagonal rule* (entry at the
  previous stage is `r_i(j) (c_j - c_{j+1})`); moments `ν_j(r) = r C^j η / j!` and `eq:shift` (from `resid_mem_F` and
  orthogonality to `F_{k+1}`); `zero_rule` (`lem:zeros`, TeX 244–248; uses `onestep` and `not_monomial`).
* **Pure algebra.** Every sequence argument of Sections 4–5 is stated as a lemma about `X v : ℕ → K` and parameters,
  with the recurrences as hypotheses on an index range, independent of tableaux:
  `dk_rtwo_alg` (`lem:rtwo` (a)–(c)), `dk_alpha0_alg` (TeX 300–320), `dk_step_alg` (`lem:step`, Steps 1–3, for
  `M = 1, 2, 3` only, which are the only values used, CHECK.md), `dk_xi0_alg` (TeX 416–439), `dk_twice_alg`
  (`lem:twice`), `dk_S2_alg`, `dk_S1_alg` (TeX 520–567).
  **Certification of the exact computations:** "a polynomial identity holding at `M + 3` points" by
  `Polynomial.eq_of_natDegree_lt_card_of_eval_eq` (or `eq_zero_of_natDegree_lt_card_of_eval_eq_zero`) on an explicit
  `Finset`; the eliminations (e.g. Lemma A's descent for `M ≤ 3`, `xi = 0` cases, (S1)/(S2)) by `linear_combination`
  with cofactors computed offline (Singular/sympy on a quick laptop run, cofactors pasted into the file), with case
  splits on the nonvanishing hypotheses (`mul_left_cancel₀`). The Groebner exclusions of CHECK.md test 1 are not
  needed as a separate certificate: each is one of these lemmas.
* `two` (`lem:two` (a)), dimension form: suppose `d_{k+1} = d_k + 1` (`F_succ` rules out `d_{k+1} = d_k`); normalize;
  `exists_rows`; the cases `α = 0` (`dk_alpha0_alg`), `ξ ≠ 0` (`dk_step_alg` three times, diagonal rule), `ξ = 0`
  (`dk_xi0_alg`) each give a contradiction for `K = k + 1 - ι ≥ 7`.
* `lem:two` (b) (row-level, `K = 6`: `α ≠ 0`, `κ₂ ≠ 0`, (S1) or (S2)) will be stated in `Two.lean` with the rows
  of `exists_rows` as data.

## G. Section 5: small degrees (`Small.lean`; TeX 447–568)

* `lem:twice` (row level, `Twice.lean`): for two consecutive growths by one, the row `r_2` for `k - 1` is `r_1` for
  `k` (same span: both end at the same stage and are orthogonal to `F_k`); then `dk_twice_alg`.
* `notthrice_a`, `notthrice_b` (`lem:notthrice`): `lem:twice` + `lem:two` (b) + diagonal rule (TeX 488–497).
* `not_12356`: TeX 503–567, (S2) by `dk_S2_alg`, (S1) by `dk_S1_alg`, final entry comparison at the fifth relevant
  stage.
* `dims`, `dims5` (`lem:dims`): `F_ge`, `notthrice_a/b`, `not_12356`, `two` by induction (TeX 500–506).

## H. `thm:main` (`Main.lean`; TeX 191–197) — **proved** from the lemmas above (see Status)

`IsMinimal.main_odd/even`: `exists_normalized`, `count_odd/even`, `dims` for `T` and `T.refl`, `dims5` for `T.refl`
at `p = 12`, `iota_le_one`, `omega`. `HasOrder.*` via `exists_isMinimal`. Matrix versions via `dk_hasOrder_of_cat`
(proved: `dirkTab` word columns are the elementary weights `RK.mEw M (tau w)`; strict lower triangularity is not
used, unlike in `hasOrder_classicalTab_iff`).

## Where the diagonal changes the argument (compared with RKShort)

1. `A η = C η` is dropped: `F_1 = ⟨Aη - Cη⟩` can be nonzero; `F_k` is the kernel definition; the reflection needs no
   `D(1)`; every count is symmetric in `T`, `T.refl`.
2. The first stage need not be explicit: the number `ι`, the normalization, and the relevant stages (absent in
   RKShort, where `c₁ = 0` and row 1 of `A` is zero automatically).
3. Eigen facts: RKShort uses nilpotency of `A`; here `lem:facts` (a), (b) (the eigenrow rule) replace them.
4. `lem:min` and `lem:onestep`: `A` is replaced by `A - a_ττ` where a pivot is used.
5. Each new row has two parameters (`κ_i`, `λ_i`): five rows instead of four, `lem:step`, the zero rule with three
   zeros, and the case analysis of Sections 4–5 (all new; RKShort's `Two.lean` does not carry over).

## Gaps in the source

None found so far. Steps A–F (through the zero rule and the ladder relations) are formalized without
repairs; the case analysis of Sections 4–5 is not yet formalized. Points to watch:
* TeX 213: "They exist by `lem:onestep`, if there are enough stages" — the dimension count of step F
  (`dim W_t = t + 1 - ι - (d_k + 1)`) is what makes each `r_i` end exactly at `m + i`; the TeX leaves it implicit.
* `lem:sep` (c) needs the normalization (`ι = 1` with zero first rows), stated as hypotheses.
* `not_12356` is stated for `p ≥ 14`, as used in the TeX (TeX 503); `p ≥ 12` may suffice but is not claimed.

## Size estimate

B ~600 lines, C ~800 (port of `Minimal.lean` + transport), D–E ~700, F onestep/rows ~900, pure algebra ~1500,
`two`/`twice`/`notthrice`/`12356` ~1500, total about 6000 lines.

## Statement changes after the skeleton

Internal statements only; the public statements (table at the top) are unchanged and frozen after
`CHECK-blueprint.md`.
1. `resid_mem_F`: added `[CharZero K]` (false without it; CHECK-blueprint R1).
2. `E_eq_F_sup`: added `[CharZero K]` (harmless; used `wpoly_one_eq`).
3. `row_eigen` (CHECK-blueprint R2): the eigen equalities `u A = κ u`, `u C = λ u` are required on the relevant
   stages only (`∀ i, ι ≤ i → (u A) i = κ u i`, same for `C`), as TeX 127 intends; the exact form does not apply
   to the unit row of the first relevant stage when `ι = 1`.
4. `finrank_E` (CHECK-blueprint M2): `hN : T.Normalized` moved into the second alternative
   (`2k + 1 ≤ p ∨ (ι = 1 ∧ T.Normalized ∧ 2k ≤ p)`), so it applies to the unnormalized reflection.
5. New internal files not in the skeleton: `ReflPort.lean` (reflection of expressions), `Delete.lean`
   (deletion and change of coordinates), `Sim.lean` (similar tableaux), `OneStep.lean` (`lem:onestep`),
   `Rows.lean` (ladder relations, moments), `Alg.lean` (pure algebra), `Example.lean` (non-vacuity).
6. `dk_indep` (internal): the second alternative is now `m ≤ k + 1 ∧ m + k ≤ p` (it contains the old
   `m = k ∧ 2k ≤ p`), so that it also gives `n ≥ d_{k+1} + 5` in `exists_rows`.

## Status (2026-12-18, 03:15 +03)

Build: `lake build RKShort.Dirk.Main RKShort.Dirk.Example` succeeds in the workstation copy (Lean 4.36 /
Mathlib v4.36). Warnings only (deprecations, unused variables, and the 4 sorrys below). Single-file
checks (`lake env lean`) do **not** apply the project's `autoImplicit := false`; use `lake build`.

**Proved (no sorry, axioms `propext, Classical.choice, Quot.sound`):**
* `thm:low` in full: `DTab.HasOrder.low_odd`, `low_even`, `low_small` and `dirk_low_odd`, `dirk_low_even`,
  `dirk_low_small` (DIRK methods of order `p` need `3q-2` stages for `p = 2q+1 ≥ 5`, `3q-4` for `p = 2q ≥ 6`,
  and `1, 1, 2, 3` for `p = 1..4`), over every field of characteristic 0.
* Everything in steps A–E: spaces, orthogonality, reflection (no `D(1)`), `lem:min` (span of columns and
  rows), the normalization (`exists_normalized`, via `Sim.lean`), `lem:facts` (a)–(e) including the eigenrow
  rule in the relevant-stage form, `lem:sep` (a)–(c), `eq:odd`, `eq:even`.
* Section 4 foundations: `lem:onestep` (`dk_onestep`, `onestep`), the rows `r₁..r₅` (`exists_rows`), the zero
  rule (`zero_rule`), `eq:ladder` (`dk_ladder_span`, `dk_ladder`), `eq:shift` (`dk_moment_A`, `dk_moment_C`),
  the diagonal rule (`dk_diag_entry`).
* Pure algebra (`Alg.lean`): `dk_rec` (eq:rec), `dk_rtwo_a`, `dk_rtwo_b`, `dk_rtwo_c` (`lem:rtwo` (a)–(c), on
  sequences), `dk_alpha0_alg` (the claim of TeX 309–317, certified by finite differences and Lagrange
  interpolation with `linear_combination`; cofactors checked with sympy).
* Normalized moments `nu` and their recurrences `dk_nu_rec` (`Rows.lean`).
* **`lem:step`, pure algebra, the case "no `X_j` is zero"**: `dk_step1_alg` (`M = 1`, `Alg.lean`),
  `dk_step2_alg`, `dk_step3_alg` (`M = 2, 3`, `Step.lean`). Hypotheses (`M = 2, 3`): `eq:v` for
  `j ∈ [j_l, j_l + M + 3]`, `eq:S` for `j ∈ [j_l, j_l + 2M + 2]`, `X_j ≠ 0` for `j ∈ [j_l, j_l + M + 2]`
  (with `j_l = ι` this needs `K ≥ M + 4`; `M = 1` uses the window `[j_l, j_l + 4]`), `ξ ≠ 0`, and "not all of `μ, β_t` zero" (the eigenrow rule
  supplies it); conclusion `κ' = 0`, `μ ≠ 0`, `λ' = ξ`, `β₀ = (σ+2)μ`, `β_t = 0` (`t ≥ 1`). Proof: eq. `eq:N` and
  the Step-3 equation from the sequences, coefficient equations by Vandermonde inversion on consecutive nodes
  (`linear_combination`), then the conclusions from Singular `lift` cofactors on these coefficients. The
  certificates were generated by the scripts in `lean/notes/dirk/certgen/` (sympy + Singular). One-stage certificates (cofactors composed with the Vandermonde inverse)
  made `ring` use 27 GB at `M = 2`; the two-stage form is cheap.
* `ξ = 0` (TeX 421–439), algebra: `dk_xi0_theta4_alg` (`θ = ι + 4`: `μ = β = γ = 0` or `g = 0`) and
  `dk_xi0_theta3_alg` (`θ = ι + 3`, `K = 6`: `μ = B = γ = 0`, or `κ' = λ' = γ = 0`, `B = (θ+1)μ`, `g = 0`).
* `lem:twice`, eq. `eq:T` (TeX 469–472), algebra: `dk_twice_T_alg`; the case `α = 0` (TeX 466):
  `dk_twice_alpha0_a`, `dk_twice_alpha0_b`; `ξ ≠ 0`, `α₁ = 0` (TeX 474): `dk_twice_alpha1zero`
  (`Step1z.lean`).
* **`lem:step`, `M = 1`, with zeros** (`Step1z.lean`): `dk_step1_core` (conclusions from eq. `eq:N` at four
  consecutive values and the Step-3 equation at three), the per-index derivations `dk_E1_nonzero`,
  `dk_E1_zero0` (`j = σ`), `dk_E1_zero1` (`j = σ - 1`), `dk_F1_nonzero`, `dk_F1_zero`, and the two wrappers
  `dk_step1_zero_alg` (`X_{σ-1} = X_σ = 0`, equations on `[σ-1, σ+3]`) and `dk_step1_zero_alg'`
  (`X_σ = 0` at the start of the window, equations on `[σ, σ+4]`).
* **The case `α = 0`** (`Two.lean`, `IsMinimal.dk_alpha_ne`, TeX 298–320): for `K ≥ 5` the coefficient `α` of
  `r₁` in `r₂ A` is not zero (row level: eigenrow rule for `r₃ - c r₂`).
* `thm:main` (`main_even`, `main_odd`, `dirk_main_*`) and `lem:dims` (`dims`, `dims5`) are proved **from** the
  four open lemmas below.
* Non-vacuity: `dk_example_midpoint` (implicit midpoint, nonzero diagonal, `HasOrder 2` over `ℚ`).

**Open: 4 sorrys** (unchanged since 02:05; the new lemmas below them are sorry-free), all in the case analysis of Sections 4–5:
1. `Ladder.lean` `IsMinimal.two` (`lem:two` (a)).
2. `Small.lean` `IsMinimal.notthrice_a`, 3. `notthrice_b` (`lem:notthrice`).
4. `Small.lean` `IsMinimal.not_12356`.

**How to resume.**
* Common set-up for 1–4 (dimension statements, so first `exists_normalized`): `F_succ` excludes
  `d_{k+1} = d_k`; `exists_rows` gives `r 0..r 4`; `dk_ladder` gives `κ_i = a_tt`, `λ_i = c_t` and the
  coefficients `β, γ` (combinations of earlier rows; for `r 1` only `r 0` occurs); dotting with `C^j η` and
  `dk_moment_A/C` gives the moment recurrences for `μ_j(r) = r ⬝ C^j η` (`ι ≤ j ≤ k`); normalized
  moments `ν_j = μ_j / j!` turn them into the TeX's form `ν_j(rA) = ν_{j+1}(r)`, `ν_j(rC) = (j+1) ν_{j+1}(r)`.
  The zero rule for `r 0` (scaled by `α`) and the eigenrow rule (`row_eigen`, for the combination rows
  `r - c r'`, e.g. TeX 319) supply the side conditions of `dk_rtwo_*`.
* Still to write as pure algebra (on sequences, `[CharZero K]`; same certificate method): `lem:step` with
  zeros for `M = 2, 3` (follow `Step1z.lean`: a core lemma with free nodes, then per-index derivations at
  `j = σ - t`, `0 ≤ t ≤ M`, TeX 361–370); the case `ξ = 0` of `lem:twice` (TeX 476–478),
  `dk_twice_alg` (TeX 451–479), `dk_S2_alg`, `dk_S1_alg` (TeX 520–567). Follow the TeX's small steps;
  certify eliminations by `linear_combination` (cofactors from sympy/Singular), never by whole-system
  Groebner certificates.
* For `α ≠ 0` scale `r 0` by `α` (then `r₁ = r₂ A - κ r₂`, TeX 257) and use `dk_rtwo_b/c`; for the next row
  replace `r 2` by `r 2 - β₀ r 1` to get `r₃ A = κ' r₃ + μ r₂` (TeX 391). Move the statement `IsMinimal.two` from
  `Ladder.lean` to a file after `Two.lean` (it needs `Rows`, `Alg`, `Two`).
* Row level still missing: applying `dk_step{1,2,3}_alg` to `r₃, r₄, r₅` (TeX 391–398: the rows `R_t` are
  `r₂, r₂ A, …`; get the hypotheses from `dk_ladder`, `dk_nu_rec`; then the diagonal rule `dk_diag_entry`),
  and the `ξ = 0` lemmas to `r₃` (TeX 416–439, with `dk_rtwo_c`).
* Then `two` (TeX 441–445), `notthrice_a` (needs `lem:two` (b) for `k = ι + 5` and `lem:twice`),
  `notthrice_b` (TeX 490–497), `not_12356` (TeX 503–567; the final step compares entries at the fifth relevant
  stage with `dk_diag_entry`).
* Estimate for the rest: 1200–2000 lines.
* Workstation builds: `Step.lean` needs `maxHeartbeats 8000000` (set per theorem) and about 2 minutes; build it
  under `systemd-run --user --scope -p MemoryMax=24G`. A first version with one-stage certificates reached 27 GB
  resident at `M = 2` and was stopped.
