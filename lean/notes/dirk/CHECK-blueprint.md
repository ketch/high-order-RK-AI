# Check of the DIRK blueprint and skeleton (before freezing the statements)

2026-12-18, independent checker (one agent). Reviewed: `lean/notes/dirk/blueprint.md` and
`lean/RKShort/Dirk/{Defs,Basic,Minimal,Facts,Ladder,Small,Main}.lean` as of 01:22–01:33 (+03) (Facts, Ladder,
Small, Main, Defs: the versions that the author's last workstation build compiled; Basic already partly proved).
Sources: `writeup/proof/dirk_bounds.tex`, `short_proofs.tex` (`lem:onestep`, `lem:end`),
`realization/checks/dirk_lower/CHECK.md`, `realization/checks/dirk_note/CHECK.md`, `lean/RKBound/Matrix.lean`,
`lean/RKShort/{Defs,Pair,Reflect,Bridge}.lean`, `lean/RKBound/P2/Calc.lean`.
Labels: [P] rederived by hand, [X] exact computation (sympy, rationals or GF(2)), [Q] quoted.
I did not compile anything; the statement that `Main.lean` compiles is read from the author's build log [Q].

## Verdict

**The public statements can be frozen.** No blocking finding. Two internal statements need a change (R1 has already
been made by the author; R2 is still open), and there are a few remarks.

## 1. Public statements

| item | result |
|---|---|
| `DTab` | [P] `A` lower triangular with any diagonal (`RK.LowerTri`: `M i j = 0` for `i < j`), `C = diag c`, any `η`, any `b`: exactly the TeX definition (TeX 87–91). |
| "no `A η = C η`" | [P] `GTab` (explicit case) has a field `eta : A η = C η`, i.e. `c = A𝟙` when `η = 𝟙`. `DTab` drops it, as TeX 93 does. This is a **generalization, not a restriction**: every DIRK method with `c = A𝟙` gives a `DTab` (`dirkTab`, with `η = 𝟙`, `c = M𝟙`, so `Aη = Cη` holds there anyway), and the `DTab` theorems also cover `c ≠ A𝟙` and arbitrary `η`. Dropping it is what makes the class closed under the reflection without `D(1)`, and minimality is taken in the larger class, as in the TeX. |
| `DTab.HasOrder p` | [P] `b w(A,C) η = 1/γ(τ_w)` for `|w| ≤ p-1`, the same conditions as `GTab.HasOrder` and TeX 90 (`1/γ(τ_w) = ⟨w(J,t)1⟩` is RKShort's). |
| `HasOrder.main_even/odd`, `low_odd/even/small` | [P] Inequalities match `thm:main`, `thm:low` (`5q ≤ n+15`, `5q ≤ n+12`, `3q ≤ n+2` for `q ≥ 2`, `3q ≤ n+4` for `q ≥ 3`, `1,1,2,3` for `p = 1..4`). Hypotheses: `[Field K] [CharZero K]`, `HasOrder p`, the order ranges. Nothing else. |
| `dirk_*` (matrix form) | [P] `RK.LowerTri M` and `RK.MCaterpillarOrder M b p` (all caterpillars of order `≤ p`, elementary weights `RK.mEw` with `c = M𝟙`). `RK.MHasOrder → RK.MCaterpillarOrder` is `dk_mHasOrder_cat` (trivial, correct). These versions assume `c = M𝟙` through `mEw`; the `DTab` versions cover `c ≠ A𝟙` (remark M1). |
| non-vacuity | [X] Genuine DIRK methods with nonzero diagonal satisfy the hypotheses (`b w(A,C)𝟙 = 1/γ(τ_w)` for all words, `c = A𝟙`): implicit midpoint (`n = 1`, order exactly 2), the 2-stage SDIRK with `γ = (3+√3)/6` (order exactly 3), extrapolated implicit midpoint with 1 and 2 steps (3 stages, diagonal `1/2, 1/4, 1/4`, order exactly 4). These attain `low_small` (`1, 2, 3`). For `p ≥ 12` the hypotheses are satisfiable, e.g. by extrapolated implicit midpoint at `p = 2q` with `q(q+1)/2` stages (TeX 608 [Q]). |

## 2. Bridge and assembly (proved)

* [P] `dk_dirkTab_word_mulVec_one`: induction on `w`; `word [] 𝟙 = 𝟙 = mEw M leaf`; `A`: `mEw M (node [t]) = M *ᵥ mEw M t`
  (`dk_mEw_node_single`, from `mEwL M [t] = (M *ᵥ mEw t) * 1`); `C`: `mEw M (addLeaf t) i = (M𝟙)_i · mEw M t i`
  (`addLeaf (node ts) = node (leaf :: ts)`), and the `c` of `dirkTab` is `M *ᵥ 𝟙` by definition. Correct.
* [P] `dk_hasOrder_of_cat`: `τ_w` is a caterpillar (`tau_isCat`) of order `|w| + 1 ≤ p` (`order_tau`); right sides
  agree literally. Strict triangularity is not used. Correct.
* [P] `IsMinimal.main_odd`: `count_odd` for the normalized `T'`, transported dimensions, `dims` for `T` and
  `T.refl` at `k = q` (needs `6 ≤ q`, `2q ≤ p`: true for `p ≥ 13`), then
  `n ≥ q+1 + (2q-6-ι) + (2q-6-ι̂) + [ι=ι̂=1] ≥ 5q-12`. Correct.
* [P] `IsMinimal.main_even`: `n ≥ q+ι+(2q-6-ι)+(2q-8-ι̂) ≥ 5q-15` for `q ≥ 7` (`dims` for `T.refl` at `q-1 ≥ 6`,
  `2(q-1) ≤ p`); for `q = 6`, `dims5` for `T.refl`: `n ≥ 6+ι+(6-ι)+(4-ι̂) ≥ 15`. The reflection trick of TeX 176 is
  not needed because `ι` cancels (as `realization/checks/dirk_note/CHECK.md` also notes). Correct.
* [P] `HasOrder.*` from `exists_isMinimal` (`m ≤ n`), and `dirk_*` from the bridge. Correct.

## 3. Skeleton lemmas

Each statement below was checked against the TeX and rederived [P] unless noted.

| lemma | result |
|---|---|
| `mem_F_iff`, `F_mono`, `E_mono`, `F_le_E`, `A_mulVec_mem_F`, `C_mulVec_mem_F` | true in every field |
| `resid_mem_F` | **R1** (required, already done): false without `CharZero`. Counterexample [X] over `GF(2)`, `j = 1`: `A = [[0,0],[1,0]]`, `c = (0,1)`, `η = (1,1)`. With `polyJ t = 2⁻¹t² = 0`, `F_2 = span{Cη−Aη, C²η−CAη, ACη, A²η} = 0`, but the claimed member is `−C²η = (0,1) ≠ 0`. The current `Basic.lean` (01:32) has `[CharZero K]` and a proof. Record it under "Statement changes". |
| `E_eq_F_sup` | true in every field (`wpoly w 1` is always a multiple of `t^{|w|}`); the added `[CharZero K]` is harmless |
| `Ehat_orth_F`, `Fhat_orth_E`, `refl_refl`, `HasOrder.refl`, `finrank_Fhat`, `refl_hasFirstRow_iff` | true; `HasOrder.refl` needs no `D(1)` (`b' w(A',C') η' = b w̃(A, I−C) η`, `w̃` reversed; e.g. `w = AC` gives `1/2 − 1/3 = 1/6`) |
| `exists_isMinimal`, `IsMinimal.refl`, `span_cols`, `span_rows` | true. For `span_cols`: a `C`-invariant subspace of `Kⁿ` is the sum of its intersections with the coordinate eigenspaces of `C`, so an echelon basis with distinct leading stages can be chosen of `C`-eigenvectors; then `A` is lower triangular and `C` diagonal in it. The port must use this (TeX 112 only mentions `A`). |
| `exists_normalized` | true (TeX 123–125; `Z` lower triangular, commutes with `C` since `c_l = 0`; moving stage `l` to the front keeps `A` lower triangular because row `l` is zero; `ι`, `ι̂`, `d_k`, `d̂_k` invariant) |
| `F_eigen`, `not_monomial`, `F_succ`, `finrank_E_even`, `end_x`, `count_odd`, `count_even`, `low_*` | true; `end_x` follows `short_proofs` `lem:end`(b), whose proof does not use the diagonal |
| `row_eigen` | **R2** (required): true as stated, but too weak for its uses. See below. |
| `F_ge` | true; its planned proof needs R2 when `ι = 1` |
| `finrank_E` | true; `hN` is needed only for the second alternative (remark M2) |
| `onestep` | true (TeX proof with `(A − a_ττ)y`, `u(A − a_ii)`; uses R2) |
| `exists_rows` | true; index translation checked (TeX stage `m+i`, 1-based, is index `ι + d_k + i − 1`, so `r (i−1)` ends at `ι + d_k + (i−1)`); `n ≥ ι + d_k + 5` from `dim W_{n−1} = n − ι − d_k − 1 ≥ 4` |
| `zero_rule` | true; `r₁` need not be `Relevant` (the columns `y_l` vanish at stage 0 when `ι = 1`, since `l ≥ ι`) |
| `two`, `notthrice_a`, `notthrice_b`, `not_12356` (`p ≥ 14`, as used), `dims`, `dims5` | true as in the TeX; ranges checked (`notthrice_a` uses `lem:twice` at `k = ι+5 ≤ p−6`; `dims` for `ι = 1, k = 7` goes through `not_12356`, `notthrice_a/b`, `F_ge`; `dims5` is `F_ge` at `k = 5`) |

**R2, `row_eigen`.** The hypotheses `hA : u ᵥ* T.A = κ • u` and `hC : u ᵥ* T.C = l • u` are exact equalities. The TeX
(TeX 127: rows "are compared at these stages only") means equality on the relevant stages. With `ι = 1`,
`(u A)_0 = Σ_i u_i a_{i0}` need not vanish, so the exact form does not apply where the lemma is used:
* `F_ge` (TeX 153): the unit row `e_1` of the first relevant stage. Example [X]: the 2-stage order-3 tableau
  `A = [[0,0],[1/3,1/3]]`, `b = (1/4,3/4)` (minimal by `low_small`, `ι = 1`, normalized) has `e_1 A = (1/3, 1/3)`,
  not a multiple of `e_1`, although `F_3 ≠ 0` (dimension 1) as `F_ge` claims.
* `onestep` (rows `u(A − a_ii)` that "end earlier") and the eigenrow rule of Sections 4–5 (`r_i A − κ_i r_i`).
Change to, e.g., `(hA : ∀ i : Fin n, T.iota ≤ (i : ℕ) → (u ᵥ* T.A) i = κ * u i)` (and the same for `C`, or keep
`hC` exact: `(uC)_0 = u_0 c_0 = 0` for relevant `u`). The stronger statement is true [P]: the proof of TeX 141–147
applies `u` only to `C^ι η`, `A C^ι η`, `A C^{ι+1} η`, `C^{ι+2} η`, elements of `F_{ι+2}`, and to `w η` with `|w| ≥ 1`,
all of which vanish at stage 0 when `ι = 1` (normalized); for `ι = 0` both forms coincide.
The same convention must be used for the ladder relations and the diagonal rule in the files still to be written.

## 4. Exact eliminations by `linear_combination`

Feasible [P], with these points:
* Truncate first: for `lem:two`(a) only `K = 7`, for (b) `K = 6`, for `lem:twice` `K = 4, 5` are needed (use the
  first moments only; `realization/checks/dirk_lower/CHECK.md`, remark 2). With `ι ∈ {0,1}` as a case split, the
  `j` are concrete integers, so every exclusion is a fixed finite polynomial system.
* "Identity from `M+3` values" (Lemma `step`, eq. `eq:W`, `eq:T`): the `j` are consecutive, so the coefficients
  are fixed linear combinations of the equations (finite differences), with cofactors polynomial in `σ`; this works
  uniformly in a free `σ ∈ K` (no-zero case). `Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero` and
  `eq_of_natDegree_lt_card_of_eval_eq` exist in the pinned Mathlib (`Algebra/Polynomial/Roots.lean`).
* Do not take certificates from the 6105 Singular systems of CHECK.md test 1: Nullstellensatz certificates for the
  whole systems can be very large. Follow the TeX's small steps (each a few equations), handle `≠ 0` hypotheses by
  `mul_left_cancel₀` / explicit inverses, and use `linear_combination (exp := 2)` for `κ'² = 0`, `(ρ − ξ)² = 0`.
  `polyrith` is not usable offline; compute cofactors with Singular `lift` or sympy, as planned.
* Remark M3: the re-indexing after Lemma `step` defines `X_{ι−1} = ν_ι(r)`, which is index `−1` when `ι = 0`.
  With sequences `ℕ → K` this needs an offset; `ℤ → K` (or a shift parameter) avoids it. The zero-pattern
  alternative ("all `X_j ≠ 0`, or `X_j = 0` exactly for `j ≤ σ`, `σ` an integer") then gives finitely many cases for
  `M ≤ 3`.

## Remarks

* M1. The matrix theorems fix `c = M𝟙` (through `RK.mEw`). That is the usual DIRK convention and what FINDINGS 58
  states; methods with `c ≠ A𝟙` are covered only through `DTab` (build it with `η = 𝟙`). If wanted, a one-line
  docstring note suffices.
* M2. `finrank_E` requires `hN` also when `2k+1 ≤ p`, where it is not needed. `exists_rows` applies `lem:sep`(a) to
  the reflected tableau (TeX 213), which is not normalized. Either move `hN` into the second alternative or prove the
  independence of `b, bC, …, bC⁴` directly (Hilbert matrix `1/(a+j+1)`, `a, j ≤ 4`).
* M3. See Section 4.
* M4. A Lean non-vacuity example is cheap at `p = 2`: `dirkTab !![1/2] _ ![1]` (implicit midpoint) satisfies
  `HasOrder 2` with a nonzero diagonal entry.
* M5. `RK.LowerTri M` is Mathlib's `M.IsLowerTriangular` (`BlockTriangular` w.r.t. `OrderDual`); the author already
  has `dk_lowerTri_iff` in `Dirk/Delete.lean`. No name clash with other folders.
* M6. The blueprint's "Gaps in the source: none" agrees with the current TeX: the two gaps of
  `realization/checks/dirk_note/CHECK.md` (the alternative after Lemma `step`; "Let `ξ ≠ 0`") are fixed in the text.
* M7. The blueprint's "Statement changes after the skeleton" still says "(none yet)" although R1 has been made.
