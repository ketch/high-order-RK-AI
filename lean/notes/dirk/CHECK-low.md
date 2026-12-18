# Independent check: `thm:low` of `writeup/proof/dirk_bounds.tex` in Lean (`lean/RKShort/Dirk/`)

Checker: independent agent, 2026-12-18. Scope: the claim (blueprint `lean/notes/dirk/blueprint.md`, Status)
that `thm:low` is formalized without `sorry`. `thm:main` was not checked beyond confirming that it still
depends on `sorryAx`.

## Verdict

[P] `thm:low` (TeX lines 45-47) is proved in Lean for DIRK methods over every field of characteristic 0, with
no `sorry` and only the standard axioms. The statements say what the TeX says, and they need less than the TeX:
only the caterpillar conditions (not all rooted-tree conditions), and any lower triangular matrix (any
diagonal, including zero or nonzero entries). No hypothesis makes them vacuous.

## 1. Build and axioms

Fresh workstation copy made with `mk_lean_copy.sh` from the main RKShort copy. Only the repository's
`lean/RKShort/`, `lean/RKBound/` and `lean/RKShort.lean` were synced into it (not the lakefile or manifest).
`lake build RKShort.Dirk.Example` (imports `RKShort.Dirk.Main`) under `check.sh` with a 32 GB resident-memory
cap: **succeeded, EXIT=0, 165 s wall time** (18343 jobs; Mathlib already built). Warnings: deprecations,
an unused simp argument in `Example.lean`, and `declaration uses sorry` in `Small.lean` (3) and `Ladder.lean`
(1), which matches the 4 sorrys reported for `thm:main`. The copy was deleted afterwards.

`#print axioms` (in a scratch file compiled against the built copy):

| Declaration | Axioms |
|---|---|
| `RKShort.dirk_low_odd` | propext, Classical.choice, Quot.sound |
| `RKShort.dirk_low_even` | propext, Classical.choice, Quot.sound |
| `RKShort.dirk_low_small` | propext, Classical.choice, Quot.sound |
| `RKShort.DTab.HasOrder.low_odd` | propext, Classical.choice, Quot.sound |
| `RKShort.DTab.HasOrder.low_even` | propext, Classical.choice, Quot.sound |
| `RKShort.DTab.HasOrder.low_small` | propext, Classical.choice, Quot.sound |
| `RKShort.dk_mHasOrder_cat` | propext, Classical.choice, Quot.sound |
| `RKShort.dk_hasOrder_of_cat` | propext, Classical.choice, Quot.sound |
| `RKShort.dk_example_midpoint` | propext, Classical.choice, Quot.sound |
| `RKShort.dirk_main_even` | propext, **sorryAx**, Classical.choice, Quot.sound (expected) |
| `RKShort.dirk_main_odd` | propext, **sorryAx**, Classical.choice, Quot.sound (expected) |

## 2. Statements

Elaborated types (`#check`):

- `dirk_low_odd : [Field K] [CharZero K] {M : Matrix (Fin s) (Fin s) K}, RK.LowerTri M → RK.MCaterpillarOrder M b p → p = 2*q+1 → 2 ≤ q → 3*q ≤ s + 2`, that is, s ≥ 3q - 2 for p = 2q+1 ≥ 5.
- `dirk_low_even : ... → p = 2*q → 3 ≤ q → 3*q ≤ s + 4`, that is, s ≥ 3q - 4 for p = 2q ≥ 6.
- `dirk_low_small : ... → 1 ≤ p → p ≤ 4 → (if p ≤ 2 then 1 else p - 1) ≤ s`, that is, s ≥ 1, 1, 2, 3 for
  p = 1, 2, 3, 4.

The natural-number forms are equivalent to the TeX bounds (no truncated subtraction on the side of `s`).

Definitions used:

- `RK.LowerTri M := ∀ i j, i < j → M i j = 0` (`Dirk/Defs.lean`): lower triangular, diagonal free. It is
  implied by `RK.StrictLower` (`StrictLower.lowerTri`), so explicit methods are included, as in the TeX (line 42).
- `RK.MCaterpillarOrder M b p := ∀ t, t.IsCat → t.order ≤ p → b ⬝ᵥ RK.mEw M t = 1/γ(t)`
  (`RKBound/Matrix.lean`), where `mEw M (node ts) i = ∏_j (M · mEw M t_j) i`, so a leaf child contributes the
  factor `(M 𝟙)_i = c_i`: the usual elementary weights with c = M𝟙. `RK.MHasOrder` is the same over all trees;
  `dk_mHasOrder_cat` is the trivial restriction, so the theorems apply to methods of order p in the usual sense.
- `DTab K n` (TeX 89-91): `A` lower triangular, `c`, `η`, `b`, with no relation between `Aη` and `Cη`.
  `DTab.HasOrder p := ∀ w, |w| + 1 ≤ p → b ⬝ᵥ (w(A,C) η) = 1/γ(τ_w)`, with `τ [] = leaf`,
  `τ (A::w) = node [τ w]`, `τ (C::w) = addLeaf (τ w)`. Since `1/γ(τ_w) = ⟨w(J,t) 1⟩`, this is the TeX
  definition. The `DTab.HasOrder.low_*` theorems therefore also cover tableaux with c ≠ A𝟙 (TeX 93).
- `dirkTab M hM b`: `A = M`, `c = M𝟙`, `η = 𝟙`. `dk_hasOrder_of_cat` proves
  `MCaterpillarOrder M b p → (dirkTab M hM b).HasOrder p` via `w(A,C)𝟙 = mEw M (τ_w)`, `tau_isCat` and
  `order (τ_w) = |w| + 1`. Its direction is the needed one (it uses only that each `τ_w` is a caterpillar).
- The reduction to minimal tableaux (`exists_isMinimal`, via `Nat.find`) quantifies over `DTab K m` with the
  same field `K`; the bound for the minimal `m ≤ n` gives the bound for `n` by `omega`.

Hypotheses: `Field K`, `CharZero K` (the TeX works in characteristic 0), the parity/range equations on p, and
the order conditions. None of them is contradictory or makes the theorems weaker than the TeX.

Non-vacuity: `dk_example_midpoint` proves `(dirkTab !![1/2] _ ![1]).HasOrder 2` over ℚ (implicit midpoint rule,
nonzero diagonal entry 1/2), so a genuine DIRK tableau with a nonzero diagonal satisfies the hypotheses of
`DTab.HasOrder.low_small`; it is sorry-free. The example is stated at the `DTab` level, not as
`RK.MCaterpillarOrder !![1/2] ![1] 2`; that the matrix-form hypothesis is satisfiable for such methods is
[H] clear by hand (b·1 = 1, b·c = 1/2), but it was not checked in Lean. For p ≥ 5 the hypotheses are met by
any explicit method of order p (strictly lower triangular matrices are `LowerTri`).

## 3. Forbidden constructs

`grep` over `lean/RKShort/Dirk/*.lean` for `axiom`, `native_decide`, `implemented_by`, `ofReduceBool`,
`unsafe`, `skipKernelTC`, `extern`, `admit`: none found. Only `set_option maxHeartbeats 8000000 in` (twice,
`Step.lean`), which is allowed. The `sorry`s are at `Ladder.lean:369` (`IsMinimal.two`) and `Small.lean:32, 37,
45` (`notthrice_a`, `notthrice_b`, `not_12356`), all on the `thm:main` path; the axiom output above shows that
`thm:low` does not use them. (The axiom check covers the imported non-Dirk files as well.)

## 4. Cleanup

The workstation copy was deleted; no jobs remain.

## Recommendation

Commit `thm:low` as proved for DIRK methods ([P], checked build and axioms). Minor, optional: a matrix-form
example (`RK.MCaterpillarOrder !![1/2] ![1] 2`) would make the non-vacuity of `dirk_low_small` itself
explicit; remove the unused simp argument `mulVec_diagonal` in `Example.lean:40`.
