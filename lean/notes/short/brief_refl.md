# Brief: part refl (round 3; items 12–13 of PLAN.md): triangular-C remark, lem:reflection

Files you own: `lean/RKShort/Triangular.lean`, `lean/RKShort/Reflect.lean`, blueprint
`lean/notes/short/refl_blueprint.md`. Helper prefix `refl_`. You import rounds 1–2 (frozen; all
proved): `RKShort.Defs`, `RKShort.Pair` (column and row expressions and their polynomials,
`colPoly`, `rowPoly`, `GTab.col`, `GTab.row`, `exprLE`, `mem_F_iff`, `mem_Fhat_iff`,
`col_sub_aeval_mem_F`, `row_sub_aeval_mem_Fhat`, `HasOrder.eq_pair`), `RKShort.Sep`,
`RKShort.Minimal` (`IsMinimal`, `exists_isMinimal`), `RKShort.Bridge`, `RKShort.Algebra.AngReal`.
Never edit their files.

## Targets

1. **Triangular-C remark** (TeX 1343–1344, last two sentences): if `C` is only required to be lower
   triangular, then on polynomials modulo `t^p` (basis `1, t, …, t^(p-1)`), `A = J` (integration
   from 0) and `C` = multiplication by `t`, `η = 1`, `b P = ∫₀¹ P`, satisfy `Aη = Cη` and all
   caterpillar conditions of order `p` (`b w η = 1/γ(τ_w)` for `|w| ≤ p - 1`) in dimension `p`.
   `GTab` has `C` diagonal, so state this for matrices directly: for every `p ≥ 1` (over a field of
   characteristic 0, or `ℚ`), there are `A C : Matrix (Fin p) (Fin p) K`, `η b : Fin p → K` with
   `A` strictly lower triangular, `C` lower triangular (say how you encode it; Mathlib has
   `Matrix.BlockTriangular` and `Matrix.lowerTriangular`-style notions, or state `∀ i j, i < j → C i j = 0`),
   `A *ᵥ η = C *ᵥ η`, and for every word `w` with `w.length + 1 ≤ p`,
   `b ⬝ᵥ (wordOf A C w *ᵥ η) = 1/(tau w).gamma`, where `wordOf` is the word product with these
   matrices (define it the way `GTab.word` is defined, or reuse `GTab.word`'s pattern). Say which
   reading of the TeX's "satisfy all conditions of order p" you formalize (the caterpillar
   conditions, as everywhere in the paper), and whether `bA = b(I - C)` also holds (D(1)); state it
   if it does. The point of the remark: none of the stage bounds above `p` follow from triangularity
   alone; a corollary such as "the count bound `3p ≤ 2n + 4` fails for `n = p`, `p ≥ 5`" is welcome
   but not required.
2. **`lem:reflection`** (TeX 580–625): define the reflection `(Ã, C̃, η̃, b̃) = (Π Aᵀ Π, Π(I−C)Π,
   Π bᵀ, ηᵀ Π)` (`Π` reverses `Fin n`, `Fin.rev`) of a `GTab` satisfying D(1) (`bA = b(I − C)`,
   i.e. `T.b ᵥ* T.muHat 1 = 0`), as a `GTab K n` (needs D(1) for its `eta` field). Then:
   (a) if `T.HasOrder p` then the reflection `HasOrder p`; (b) the reflection satisfies D(1);
   (c) for every `k`, `v ↦ Π vᵀ` maps `T.Ehat k` onto the reflected `E k` and `T.Fhat k` onto the
   reflected `F k` (state as `Submodule.map` of the linear equivalence equal to the reflected space);
   (d) a row expression with row polynomial `P(t)` gives a reflected column expression with
   polynomial `P(1−t)` (state it on expressions, `Word →₀ K`: e.g. a map `refl_expr` with
   `T'.col (refl_expr x) = Π (T.row x)` and `colPoly (refl_expr x) = (rowPoly x).comp (1 - X)`,
   preserving `exprLE k`); (e) "if the original stage count is minimal, the reflected count is
   minimal as well": `T.IsMinimal p → T'.IsMinimal p` (the stage count is the same). Check the
   orientation of the TeX's formulas (does `bA = b(I−C)` give `Ãη̃ = C̃η̃`?) and whether the lemma
   needs `p ≥ 1` or characteristic 0.

## Phases

1. Blueprint + compiling skeleton (sorry only in proof bodies); for each public statement give the
   TeX lines. Build with `~/dh_lean/bin/check.sh ~/rk_short_refl RKShort.Reflect <cores>` (and
   `RKShort.Triangular`). Then **stop and report** the statements (under 250 words) and wait for the
   supervisor's go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem, final report (files,
   what is proved, axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_refl`, cores given in your prompt.
