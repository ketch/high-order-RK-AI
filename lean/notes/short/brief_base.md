# Brief: part base (definitions and first identities of short_proofs.tex)

Files you own: `lean/RKShort/Defs.lean`, `lean/RKShort/Normalize.lean`, `lean/RKShort/Residual.lean`,
`lean/RKShort/Cut.lean`, `lean/RKShort/Bridge.lean`, blueprint `lean/notes/short/base_blueprint.md`.
Workstation copy `~/rk_short_base2`, helper prefix `base_`.

`Defs.lean` is the interface for all later parts of the paper, so get it right and keep it small and
transparent: a checker must be able to compare each definition with the TeX line by line.

## Definitions (TeX 154–172, 184–226, 245–346)

Use finite matrices over `Fin n` (Mathlib `Matrix`), a field `K` (`[CharZero K]` only where needed).
Suggested design (you may improve it; justify changes in the blueprint):

* `structure GTab (K) [Field K] (n : ℕ)`: `A : Matrix (Fin n) (Fin n) K`, `c η b : Fin n → K`,
  `strictLower : ∀ i j, i ≤ j → A i j = 0`, `eta : A *ᵥ η = fun i => c i * η i` (that is Aη = Cη with
  C = diag(c)). This is the TeX's generalized tableau (Definition, 320–324) minus the order conditions.
* `GTab.letter : Letter → Matrix` (`A ↦ T.A`, `C ↦ diagonal T.c`), `GTab.word : Word → Matrix` with
  `word [] = 1`, `word (Z :: w) = letter Z * word w` (the word Z₁⋯Z_l acts as the product).
* `tau : Word → RK.RTree` with `tau [] = RK.leaf`, `tau (A :: w) = RK.RTree.node [tau w]`,
  `tau (C :: w) = RK.addLeaf (tau w)` (TeX 162–166), and γ = `RK.RTree.gamma`.
* `GTab.HasOrder T p : Prop := ∀ w : Word, w.length + 1 ≤ p → T.b ⬝ᵥ (T.word w *ᵥ T.η) = 1 / ((tau w).gamma : K)`
  (the TeX's `|w| ≤ p-1`; say in a docstring why `+1 ≤ p`).
* `mu j = A C^(j-1) - (1/j) C^j` and `muHat j = C^(j-1) A - (1/j)(1 - C^j)` as matrices (184–217).
* Spaces (251–284) as `Submodule K (Fin n → K)` spanned by the given sets: `E ℓ`, `F ℓ` (columns,
  j ≥ 2, |w| + j ≤ ℓ), `Ehat k`, `Fhat k` (rows `(b ᵥ* muHat j) ᵥ* word w`, j ≥ 1, j + |w| ≤ k). Rows
  and columns are both `Fin n → K`; "v x" is `v ⬝ᵥ x`.
* `IsMinimal p T : Prop := T.HasOrder p ∧ ∀ m (T' : GTab K m), T'.HasOrder p → n ≤ m` (TeX 335–337).
* The classical method: for `M : Matrix (Fin s) (Fin s) K` with `RK.StrictLower M` and `b`, the
  generalized tableau with `c = M *ᵥ 1`, `η = 1` (TeX 326).

## Targets (each a public theorem typed by a `…Statement` or with a docstring naming TeX lines)

1. `Normalize.lean`, order-one normalization (177–182): for the classical method (η = 1, c = A1),
   every nonempty word column has first entry 0, and changing `b₁` to `b₁ + (1 - b ⬝ᵥ 1)` gives
   `b ⬝ᵥ 1 = 1` and leaves every `b ⬝ᵥ (word w *ᵥ 1)` with `w ≠ []` unchanged.
2. `Residual.lean`, the rewrite (eq. caterpillar-rewrite, 194–209): for `[CharZero K]`,
   `T.HasOrder p ↔ (bushy conditions bCʳη = 1/(r+1), 0 ≤ r ≤ p-1) ∧ (b w μ_j η = 0 for j ≥ 2,
   |w| + j ≤ p-1)`, both directions as in the TeX. And the row residual identity (214–226):
   `T.HasOrder p → b μ̂_j w η = 0` for j ≥ 1, j + |w| ≤ p-1.
3. `Cut.lean`: the spanning claims (258–260 and 285–286: adjoining `C^i η`, i ≤ ℓ, to `F ℓ` spans
   `E ℓ`; `A • F ℓ + C • F ℓ ≤ F (ℓ+1)`; the row analogues), the orthogonality `Ehat k ⟂ F ℓ` and
   `Fhat k ⟂ E ℓ` for k + ℓ ≤ p-1 (305–307), and the cut bounds (eq:cut-bounds, 309–316):
   `finrank (E ℓ) + finrank (Fhat k) ≤ n` and `finrank (F ℓ) + finrank (Ehat k) ≤ n`.
4. `Bridge.lean` (stretch goal, do it if time allows): `RK.MCaterpillarOrder M b p` (classical
   caterpillar order of a strictly lower triangular `M`) implies `HasOrder p` of the classical
   generalized tableau; reuse `RKBound/Caterpillar.lean`, `RKBound/Matrix.lean`. Check first how
   `MCaterpillarOrder` is defined and report whether the converse holds too.

## Phases

1. Blueprint `base_blueprint.md` (definitions with TeX lines; each target: Lean statement, TeX lines,
   proof steps naming Mathlib lemmas checked by grep, estimated lines; risks; fidelity notes) and a
   compiling skeleton of all files (no sorry in definitions; sorry only in proof bodies). Then **stop
   and report** (short message). The supervisor reviews `Defs.lean` against the TeX before you continue.
2. After the go-ahead: proofs, `#print axioms` (scratch file, deleted afterwards), final report.
