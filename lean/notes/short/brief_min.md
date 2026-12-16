# Brief: part min (round 2; item 9 of PLAN.md): minimal generalized tableaux

Files you own: `lean/RKShort/Minimal.lean` (and, if you want to split, `lean/RKShort/Delete.lean` for
stage deletion and conjugation), blueprint `lean/notes/short/min_blueprint.md`. Helper prefix `min_`.
Round 1 (`Defs`, `Residual`, `Cut`, `Bridge`, `Algebra/*`) is committed and frozen: import it, do not
edit it.

TeX: `writeup/proof/short_proofs.tex` 318–414 (read 154–475 for context).

## Targets

1. **Existence** (TeX 335–337): every generalized tableau of order p with s stages gives a minimal
   one: `T.HasOrder p → ∃ n ≤ s, ∃ T' : GTab K n, T'.IsMinimal p`. (Nat.find.)
2. **Stage deletion and change of coordinates** (TeX 348–353, 371–380, 386–389): (i) if row j of `A`
   is zero and `η j = 0`, deleting stage j gives a `GTab K n` (from `GTab K (n+1)`) with the same
   products `b w η` for every word; (ii) the same if column j of `A` is zero and `b j = 0`; (iii) for an
   invertible lower triangular `T` commuting with `C`, `(T A T⁻¹, C, T η, b T⁻¹)` is a generalized
   tableau with the same products. Use `Fin.succAbove`/`Fin.removeNth` or similar for deletion.
3. **Minimality facts** (TeX 348–354): for `T.IsMinimal p` with `p ≥ 1`: `n ≥ 1`, `η 0 ≠ 0`,
   `b (last) ≠ 0`, `c 0 = 0`.
4. **`lem:min`** (TeX 356–390): for `T.IsMinimal p`, the columns `T.word w *ᵥ T.η` span `Fin n → K` and
   the rows `T.b ᵥ* T.word w` span it too.
5. **`cor:common-eigenvectors`** (TeX 392–405): `A x = 0`, `C x = λ x`, `b ⬝ᵥ x = 0` ⟹ `x = 0`; and
   `u A = 0`, `u C = λ u`, `u ⬝ᵥ η = 0` ⟹ `u = 0`.
6. **eq:second-stage** (TeX 407–414): for `T.IsMinimal p` with `n ≥ 2`: `c 1 * η 1 = A 1 0 * η 0`,
   `A 1 0 * η 0 ≠ 0`, `(T.mu 2 *ᵥ T.η) 1 = -(1/2) * c 1 ^ 2 * η 1`, and this is `≠ 0`. Also: if
   `T.IsMinimal p` and `p ≥ 2` then `n ≥ 2` (from `b η = 1`, `b C η = 1/2`, `c 0 = 0`), so later parts
   can drop the hypothesis `n ≥ 2`.

Statements use `T.IsMinimal p` exactly as defined in `Defs.lean`; do not weaken it. Where a weaker
hypothesis suffices (e.g. lem:min only needs that no generalized tableau of order p has fewer stages),
state the theorem with `IsMinimal` anyway, and note the weaker form in the blueprint.

Phases as in round 1: blueprint + compiling skeleton (sorry only in proof bodies) → stop and report →
after the go-ahead, proofs, build, `#print axioms`, final report under 250 words.
