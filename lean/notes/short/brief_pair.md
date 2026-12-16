# Brief: part pair (round 2; item 8 of PLAN.md): eq:pair and lem:sep

Files you own: `lean/RKShort/Pair.lean`, `lean/RKShort/Sep.lean`, blueprint
`lean/notes/short/pair_blueprint.md`. Helper prefix `pair_`. Round 1 (`Defs`, `Residual`, `Cut`,
`Bridge`, `Algebra/*`) is committed and frozen: import it, do not edit it.

TeX: `writeup/proof/short_proofs.tex` 419–473 (read 154–475 for context).

## Definitions (suggested; justify changes in the blueprint)

* Column expressions: `y : Word →₀ K` with all words of length ≤ ℓ (`∀ w ∈ y.support, w.length ≤ ℓ`).
  Column `T.col y = ∑ w ∈ y.support, y w • (T.word w *ᵥ T.η)`; column polynomial
  `colPoly y = ∑ w ∈ y.support, y w • RK.wpoly w 1` (the TeX's Q_w = w(J,t)1, TeX 422–428;
  `RK.wpoly` sends A to `RK.polyJ` and C to multiplication by X).
* Row expressions: `x : Word →₀ K`, row `T.row x = ∑ x u • (T.b ᵥ* T.word u)`, row polynomial
  `rowPoly x = ∑ x u • rpoly u`, where `rpoly u` reads u from left to right starting with 1, applying
  `RKShort.Jstar` for A and multiplication by X for C (TeX 437–439): e.g. a helper
  `rpolyAux : Word → K[X] → K[X]`, `rpolyAux [] P = P`, `rpolyAux (Z :: u) P = rpolyAux u (op Z P)`.
* Keep definitions in `Pair.lean`; they become part of the frozen interface for later rounds.

## Targets

1. Basic facts (TeX 425–429, 452–453): `ang (RK.wpoly w 1) = 1/γ(τ_w)`;
   `ang (P * RK.polyJ Q) = ang (Jstar P * Q)` (TeX 434–435); the column residual expressions have
   polynomial zero and so do the row residual ones.
2. **eq:pair** (TeX 442–449): `[CharZero K]`, `T.HasOrder p`, row expression of lengths ≤ k, column
   expression of lengths ≤ ℓ, `k + ℓ + 1 ≤ p` ⟹ `T.row x ⬝ᵥ T.col y = ang (rowPoly x * colPoly y)`.
3. TeX 454–456: `T.col y - (colPoly y).eval-at-C applied to η ∈ T.F ℓ` (write Q(C)η as
   `Polynomial.aeval T.C (colPoly y) *ᵥ T.η`), and `T.row x - b P(C) ∈ T.Fhat k`; and the
   characterizations `T.F ℓ = {T.col y | lengths ≤ ℓ, colPoly y = 0}`,
   `T.Fhat k = {T.row x | lengths ≤ k, rowPoly x = 0}` (no order conditions needed here, any field
   of char 0 for the 1/j; check).
4. TeX 458–460: if `T.c 0 = 0` (n > 0), the column of an expression with polynomial P has first entry
   `P.eval 0 * T.η 0`; and the Gram fact: `Q` of degree ≤ k with `ang (t^i (1-t)^j * Q * r) = 0` for
   all `r` of degree ≤ k is zero (reuse `RK.hankel_a` / `RK.hankel_a_Lmom`; `RK.Lmom n` has weight
   (1-t)^n/n!).
5. **`lem:sep`** (TeX 462–473), for `[CharZero K]`, `T.HasOrder p`, `n > 0`, `T.η 0 ≠ 0` (in the TeX this
   comes from minimality; taking it as a hypothesis gives a stronger theorem; `T.c 0 = 0` follows from
   `T.eta` and strict triangularity):
   (a) if `2ℓ ≤ p`: two column expressions of lengths ≤ ℓ with the same column have the same
   polynomial; and `finrank (T.E ℓ) = ℓ + 1 + finrank (T.F ℓ)`;
   (b) if `2k + 1 ≤ p` (the TeX's 2k ≤ p−1): the same for rows, and
   `finrank (T.Ehat k) = k + 1 + finrank (T.Fhat k)`.
   Also export the polynomial map on `E ℓ` if convenient (a linear map `E ℓ → K[X]` with kernel `F ℓ`
   and range `ℙ_ℓ`); the next part (lem:growth, lem:end, thm:count) uses eq:pair and lem:sep.

Phases as in round 1: blueprint + compiling skeleton (sorry only in proof bodies) → stop and report →
after the go-ahead, proofs, build, `#print axioms`, final report under 250 words.
