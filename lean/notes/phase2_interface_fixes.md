# Phase II: interface fixes for the stub agent (collected from the blueprint checks)

Source: `p2a_tools_blueprint_check.md`, `p2d_thmA_steps123_blueprint_check.md`, `p2c_thmB_blueprint_check.md`.
The stub agent must resolve all of these when it fixes definitions and statements.

1. **Names (one set for all parts).** `polyJ` (not `Jp`), `pair`, `Lmom` (linear map), `momR` (not
   `polyMom`), `rcomb`/`rpoly` with `y : Word → K`, `IsRight` (not `HasRight`), `IsLeft`/`lvec`/`lmom`,
   `Wt` with a `Wt_iff` lemma to p2a's `InW`, `Irred.mono`. Polynomials are Mathlib `K[X]`; weights stay
   moment sequences `ℕ → K` as in `IsG`.
2. **`Irred`:** dual form in p2a, span form in p2c/p2d; `irred_iff_span` is required.
3. **Support statements are bounded.** Vectors are defined on all of ℕ; never state `∀ i, j ≤ i → u i = 0`
   without an upper bound s−1 (p2d's T-left/A1a as written cannot be delivered), or use `cut`.
   Same for right combinations (`rcomb a y k i` may be nonzero for i ≥ s) and lem:T5's support.
4. **Missing lemma** `momR_peel` (= p2d's `peelPoly`, A0m): J^*((1−t)^n q) = (1−t)^{n+1} q' with
   deg q' ≤ deg q, q' ≠ 0 if q ≠ 0. Put it in the Calc file.
5. **Instantiation table additions:** lem:rightcut at r = 7 (thm:B, p2c's simplification); the budget
   left length 2 + right length ≤ 4 at p = 8 (thm:A Steps 2(d), 3).
6. **lem:irr(a)** must export the strict-increase (strong) form; lem:peel the general γ identity.
7. **Tail lemmas T4/T5** in polynomial form H_j = `Lmom (n+j) h`, with the eq:pair bridge inside;
   T4(b) returns orthogonality for i < 3.
8. **prop:supp + lem:hforms at r = 5** as one disjunction keeping the moment information (p2d's H1–H5),
   or both lemmas plus that corollary.
9. **cor:leftcut hypothesis:** b_s ≠ 0 and c_s ≠ 1 (derive δ_s ≠ 0 inside).
10. **Real-root transfer:** `root_transfer` via `minpoly` (proof in `scripts/check_p2a_lean.lean`);
    add ~2 lemmas from three IVT roots to `Splits` of P_ν over ℝ. p2d's resultant certificates for
    Step 2(e) avoid it there; decide per use.
11. Normalization: r = q·(1−t)^n/n! (p2c) vs (1−t)^n q (proof.tex) differ by n!; pick one.
12. **Witness (part f):** the production certificate generator must tie each table density to `gamma`:
    define the density of each `atvD k` entry as `k * fvg_{k−1,j}` (or check it in T1); in the prototype
    the densities in T2/T4 are Python literals, which the coverage proof cannot connect to `gamma`.
    Also run the missing T0 and T2 (n ≤ 6) checks.
