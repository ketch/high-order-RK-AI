# Planning notes (Lean formalizer, 2026-12-04; paused by the manager)

Status of the manager's three planning tasks: task 1 (reuse search) mostly done, below; task 2
(simplifications) and task 3 (blueprint / leanblueprint) not started beyond reading the proof.

## 1. Reuse search

### D. K. Zhang, `dzhang314/RKResearch` (most important)

Read through the GitHub API only (no clone, no build, mathematics not checked), commit
`d325941d905e530e22816382d7b6d726466a42ed` (pushed 2026-12-04). Same toolchain as ours (Lean 4.36.0,
Mathlib `fc4f59e`). Apache-2.0.

* Palomar entry `PALOMAR-2026-12-04-000027` (registered 2026-12-04 07:50 UTC, review status
  "agent-reviewed"): `erk_order_eleven_lower` (real strictly lower-triangular tableau with
  `HasOrder 11` ⇒ `17 ≤ s`) and `erk_order_eleven_attained` (a 17-stage real tableau of order exactly
  11). Source `ai-generated/palomar/erk11` (573 files, about 3.3 MB). Permitted axioms: propext,
  Classical.choice, Quot.sound (checked by Palomar's Comparator).
* `ai-generated/lean/ERK-ORDER-NINE-ORDERED.md`: `RKCert.Paired.explicit_order_nine_at_least_thirteen`
  (module `RKCert.ERKOrderNineOrderedComplete`): over any ordered field, order 9 ⇒ `13 ≤ s`; "no sorry
  or native_decide". Their characteristic-0 column gives only 12 at order 9.
* `ai-generated/lower-bounds/README.md`: table of ERK/DIRK/SDIRK lower bounds for orders 1-20 over
  rings, char-0 fields and ordered fields (ordered: 9 → 13, 10 → 15, 11 → 17, 12 → 18, 13 → 20, ...),
  partly in Lean, partly paper proofs.
* Their definitions (`Challenge.lean`): `RKResearch.FiniteRootedTree` (`leaf`, `butcherProduct`),
  `order`, `factorial` (γ), `Φ` on `Matrix ι ι R`, `HasOrder p A b` (γ(t)·b^T Φ(t) = 1 for |t| ≤ p),
  `ERK A` (strictly lower triangular). Reusable to state our theorem in the same terms (replaces my
  `RTree`/`HasOrder`; a bridge between the two would be a short proof).

### Palomar

`palomar.lean-lang.org` did not resolve (DNS) on 2026-12-04; the registry is at
`https://palomar-registry.org/` (data: `https://data.palomar-registry.org/recent.json`, 200 most recent
entries). It is a registry of fixed snapshots of formalizations, not a library. Keyword search of the
200 entries: the only Runge–Kutta entry is Zhang's above; nothing on B-series, Gauss quadrature,
orthogonal polynomials, Beta integrals, resultants, Gröbner bases or Descartes' rule.

### Reservoir

Search of the `leanprover/reservoir-index` repository (GitHub code search; stopped by the API rate
limit after 9 queries): nothing for "Runge", "B-series", "rooted tree", "quadrature", "orthogonal
polynomial", "Sturm". Found:
* `alerad/leancert` 0.1.0 (commit 9a8e329, Lean v4.36.0): verified interval arithmetic, root
  existence/exclusion certificates, exact rational polynomial integration. Possible use: root
  exclusion for the cubics in ν (but our roots are needed only at integers, where `interval_cases` +
  monotonicity suffices).
* `girving/interval` (commit 2562d37, Lean v4.35.0): conservative floating-point interval arithmetic.
  Not needed.
* `hagb/lean-groebner`: archived, Lean nightly-2023-06; not usable.

### Mathlib (local copy, commit fc4f59e)

| topic | what exists | use |
|---|---|---|
| RK, trees, B-series | nothing in Mathlib | Zhang's definitions (above) |
| Beta integral | `Complex.betaIntegral`, `Complex.Gamma_mul_Gamma_eq_betaIntegral` (`Mathlib/Analysis/SpecialFunctions/Gamma/Beta.lean`), complex only | easier: induction with `t + (1-t) = 1`, `intervalIntegral.integral_comp_sub_left`, `integral_pow` (`Mathlib/Analysis/SpecialFunctions/Integrals/Basic.lean`) |
| positive integrals | `intervalIntegral.intervalIntegral_pos_of_pos_on`, `intervalIntegral.integral_pos_iff_support_of_nonneg_ae` (`MeasureTheory/Integral/IntervalIntegral/Basic.lean`), `integral_eq_zero_iff_of_nonneg` (Bochner) | Gram/positivity lemma of item 2 |
| orthogonal polynomials | `Polynomial.shiftedLegendre` (Rodrigues formula, symmetry), `Chebyshev`, `Hermite`; no Jacobi polynomials, no Gauss quadrature, no real-rootedness of orthogonal polynomials | the proof needs only explicit low-degree polynomials; check orthogonality by computing moments |
| finrank | `finrank_span_le_card`, `finrank_span_eq_card` (`LinearAlgebra/Dimension/Constructions.lean`), rank–nullity | Lemma Rank, kill spaces |
| triangular matrices | `Matrix.IsLowerTriangular`, `det_of_isLowerTriangular`, block-triangular API | not needed with my ℕ-indexed encoding (explicitness is built in) |
| resultants | `Polynomial.resultant` (Sylvester), `resultant_eq_prod_roots_sub`, `exists_mul_add_mul_eq_C_resultant` (`RingTheory/Polynomial/Resultant/Basic.lean`) | resultant steps can instead be checked as explicit Bézout identities with `linear_combination` |
| Gröbner / certificates | `polyrith` removed (Sage server shut down); core tactic `grobner` (`Init/Grind/Tactics.lean`, grind's Gröbner solver) closes polynomial goals from polynomial hypotheses without a printed certificate; `linear_combination` checks external cofactors | item 7: cofactors from Singular/sympy checked by `linear_combination`; try `grobner` directly on the 12 small systems |
| real roots | `Polynomial.card_roots_le_derivative`; Sturm only as a local sign lemma (`Analysis/Polynomial/SignRight.lean`); no Descartes rule, no interval arithmetic tactic | cubics in ν: `interval_cases` for small integers + monotone bound; P_10: `positivity` |

## Answer to the manager's question on characteristic 0 (from what I have read; not new work)

* NOTES.md states (A') (Sec. 10) and (A) (Sec. 13) "in characteristic 0" and Sec. 8 items 3-5 "over C";
  (B) (Sec. 11) "no mod-p input".
* "Positivity" appears in two forms. (i) Applied to fixed rational weights, e.g. "∫ t^a (1-t)^n q P_d = 0
  ⇒ q = 0": this is nonsingularity of a rational Gram/Hankel matrix, so it holds over every
  characteristic-0 field. (ii) Applied to tableau unknowns via complex conjugation (Sec. 10 step 6,
  Sec. 13 steps 2-3: "q = t - conj(c_6)", "∫(1-t)^m |t-c_8|^2 Jh = 0 impossible"); my reading is that
  these reduce to Cauchy–Schwarz-type inequalities among rational (or real algebraic) numbers, e.g.
  L(g)L(t^2 g) ≠ L(tg)^2, so they are valid over C. Sec. 13 says the only reality used is that the roots
  of the orthogonal cubic are real. I have not checked these steps line by line.
* Over C implies over every characteristic-0 field: each Sp_n(p,s) is a finite polynomial system with
  rational coefficients; if it has no solution over C, then 1 is in the ideal over Q, so it has no
  solution in any field of characteristic 0.
* The gap is Butcher 1985 (and 1965): NOTES only says the 1985 paper's proof covers every integer n
  (pages 521-523 and 530 were read); nothing in the project says whether it works over C. Zhang's table
  gives 11 stages at order 8 in all columns (rings, char 0), which covers Sp_0(8,10) = ∅ but not the
  weighted Sp_n(8,10), n ≥ 1, that our final step needs.
* My Lean definitions are over ℝ (manager's decision); a char-0 version would need a field parameter.

## leanblueprint (task 3; from prior knowledge, not verified today)

leanblueprint (P. Massot) is a Python package (`pip install leanblueprint`) built on plasTeX; the
dependency graph needs Graphviz with `pygraphviz` (C headers), and the PDF needs a LaTeX installation.
It fits this project (a theorem with about 30 lemmas and explicit computational leaves). Building the
web version is light (seconds, well under the laptop limits) once installed; `pygraphviz` needs the
Graphviz C library, which may need Homebrew on the laptop (ask first) or could be done on the
workstation. Not installed; not written.
