# Lean 4 plan for the caterpillar stage barriers

## Deliverables

1. **First release — the full displayed corollary** (`cor:bounds` in [linear_spine.tex](../writeup/linear_spine/linear_spine.tex)). For every field K of characteristic zero and every explicit s-stage tableau over K with c=A1 satisfying the rooted caterpillar conditions through order p, prove **both** assertions
   - for every n ≥ 0, if p ≥ uₙ then s > p+n, where u₀=5 and uₙ₊₁=⌊(4uₙ+2n+3)/3⌋;
   - if p ≥ 8 then s ≥ p+3.

   The first assertion requires Butcher (1975) for arbitrary n. The second uses the weighted ten-stage obstruction of Butcher (1985). Both theorems must be proved in Lean before this release. This corollary concerns lower bounds and requires no attaining tableaux.

2. **Second release — the main result of [proof.tex](../writeup/proof/proof.tex)** (`thm:main`). Prove emptiness of the word-only weighted system Catₙ(9,12) for every n and K, deduce s ≥ p+4 for all p ≥ 9 for caterpillar order and hence full rooted-tree order, and certify a real 13-stage witness for the equality at order nine.

The Lean interface for order throughout is an algebraic predicate on a tableau. In the linear-system application of the main theorem the formal conclusion is the obstruction for the necessary caterpillar coefficients. The manuscript supplies their interpretation as local error on linear systems. State this boundary in the release notes: the algebraic obstruction and sharp stage count are kernel-checked, while the analytic equivalence is cited. ODE solutions, local-error asymptotics, and existence or correctness of B-series are outside both releases.

## Existing code


The existing [Lake project](lakefile.toml) builds with Lean and mathlib v4.36.0. The following declarations already exist over the reals.

| File | Reusable work | Remaining interface |
|---|---|---|
| [Defs](RKBound/Defs.lean) | Words, stage vectors, beta moments, word-only `RK.Sp`, mass-normalized `RK.Sp1`, endpoint predicate `RK.F` | Parameterize coefficients by a field. |
| [Peel](RKBound/Peel.lean) | Adjoint action of A on a finite sum, beta-moment recurrences, one-step peeling, iterated normalized peeling, padding | Generalize to characteristic zero and expose iterated word-only peeling if needed. |
| [Order](RKBound/Order.lean) | Rooted trees, density and elementary weights, the rooted caterpillar construction, `RK.HasOrder.sp1` | Transport the arithmetic identities to the general field. |
| [Main](RKBound/Main.lean) | `RK.two_ends`, `RK.not_sp1_9_12`, `RK.stage_bound` | The current stage bound takes **three** proof arguments: `Butcher1985`, `StatementA`, `StatementB`. The normalized impossibility theorem does not yet expose the manuscript's word-only conclusion. |

The local [comparison with Zhang's theorem](ZHANG_CHECK.md) records a checked order-nine lower bound over ordered fields for full tree order. That is a useful comparison theorem. Reusing it for the weighted base case would require a separate implication from a tableau satisfying the weighted caterpillar conditions to its hypotheses. The current proof supplies no such implication.

## Shared definitions

Write **Catₙ(p,s)** for the weighted rooted caterpillar system. In the field-generic Lean API, rename the current `RK.Sp` and `RK.Sp1` predicates to `RK.Cat` and `RK.Cat1`, respectively. Use the same convention for derived declarations, for example `RK.HasOrder.cat1`. The inventory above uses the names currently present in the source.

Generalize the scalar-dependent definitions in `Defs`, `Peel`, and `Order` to `[Field K] [CharZero K]`. Keep words and trees independent of K. Retain the existing natural-index tableau with sums over `range i` for peeling. Provide a finite-matrix interface with strict lower triangularity, restriction to `Fin s → K`, and agreement of the two presentations on word evaluations and finite dot products. Provide a lemma for the zero first coordinate of every word vector. Instantiate principal results at ℂ as well as ℝ to detect accidental order assumptions on K.

Define `CaterpillarOrder` by densities and elementary weights on rooted trees. Show that each non-leaf caterpillar is obtained from the two-vertex tree by adding a root or a leaf at the root, and that these operations implement the A and C letters. The leaf supplies the mass condition at p ≥ 1. This gives the bridge to the unweighted word predicate required by both papers, with the mass condition kept separate. In particular the weighted 1985 obstruction must use `Cat`, which quantifies only over words. Use `HasOrder` implying caterpillar order for the final classical bound. These are induction proofs about finite trees.

## Phase I — Butcher over characteristic zero

**I.1. Start with the 1985 theorem.** The target is
`∀ (n : ℕ) (a : Tab K) (b : Vec K), ¬ Cat n 8 10 a b`.
Translate (1.3) of [Butcher (1985)](../literature/Butcher-1985-nonexistence.pdf) into the existing beta-moment normalization. Develop Table 2.1 in two layers: derive each moment identity from words of admissible length, and prove its reduction to a short finite sum by strict triangularity and the stated case hypotheses. Verify one complete row and the cubic–quintic coprimality calculation in case 0 first. Then encode the numbered cases as implications to later cases or contradiction. Supply every nonzero denominator before field division. For the exceptional cubic, prove nonvanishing at natural n in ℤ and transport it to K. An external polynomial calculation can generate Bézout coefficients for Lean to check.

**I.2. Export the 1985 stage bound.** From a hypothetical tableau with p ≥ 8 and s ≤ p+2, pad to p+2 stages and peel p−8 times. The resulting ten-stage tableau would satisfy `Cat (p-8) 8 10`. Export both the weighted obstruction and the unweighted all-p corollary. The order-nine proof will import the former directly.

**I.3. Formalize the 1975 general bound.** Follow [Butcher (1975)](../literature/Butcher-1975.pdf) in three pieces.

| Part | Formalization target | Check before proceeding |
|---|---|---|
| §3, generalized schemes | Encode the auxiliary abscissas d and the (m,n)-order conditions on Butcher’s tree set T′. Prove the tree-set bridge to rooted caterpillars and specialize ordinary tableaux via d=c and (m,n)=(1,0). Formalize the stage-reduction lemmas and propagation of nonexistence. | Verify the moment normalization under each reduction. Keep d independent of c inside the generalized lemmas. |
| §4, degeneracy | Prove the degeneracy and reduction results through Theorem 4.3. For (4.1) establish nonsingularity of the beta-moment matrix for arbitrary size q. | Its entries are rational. Prove its determinant nonzero over ℚ, e.g. by identifying its real image as a positive definite Gram determinant, then map that rational determinant to K. Fixed low-dimensional determinants do not cover this theorem. |
| §5, induction | Define u by recursion on naturals, using natural division by 3. Prove the index inequalities of Lemmas 5.1–5.2, the small base obstruction, and the inductive degeneracy assertion at s=p+n. Specialize to an ordinary tableau and carry out the final stage deletion and contradiction. Pad smaller tableaux as needed. | Export a theorem quantified over all n and p. Check u₀,u₁,u₂,u₃ = 5,7,11,17 as indexing tests. |

**I.4. Release the corollary.** Combine I.2 and I.3 into one declaration. Its intended interface, with proposed names, is

```lean
theorem caterpillar_stage_barriers {K : Type*} [Field K] [CharZero K]
    {p s : ℕ} (a : Tab K) (b : Vec K) (h : CaterpillarOrder a b s p) :
    (∀ n : ℕ, u n ≤ p → p + n < s) ∧ (8 ≤ p → p + 3 ≤ s)
```

Export the finite strictly lower-triangular matrix version with c defined as the row sums. As regression examples, derive the lower bounds 6, 7, 9 and 11 at orders 5, 6, 7 and 8. Audit the generic theorem itself: the test cases alone do not meet the phase goal.

## Phase II — the order-nine obstruction and sharpness

The labels below refer to `proof.tex`. I.1 provides the ten-stage obstruction and I.3 provides the general rational Gram lemma.

| Milestone | Manuscript nodes | Implementation and exit test |
|---|---|---|
| 1. Polynomial calculus | `lem:calc`, `lem:hankel`, `cor:hankel`, `lem:Rk` | Build the moment functional by applying the beta moments coefficientwise. Define integration from zero on monomials and its adjoint. Prove the commutator, moment shifts and exact image of each word. Prove the required Gram matrices invertible over ℚ and transport nonvanishing to K. Check both normalized and unnormalized conventions and their factor of n!. |
| 2. Stage spaces | `lem:irr`, `lem:red`, `lem:rank`, `lem:orbit`, `cor:leftcut`, `lem:W`, `cor:Wdim`, `lem:rightcut` | Implement word combinations of bounded length and their maps to stage vectors and polynomials. Use spans, kernels, ranges and finite-dimensional rank–nullity. For stage deletion, prove on every surviving stage that all word vectors agree after redistributing the deleted coefficient. For the right cut, identify the annihilator as the image of the weight-space map. Instantiate both cuts at the exact dimensions used in Sections 6–7. |
| 3. Diagonal blocks and tails | `prop:cut`, `prop:geom`, `prop:supp`, `prop:weights`, `lem:hforms`, `lem:66`, `lem:T4`, `lem:T5` | Prove the diagonal moment recurrence and support classification, and obtain polynomial-weight exclusions from the Gram result. Develop the four- and five-stage tails on local coordinates, with a single lemma for pairing a tail against a left word. Check the length budgets and every zero/nonzero branch. These two work streams can proceed independently after their interfaces are fixed. |
| 4. Order-nine endpoint B | `thm:B` | Apply the proved weighted 1985 theorem to exclude a reducible tableau, a zero final weight, and a zero final subdiagonal. Cut after six stages. Identify the right polynomial space with one of the two consecutive-monomial spans, impose the seventh-stage zero, and apply the five-stage tail. Exit theorem: `StatementB K`. This exercise uses all the principal cut interfaces and no elimination certificate. |
| 5. Order-eight endpoint A | `thm:A`, Steps 1–3 | Split the proof into named nodes: vanishing through stage six forces zero polynomial; the left restriction to the last five stages is bijective; the two-stage overlap gives the commutator equation; the connecting entry is nonzero; hence the middle nodes agree. Then package the three moment families and four necessary tail alternatives. In the R4 branch retain the dependency on the six-order endpoint `lem:66`. |
| 6. Close A and assemble | `thm:A`, Steps 4–5, Appendix A (`app:computer`), `prop:final`, `thm:main` | Sparse families (Step 4): Gaussian quadrature — the evaluation identity by division by t−y, the node ratio of two roots of the orthogonal quadratic or cubic, and the two cubic resultants of Appendix A (exceptional polynomials f, e). Geometric family (Step 5): the 4×4 moment system for ψ, then univariate resultants (R1: Q₁ of degree 6 and Q₂ of degree 18 in x, R = f⁶g*²P₁₀) and a univariate gcd (R2: f g*, R3: g*²); the R4 endpoint branch y=1 via `lem:66`. Exit theorem: `StatementA K`. Use both endpoints to prove word-only two-end truncation to the forbidden ten-stage system at index n+1. Export `noCat912` and use padding and iterated peeling to obtain the bound for every p ≥ 9. |

**Real sharpness.** Add an independent existence theorem. Start from [the algebraic coefficient tower](../data/moenius13_order9_tower.json) and [the exact verifier](../verify_moenius13.py). Prove existence of one real specialization with all required denominators nonzero. Certify the order conditions symbolically in the tower and transport them to that specialization. Prove that the canonical nonplanar tree enumeration through order nine covers the project's recursively defined trees up to permutations of sibling lists, and that weights and density respect those permutations. Testing 486 representatives becomes a proof only after this coverage lemma. Combine the existence theorem with the lower bound to obtain the minimum.

## Phase II certificate strategy

Follow the revised proof.tex (commits d12fa77, 6dcd1f5, 734e54d). The weight exponent in `thm:A` is n (earlier drafts used m; `StatementA` in `Main.lean` still names its bound variable m). The exact computations are generated and checked by [check_proof.py](../writeup/proof/check_proof.py); the parameter is ν during elimination and is specialized to n ≥ 0 at the end.

* Every elimination step is a univariate resultant (Sylvester determinant identity: a common zero forces the resultant to vanish) or, in R2/R3, a univariate gcd in ℚ[ν] with an explicit Bézout combination. Lean only needs the necessary vanishing identities, e.g. cofactors U, V with U·A + V·B = R after clearing denominators; minimal eliminants and multiplicities are optional.
* Record units, cleared denominators and every removed content factor. Removed factors are nonzero constants times products of ν+ℓ with ℓ ≥ 1, nonzero in K. After substituting y = Y the only new denominator is U_j, proved nonzero in Step 5. Never specialize an identity in a fraction field until these obligations have been discharged.
* Generate integer coefficient arrays and check polynomial identities in the kernel. Prototype the hardest case first (R1: Res_x of degrees 6 and 18) and measure build time and peak memory before fixing the encoding. Start with the sparse d=1 cubic resultant to establish the certificate interface.
* The exceptional polynomials f, g*, e have one positive root each and sign changes f(8)<0<f(9), g*(7)<0<g*(8), e(3)<0<e(4); P₁₀ has positive coefficients. Prove nonvanishing at natural n by a finite check plus a shifted expansion with positive coefficients, in ℤ or ℚ, and transport to K.

**Reality and positivity.** The unknown tableau lives over an unordered field. Keep a small interface for the three nonzero quantities in Step 2(e), the R4 integral in Step 5 and the exclusion of y=0,1 for the sparse cubic. First test whether these can be discharged by explicit rational polynomial certificates. The revised proof uses positivity in a real embedding of ℚ(x) (Step 2(e), the R4 integral in Step 5, `rem:79`); x is a root of an orthogonal polynomial with rational coefficients, so ℚ(x) embeds in ℝ with x ∈ (0,1). For example, compute coprimality identities against the defining orthogonal cubic, and evaluate the sparse cubic at the two endpoints. The three Step 2(e) resultants already have an exact arithmetic implementation in [the coefficient checks](../analysis/char0/char0_checks.py). If using the manuscript's positivity proof directly, establish positivity over ℝ for the specified cubic roots, then transfer the resulting nonvanishing to K via coprimality over ℚ or an embedding of ℚ(x). No ordering on K is needed. The general Gram lemma has a separate solution via positive definiteness over ℝ and base change of a rational determinant, or fixed-size symbolic beta-moment determinants.

## Blueprint and acceptance

Use the existing Lake project with a theorem-level blueprint under `lean/blueprint/src/`. Give the two papers distinct label prefixes. The phase-I corollary has two proof dependencies: the general 1975 theorem and the peeled consequence of the 1985 theorem. The phase-II endpoints depend on the weighted 1985 theorem and the stage-cut lemmas. The real upper-bound witness is a separate dependency of the sharp minimum theorem. The order-seven side remark in `proof.tex` is outside the main theorem's dependency graph.

Use `\lean` for fully qualified names, `\uses` for statement and proof dependencies, and `\leanok` for completed statements and proofs. Build the pinned Lake project, render the blueprint and run `leanblueprint checkdecls`. Inspect the exported types and `#print axioms` at each release. Require no unresolved Butcher or endpoint hypotheses, no `sorryAx`, and only accepted standard Lean foundations. Test the finite-matrix lower bounds over ℝ and ℂ. For phase II separately audit the real witness and the conjunction establishing the minimum. [Blueprint documentation](https://github.com/PatrickMassot/leanblueprint#editing-the-blueprint)
