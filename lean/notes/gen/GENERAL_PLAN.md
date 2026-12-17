# Lean formalization of the general construction (realization/nonlinear/PROOF.md): plan, phase 1

Date: 2026-12-17. Task from the realization supervisor (user's request): formalize PROOF.md, main theorem
a(p) <= floor((2/3)p^{3/2} + 3p) for p >= 3 with rational coefficients and order p on all rooted trees, plus the exact
count N(p) of its step 7. This file is a plan only; nothing is built. Read: PROOF.md (steps 1–7), LOWER
(`realization/quadratic/lower/NOTES.md`, Lemmas 1–3), CONSTRUCT (`realization/quadratic/construct/NOTES.md`, Theorems 1–2),
ORDINARY.md, FINDINGS 55 and 268, the two checks `realization/checks/cgpt_count_bound_{a,b}/`, REVIEW.md (T13: "value for
publication") and NEW_APPROACHES.md.

## 1. Proposed statements (frozen after review, before any proof)

In a new folder `lean/RKGen/` (a separate `lean_lib`, importing `RKBound.Matrix` and the attainment files):

```lean
/-- Stage numbers of explicit rational methods of order (at least) p, all rooted trees. -/
def RatStages (p : ℕ) : Set ℕ :=
  {s | ∃ (M : Matrix (Fin s) (Fin s) ℚ) (b : Fin s → ℚ), RK.StrictLower M ∧ RK.MHasOrder M b p}

/-- The exact stage count of the construction (PROOF.md step 7), as a computable function. -/
def Ngen (p : ℕ) : ℕ := ...   -- n = (p-1)/2, e = p-n-2, n_j = (n+1)/2^j - 1, J, F, U, tau as in step 7

theorem general_exact  : ∀ p, 3 ≤ p → Ngen p ∈ RatStages p                      -- the construction
theorem Ngen_le        : ∀ p, 3 ≤ p → (Ngen p : ℝ) ≤ 2/3 * (p : ℝ) ^ (3/2 : ℝ) + 3 * p   -- steps 4, 6
theorem general_bound  : ∀ p, 3 ≤ p → ∃ s ∈ RatStages p, (s : ℝ) ≤ 2/3 * (p : ℝ) ^ (3/2 : ℝ) + 3 * p
```

`(s : ℝ) ≤ x` for a natural number `s` is the same as `s ≤ ⌊x⌋`; a `Nat.floor` form can be added. `Ngen` must equal
`construction(p)` of `figures/stage_bounds.py` (checked by `decide` for p <= 200 and by a script against the figure code; `construction(p)` gives 3, 5, 7, 11, 16, 19, 22,
28, 35, 39 at p = 3..12, the stage counts of the stored methods of the two checks;
39, 85, 155, 241, 429, 896 at p = 12, 20, 30, 40, 60, 100). Optionally the same over every field of characteristic 0
(the proof only uses that K is infinite of characteristic 0; ℚ is the case asked for). The dense-output corollary of
PROOF.md (D(n) <= F(n) + 3n - 3) is an intermediate result, stated if the definitions of step 4 make it cheap.

## 2. The hard parts and how to handle them

**(a) Power series "for all f" versus the tree conditions. Recommendation: no link to analysis; a small B-series
calculus.** PROOF.md works with formal power series solutions of y' = h f(y) for all f. Formalizing the classical
equivalence (order conditions for all f <=> tree conditions; needs the independence of elementary differentials) is a large
project in itself and is not needed: every power-series statement in the proof is a statement about the coefficients of
B-series, i.e. about functions on rooted trees, and `RK.MHasOrder` is already the tree condition. Model: a "series" is a
function a : RTree → K (one coefficient per tree; planar trees, as in `RK.RTree`, so no symmetry factors and no
reordering), "mod h^m" means "on trees of order < m", and the operations are combinatorial:
- h f(U) for a series U: (t = node [t_1..t_k]) ↦ ∏ U(t_i) (this is `RK.mEwL`'s recursion; stage vectors k_s);
- the exact solution y(τ): t ↦ τ^{|t|}/γ(t); y': t ↦ τ^{|t|-1}|t|/γ(t);
- h f'(Y) Z (step 5): t ↦ Σ_i Z(t_i) ∏_{k≠i} Y(t_k), and "f(Y+Z) = f(Y) + f'(Y)Z + O(Z²)" becomes the expansion of
  ∏ (Y(t_i) + Z(t_i)), whose terms with two Z-factors vanish on small trees when Z vanishes on trees of order <= n.
Then (1) of step 1, step 2 (nonlinear sense), step 4 (dense output, Y = y0 + Σ b_i(t) k_i with polynomial b_i) and step 5
become identities between such functions with polynomial-in-τ coefficients. This must be checked step by step in the
blueprint (risk below), but I see no place where "for all f" is used beyond what these coefficient identities say:
statement (1) is exactly the expansion of the product over the children of a tree (first-order term via (R2), the
two-error terms vanish by (R3), the zeroth-order term via (R1)).

**(b) Genericity.** Three kinds, all over an infinite field (ℚ):
- "generic ν" (Lemma 3 of LOWER, the spanning of the layer functionals): a nonzero determinant, polynomial in the
  coordinates of ν. Finitely many such conditions; their product is a nonzero `MvPolynomial`, and Mathlib has nonvanishing of
  a nonzero polynomial over an infinite domain (`MvPolynomial.funext` and relatives; to be grepped). ν is chosen first,
  once for the whole pipeline (the spanning conditions do not depend on the nodes).
- nodes and θ chosen one after another, each avoiding finitely many values of one variable (distinct nodes, φ(x_u) ≠ 0,
  z_u ≠ 0 as an affine function of θ with nonzero slope, β in the free stages, the x_i of step 5): a lemma "an infinite
  type minus a finite set is nonempty" (`Set.Infinite.exists_not_mem_finset`), used inside the inductive construction, so
  every choice is an explicit existence step in the proof of the induction claim.
- step 5: "a row ρ of order e with ρ_s ≠ 0 for generic x_i" and the nondegeneracy of ⟨π(t) f(1−t)⟩ (argument over ℚ:
  ⟨t a(t)^2⟩ > 0; over a general K by the rationality of the Gram matrix — over ℚ itself it is direct).
The Lemma 3 determinant (Laplace expansion over maps σ with prescribed fibre sizes, ν_x = ε^{x²}, unique minimal exponent
by the rearrangement inequality) is the most delicate algebra; an agent should first look for a shorter route
(e.g. a triangular ordering of the functionals that makes the matrix triangular for a special ν).

**(c) Steps 3/3', 5 and the estimates.**
- Data structure: stages are added one at a time, so use RKBound's infinite arrays (`RK.Tab K = ℕ → ℕ → K`, `RK.Vec`, with
  a stage count) during the construction and convert to `Matrix (Fin s) (Fin s) ℚ` at the end (`RK.ofTab`, `mHasOrder_iff`
  exist).
- Rows with an order in **both senses** behind one interface: "a row notion" with δ_1, sums, restriction to lower order and
  the adding-a-stage lemma (LOWER Lemma 1 / PROOF step 2). The pipeline (step 3 and 3') is then proved **once**, for any
  row notion, and used in the nonlinear sense (step 4) and in the linear sense (the second system of step 5). This is
  PROOF.md's own remark "in both senses".
- Pipeline bookkeeping (layers n = q+1..h', fronts f_n, r_i, the stages i = f_{n-1}+1..n, the polynomials p_i, the
  identity p_i J = Σ J^{1+u} p_i^{(u)}): the largest part. Formalize the layer structure as explicit index functions with
  lemmas (f_n <= f_{n-1}+1, f_{h'} = K', stage counts per layer), then the claim "after layer n, (a) holds with f_n" by
  induction on n. The count Δ(q,K') + τ(q,K') comes out of the same index functions.
- Step 3' (free stages only at triangular fronts): the null row ε from linear dependence (more than f+1 rows whose
  functionals lie in P_f^*, dimension f+1) — a `finrank` argument; then "z ≠ 0" by the θ-derivative computation (z_u affine
  in θ; slope −φ(x_u)/∏(x_u−x_v)).
- Step 5 (endpoint): reflection of the second system (RKShort already has `lem:reflection`-style material, `Reflect.lean`),
  the rows read backwards (2), the corrected stages U_s, and the expansion "insert w repeatedly in b2 P" — in the B-series
  model an induction on the tree structure that peels off factors of M = h f'(Y). Second-hardest part.
- Estimates (steps 4, 6, 7): r_i, T, F(m) = m r_m − (r_m³ − r_m)/6 = max_j (jm − (j³−j)/6), F(m) <= (2√2/3)(m+1/6)^{3/2}
  (real maximum of a cubic), E(n) <= 3n − 3 by strong induction, U(m) <= m − 1, τ <= r_n − 1, and the final
  F(n) + F(e) <= (2/3)p^{3/2}. Pure arithmetic over ℕ and ℝ; independent of everything else; a good first target.

## 3. Milestones

- **M0 (independent, cheap): arithmetic.** `Ngen`, its agreement with `construction(p)` (script + `decide` for small p),
  `Ngen_le`. Also, as a computational sanity check, Lean proofs that the stored rational methods of the two checks
  (`realization/checks/cgpt_count_bound_{a,b}/methods/`, exactly N(p) stages, p = 3..12) have `MHasOrder` p, with the
  certificate checker of the attainment work: `Ngen p ∈ RatStages p` for small p, independent of the general proof.
- **M1: the linear (caterpillar) version.** LOWER Lemma 1, Lemma 3; the pipeline (CONSTRUCT Theorem 1 = step 3 in the
  linear sense, with ORDINARY / step 3' for z_s ≠ 0); joining (CONSTRUCT Theorem 2); rescaling to c = A1. Result:
  `RK.MCaterpillarOrder` with an explicit count (2/3)p^{3/2} + O(p) (the count of ORDINARY, N1(e) + e + N1(e') + e', or the
  triangular-front version). It fits the existing definitions well: RKShort's `GTab` is exactly a system (A, C, z) with
  Az = Cz (`eta`), its `HasOrder` is the word condition, and `hasOrder_classicalTab_iff` is the bridge to
  `MCaterpillarOrder`. Most of M1 (Lemma 1, Lemma 3, the pipeline, genericity) is reused by the nonlinear proof through the
  row interface; only joining is specific to the linear case (the nonlinear proof uses the endpoint of step 5 instead).
- **M2: the nonlinear theorem.** B-series calculus; rows in the nonlinear sense, (1), step 2; the pipeline instantiated in
  the nonlinear sense (step 3'); dense order (step 4, induction on n); endpoint (step 5); assembly with the exact count
  (`general_exact`, then `general_bound` from `Ngen_le`).

## 4. Size and time (estimates [H])

| part | Lean lines | notes |
|---|---|---|
| M0 arithmetic | 800–1,500 | real cubic maximum, floor/sqrt, induction on n |
| M0 certificates p = 3..12 | data + 0 proof | kernel time: minutes to about 20 min at p = 12 (39 stages, ~3 M rational operations), memory to be split under the 96 GB cap; p <= 10 is cheap |
| row interface, Lemma 1 (both senses), δ_1, sums | 800–1,200 | |
| Lemma 3 (spanning determinant) | 800–1,500 | risk: Laplace expansion and the leading-term argument |
| pipeline 3/3' with genericity and null rows | 2,500–4,000 | largest; index bookkeeping |
| joining + rescaling (M1 only) | 800–1,200 | |
| B-series calculus, (1), stage errors | 1,500–2,500 | |
| dense order (step 4) | 600–1,000 | |
| endpoint (step 5) | 2,000–3,000 | risk: the expansion argument |
| assembly, exact count | 300–600 | |
| **total** | **about 11,000–18,000** | M1 alone about 6,000–9,000 |

For comparison: the RKShort formalization of short_proofs.tex was about 12,000 lines in five rounds with three to four
agents each (about a day and a half of wall clock). So M0 plus M1: two or three rounds; M2: three to five more rounds; in
all roughly 2–4 days of wall clock with 3–4 Opus agents in parallel, plus checkers. The estimate for the pipeline and the
endpoint is the least certain; a blueprint round for those two parts first would sharpen it.

## 5. What could go wrong

- A hidden use of "for all f" in step 5 that is not a coefficient identity on trees (e.g. if a step silently uses that
  the elementary differentials of a specific f separate trees). The blueprint for step 5 must translate every line; if one
  does not translate, report it as a gap of PROOF.md (G-numbered) for the user's decision.
- Lemma 3's determinant argument may need a different proof in Lean.
- Index errors in PROOF.md's layer bookkeeping are possible (it was checked twice by hand and by implementations, which
  lowers the risk; the implementations in the checks can be used to test each Lean definition of the index functions).

## 6. Papers

None missing for the plan: PROOF.md, LOWER, CONSTRUCT and ORDINARY are self-contained. Moenius's preprint on the
linearization (doi:10.5281/zenodo.24887326) is the source of step 5; `literature/Moenius2026_theta_p32.tex` ("Explicit
Runge-Kutta methods of order p need Theta(p^(3/2)) stages") is probably that paper (its DOI is not in the file; not
read for this plan). J. D. Lawson (1966) is not needed here.

## 7. Decisions after round 1 (2026-12-17)

- M1 is `gL_linear_single` (caterpillar order k+1 from one pipeline system, 1 + Δ(0,k) + τ(0,k) stages, about
  (2√2/3) k^{3/2}). The joined version `gL_linear_joined` (CONSTRUCT Theorem 2 plus ORDINARY, about (2/3) p^{3/2} for the
  caterpillar conditions) was first deferred; the user approved it after M2, and it was **proved in round 3**
  (`RKGen/JoinCore.lean`, `RKGen/JoinOrdinary.lean`; ORDINARY's limit sketch replaced by a polynomial argument, checked in
  `CHECK-join-ordinary.md` before the proof; final check `CHECK-round3.md`).
- Lemma 3 by the shorter route (one fixed ν(t^x) = x!·2^{x²}, root count) only if the independent check confirms that it
  proves what PROOF.md uses LOWER Lemma 3 for.

## 8. Status (2026-12-17, end of round 2)

Proved, standard axioms only: `general_exact` (for every p ≥ 3 an explicit rational method of order p on all rooted
trees with exactly `Ngen p` stages), `Ngen_le`, `general_bound`, `general_bound_floor`, `general_bound_field`
(`RKGen/Main.lean`), M1 `gL_linear_single`, and `Ngen p ∈ RatStages p` for p = 3..12 by certificates. The joining lemmas of `Join.lean`,
open at the end of round 2, were proved in round 3 (§9). About 6,600 Lean lines in `lean/RKGen/` (without the generated certificate
data). Checks: `CHECK-round1.md`, `CHECK-round2.md`. Statement changes during the proofs (approved): R3 on
`gL_front_first`; `(hD : D.Valid)` on `EndData.secRow_supp`, `EndData.weights_supp` (false for n = 0, which PROOF.md
excludes).

## 9. Status (2026-12-17, end of round 3)

`lean/RKGen/` has no `sorry`. Proved in round 3, standard axioms only: `gL_rescale`, `gL_join` (CONSTRUCT Theorem 2),
`gL_join_ordinary` (ORDINARY: generic scales give all η_s ≠ 0), `gL_linear_joined` (caterpillar order e+e'+2 with
(1 + Δ(0,e) + τ(0,e)) + (1 + Δ(0,e') + e') stages). New files `JoinCore.lean` (610 lines), `JoinOrdinary.lean` (457).
No frozen statement changed in round 3; no gap. Checks: `CHECK-join-ordinary.md` (before the proof), `CHECK-round3.md`.
