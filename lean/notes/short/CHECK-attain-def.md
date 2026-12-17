# Check: the definition `RK.MHasOrder` against the standard order conditions

Date: 2026-12-17. Independent read-only check for the attainment work (`ATTAIN_PLAN.md`), following
`brief_attdef.md`. I checked statements; I wrote no proofs for the project. Labels: [P] proved (by hand here,
or by Lean where stated), [Q] quoted (location given), [X] Lean kernel check of a closed computation.

**Overall verdict.** `RK.MHasOrder M b p` is exactly Butcher's condition "Φ(t) = 1/t! for every rooted tree t
with |t| ≤ p" (Butcher 2016, Theorem 315A; HNW I, Theorem 2.13), with Φ built from the coefficient matrix
alone (as in Butcher's Definition 312A). I found no discrepancy. The target statement
`IsLeast {s | ∃ (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ), RK.StrictLower M ∧ RK.MHasOrder M b p} n`
says what it is meant to say: the fewest stages of a real explicit Runge–Kutta method of order at least p
is n. Three points to keep in mind (none an error): (a) the link from the tree conditions to the analytic
definition of order (local error O(h^{p+1})) is the books' theorem, not formalized; (b) the definition never
reads a separate c, so it is order on autonomous systems, which gives the same minimal stage counts as the
non-autonomous definition (item 2); (c) the statement is over ℝ (item 4).

Files read: `lean/RKBound/Order.lean` (`RTree`, `order`, `gamma`, `ew`, `HasOrder`), `lean/RKBound/Matrix.lean`
(`StrictLower`, `mEw`, `mEwL`, `MHasOrder`, `MCaterpillarOrder`, `MHasOrder.mCaterpillarOrder`, `mEw_eq'`),
`lean/RKBound/Caterpillar.lean` (`IsCat`, `order_pos`, `same_of_perm`, `same_cons`), `lean/RKShort/Count.lean`,
`Eight.lean`, `Nine.lean`, `Ten.lean`, `General.lean`, `Bridge.lean` (`hasOrder_classicalTab_iff`), `Defs.lean`
(`classicalTab`). Books read with `pdftotext -layout`: J. C. Butcher, *Numerical Methods for Ordinary
Differential Equations*, 3rd ed., Wiley 2016 (below "Butcher"), Sections 300–316, 324; E. Hairer, S. P. Nørsett,
G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed., Springer (below "HNW"), Sections II.1, II.2,
II.15.

## The Lean definitions (as read)

- `inductive RTree | node : List RTree → RTree`; `leaf := node []`.
- `order (node ts) = 1 + Σ order(tⱼ)`; `gamma (node ts) = order (node ts) · Π gamma(tⱼ)` (ℕ; empty sum 0,
  empty product 1).
- `mEw M (node ts) = mEwL M ts`, with `mEwL M [] = fun _ => 1` and
  `mEwL M (t :: ts) i = (M *ᵥ mEw M t) i * mEwL M ts i`, i.e. `mEw M (node [t₁,…,t_k])ᵢ = Πⱼ (M Φ(tⱼ))ᵢ`.
- `MHasOrder M b p := ∀ t : RTree, t.order ≤ p → b ⬝ᵥ mEw M t = 1 / (t.gamma : K)`.
- `StrictLower M := ∀ i j : Fin s, i ≤ j → M i j = 0`.
- `MCaterpillarOrder M b p`: the same condition restricted to trees with `t.IsCat`.

## Item 1. `RTree` with children as a list

**Verdict: correct.** Quantifying over all list representatives is equivalent to quantifying over unlabeled
rooted trees.

- [Q] Butcher, Sec. 301, pp. 146–147: a forest is a collection of trees with repetitions allowed (a
  multicombination); a tree is `[t₁ t₂ ⋯ t_m]`, a new root joined to the roots of a forest, built recursively
  from the empty forest (`τ = [1]`). HNW Definition 2.12, p. 152: `t = [t₁, …, t_m]` is the tree whose root and
  adjacent edges, when removed, leave `t₁, …, t_m`; p. 152: the class of t depends only on the classes of the
  tᵢ.
- [P] Surjectivity: every unlabeled rooted tree is `[forest]`; by induction on the number of vertices, choose a
  representative of each subtree and list them in any order. Every `RTree` is finite (inductive type), so it
  names exactly one unlabeled rooted tree (forget the list order at every level).
- [P] Independence of the representative: two lists name the same unlabeled tree iff they agree after
  permuting children at some vertices. `order` and `gamma` are a sum and a product over the children in ℕ
  (commutative), and `mEw` is a pointwise product over the children in a commutative field, of quantities of
  the children; by induction on the order, all three are invariant under permuting children at any level.
  The Lean files prove the two steps of this induction for the natural-index form `ew` (`same_of_perm`:
  permuting the root's children; `same_cons`: replacing a child by one with the same invariants;
  `Caterpillar.lean`), and `mEw_eq'` transfers `ew` to `mEw` for strictly lower triangular M. The full
  recursive invariance is not stated as one Lean theorem, but it is not needed for the statement: since the
  three quantities depend only on the unlabeled tree, `∀ t : RTree, P t` is the same as "P for every unlabeled
  tree", the redundant representatives repeating the same condition.
- [X] Spot check (Lean, scratch, see below): `γ([τ,[τ]]) = γ([[τ],τ]) = 8` by `decide`.

## Item 2. γ and Φ against the books; the role of c

**Verdict: correct.** γ and Φ agree with both books' recursive definitions.

**Density.** [Q] Butcher, Theorem 304A, (304a) and (304c), p. 154: for `t = [t₁^{m₁} ⋯ t_k^{m_k}]`,
`|t| = 1 + Σ mᵢ|tᵢ|` and `t! = |t| Π (tᵢ!)^{mᵢ}`; (304d), p. 155: `|τ| = τ! = 1`; Butcher calls t! the
"density" γ(t) (p. 154). HNW (2.17), p. 152: `γ(t) = q · γ(t₁) ⋯ γ(t_m)` with q = |t|. The Lean `order` and
`gamma` are these formulas with the repetitions written out. [X] Lean `decide` gives Butcher's example on
p. 154 (nine vertices, `[[τ³][τ³]]`): order 9, γ = 144; also γ = 1, 2, 3, 6, 8, 24, 4, 12, 20, 30 for τ, [τ],
[τ²], [[τ]], [τ[τ]], [[[τ]]], [τ³], [[τ²]], [[τ][τ]], [τ[[τ]]].

**Elementary weights.** [Q] Butcher, Definition 312A, p. 170: `(ΦᵢD)(τ) = 1` (312a);
`Φᵢ(t) = Σⱼ a_{ij} (ΦⱼD)(t)` (312b); `(ΦᵢD)([t₁ ⋯ t_k]) = Πⱼ Φᵢ(tⱼ)` (312c); `Φ(t) = Σᵢ bᵢ (ΦᵢD)(t)` (312d).
Lean's `mEw M t` is Butcher's derivative weight `(ΦᵢD)(t)` (as a vector in i), `(M *ᵥ mEw M t)ᵢ` is his
internal weight `Φᵢ(t)`, and `b ⬝ᵥ mEw M t` is his `Φ(t)`. This is an exact match. [Q] HNW Definition 2.9 and
(2.19), pp. 151–152: `Φⱼ(t) = Σ a_{jk₁} ⋯ a_{jk_m} Φ_{k₁}(t₁) ⋯ Φ_{k_m}(t_m) = Πᵢ (A Φ(tᵢ))ⱼ`, a product of
a's only; the condition is `Σⱼ bⱼ Φⱼ(t) = 1/γ(t)` (2.21). Again an exact match (Lean's `mEw` is HNW's `Φⱼ`).

**Order conditions.** [Q] Butcher, Theorem 315A, p. 175: a method has order p iff `Φ(t) = 1/t!` for all t with
`|t| ≤ p`. HNW Theorem 2.13, p. 153: order p iff (2.21) for all trees of order ≤ p. HNW Definition 1.2,
p. 134: order p means `‖y(x₀+h) − y₁‖ ≤ K h^{p+1}` for sufficiently smooth problems. `MHasOrder` is the
algebraic side of these theorems; the equivalence with the analytic definition is the books' theorem and is
not part of the Lean development (the statement is "order p" in the standard algebraic sense). "Order" here
is order for systems of ODEs; for a single scalar equation fewer conditions are needed from order 5 on
(Butcher Sec. 316, p. 175; HNW Exercise 3, p. 154). That is the standard convention, and the right one.

**The role of c.** Neither book's Φ (Definitions 312A, 2.9) contains c: with c = A𝟙, the bushy parts give
`(A𝟙)ᵢ^k = cᵢ^k`, which is how c enters the usual printed conditions (HNW p. 153, example for t₄₂ "using
(1.9)"). Butcher derives the expansions for the autonomous system `y' = f(y)` (Sec. 310, p. 163; Sec. 312,
pp. 168–169). [Q] HNW Definition 1.1, p. 134, has separate coefficients cᵢ, with (1.9) `cᵢ = Σⱼ a_{ij}` "usually"
satisfied; HNW pp. 143–144: under (1.9), only the autonomous equation needs to be considered. So
`MHasOrder M b p` is "order p on autonomous systems", equivalently "order p on all problems with c := M𝟙".

[P] For minimal stage counts the stated c does not matter: (i) a method (A, b, c) with any c that has order p
for all problems `y' = f(x, y)` has order p in particular on autonomous systems, where c is never used, so it
satisfies `MHasOrder A b p` (the "only if" of Theorem 315A / 2.13 uses autonomous systems only: Butcher
Sec. 314, Theorem 314A, p. 174; HNW Exercise 4, p. 155); (ii) a method with `MHasOrder M b p` and c := M𝟙 has
order p for all problems. Hence the set in the `IsLeast` statement has the same least element under either
convention. A method whose published c differs from M𝟙 is a different method on non-autonomous problems, and
`MHasOrder` says nothing about it there. [P] Example: M = [[0,0],[1/2,0]], b = (0,1) (the midpoint method)
satisfies the conditions through order 2, but with a stated c = (0,0) it gives `y₁ = y₀ + h x₀` for `y' = x`,
whose exact step is `y₀ + h x₀ + h²/2`: order 1 only. (HNW Sec. II.15, (15.14), p. 308, treats methods violating
(1.9).) For the attainment sources this matters only if a source is presented with its own c; the plan
reports c = A𝟙 checked for the Stepanov conversion.

## Item 3. Conventions

**Verdict: all standard.**

- `Fin s` indexing, `M i j` = row i, column j, `(M *ᵥ v) i = Σⱼ M i j * v j`: stage i uses the stage values
  j with M i j ≠ 0, as in `a_{ij}`.
- `b ⬝ᵥ v = Σᵢ b i * v i` (Mathlib `dotProduct`): Butcher's (312d), HNW's `Σⱼ bⱼ Φⱼ(t)`.
- `StrictLower`: `M i j = 0` for `j ≥ i`, diagonal included. This is the explicit form of HNW Definition 1.1
  (only `a_{ij}`, j < i; `k₁ = f(x₀, y₀)`) and of Butcher's proof of Theorem 324A, p. 200 ("A is strictly
  lower triangular"). [P] A method that is explicit only after reordering stages (A = P L Pᵀ with L strictly
  lower triangular, P a permutation) has the same elementary weights as (L, Pᵀb), so restricting to the
  ordered form changes no stage count.
- `1 / (t.gamma : K)`: γ is a natural number ≥ 1 (order ≥ 1 by `order_pos`, products of positive numbers), so
  the cast is nonzero in characteristic 0 and Lean's `1/0 = 0` convention never applies. In ℝ this is the
  number 1/γ(t).
- Trees with `order ≤ p`: every `RTree` has order ≥ 1 (`order_pos`), so there is no order-0 tree; `p = 0` gives
  the empty condition set, as it should. The leaf gives `Σ bᵢ = 1` (Butcher's t = τ, `τ! = 1`).
- [X] RK4 (`M = [[0,0,0,0],[1/2,0,0,0],[0,1/2,0,0],[0,0,1,0]]`, `b = (1/6,1/3,1/3,1/6)`, over ℝ): Lean proves
  `StrictLower`, the conditions for `[τ[τ]]` (1/8), `[[[τ]]]` (1/24) and `[τ³]` (1/4), and, as negative
  controls, that the conditions for `[[[[τ]]]]` (value 0 ≠ 1/120) and `[τ⁴]` (value 5/24 ≠ 1/5) fail. This
  confirms the reading of row/column order, `mulVec`, the product over children and γ. (I did not prove the
  full `MHasOrder M4 b4 4`, which needs an enumeration of trees.)

## Item 4. The `IsLeast` statement

**Verdict: it states "the minimal number of stages of a real explicit RK method of order p is n", in the
standard sense.**

- `IsLeast S n` means `n ∈ S` and `n ≤ s` for all `s ∈ S`: an n-stage method exists and none with fewer
  stages. It does not claim that methods exist for every s ≥ n (that is true, by adding stages with zero
  weight, but not needed).
- **Order at least p vs exactly p.** `MHasOrder M b p` is "at least p", the standard meaning of "minimal
  stages for order p" (Butcher Sec. 324, HNW Sec. II.5). [P, Lean scratch] For p = 5, …, 10 the two
  readings give the same n: the lower bounds for order p + 1 exceed n (7 > 6, 9 > 7, 11 > 9, 13 > 11, 15 > 13,
  and 17 > 15 from `classical_general` at p = 11), so every n-stage method of order ≥ p has order exactly p.
- **Real coefficients.** HNW Definition 1.1 takes real coefficients; the set is over ℝ. Methods over a
  subfield (ℚ, ℚ(√21), the towers of the plan) embed in ℝ, so a rational or algebraic witness gives the
  existence half once mapped into ℝ (the evaluation homomorphism must send the generators to the real roots
  meant; this is the plan's concern, not the statement's). The lower bounds of `classical_stages_567`,
  `classical_eight`, `classical_nine` hold over every field of characteristic 0, `classical_ten` only over ℝ;
  complex methods are not covered by the statement, as usual.
- **Stage count.** s is the size of M, i.e. the number of evaluations of f per step, the first stage
  (row 0 of M is zero, so `c₁ = 0`) included. This is the usual count (HNW Def. 1.1, Butcher Sec. 324). FSAL
  savings are not subtracted, also as usual for stage bounds. Stages with zero weight or unused stages are
  allowed, which can only lower the minimum and is the standard convention.
- Nothing makes the statement easier than intended: the existential is over M and b only, with the full set
  of tree conditions (not only caterpillars), and no condition on c is needed (item 2).

## Item 5. `MHasOrder.mCaterpillarOrder` and the lower bounds of `RKShort`

**Verdict: they apply directly to `MHasOrder` methods.**

- `MHasOrder.mCaterpillarOrder` is the restriction of the universal statement to trees with `IsCat`
  (`fun t _ ht => h t ht`); it needs no `StrictLower` and no `CharZero`.
- `classical_stages_567 hM : (MCaterpillarOrder M b 5 → 6 ≤ s) ∧ (… 6 → 7 ≤ s) ∧ (… 7 → 9 ≤ s)`,
  `classical_eight hM : MCaterpillarOrder M b 8 → 11 ≤ s`, `classical_nine hM : … 9 → 13 ≤ s` (all for a
  field with `CharZero`), `classical_ten hM : … 10 → 15 ≤ s` (M over ℝ). Hypotheses: `RK.StrictLower M` and
  the caterpillar conditions only; they go through `hasOrder_classicalTab_iff` (`Bridge.lean`), which uses the
  generalized tableau `classicalTab` with `c := M *ᵥ 𝟙`, `η := 𝟙` (`Defs.lean`), consistent with item 2.
- [X/P, Lean scratch] With `S p := {s | ∃ (M : Matrix (Fin s) (Fin s) ℝ) (b : Fin s → ℝ), RK.StrictLower M ∧
  RK.MHasOrder M b p}`, the following compile, each by a two-line term
  (`rintro s ⟨M, b, hM, h⟩; exact … h.mCaterpillarOrder`): `6 ∈ lowerBounds (S 5)`, `7 ∈ lowerBounds (S 6)`,
  `9 ∈ lowerBounds (S 7)`, `11 ∈ lowerBounds (S 8)`, `13 ∈ lowerBounds (S 9)`, `15 ∈ lowerBounds (S 10)`, and
  `17 ∈ lowerBounds (S 11)` (from `classical_general`). So the lower-bound half of each `IsLeast` is
  immediate; the remaining work is the membership `n ∈ S p`.
- [X] `#print axioms` for `RK.MHasOrder.mCaterpillarOrder`, `RKShort.classical_stages_567`, `classical_eight`,
  `classical_nine`, `classical_ten`, `classical_general`: `[propext, Classical.choice, Quot.sound]` only.

## Scratch compile

One scratch file importing `RKBound.Matrix` and `RKShort`, compiled with `lake env lean` in a built copy of the
project whose sources (`RKBound/{Matrix,Order,Caterpillar}.lean`, `RKShort/{Count,Eight,Nine,Ten,General,
Bridge,Defs}.lean`) have the same md5 sums as the working tree on 2026-12-17. Exit 0 (only linter warnings
about an unused tactic in my `StrictLower` example). The file was deleted afterwards; its contents are
summarized above (γ values by `decide`, RK4 conditions and two failing conditions by `simp`/`norm_num`, the
seven `lowerBounds` statements, axioms).

## Not checked

- The analytic equivalence (Theorem 315A / 2.13) itself; it is quoted.
- Whether the attainment witnesses of the plan are mapped into ℝ with the intended real roots (a question for
  the attainment proofs, not for the definition).
- A full `MHasOrder` proof for any concrete method (RK4 was spot-checked tree by tree only).
