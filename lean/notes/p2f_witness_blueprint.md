# Phase II, part f: blueprint for the real 13-stage order-9 witness (sharpness)

Blueprint agent p2f, 2026-12-04. Brief: `lean/notes/phase2_brief.md`. Plan paragraph: "Real sharpness" in
`lean/FORMALIZATION_PLAN.md`. Scripts and prototypes: `lean/scripts/p2f_*` (listed in Section 9).
Notation used below: R = ℚ[t,y]/(F(t), y² − P₁(t) y − P₀(t)) is the coefficient ring of the tower
(Section 1); t₀, y₀ are real numbers with F(t₀) = 0 and y₀² = P₁(t₀) y₀ + P₀(t₀); "tree value" is a pair
(Φ, γ) = (stage elementary weight vector, density) of a rooted tree for this tableau; "forest value" is the
pair (∏ⱼ AΦ(tⱼ), ∏ⱼ γ(tⱼ)) of a list of trees (Hadamard product of the vectors).

**Target theorem** (Lean, over ℝ): `∃ (a : Tab ℝ) (b : Vec ℝ), HasOrder a b 13 9`, and its consequence
`IsLeast {s | ∃ a b, HasOrder (K := ℝ) a b s 9} 13` given `Butcher1985 ℝ`, `StatementA ℝ`, `StatementB ℝ`
(lower bound `stage_bound`, `RKBound/Main.lean`).

**Recommendation in one paragraph.** Do not build a number field in Lean. Prove a generic "evaluation is a
ring homomorphism" lemma for a small computable arithmetic on pairs of rational coefficient lists
(u(t) + v(t) y), valid for any field K of characteristic 0 and any t₀, y₀ in K satisfying the two defining
relations. Check the order conditions by kernel evaluation (`decide +kernel`, no `native_decide`) against
generated certificate tables of tree values and forest values, split into about 1200 small independent
theorems; coverage of all `RTree`s (2056 plane trees of order ≤ 9) follows by structural induction from a
closure property of the tables, so no sibling-permutation lemma and no canonical enumeration of nonplanar
trees is needed. The real point is obtained from an isolating interval of F (IVT) and a termwise lower bound
of the discriminant D = P₁² + 4P₀ on that interval. Measured kernel cost of the checks: about 55 CPU-minutes
in total, all checks passing (Section 5); a single monolithic `decide` is not feasible (memory grows about 11 MB per ring
multiplication).

## 1. The algebraic data

Source: `data/moenius13_order9_tower.json` (the file `results/sigma_rur_inner1_tower.json` of
doi:10.5281/zenodo.23874041), checked by `verify_moenius13.py` (re-run 2026-12-04 on the workstation: all
486 conditions hold exactly in R, 13 s; control perturbation fails at order 2; order-10 bushy condition
fails; 8 real roots of F in [0,1], D > 0 at each, so 16 real points).

* **Tower.** ℚ ⊂ ℚ(t) ⊂ ℚ(t, y), t = c₃ (third abscissa), y = c₁₂. F ∈ ℤ[t] has degree 8, integer
  coefficients of up to 72 digits, leading coefficient F₈ ≈ 4.909·10⁷⁰ (71 digits, positive; corrected after the independent check). y² = P₁(t) y + P₀(t) with
  P₀, P₁ ∈ ℚ[t] of degree ≤ 7 (numerators up to 174 digits, denominators up to 164 digits). As a
  ℚ-vector space R has basis tⁱ yʲ (0 ≤ i ≤ 7, 0 ≤ j ≤ 1), dimension 16. The JSON also contains a
  rational univariate representation over a primitive element θ = c₁₂ + c₃ of degree 16 (f with 865-digit
  coefficients, coordinates g_j(θ)/f′(θ)); the route below does not use it, and so it has no denominators
  f′(θ) to control.
* **Tableau.** 91 coordinates (78 entries a_ij, i > j, and 13 weights). 14 are fixed rationals (12 zeros:
  a_{i,2} for i = 5,…,8, 10,…,13 and b₂, b₃, b₄, b₉; a₂,₁ = 5/4, a₁₃,₉ = −4); the other 77 are u(t) + v(t) y
  with u, v ∈ ℚ[t] of degree ≤ 7; 31 of them have v = 0. Nonzero: 70 of 78 entries of A, 9 of 13
  weights. In the normalized integer form (U, V, d) (common denominator, gcd 1) the largest integer has 875
  digits (a₁₂,₄); the whole tableau is about 418,000 digits (`p2f_sizes.log`).
* **Is a better basis worth it?** The characteristic polynomials over ℚ of the larger entries have
  2400-3400-digit integer coefficients (a₁₃,₁₂: 2386, a₁₂,₄: 3436, a₁₂,₆: 3096; `p2f_heights.log`), so the
  entries have large height intrinsically; a different basis of the same field could shrink the stored
  integers by at most a small factor. Not pursued.
* **R need not be shown to be a field.** The proof only uses that the evaluation at (t₀, y₀) respects
  + and ·, which follows from the two relations alone.

## 2. Order conditions as Lean sees them

`HasOrder a b s p` (`RKBound/Order.lean`) quantifies over all `t : RTree` with `t.order ≤ p`, where
`RTree.node : List RTree → RTree` has *ordered* children. Counting (checked by enumeration):

| order n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | total |
|---|---|---|---|---|---|---|---|---|---|---|
| `RTree` values (plane trees, Catalan(n−1)) | 1 | 1 | 2 | 5 | 14 | 42 | 132 | 429 | 1430 | **2056** |
| rooted trees up to sibling order | 1 | 1 | 2 | 4 | 9 | 20 | 48 | 115 | 286 | **486** |
| distinct (Φ, γ) for this tableau | 1 | 1 | 2 | 4 | 9 | 20 | 48 | 114 | 280 | **469** |

(The last row: different trees with the same Φ vector and the same density occur 1 time at order 8 and 6
times at order 9, because of the zero pattern of A and b; same vector with different density never
occurs — asserted in `p2f_sizes.py`.)

**Decision.** Neither enumerate the 2056 plane trees (about 900,000 ring multiplications without sharing)
nor the 486 canonical trees with a coverage-up-to-permutation lemma. Instead use *value tables closed under
the tree-building operation* (Section 4). Coverage is then a plain structural induction on `RTree` /
`List RTree`; commutativity of the Hadamard product is never invoked, because every ordered list of
children is covered directly.

## 3. Routes considered

1. **Exact arithmetic in a Lean number field** (`AdjoinRoot`, `Polynomial` over ℚ). Not computable by the
   kernel at this size; proving 486 identities by `ring`/`norm_num` on 900-digit coefficients with
   reduction modulo F is not practical. Rejected.
2. **A rational witness.** None is known. `search/solutions/s13_p9_*` (32 files) are all floating-point
   or high-precision decimal solutions (Khashin-type, Moenius-type, reduced/quadstruct searches);
   `data/khashin13_order9_refined_S1.txt` is numerical too. Whether the 13-stage order-9 variety has a
   rational point is open (FUTURE_TASKS item 8 asks for an exact form, possibly of lower degree, of
   another 13-stage order-9 method, of type [1,1,1,2,3,2,1,1]; low priority). Rejected
   for now; if a rational or low-degree witness appears later, the same certificate pipeline applies with
   smaller numbers.
3. **Kernel-checked arithmetic in R with a proved evaluation homomorphism** (recommended). Variants
   measured (Section 5): (U, V, d) integer triples with explicit gcd normalization (port of the verifier),
   the same unrolled to straight-line code, and pairs of lists of Lean rationals `ℚ` (normalization done by
   `Rat` itself). The ℚ-list variant is the fastest (35% faster on the heaviest check) *and* has the
   simplest soundness proof (evaluation is `Rat.cast`, a ring homomorphism; no gcd or exact-division
   lemmas). Data are stored compactly as integer triples and converted by `ofI` in the kernel.
4. Interval/Krawczyk certification from a numerical solution: not applicable (486 equations in 77
   unknowns after the 14 fixings; the system is overdetermined, so an existence certificate needs the
   exact algebra anyway).

## 4. Lean nodes

Namespace `RK.Witness`; files under `RKBound/Witness/`. "gen" marks generated files (from a script
modeled on `lean/scripts/p2f_gen_certs.py`). K is any field with `[CharZero K]`; all lemmas before
Section 4.5 are stated over such K, so the witness is also valid over any such field containing a point
(t₀, y₀).

### 4.1 `Witness/Arith.lean` — computable arithmetic and its evaluation (hand-written, ~20 lemmas)

Definitions (exactly as in `p2f_gen_certs.py`, `P2fCertRing.lean`): `Q := List ℚ`, `E := Q × Q`,
`padd`, `pscale`, `pmul` (structural recursion on lists), `negFmD : Q` (the list −Fᵢ/F₈, i = 7,…,0;
define it in Lean as `(FdL.map fun c => -(c : ℚ) / F8)` from the integer list of F so that no separate
identity is needed), `stepD`, `redD`, `pad8`, `redF`, `P0 P1 : Q`, `isZ`, `ZERO`, `isZero`, `add`,
`mul`, `sumE`, `rowDot`, `matvec`, `had`, `resOK`, `ofI : List ℤ × List ℤ × ℕ → E`, `ofV`. Make the
tower constants (`FdL`, `F8`, `P0`, `P1`) arguments of a structure `Tower` so the lemmas are proved once.

Evaluation: `evalQ (t₀ : K) : Q → K`, `evalQ t₀ [] = 0`, `evalQ t₀ (a :: p) = (a : K) + t₀ * evalQ t₀ p`;
`ev t₀ y₀ (x : E) := evalQ t₀ x.1 + evalQ t₀ x.2 * y₀`.

Hypotheses used below: `hmon : t₀ ^ 8 = evalQ t₀ (negFmD.reverse) ` (equivalently F(t₀) = 0, given
F₈ ≠ 0), `hy : y₀ ^ 2 = evalQ t₀ P1 * y₀ + evalQ t₀ P0`.

| node | statement | proof sketch |
|---|---|---|
| `evalQ_padd` | `evalQ t (padd p q) = evalQ t p + evalQ t q` | induction on p, q; `ring` |
| `evalQ_pscale` | `evalQ t (pscale c p) = c * evalQ t p` | induction; `push_cast; ring` |
| `evalQ_pmul` | `evalQ t (pmul p q) = evalQ t p * evalQ t q` | induction on p using the two above |
| `evalQ_append_zeros` | `evalQ t (p ++ replicate k 0) = evalQ t p` | induction on p |
| `evalQ_eq_sum` | `evalQ t p = ∑ i < p.length, p[i] * t ^ i` | induction; needed for the descending form and in 4.4 |
| `length_stepD` | `rest.length ≥ 8 → (stepD c rest negFmD).length = rest.length` | induction |
| `evalQ_rev_stepD` | `rest.length ≥ 8 → hmon → evalQ t (stepD c rest negFmD).reverse = evalQ t (c :: rest).reverse` | `evalQ_eq_sum`; the first 8 entries change by c·(−Fᵢ/F₈) which sums to c·t^{len−8}·t⁸ by `hmon` |
| `evalQ_redD` | `hmon → evalQ t (redD k r).reverse = evalQ t r.reverse` for `r.length ≥ k + 8` | induction on k |
| `evalQ_redF` | `hmon → evalQ t (redF p) = evalQ t p` (any p; if `p.length ≤ 8` then `redD 0` and padding) | `evalQ_redD`, `List.reverse_reverse`, `evalQ_append_zeros` |
| `isZ_eval` | `isZ p = true → evalQ t p = 0` | `List.all_eq_true`, induction |
| `ev_ZERO`, `isZero_ev` | `ev ZERO = 0`; `isZero x = true → ev x = 0` | `isZ_eval` |
| `ev_add` | `ev (add x y) = ev x + ev y` | `evalQ_padd`; `ring` |
| `ev_mul` | `hmon → hy → ev (mul x y) = ev x * ev y` | three cases of `mul` (a factor zero; `isZ x.2 ∨ isZ y.2`; general): `evalQ_redF`, `evalQ_pmul`, `evalQ_padd`, then `linear_combination (evalQ x.2 * evalQ y.2) * hy` |
| `ev_sumE_zipWith` | `ev (sumE (zipWith mul l v)) = ∑ j < min l.length v.length, ev l[j] * ev v[j]` (getD form) | induction on l, v; `ev_mul`, `ev_add` |
| `resOK_sound` | `resOK b v g = true → (g : K) ≠ 0 → ∑ i < 13, ev b[i] * ev v[i] = 1 / g` when `b.length = 13 = v.length` | `isZero_ev`, `ev_add`, `ev_sumE_zipWith`; the constant `(pad8 [−1/g], pad8 [])` evaluates to −1/g (`Rat.cast_div`, `Rat.cast_natCast`) |

Nonvanishing obligations here: F₈ ≠ 0 (a literal; `decide`), only to derive `hmon` from F(t₀) = 0 in
4.4; γ ≠ 0 in `resOK_sound` (supplied in 4.3 from `gamma_pos`). There is no other division by a quantity
depending on t₀, y₀.

Hard: `evalQ_rev_stepD`/`evalQ_redD` (list index bookkeeping; ~60 lines). `ev_mul` is mechanical.

### 4.2 `Witness/Tableau.lean` — the tableau and its matrix action (hand-written, ~8 lemmas)

| node | statement | proof sketch |
|---|---|---|
| `Arows`, `bv` (gen, `Witness/Data/Tableau.lean`) | `List (List E)` (row i lists `ofI` of a_{i,0..i−1}, 0-based), `List E` | data, ~0.43 MB source |
| `Arows_shape` | `Arows.length = 13 ∧ ∀ i < 13, (Arows.getD i []).length = i`, `bv.length = 13` | `decide +kernel` (cheap: lengths only) |
| `aR t₀ y₀ : Tab K` | `fun i j => ev t₀ y₀ ((Arows.getD i []).getD j ZERO)` | def; entries with j ≥ i or i ≥ 13 are `ev ZERO = 0` |
| `bR t₀ y₀ : Vec K` | `fun i => ev t₀ y₀ (bv.getD i ZERO)` | def |
| `evV`, `evV_had` | `evV v i := ev (v.getD i ZERO)`; `evV (had v w) i = evV v i * evV w i` for `i < 13` (lengths 13) | `ev_mul` |
| `matvec_ev` | for `v.length = 13`, `i < 13`: `evV (matvec Arows v) i = mulA (aR t₀ y₀) (evV v) i` | `Arows_shape`, `ev_sumE_zipWith` (zip truncates to j < i), `Finset.sum_range` |
| `length_matvec`, `length_had` | lengths stay 13 | `simp` |

Note on indices beyond 13: `ew a t i` for i ≥ 13 is 0 or 1, but `dot 13` only reads i < 13, so all
statements are restricted to i < 13.

### 4.3 `Witness/Cover.lean` — coverage by closed value tables (hand-written, ~12 lemmas)

Tables (gen, `Witness/Data/Level<n>.lean`): `fvD : ℕ → List (List E × ℕ)` for n = 0..7 (forest values of
total order n = tree values of order n+1; `fvD 0 = [(ones, 1)]`), `atvD : ℕ → List (List E × ℕ)` for
k = 1..8, aligned with `fvD (k−1)`: `atvD k = [(Aφⱼ, k·gⱼ)]` where `(φⱼ, gⱼ) = (fvD (k−1))[j]`. Sizes:
199 + 199 vectors (`p2f_tablesize.log`).

Certificate conditions (each a decidable proposition, proved in 4.6):
* **T0** `fvD 0 = [(ofV ones, 1)]` (by `rfl`/`decide`).
* **T1** for k = 1..8 and every j: `matvec Arows (fvD (k−1))[j].1 = (atvD k)[j].1` and the
  second components are `k * (fvD (k−1))[j].2` (199 checks, ≤ 70 ring multiplications each).
* **T2** (closure) for n = 1..7, k = 1..n, every `a ∈ atvD k`, `f ∈ fvD (n−k)`:
  `(had a.1 f.1, a.2 * f.2) ∈ fvD n` (312 checks, 13 multiplications plus a list lookup by syntactic
  equality; ℚ normal forms are unique, so Python's and Lean's normal forms coincide — confirmed by the
  prototype).
* **T3** for n = 1..8 and `(φ, g) ∈ fvD (n−1)`: `resOK bv φ (n * g) = true` (199 checks).
* **T4** (order 9 without storing fv₈) for k = 1..8, `a ∈ atvD k`, `f ∈ fvD (8−k)`:
  `resOK bv (had a.1 f.1) (9 * (a.2 * f.2)) = true` (476 checks).

| node | statement | proof sketch |
|---|---|---|
| `order_pos` | `1 ≤ t.order` | `cases t; simp [order]` |
| `orderL_cons`, `gammaL_cons`, `gamma_node` | unfoldings: `orderL (t :: ts) = order t + orderL ts`, `gamma (node ts) = (1 + orderL ts) * gammaL ts` | `rfl`/`simp [order, gamma]` |
| `gamma_pos`, `gammaL_pos` | `0 < t.gamma`, `0 < gammaL ts` | mutual/strong induction |
| `ew_node` | `ew a (node ts) = ewL a ts`; `ewL a (t :: ts) i = mulA a (ew a t) i * ewL a ts i` | `rfl` |
| `cover_forest` | given T0–T2, `hmon`, `hy`: ∀ n ≤ 7, ∀ ts, `orderL ts = n → ∃ e ∈ fvD n, (∀ i < 13, ewL (aR t₀ y₀) ts i = evV e.1 i) ∧ e.2 = gammaL ts ∧ e.1.length = 13` | strong induction on n. `ts = []`: T0, `ewL [] = 1`, `ev (ofI one) = 1`. `ts = node ts' :: rest` with k = order (node ts') ≥ 1: IH at k−1 for ts' gives (φ, g) ∈ fvD (k−1); T1 gives (Aφ, k g) ∈ atvD k with `evV (Aφ) i = mulA aR (ew aR (node ts')) i` (`matvec_ev`); IH at n−k for rest gives f; T2 gives `(had …) ∈ fvD n`; `evV_had` and `ewL_cons` give the vector, `gammaL_cons`/`gamma_node` the density |
| `cover_tree` | for `t` with `t.order ≤ 8`: `∃ e ∈ fvD (t.order − 1), (∀ i < 13, ew aR t i = evV e.1 i) ∧ t.gamma = t.order * e.2` | `cover_forest` on the children |
| `hasOrder_of_cert` | T0–T4, `hmon`, `hy` → `HasOrder (aR t₀ y₀) (bR t₀ y₀) 13 9` | intro t. If `t.order ≤ 8`: `cover_tree`, T3, `resOK_sound` (γ ≠ 0 by `gamma_pos` cast, char 0). If `t.order = 9`: `t = node (t₁ :: rest)` (children nonempty since orderL = 8); `cover_tree t₁` + T1 gives an `atvD k` entry, `cover_forest rest` (order 8−k ≤ 7) gives an `fvD (8−k)` entry; T4 and `resOK_sound`. `dot 13 bR v = ∑ i < 13, …` by `Finset.sum_range` |

Hard: `cover_forest` (nested inductive `RTree`, but strong induction on `orderL` avoids mutual
induction; ~80 lines). Everything else is short.

### 4.4 `Witness/RealPoint.lean` — the real point (hand-written + one gen file, ~10 lemmas)

Data (gen): `FdL`, `F8` (integers), `lo, hi : ℚ` with denominators 2⁶⁰-2⁷⁶ (18-23 digits). Any of the
8 roots works; e.g. the root near 0.18899990058 (`p2f_realroot.log`: 45 bisections from the 2⁻¹⁵ grid
give an interval on which the termwise bound of D is ≥ 0.149).

| node | statement | proof sketch |
|---|---|---|
| `evalQ_cast` | `evalQ ((q : ℚ) : ℝ) p = ((evalQ q p : ℚ) : ℝ)` | induction; `push_cast` |
| `F_lo_neg`, `F_hi_pos` | sign of `evalQ lo Fq` and `evalQ hi Fq` (Fq = F as a ℚ list), in ℚ | `decide +kernel` (Rat order is decidable) or `norm_num` |
| `continuous_evalQ` | `Continuous fun t : ℝ => evalQ t p` | induction; `fun_prop` |
| `exists_t0` | `∃ t₀ ∈ Set.Icc (lo:ℝ) hi, evalQ t₀ Fq = 0` | `intermediate_value_Icc` (or `…_Icc'` depending on the sign pattern) |
| `hmon_of_root` | `evalQ t₀ Fq = 0 → t₀ ^ 8 = evalQ t₀ negFmD.reverse` | `evalQ_eq_sum`, divide by F₈ ≠ 0 (literal) |
| `termLB`, `termLB_le` | `termLB p lo hi := ∑ₖ (if 0 ≤ pₖ then pₖ lo^k else pₖ hi^k)`; for `0 ≤ lo ≤ t ≤ hi`: `termLB p lo hi ≤ evalQ t p` | `evalQ_eq_sum`, termwise `pow_le_pow_left` |
| `Dq`, `D_eval` | `Dq := padd (pmul P1 P1) (pscale 4 P0)`; `evalQ t Dq = evalQ t P1 ^ 2 + 4 * evalQ t P0` | `evalQ_padd`, `evalQ_pmul`, `evalQ_pscale` |
| `D_lb_pos` | `0 < termLB Dq lo hi` (in ℚ) | `decide +kernel` (15 terms, 340-digit rationals) |
| `exists_y0` | with `y₀ := (P₁(t₀) + √D(t₀))/2`: `y₀ ^ 2 = P₁(t₀) y₀ + P₀(t₀)` | `Real.sq_sqrt` (needs D(t₀) ≥ 0 from the two lemmas above), `ring` |
| `real_point` | `∃ t₀ y₀ : ℝ, hmon ∧ hy` | combine |

Nonvanishing / positivity obligations: F₈ ≠ 0 (literal), F(lo)·F(hi) < 0 and termLB > 0 (exact rational
computations), lo ≥ 0. Positivity is used only over ℝ for this real point; it is not needed for the
general-K statement `hasOrder_of_cert`.

### 4.5 `Witness/Main.lean` — endpoints (hand-written, ~5 lemmas)

| node | statement | proof sketch |
|---|---|---|
| `moenius13_order9` | `∃ (a : Tab ℝ) (b : Vec ℝ), HasOrder a b 13 9` | `real_point`, `hasOrder_of_cert`, `certOK` |
| `moenius13_order9_matrix` | `∃ (M : Matrix (Fin 13) (Fin 13) ℝ) (b : Fin 13 → ℝ), StrictLower M ∧ MHasOrder M b 9` | `M := ofTab 13 aR`, `b := ofVec 13 bR`; `strictLower_ofTab`, `mHasOrder_iff`, and a congruence lemma: `HasOrder` depends only on `a i j` for `j < i < s` (`toTab_ofTab`; prove `ew` congruence as `mEw_eq'`/`wvec_congr` do for words) |
| `smin_nine` | `Butcher1985 ℝ → StatementA ℝ → StatementB ℝ → IsLeast {s | ∃ a b, HasOrder (K := ℝ) a b s 9} 13` | membership: `moenius13_order9`; lower bound: `stage_bound … 9 le_rfl` gives `9 + 4 ≤ s` |
| (optional) `smin_nine'` | the same with the Phase II theorems discharging the three hypotheses | from the Phase II endpoints |

### 4.6 Generated certificate files (gen)

* `Witness/Data/Tableau.lean`: `Arows`, `bv`, tower constants (0.43 MB).
* `Witness/Data/Level<n>.lean`, n = 0..7: `fv_n_j : List EI`, `fvg_n_j : ℕ`, `fvD n`, `atv_{n+1}_j`
  (integer triples). Sizes: Level0-5 < 1.3 MB each, Level6 3.5 MB, Level7 9.1 MB (split Level7 into 4
  files). Total 14.5 MB source; measured elaboration 3-28 s per file, Level7 olean 52 MB.
* `Witness/Check/T1_<k>_<part>.lean`, `T2_<n>.lean`, `T3.lean`, `T4_<part>.lean`: one `theorem` per
  check (`… = true := by decide +kernel`), 5-25 checks per file for the expensive T1 and T4, more for the
  cheap ones; about 1186 theorems in about 30 files.
* `Witness/CertOK.lean`: assembles T0–T4 into `certOK : CertOK` (a `structure`/`∧` of the four
  ∀-statements). Each ∀ over a literal list is closed by `simp only [List.forall_mem_cons, …]` and the
  per-entry theorems (generated `exact ⟨t1_8_0, t1_8_1, …⟩`), or by `List.forall_iff_forall_getElem`
  and a generated `match`.

## 5. Prototype measurements (workstation, Lean 4.36 + Mathlib v4.36, one core per job)

Prototypes are generated by `p2f_gen_proto*.py`/`p2f_gen_certs.py`; the import of `RKBound.Order`
(Mathlib) costs about 4.5 s and 7 GB resident (shared pages).

1. **Monolithic check** (all levels in one `decide +kernel`, lazily evaluated, ℤ triples with gcd
   normalization, port of the verifier; `p2f_proto_ring.lean`, `p2f_proto_check<k>d.lean`):

   | conditions up to order | ring mults needed | wall time | peak RSS |
   |---|---|---|---|
   | 2 | 101 | 13.0 s | 7.8 GB |
   | 3 | 203 | 34.4 s | 9.1 GB |
   | 4 | 417 | 79.5 s | 10.2 GB |
   | 5 | 867 | 513.9 s | 17.3 GB |

   Time per multiplication grows from 0.08 s to 0.58 s and memory by about 11 MB per multiplication (the
   kernel caches every intermediate term within one declaration). Extrapolated to all 22,887
   multiplications: well over 100 GB and many hours. **Not feasible**; splitting is required. Variant
   without deduplication: same cost at these orders. Negative control (perturbed a₁₃,₁₂): `decide`
   returns `false` (13 s). Unrolled straight-line ℤ code (`p2f_gen_proto2.py`): slower (101.6 s at
   order 4), less memory.
2. **Single operations** (`p2f_proto_micro.lean`): one ring multiplication of two large entries 88 ms;
   chain of 10 multiplications by the same entry 8.0 s (the integers grow with the chain); one `pmul`
   2 ms; one `redF` 5 ms.
3. **Certificate-style checks** (`p2f_gen_proto3.py`, ℤ triples): T1 for the order-8 tree value with the
   largest data 11.1 s; one T2 closure check against the 280-entry table 0.67 s; T3/T4-type residuals
   0.66-1.24 s; peak RSS 7.7 GB. ℚ-list arithmetic (`p2f_gen_proto4.py`): the same T1 7.2 s, one
   multiplication 90 ms.
4. **Full T1-T4 timing run with ℚ-list arithmetic and integer-triple data** (`p2f_gen_certs.py`; 1062 of
   the 1186 checks, 18 files, 8 cores, 2026-12-04):

| check kind | theorems | kernel time (sum) | max per theorem | peak RSS per process |
|---|---|---|---|---|
| T1, k = 1..6 | 37 | 263 s | 9.4 s | 8.4 GB |
| T1, k = 7 | 48 | 348 s | 10.0 s | 8.4 GB |
| T1, k = 8 | 114 | 804 s | 10.0 s | 8.5 GB |
| T2, n = 7 (all 188 combinations) | 188 | 212 s | 1.5 s | 7.1 GB |
| T3 (orders 1-8) | 199 | 325 s | 1.9 s | 7.3 GB |
| T4 (order 9, all 476 pairs) | 476 | 1230 s | 3.5 s | 7.5 GB |
| **total run** | **1062** | **3182 s (53 min)** | | |

   All 1062 theorems were accepted by the kernel (every file exited 0, no errors). Not run: T2 for
   n ≤ 6 (124 cheap checks, est. < 2 min) and T0 (trivial). So the computational content of the whole
   certificate (all order conditions through order 9, all A·Φ values, the closure at the largest level)
   has already been checked by the Lean kernel; what remains is the hand-written soundness layer of
   Section 4. Times are with 8 jobs running concurrently on CPUs 32-39 (plus unrelated jobs on other
   cores). Data build: 8 data modules, 3-28 s each (`P2fCertData7`, 9.1 MB source, 28 s, 52 MB olean).
   Total estimated kernel time for the production build: about 55 CPU-minutes; about 11 minutes of wall
   time on 8 cores. Raw numbers: `lean/scripts/p2f_certs_timings.log`.

## 6. Errors, gaps and remarks

1. **proof.tex, proof of `thm:main` (a)** (around line 1158): "For p = 9, 13-stage methods exist
   \cite{Khashin2009,Moenius2026}". Khashin's method is numerical (proof.tex line 67 says so itself), so it
   does not prove existence; the existence claim rests on Moenius's exact method (and, after Phase II, on
   this Lean witness). Suggested wording: "Moenius \cite{Moenius2026} gives a real 13-stage method of order
   9 with exact algebraic coefficients (Khashin \cite{Khashin2009} found one numerically)".
2. **FORMALIZATION_PLAN, "Real sharpness"**: (a) "Prove existence of one real specialization with all
   required denominators nonzero": in the (t, y) tower coordinates every tableau entry is a polynomial in
   t₀, y₀ with rational coefficients, so there are no such denominators; the only obligations are F₈ ≠ 0
   and D(t₀) ≥ 0 (Section 4.4). The denominators f′(θ) appear only in the RUR form, which this route does
   not use. (b) "Prove that the canonical nonplanar tree enumeration through order nine covers the
   project's recursively defined trees up to permutations of sibling lists": not needed with closed value
   tables (Section 4.3). (c) "Testing 486 representatives": Lean's `HasOrder` ranges over 2056 `RTree`
   values; with the tables, 469 distinct values are checked.
3. No error found in the data or in `verify_moenius13.py`. The Lean ports of the arithmetic agree with it
   exactly (all prototype checks returned `true`; the perturbed tableau returned `false`).
4. I did not read Moenius's preprint (not in `literature/`); it was not needed, since the data file and
   the independent verifier fully determine the witness. If the manager wants the paper's own description
   of the tower cited in the blueprint: M. Moenius, "An explicit 13-stage Runge–Kutta method of order 9
   with exact algebraic coefficients", Zenodo preprint (2026), doi:10.5281/zenodo.23874041.

## 7. Size estimate and file split

| file | lemmas | difficulty |
|---|---|---|
| `Witness/Arith.lean` | ~20 | medium (`evalQ_redD`, `ev_mul`) |
| `Witness/Tableau.lean` | ~8 | easy-medium (`matvec_ev` indexing) |
| `Witness/Cover.lean` | ~12 | medium (`cover_forest`) |
| `Witness/RealPoint.lean` | ~10 | easy-medium (`termLB_le`, IVT plumbing) |
| `Witness/Main.lean` | ~5 | easy (`HasOrder` congruence for the matrix form) |
| `Witness/CertOK.lean` | ~5 + generated glue | easy, generated |
| generated data | 9-12 files, 14.5 MB | — |
| generated checks | ~30 files, ~1186 theorems | kernel time only |

About 55-60 hand-written lemmas. Build cost: ~1.5 min of elaboration for the data, about 55 CPU-minutes of
kernel checking (Section 5), parallel over the check files; peak memory per Lean process about 8-9 GB
(mostly the shared Mathlib import).

Possible later optimizations (not needed): raw literals (`Int.ofNat (nat_lit n)`) to shrink the 52 MB
olean of Level7; grouping several checks per theorem to reduce theorem count; storing `fvD 8` instead of
T4 (trades 11 MB of data for about 200 s of kernel time).

## 8. Open questions

* Is a witness with rational or lower-degree coefficients available? It would shrink all numbers (the
  pipeline is unchanged).
* Mathlib's `decide +kernel` relies on the kernel's GMP acceleration of `Nat` operations; `Int` and `Rat`
  operations reduce to them. The axioms of the final theorem should be checked with `#print axioms`
  (expected: `propext`, `Classical.choice`, `Quot.sound` only; no `Lean.ofReduceBool`).

## 9. Files

Scripts (`lean/scripts/`, run from the repository root):
* `p2f_sizes.py` (+ `.log`): operation counts, digit sizes, distinct values per order.
* `p2f_heights.py` (+ `.log`): heights of characteristic polynomials of entries.
* `p2f_realroot.py` (+ `.log`): isolating intervals and termwise bounds of D for all 8 roots.
* `p2f_tablesize.py` (+ `.log`): certificate table sizes and check counts.
* `p2f_gen_proto.py`, `p2f_gen_proto2.py`, `p2f_gen_proto3.py`, `p2f_gen_proto4.py`, `p2f_gen_certs.py`:
  Lean prototype generators (the last one is the template for the production generator).
* `p2f_proto_timings.log`, `p2f_certs_timings.log`: measured times.

Prototypes (`lean/scripts/`; they import modules `RKBound.Scripts.P2f*` that the generators write and that
must be copied to `RKBound/Scripts/` in a scratch copy of the Lean project; large generated data files are
not stored in the repository): `p2f_proto_ring.lean`, `p2f_proto_check4d.lean`, `p2f_proto_check9d.lean`,
`p2f_proto_neg.lean`, `p2f_proto_micro.lean`, `p2f_proto_v3_check.lean`, `p2f_proto_v4_check.lean`,
`p2f_proto_cert_t1_8_0_head.lean`.
