# Blueprint, part bpL: rows, Lemma 3, the pipeline, joining (RKGen, milestone M1)

Date: 2026-12-17. Phase 1 (blueprint and compiling skeleton). Helper prefix `gL_`. Sources (read-only): PROOF =
`realization/nonlinear/PROOF.md`, LOWER = `realization/quadratic/lower/NOTES.md`, CONSTRUCT =
`realization/quadratic/construct/NOTES.md`, ORDINARY = `realization/quadratic/construct/ORDINARY.md`, CHECKQ =
`realization/checks/quadratic_construct/CHECK.md`. Line numbers refer to these files as of 2026-12-17.

Skeleton files (all compile; `sorry` only in proof bodies; no `sorry` in any definition):

| file | contents | est. lines |
|---|---|---|
| `lean/RKGen/Rows.lean` | functionals, rows, step-2 formulas, `RowNotion`, linear instance `gL_linNotion` | 750 |
| `lean/RKGen/Lemma3.lean` | explicit `ν`, Lemma 3 (dual and span forms) | 600 |
| `lean/RKGen/PipeIndex.lean` | `h'`, fronts `f_n`, counts | 300–500 |
| `lean/RKGen/Layer.lean` | (a)/(b)/(c), layer recursion, θ-slope, one layer, free stage, surplus | 1,300–1,700 |
| `lean/RKGen/Pipeline.lean` | invariant, step, pipeline (3 and 3'), the linear system from one stage | 1,300–1,700 |
| `lean/RKGen/Join.lean` | weights, rescaling, joining, the two milestone candidates | 1,500–2,200 |

Total about 6,000–7,500 lines; without joining (not needed for PROOF's theorem) about 4,500–5,500.
`Rows.lean` imports `RKGen.Spec` (part arith) for `tri`, `rnum`, `Delta`, `tauCnt`; `PipeIndex.lean` will need the
`rnum` facts that part arith proves in `RKGen/Count.lean` (`ga_le_tri_rnum` and relatives).

Status labels: [P] proved by hand here or in the source; [X] exact computation; [M] modulo a prime; [H] estimate.

## 0. Decisions (for the supervisor)

1. **Normalized systems only.** PROOF step 2 divides the new row of `A` by `z` in both senses, so every system is a
   tableau `a : RK.Tab K` with `c = A𝟙` (`RK.nodes a`). LOWER's systems `(A, C, z)` are needed only inside joining.
   Stages are 0-based (PROOF's stage 1 is stage 0).
2. **Rows are `ℕ →₀ K`**, functionals are linear maps `K[X] →ₗ[K] K` on all polynomials, and "order `j`" only looks
   at `P_j` (interface field `congr_fn`). Supports are explicit Finsets (`r.support ⊆ S`).
3. **One row interface** `RowNotion K` (Rows.lean) with fields `IsRow`, `Acc`, `Fits`, linearity, restriction,
   `congr_fn`, `delta`, `pair_one`, `congr_tab`, `acc_congr`, and `add_stage` (PROOF step 2 with explicit formulas
   `gL_stepTab`, `gL_stepRow`, `gL_stepZ`). The nonlinear sense (part bpN) sets `Acc a s L := v_s ≥ L+1` and
   `Fits j L := j ≤ 2L+1`; the linear sense sets both to `True`. The pipeline is proved once for any `RowNotion`.
4. **Lemma 3 without genericity in `ν`** (Section 3): one explicit functional `ν(t^x) = x! 2^{x²}` works at every
   front of every pipeline, and also gives `ψ_1(t) ≠ 0`. No `MvPolynomial` argument and no Laplace expansion. The
   remaining "generic" choices (nodes, θ, β, the combination `m'`) each avoid a finite set of one variable.
5. **Steps 3 and 3' are one theorem** with a predicate `free` on the fronts (`gL_pipeline`); 3' is
   `free f := f < K' ∧ f triangular` (count `Δ + τ`), 3 is `free := True` (count `Δ + K' - q`, and (b), (c)).
6. **Free stages in 3'** may use `m' = 0`, `β = 1` (an evaluation stage at `x`, as in check A's mode `tri`); the
   generic `m'` is needed only for (b), i.e. only in the full step 3 (second system of step 5).
7. **Milestone M1**: two candidates (Join.lean). `gL_linear_single` (pipeline + weights; caterpillar order `k+1`,
   `1 + Δ(0,k) + τ(0,k)` stages) lies on the critical path of PROOF and is cheap. `gL_linear_joined` (CONSTRUCT
   Theorem 2 + ORDINARY's joining paragraph; `(2/3)p^{3/2}`) costs 1,200–1,800 more lines and is not needed for the
   main theorem, since `RK.MHasOrder.mCaterpillarOrder` turns PROOF's theorem into the same caterpillar bound with
   `Ngen p` stages. Recommendation: freeze `gL_linear_single` now; do joining last, or drop it.

## 1. Rows and the linear sense (Rows.lean)

Sources: PROOF lines 32–38 (step 1), 40–41 (step 2); LOWER lines 29–42 (Section 1, Lemma 1).

Definitions: `Fnl K`, `gL_mulFn ψ p` (`f ↦ ψ(p f)`), `gL_jFn ψ` (`f ↦ ψ(J f)`), `gL_evalFn x`, `gL_pair r v`,
`gL_scale r w` (`r diag(w)`), `gL_tabRow`, `gL_rowA` (`rA`), `gL_extend`, `gL_resolv` (`m = m'(C-x)⁻¹`),
`gL_stepZ`, `gL_stepTab`, `gL_stepRow`, `gL_shiftFn ν x` (`f ↦ -ν((t-x)f)`), `RowNotion`, `gL_LinRow`,
`gL_linNotion`.

Pairing API to add first (not in the skeleton; about 150 lines): `gL_pair_add_left/right`, `gL_pair_smul`,
`gL_pair_single`, `gL_pair_scale` (`gL_pair (gL_scale r w) v = gL_pair r (w * v)`),
`gL_pair_rowA` (`gL_pair (gL_rowA a r) v = gL_pair r (RK.mulA a v)`), `gL_pair_congr` (only `v` on `r.support`
matters). Mathlib: `Finsupp.sum_add_index'`, `Finsupp.sum_single_index`, `Finsupp.sum_smul_index`,
`Finsupp.onFinset_apply`, `Finsupp.sum_finset_sum_index`.

| lemma | statement | proof steps | lines |
|---|---|---|---|
| `gL_row_sum` | finite sums of rows | `Finset.induction_on`, `R.zero`, `R.add` | 15 |
| `gL_stepTab_agree`, `gL_nodes_stepTab_old` | rows `< N` unchanged | unfold `gL_extend`; `RK.nodes` = `mulA` sum over `range i`, `Finset.sum_congr` | 25 |
| `gL_stepRow_apply` | entries of `z δ_N - m` | `Finsupp.single_apply`, `onFinset_apply`; `N ∉ m'.support` | 30 |
| `gL_nodes_stepTab` | node of new stage is `x` (PROOF line 41) | (1) `RK.nodes a' N = Σ_{k<N} row_k = z⁻¹ (g𝟙 + (mA)𝟙)` (`gL_pair_rowA`, supports `< N`); (2) `(mA)𝟙 = m c`; (3) `m c = m(C-x)𝟙 + x m𝟙 = m'𝟙 + x m𝟙` (`gL_pair_scale`, `x ≠ c_i` on `supp m'`, `mul_inv_cancel₀`); (4) `g𝟙 = ν(J1) = ν(t)`, `m'𝟙 = -ν(t-x)` by `R.pair_one`; (5) sum `= x z`, `inv_mul_cancel₀` | 80 |
| `gL_lin_zero/add/smul/mono` | linearity, restriction | pairing API, `map_add`, `map_smul` | 50 |
| `gL_natDegree_wpoly_le` | `deg w(J,t)1 ≤ |w|` | induction on `w`; `pair_natDegree_polyJ_le` (RKShort/Pair.lean 218), `natDegree_X_mul_le`-type bound | 25 |
| `gL_lin_congr_fn` | only `P_j` matters | `gL_natDegree_wpoly_le` | 10 |
| `gL_lin_delta` | `δ_0` has every order, functional `f(0)` | `w = []`: `1`; `w ≠ []`: `RK.act_zero` (RKBound/Caterpillar.lean 35) and `eval 0 (wpoly w 1) = 0` (`pair_polyJ_eval_zero`, RKShort/Pair.lean 722; `eval_mul_X`) | 35 |
| `gL_lin_pair_one` | `r𝟙 = ν(1)` | word `[]` | 5 |
| `gL_lin_congr_tab` | rows `< N` survive | `RK.act_congr` (RKBound/Matrix.lean 204) with `s := N` | 30 |
| `gL_lin_add_stage` | LOWER Lemma 1 with `z = 1` | (1) `rA = g` as rows on the vectors `act a' w 𝟙` (`gL_pair_rowA`, `δ_N A = row N`, `mA` uses rows `< N` only); (2) `rC = x r - m'` (`gL_nodes_stepTab`, `gL_stepRow_apply`, `(c_i - x)(c_i - x)⁻¹ = 1` on `supp m'`); (3) `r𝟙 = z - m𝟙 = ν(1)` (definition of `z`); (4) induction on `w`, `|w| ≤ j`: `A::w` gives `g w𝟙 = ν(J w^)`, `C::w` gives `x ν(w^) + ν((t-x) w^) = ν(t w^)`; old rows by `gL_lin_congr_tab` | 180 |

## 2. Lemma 3 (Lemma3.lean)

Source: LOWER lines 71–76; used in PROOF line 50 and CONSTRUCT line 51.

**Route [P].** Let `ν(t^x) = x! 2^{x²}` (`gL_nu`). For `l + b = s` and `L = m + l`:
`ν(J^L(t^b t^d)) = (d+b)! 2^{(d+b+L)²}`, so for `F = Σ_d F_d t^d` and `Q = Σ_d F_d d! 2^{d²} t^d` (`gL_twist`):
`ν(J^{m+l}(t^b F)) = 2^{(m+s)²} (D^b(t^b Q))(4^{m+s})`. If these vanish for all `b ≤ s` then `Q^{(k)}(4^{m+s}) = 0`
for `k ≤ s` (Leibniz: `D^b(t^b Q) = Σ_k C(b,k) (b!/k!) t^k Q^{(k)}`, triangular in `k` with diagonal `t^b`, `4^{m+s} ≠ 0`).
So `Q` has a root of multiplicity `≥ s+1` at each of the `H+1` distinct nonzero points `4^{m+s}` and a root at 0
(`F(0) = 0`): `T(H+1) + 1` roots counted with multiplicity, more than `deg Q ≤ i`. Hence `Q = 0` and `F = 0`.
Tests: [X] the rank of the family is `i + 1` exactly when `i ≤ T(H+1)`, for `H, m ≤ 4`, over Q (positive control:
rank deficient for `i > T(H+1)`); [M] the full construction of check A (`realization/checks/cgpt_count_bound_a/code`,
modes `proof` and `tri`) with this `ν` in place of a random one gives methods of order exactly `p` (all rooted trees,
modulo the prime of the check) for `p = 3..12` with the stage counts of step 7 (scratch copy, not stored).

| lemma | proof steps (Mathlib) | lines |
|---|---|---|
| `gL_polyJ_pow_X_pow` | induction on `L`; `RK.polyJ_X_pow` (Calc.lean 69), `Nat.factorial_succ`, `field_simp` | 30 |
| `gL_nu_polyJ_pow_X_pow` | previous + `RK.pair_X_pow` (Calc.lean 76), `map_smul` (`C_mul'`) | 20 |
| `gL_natDegree_twist_le`, `gL_twist_eval_zero`, `gL_eq_zero_of_twist_eq_zero` | `natDegree_sum_le_of_forall_le`, `eval_finset_sum`, `coeff` of the sum (`finset_sum_coeff`, `coeff_C_mul_X_pow`), `Nat.factorial_ne_zero`, `pow_ne_zero` | 80 |
| `gL_nu_eval` | expand `F = Σ_d C(F_d) X^d` (`as_sum_range_C_mul_X_pow`), linearity, `gL_nu_polyJ_pow_X_pow`, `iterate_derivative_X_pow_eq_smul` (Derivative.lean 545) for `D^b X^{d+b}`, `eval_finset_sum`, exponent identity `(d+b+L)² = d² + 2d(b+L) + (b+L)²`, `pow_add`, `pow_mul` | 80 |
| `gL_iterDeriv_roots` | strong induction on `k`; `iterate_derivative_mul` (Derivative.lean 307), `iterate_derivative_X_pow_eq_smul`, the terms `k' < b` vanish by induction, `pow_ne_zero` | 80 |
| `gL_four_pow_injective` | `pow_right_injective₀`-type lemma in `K`, or `Nat.pow_right_injective` (Data/Nat/Basic.lean 69) and `Nat.cast_injective` | 15 |
| `gL_roots_bound` | multiset `M = {0} + Σ_{s ≤ H} (s+1)•{4^{m+s}}`; `M ≤ Q.roots` by `Multiset.le_iff_count` (Count.lean 196), `count_roots` (Roots.lean 96), `lt_rootMultiplicity_of_isRoot_iterate_derivative` not needed here (hypothesis is on `rootMultiplicity`); `Multiset.card_le_card`, `card_roots'` (Roots.lean 77); `card M = 1 + T(H+1)` (`Finset.sum_range_succ`, arith's `tri`) | 100 |
| `gL_l3_dual` | `gL_nu_eval`, `gL_iterDeriv_roots`, `lt_rootMultiplicity_of_isRoot_iterate_derivative` (FieldDivision.lean 168), `gL_roots_bound`, `gL_natDegree_twist_le`, `gL_eq_zero_of_twist_eq_zero` | 60 |
| `gL_span_of_dual` | coordinates `res F ↦ (F(t^d))_{d ≤ i} ∈ Fin (i+1) → K`; if the span of `res ∘ φ` is not `⊤`, `Submodule.exists_le_ker_of_lt_top` (Basis/VectorSpace.lean 322) gives `λ ≠ 0`; `F = Σ_d λ(e_d) t^d` is killed by all `φ k`, so `F = 0` and `λ = 0`; then `Submodule.mem_span_range_iff_exists_fun` | 100 |
| `gL_lemma3` | `gL_span_of_dual` with the family `gL_l3Fam`, hypothesis from `gL_l3_dual` | 60 |

## 3. The pipeline

Sources: PROOF lines 43–59 (step 3), 61–62 (3'); CONSTRUCT lines 43–52; ORDINARY lines 8–19; CHECKQ lines 40–46.

### 3.1 Index functions (PipeIndex.lean)

`gL_top K' = K' + r_{K'} - 1`, `gL_front q n = max(q, #{1 ≤ i ≤ n : i + r_i ≤ n + 1})`, `gL_IsTri`. Layer `n`
(`q < n ≤ h'`) has labels `f_{n-1}+1..n`; label `i` has order `min(i, K')`; global stage of label `k` in layer `n'`:
`gL_stageOf free q N n' k = N + gL_countAfter free q (n'-1) + (k - f_{n'-1} - 1)` (Pipeline.lean).

All lemma statements of PipeIndex.lean were tested in Python for `K' < 80`, `q < K'` [X]: `f_q = q`,
`f_{h'} = K'`, `f_{n-1} ≤ f_n ≤ f_{n-1}+1`, `f_n ≤ min(n, K')`, the move `f_n = f_{n-1}+1 =: i` gives
`T(n-i+1) ≥ i`, `f_{n-1} = 0` only for `q = 0, n = 1`, the front `f > q` is reached first after layer `f + r_f - 1`,
the layers `f..f+r_f-1` contain `T(r_f)` stages with labels `≥ f`, non-triangular `f` has `T(r_f) > f`, and
`Σ_{n=q+1}^{h'} (n - f_{n-1}) = Δ(q,K')` with arith's `Delta`.

Proof steps: the count `#{i ≤ n : i + r_i ≤ n+1}` equals the largest `i` with `i + r_i ≤ n + 1`, since `i + r_i` is
strictly increasing (`r_{i+1} ≥ r_i`, arith's `rnum` lemmas). `gL_layers_count`: double counting of the pairs
(layer `n`, label `i`), `Finset.sum_comm'` / `Finset.card_sigma`; label `i ≤ K'` lies in the layers `i..i+r_i-1`,
label `i > K'` in `i..h'` (PROOF line 59). `gL_free_count_*`: `Finset.filter_congr` with arith's `tauCnt`.
Estimate 300–500 lines; the count lemma is the longest (150).

### 3.2 Tools (Layer.lean)

| lemma | content | proof steps | lines |
|---|---|---|---|
| `gL_layerPoly_*` | `p_i` monic, degree `n-i`, `p_{i-1} = p_i (t - x_i)` | `monic_prod_of_monic` (Monic.lean 291), `monic_X_sub_C`, `natDegree_prod_of_monic` (BigOperators.lean 217), `Finset.prod_Ioc_succ_top`-type split | 40 |
| `gL_mul_polyJ` | `p J f = Σ_u J^{1+u}(p^{(u)} f)` (PROOF 49) | induction on `natDegree p` with `p J f = J(p f) + J(p' J f)`; the latter by `derivative` of both sides (`refl_derivative_polyJ`, RKShort/Reflect.lean 348) and value at 0 (`pair_polyJ_eval_zero`), uniqueness via `Polynomial.eq_of_...`: prove `G = J(G')` when `G(0) = 0` (coefficients, `RK.polyJ_monomial`); `iterate_derivative_eq_zero` (Derivative.lean 204) to truncate | 80 |
| `gL_monic_combo` | monic `P_d` of degree `d` span `P_D` | induction on `D`: subtract `lead · P_D`, `natDegree_sub_lt`-type lemma | 60 |
| `gL_linIndep_of_top` | distinct tops ⇒ independent | `linearIndependent_iff'` (Defs.lean 727): if `Σ c_k v_k = 0` with some `c_k ≠ 0`, take `k` with `c_k ≠ 0` and largest top (`Finset.exists_max_image`), evaluate at it | 60 |
| `gL_phi_ne_zero_cofinite` | `φ` has finitely many zeros | `φ(y) ∏_{i ∈ supp ε}(c_i - y)` is the polynomial `P = Σ_i ε_i ∏_{k ≠ i}(c_k - X)`; `P(c_{i0}) = ε_{i0} ∏_{k≠i0}(c_k - c_{i0}) ≠ 0`, so `P ≠ 0`; `B = P.roots.toFinset ∪ c(supp ε)`; `mem_roots'` (Roots.lean 103) | 80 |
| `gL_exists_avoid_affine` | one θ for finitely many affine functions | the bad set is finite (`Finset.image` of `-z0/z1` over `s`, plus `B`); `Infinite.exists_notMem_finset` (EquivFin.lean 449) | 30 |
| `gL_exists_generic_combo` | generic `Σ c_k R_k` nonzero on `T` | enumerate `s` (`Finset.equivFin`), `c_k = θ^{index k}`; at each `v ∈ T` the polynomial `Σ_k (R_k v) X^{index k}` is nonzero; avoid its roots (`Polynomial.roots`), `Infinite.exists_notMem_finset` | 80 |
| `gL_layer_slope` | `z_u(ρ+θε) = z_u(ρ) - θ φ(x_u)/∏_{v<u}(x_u - x_v)` (PROOF 55–56) | (1) `gL_layerRec` is affine in `(P, ρ)`: `rec(P, ρ+θε) = rec(P, ρ) + θ rec(0, ε)` (induction on `u`, pairing API); (2) homogeneous recursion: `r'_u 𝟙 = 0` and `r'_u(C - x_u) = r'_{u-1}`, hence `r'_{u-1}(C-y)⁻¹𝟙 = (y - x_u) r'_u(C-y)⁻¹𝟙` for `y` not a node; (3) induction: `r'_u(C-y)⁻¹𝟙 = φ(y)/∏_{v ≤ u}(y - x_v)`; (4) `z'_u = -r'_{u-1}(C-x_u)⁻¹𝟙` | 200 |

### 3.3 One layer: `gL_layer` (Layer.lean)

Statement: see the file (front `f` on `S`, `0 ∈ S`, (c) at `f` if `f ≥ 1`, `ψ(t) ≠ 0` if `f = 0`, rows `g` supplied
for labels `≥ f+2` as a function of the nodes). Proof steps:
1. `ε`: from `hC` if `f ≥ 1`. Choose nodes `x_{f+1..n}` one at a time outside `Avoid`, the nodes of `S`, the earlier
   `x_v`, and the zero set of `φ` (`gL_phi_ne_zero_cofinite`; with `hinj` restricted to `supp ε ⊆ S`). Case `f = 0`:
   `n = 1`, only `x_1 ∉ Avoid ∪ c(S)` (so `x_1 ≠ 0 = RK.nodes a 0`).
2. `ρ0`: a row of order `f` with functional `ψ p_f` (`hA`); for `f = 0` take `ψ(t - x_1) δ_0` (`R.delta`, `R.smul`,
   `R.congr_fn`). The rows `g_i`: from `hA` for `i = f+1` (functional `gL_jFn (ψ p_{f+1})` on `P_f`), from `hg` for
   `i ≥ f+2`.
3. `θ`: with `P u = ψ(p_u)` and `c` = the nodes after the layer (old nodes on `S`, `x_u` on the new stages), the
   values `z_u(θ) = (gL_layerRec c P x M (ρ0 + θε) u).2` are affine in θ with slope
   `-φ(x_u)/∏(x_u - x_v) ≠ 0` (`gL_layer_slope`); `gL_exists_avoid_affine` gives θ with all `z_u ≠ 0`. Case `f = 0`:
   `z_1 = ψ(t)/x_1 ≠ 0` directly.
4. Induction on `u = f+1..n`: apply `R.add_stage` with `j = min(u, K')`, `m' = -r_{u-1}` (functional
   `-ψ p_{u-1} = gL_shiftFn (ψ p_u) x_u` by `gL_layerPoly_pred`; order `min(u-1,K') ≥ j - 1`, `R.mono`), `g = g_u`
   (moved to the current tableau by `R.congr_tab`). Show `gL_stepZ = z_u` and `gL_stepRow = r_u` of the recursion
   (`gL_stepRow_apply`, the node of each new stage is `x_u` by `gL_nodes_stepTab`). `L ≤ j`, `Fits j L` from
   `hfit` and `R.fits_mono`; `Acc` of `supp m'` from `hacc` and the previous `add_stage`.
5. Conclusions: agreement (`gL_stepTab_agree`, transitivity), nodes, injectivity, `Acc`; `r_u` is nonzero on all new
   stages `≤` its own, since `r_u = z_u δ + r_{u-1}(C - x_u)⁻¹` with `z_u ≠ 0` and `(c_i - x_u)⁻¹ ≠ 0`.
Estimate 500–700 lines (the bookkeeping of global stage numbers `M + (u - f - 1)` is most of it).

### 3.4 Free stage: `gL_free_stage` (Layer.lean; PROOF 52, ORDINARY 10)

1. `x ∉ Avoid ∪ c(S)` (`Infinite.exists_notMem_finset`).
2. `ν'(F) = β F(x) - μ((F - F(x)) /ₘ (X - C x))`, a linear map: `add_divByMonic` (Div.lean 713), `smul_divByMonic`
   (RingDivision.lean 62); `ν'(1) = β`, `gL_shiftFn ν' x = μ` (`mul_divByMonic_eq_iff_isRoot`, Div.lean 620,
   `eval_mul`, `X_sub_C` root); so `m'` is a row for `gL_shiftFn ν' x` (`R.congr_fn`).
3. `g`: a row of order `f - 1` for `gL_jFn ν'` (`hA`, `R.mono`).
4. `β = 1 - (gL_resolv a m' x)𝟙`, so `z = 1` (`gL_stepZ`).
5. `R.add_stage` with `j = f`; `r M = z ≠ 0`; on `S`, `r i = -m'_i/(c_i - x)` (`gL_stepRow_apply`).
6. (c): an older row `r0` on `S` with functional `ν'` (`hA`); `ε = r - r0` has `ε M = 1`, functional 0
   (`R.add`, `R.smul (-1)`, `R.congr_fn`). Estimate 200 lines.

### 3.5 Surplus: `gL_surplus` (Layer.lean; PROOF 62)

Family `Option ι`: `none ↦ δ_0` (top 0), `some k ↦ rows k`. Independent (`gL_linIndep_of_top`). The restricted
functionals `(fns k (t^d))_{d ≤ f}` lie in `Fin (f+1) → K` of dimension `f + 1 < card (Option ι)`
(`Module.finrank_fin_fun`, `LinearIndependent.fintype_card_le_finrank`, Dimension/Finite.lean 162), so they are
dependent (`Fintype.not_linearIndependent_iff`, Defs.lean 777): coefficients `c ≠ 0` with
`Σ c_k fns_k = 0` on `P_f`. `ε = Σ c_k rows_k ≠ 0` by independence of the rows; `gL_row_sum`, `R.congr_fn` (monomials
span `P_f`: `as_sum_range_C_mul_X_pow`). Estimate 120 lines.

### 3.6 Invariant and step (Pipeline.lean)

`gL_Inv` (after layer `n` and its free stage): agreement with `a0` below `N`; distinct nodes and `Acc` on
`S ∪ [N, N + gL_countAfter free q n)`; new nodes outside `Avoid`; (a) at `f_n`; `layers` (layer `n'` provides
`ψ_{n'} a`, `deg a ≤ n' - k`, at order `min(k,K')` for its labels `k`); `tops` (for the surplus); (c) at `f_n` when
`f_n ≥ 1` and (`f_n < K'` or `free f_n`); (b) at `f_n` when every front is free and (b) held at `q`.

`gL_inv_step` (`q < n ≤ h'`), from the invariant at `n - 1` (front `f = f_{n-1}`):
1. `hg` for `gL_layer`: `gL_g_from_layers` (from `layers` at `n' < n`; `gL_mul_polyJ`, `ψ_n J^{1+u} = ψ_{n-1-u}`,
   `gL_layerPoly_natDegree`, label `k = i - 1 > f_{n'-1}`, degree `≤ n' - (i-1)`; `gL_monic_combo` is used inside
   `layers` already). (c) at `f`: from the invariant if `f ≥ 1` (`f < K'`, since the front first equals `K'` after layer `h'`:
   `gL_front_first` with `f = K'`, `gL_front_mono`). `ψ_1(t) ≠ 0` if `f = 0` (`gL_front_zero`,
   `gL_psi_one_X`).
2. Apply `gL_layer` with `ψ = gL_psi h' n`, `M = N + gL_countAfter free q (n-1)`.
3. `layers` for `n` by `gL_layer_span`; `tops` for `n` from the layer rows.
4. If `f_n = f_{n-1}`: carry (a), (b), (c) over (`R.congr_tab`), and (b) on the new stages from `r_n` (order
   `min(n,K') ≥ f_n`). Count: `gL_countAfter` gains `n - f`.
5. If `f_n = f + 1 =: i`: (a) at `i` by `gL_claim_front` (`gL_front_move`, `layers` at `n' = n - l`, label `i`,
   `p = t^b`, `gL_psi_X_pow`, then `gL_lemma3` with `m = h' - n`, `H = n - i`). Then:
   - `free i`: `gL_free_stage` with `m' = 0` in general, or with the generic `m'` from (b) at `f`
     (`gL_exists_generic_combo` over the rows of (b) at `f` and the last rows of the layers since the last front) when
     every front is free; gives (c) at `i` and, in the second case, (b) at `i`. Count gains 1.
   - not `free i` and `i < K'`: `i` is not triangular (`hfree`); (c) at `i` by `gL_surplus` with the `tops` rows of
     the layers `i..n` (`gL_front_first`: `n = i + r_i - 1`), `T(r_i) ≥ i + 1` (`gL_tri_rnum_of_not_tri`).
   - not `free i` and `i = K'`: nothing.
Estimate 600–900 lines; split into three lemmas (no move / move with free stage / move with surplus).

`gL_pipeline`: induction from `gL_inv_base` (`n = q`) to `n = h'` with `gL_inv_step`; `gL_front_top`,
`gL_countAfter_top` (with `gL_layers_count`). `gL_pipeline_tri`, `gL_pipeline_all`: `gL_free_count_tri`,
`gL_free_count_all`. `gL_linear_system`: `gL_pipeline_all` for `gL_linNotion`, `q = 0`, `S = {0}`, `N = 1`, with
`gL_start_frontA` (`ν(1) δ_0`), `gL_start_frontB` (`δ_0`). Estimate for the rest of Pipeline.lean: 400 lines.

## 4. Joining and the milestone (Join.lean)

Sources: LOWER line 83 (weights), CONSTRUCT lines 71–82 (Theorem 2), ORDINARY line 23, CHECKQ lines 56–58.

| lemma | proof steps | lines |
|---|---|---|
| `gL_ang_wpoly` | induction on `w`: `RK.wpoly w 1 = C κ_w X^{|w|}` (`RK.polyJ_X_pow`), `RKShort.ang (X^k) = 1/(k+1)`; compare `κ_w/(|w|+1)` with `RKShort.gamma_tau_A`, `gamma_tau_C`, `order_tau` (RKShort/Defs.lean) | 60 |
| `gL_mEw_ofTab` | `RKShort.classicalTab_word_mulVec_one` (Bridge.lean) and `RK.mAct_eq`/`RK.act_congr` with `RK.toTab_ofTab` | 40 |
| `gL_coeffRows` | `B_d` from (a) for `Polynomial.lcoeff K d`; `as_sum_range_C_mul_X_pow`, `gL_natDegree_wpoly_le` | 80 |
| `gL_linear_single` | `k = 0`: one stage, `b = 1`. `k ≥ 1`: `gL_pipeline_tri` for `gL_linNotion`, `q = 0`, `S = {0}`, `N = 1`; `b` = row of order `k` for `RKShort.ang`; `RK.mCaterpillarOrder_iff`/`RKShort.hasOrder_classicalTab_iff` with `gL_mEw_ofTab` and `gL_ang_wpoly` | 120 |
| `gL_rescale` | `M = D A D⁻¹`, `D = diag(1/η)`: `M𝟙 = D A η = D C η = c`; `b' w(M, C)𝟙 = b w(A,C) η`; `RKShort.hasOrder_classicalTab_iff` | 150 |
| `gL_join` | CONSTRUCT 73–82: scale (any `h1, h2` with no common node, `Infinite.exists_notMem_finset`); the map `φ` from `gL_coeffRows`; the column map `y(q)` of the reflected second system ((1), line 73: rows of order `e'` read backwards); `L'`, (a), (b) by induction on words; `A'z' = C'z'`; Sylvester solution `W_{s,v} = R_{s,v}/(c2_s - c1_v)` and the block similarity; GTab with `η = (1, W𝟙)` | 600–900 |
| `gL_join_ordinary` | CHECKQ 56–58, made algebraic: `z_s(h)` times `∏_v (X - h c_v)` is a polynomial in `h` whose value at `h = 0` is `X^{N1-e-1} y_s(t^{e+1})`; nonzero by (b) of the second system (the `B_d` adjusted by null rows); finitely many bad `h` | 500–800 |
| `gL_linear_joined` | `gL_pipeline_tri` (first system), `gL_linear_system` (second), `gL_join_ordinary`, `gL_rescale` | 60 |

## 5. Interface for part bpN (proposed to freeze)

`RowNotion` and the step-2 formulas (Rows.lean); `FrontA`, `FrontB`, `FrontC` (Layer.lean); `gL_pipeline`,
`gL_pipeline_tri`, `gL_pipeline_all`, `gL_linear_system`, `gL_psi`, `gL_pipeCount` (Pipeline.lean); `gL_nu`
(Lemma3.lean). bpN instantiates `RowNotion` with (R1)–(R3), `Acc a s L := v_s ≥ L + 1`, `Fits j L := j ≤ 2L+1`; step
4 calls `gL_pipeline_tri` with `L = q`, `S` = stage 0 and the `q+1` predictor stages (whose nodes and the base
method's nodes go into `Avoid` if needed); step 5 calls `gL_linear_system e` with `Avoid = {1}` and uses its (a),
(b), (c) on all stages.

## 6. Risks and gaps

- **No gap found** in PROOF steps 1 (linear sense), 2 (linear sense), 3, 3', CONSTRUCT Theorem 1, LOWER Lemmas 1 and 3,
  ORDINARY's free stages. Clarifications used (not gaps): (i) in step 3 the order of choices is nodes, then `ρ` and the
  rows `g`, then θ (PROOF line 57 says so for nodes, `ρ`, θ); (ii) the start row for `q = 0`, `n = 1` must be
  `ψ(t - x_1) δ_0` (or any row with the same value of `z`), which needs stage 0 in `S` (PROOF line 55 computes `z` for
  this row); (iii) the surplus rows of step 3' must be the actual layer rows (their "tops" are the new stages), not
  arbitrary rows with the same functionals: the invariant keeps them (`tops`).
- **Joining, `η ≠ 0`** (ORDINARY line 23, CHECKQ lines 56–58): written as a limit `h → 0` in three lines; the algebraic
  version above is my reconstruction [H], not yet checked in detail. It matters only for `gL_linear_joined`.
- **Size of `gL_inv_step`** and of `gL_layer` (stage-number bookkeeping). Mitigation: the layer recursion
  `gL_layerRec` separates the algebra of rows from the tableau; split the step into three lemmas.
- **Dependence on part arith** for `rnum` facts (monotonicity, `i ≤ T(r_i)`, `T(r_i - 1) < i`), used in PipeIndex.lean.
- `Finsupp` arithmetic is verbose; a small pairing API (Section 1) should come first.
- `RKGen.lean` (the library root) does not import the new modules yet (supervisor's file).
