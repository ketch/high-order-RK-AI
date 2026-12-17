# Blueprint, part bpN: tree calculus and PROOF.md steps 1, 2, 4, 5, 7 (assembly)

Date: 2026-12-17. Round 1 (phase 1: blueprint and compiling skeletons). Source: `realization/nonlinear/PROOF.md`
(cited as "line N"). Files: `lean/RKGen/Series.lean`, `NonlinRows.lean`, `Dense.lean`, `Endpoint.lean`. All four
compile (Lean 4.36.0 / Mathlib v4.36.0); `sorry` only in proof bodies; no `sorry` in definitions. They use bpL's
interface (`RKGen/Rows.lean`: `RowNotion`, `gL_pair`, `gL_stepTab`, `gL_stepRow`, `gL_stepZ`, `gL_LinRow`,
`gL_linNotion`; `RKGen/Layer.lean`: `FrontA/B/C`; `RKGen/Pipeline.lean`: `gL_pipeline_tri`, `gL_linear_system`) and
the arith part's counts (`RKGen/Spec.lean`, `RKGen/Count.lean`: `Delta`, `tauCnt`, `Dcount`, `Stages`,
`GeneralExactStatement`, `GeneralExactFieldStatement`, `ga_Ngen_eq_Dcount`).

## 0. Verdict on translatability

**Every line of steps 1, 2, 4 and 5 translates into identities of coefficient functions on rooted trees. I found no
candidate gap** [the translation was checked line by line below; status of the claim: argument, not yet a Lean proof].
"For all f" is used only at the very end (line 81, "for all f, which is classical order p"), and there it is the
definition: `RK.MHasOrder` is the tree condition, and `hasOrder_iff_yone` (proved) says it is `y₁ = y(1) mod
h^(p+1)` in the tree calculus.

Places where PROOF.md is terse and the formal proof has to add an argument (none changes a statement):
- **E1** (line 34, (R2)): "`r C^l e = 0 mod h^(j+1-l)` for `l ≤ j`" is formalized as `∑_s r_s c_s^l e_s(t) = 0` for
  all trees with `l + |t| ≤ j`; (R3) "`2v_s ≥ j+1`" as `e_s(t) = 0` for `2|t| ≤ j` (equivalent; no valuation number
  with the value ∞ is needed).
- **E2** (line 37): the proof of (1) is the one-error expansion of the product over the children of a tree
  (`hf_add_eq`); the three parts are exactly (R1), (R2) with `l = |t| - 1 - |t_i|`, (R3).
- **E3** (line 66): the predictor stage `U = Y(x)` has node `x` only because dense order `q ≥ 1` (one-vertex tree:
  `∑ b_i(τ) = τ`); PROOF has `q ≥ 1`.
- **E4** (line 67): the base cases `D(1) = 1`, `D(2) = 2` are asserted (`E(1) = 0`, `E(2) = -1`) but no method is
  given: Euler `Y = y₀ + τk₁`, and `c₂ = 1`, `Y = y₀ + (τ - τ²/2)k₁ + (τ²/2)k₂`.
- **E5** (line 71): "a row ρ of order e for ψ with ρ_s ≠ 0 for all s, for generic x_i" needs, besides the stated
  argument for the stages where all null rows vanish, a choice of `ρ` in the affine space `ρ₀ + (null rows)` avoiding
  finitely many affine hyperplanes (sequential choice of coefficients), and the statement "products of n linear
  factors span P_n" as a genericity argument (sequential choice of the `x_i`, Section 5.3).
- **E6** (line 71, "nondegenerate over every K"): needs a proof over `K` of characteristic 0 (Section 5.3, two routes).
- **E7** (line 80, "insert w repeatedly"): becomes one strong induction on the tree with the claim
  `C(u): b2 u w(t) = ⟨u(J,t) Z(t)⟩ for |t| + |u| ≤ p - 1`, all words `u` at once (Section 5.5). The bounds on word
  lengths in line 80 are exactly what the induction needs.
- **E8** (lines 70, 72): `X2_s ≠ 0` (second-system nodes `≠ 1`) is needed because `x_1 = 0` is a root of `π`; PROOF
  states both conditions.

An exact test of the Lean definitions of the endpoint method (Section 7) found order exactly `p` in 15 runs.

## 1. The tree calculus (`Series.lean`)

| PROOF.md | Lean (`RKGen.`) |
|---|---|
| series in `h` (minus `y₀`) | `RTree → K`; with functions of `t`: `RTree → K[X]` (variable `τ`) |
| `U = V mod h^(m+1)` / `U = O(h^v)` | `EqUpTo m U V` / `VanBelow v U` |
| `h f(y₀ + V)` | `hf V : (node ts) ↦ ∏ V(tᵢ)` |
| `h f'(Y) Z` | `hfLin Y Z : (node ts) ↦ ∑ᵢ Z(tᵢ) ∏_{k≠i} Y(tₖ)` (`linL`, Leibniz recursion) |
| `y(τ)` (exact solution) | `ysol t = τ^|t|/γ(t)`; `y' = h f(y)` is `ysol_ode` |
| `k_s`, `U_s`, `e_s`, `c = A1` | `kser a s` (= `RK.RTree.ew`), `user a s`, `serr a s`, `RK.nodes a` |
| `y₁` | `yone a b s` |
| `ν(·)` applied to a series in `τ` | `napp ν P` (or `ν (P t)` directly) |
| dense output `Y = y₀ + ∑ bᵢ(τ)kᵢ` | `Yser a s bp`; dense order `n`: `IsDense a s bp n` |
| `F = h f(Y) - Y'` | `defect Y` |

Planar trees (`RK.RTree.node : List RTree → RTree`) are used throughout; every operation is defined on planar trees
and the order condition `RK.MHasOrder` is stated on planar trees, so no symmetry factors or quotients arise.

Lemmas (signatures in the file; proved: `kser_eq_hf`, `user_eq`, `user_zero`, `serr_leaf`, `hasOrder_iff_yone`,
`mHasOrder_iff_yone`, `evalSer_hf`):
1. `ysol_ode` [CharZero]: `derivative (ysol t) = hf ysol t` — `γ(node ts) = |t| ∏γ(tᵢ)` (`RK.RTree.gammaL_eq`,
   `orderL_eq`), `derivative_X_pow`. ~30 lines.
2. `ew_congr`: elementary weights of stages `< n` depend only on rows `< n` (tree induction, `ewL_eq`). ~40.
3. `hf_add_eq`: `Z = O(h^v)` ⇒ `hf (Y+Z) t = hf Y t + hfLin Y Z t` for `|t| ≤ 2v`. Induction on the list of
   children with the invariant "product with ≥ 2 `Z`-factors vanishes", `List.prod` lemmas. ~80.
4. `hfLin_vanBelow`, `linL_eq_sum` (`∑_c Z(t_c) ∏(eraseIdx c)`; `List.eraseIdx`, `Fin` sums). ~70.
5. `IsDense.natDegree_le` (`deg Y(t) ≤ min(|t|, n)`), `IsDense.eval_zero`, `IsDense.defect_vanBelow`
   (`F = O(h^(n+1))`: children of `|t| ≤ n` have order `< n`), `IsDense.defect_natDegree` (`deg F(t) ≤ |t| - 1`;
   `natDegree_list_prod_le`, `natDegree_derivative_le`). ~120.

## 2. Step 1: rows in the nonlinear sense, statement (1) (`NonlinRows.lean`, lines 32–38)

`gN_IsRowN a r j ν` (rows `r : ℕ →₀ K`, functional `ν : Fnl K`): fields `R1`, `R2`, `R3` as in E1.
`gN_Acc a s L := VanBelow (L+1) (serr a s)` (`v_s ≥ L + 1`).

**(1) `gN_kdot`** [CharZero]: `|t| ≤ j+1 ⇒ ∑_s r_s k_s(t) = ν(y'(t))`. Proof steps:
1. `k_s = hf(user a s)` (`kser_eq_hf`), `user = evalSer c_s ysol + serr` (`user_eq`).
2. For `s ∈ supp r`: (R3) gives `VanBelow v (serr a s)` with `v = j/2 + 1`, `|t| ≤ j+1 ≤ 2v`; `hf_add_eq`.
3. Zeroth order: `hf (evalSer c ysol) t = c^(|t|-1)·|t|/γ(t) = eval c (derivative (ysol t))` (from `ysol_ode`,
   `evalSer_hf`); sum with (R1) at `d = |t| - 1 ≤ j`: `ν(derivative (ysol t))` (`derivative (ysol t)` is a monomial;
   linearity of `ν`).
4. First order: `linL_eq_sum`, swap the finite sums; each `∑_s r_s c_s^l e_s(t_c)` with `l = |t| - 1 - |t_c|`
   vanishes by (R2) (`l + |t_c| = |t| - 1 ≤ j`). Here `∏_{k≠c} (c_s^|t_k|/γ(t_k)) = c_s^l / ∏_{k≠c} γ(t_k)`.
Estimate ~150 lines. `gN_udot` (`r U = ν(y)` for `|t| ≤ j`: (R1) at `d = |t|` plus (R2) at `l = 0`) ~25.

Interface fields (`gN_nl_zero/add/smul/mono/congr_fn/delta/pair_one/congr_tab/acc_congr`): linearity of `gL_pair`,
support of a sum/multiple (`Finsupp.support_add`, `support_smul`), `δ₀`: `c₀ = 0`, `serr a 0 = 0` (`user_zero`,
`ysol` vanishes at 0 since `|t| ≥ 1`), `congr_tab` via `gN_serr_congr` (`ew_congr`) and `gL_nodes` agreement.
~180 lines. The instance `gN_nlNotion` (definition, complete) has `Fits j L := j ≤ 2L+1`.

## 3. Step 2: adding a stage, nonlinear sense (lines 40–41)

`gN_nl_add_stage_val` (core) and `gN_nl_add_stage` (the interface field). Notation: `m = gL_resolv a m' x`,
`z = gL_stepZ`, new stage `N`, `a' = gL_stepTab …`, `r = gL_stepRow … = z δ_N - m`.
1. Old stages unchanged in `a'` (`gL_stepTab_agree`, `gN_serr_congr`); `c_N = x` (bpL's `gL_nodes_stepTab`, which
   uses only `pair_one` and (R1) at `d = 1`; or reprove: `g1 + mc = ν(t) + x m1 + m'1 = xz`).
2. `r_s c_s = x r_s - m'_s` for every `s` (`m_s (c_s - x) = m'_s`: `hx` where `m'_s ≠ 0`; `gL_stepRow_apply`).
3. (R1) by induction on `d`: `r C^(d+1) 1 = x ν(t^d) + ν((t - x) t^d)` (functional of `m'` is `gL_shiftFn ν x`).
4. `z U_N - m U = ν(1)·0 + g k` (series identity, `user`, `RK.mulA`, `gL_rowA`); `g k = ν(J y')(t) = ν(y(t))` for
   `|t| ≤ j` by `gN_kdot` for `g` (order `j-1`) and `polyJ (derivative (ysol t)) = ysol t`.
5. (R2), `l = 0`: `r e(t) = r U(t) - r y(c)(t) = ν(ysol t) - ν(ysol t)` ((R1) at `d = |t|`).
6. (R2), `l ≥ 1`: `r C^l e = x r C^(l-1) e - m' C^(l-1) e` (step 2), induction on `l`, (R2) of `m'`.
7. Valuation: `z e_N = m e + r e`; for `|t| < min(j+1, v)` both vanish; `z ≠ 0`.
8. (R3): at old stages of `supp r ⊆ supp m'` from `hv`; at `N` from 7 with `v = j/2 + 1`.
9. `gN_nl_add_stage`: `hv` from `gN_Acc … L` and `j ≤ 2L+1`; `Acc` of the new stage from 7 and `L ≤ j`.
Estimate ~280 lines.

## 4. Step 4: dense order (`Dense.lean`, lines 64–67)

`HasDense K n s := ∃ a bp, IsDense a s bp n`.
- `gN_hasDense_one`, `gN_hasDense_two` (E4): direct computation on trees of order ≤ 2 (`order ≤ 2` ⇒ `t = leaf` or
  `node [leaf]`). ~80.
- `gN_predictor_stage` (`a' = gL_extend a N (gN_predRow s₀ bp x)`): `user a' N = evalSer x Y` (`ew_congr`, row sums);
  node `x` from the one-vertex tree (`q ≥ 1`); `gN_Acc a' N q` from `IsDense.order`. ~80.
- `gN_unit_row`: `δ_s` has order `q`, functional `f(c_s)` (`gL_evalFn`). ~40.
- `gN_predictor_frontA` (a): for `μ`, take `r = ∑_{s∈S'} μ(L_s) δ_s` with the Lagrange basis on `q+1` of the nodes
  (`Lagrange.basis`, `Lagrange.eq_interpolate`, `sum_basis`): `r` has functional `f ↦ μ(interpolant of f) = μ(f)` on
  `P_q`. `gN_IsRowN` closed under sums (`gL_row_sum` for `gN_nlNotion`). ~120.
- `gN_predictor_frontC` (c): the linear map `(S → K) → (Fin (q+1) → K)`, `w ↦ (∑ w_s c_s^d)_d` has a nonzero kernel
  vector (`LinearMap.ker_ne_bot_of_finrank_lt`, `Module.finrank_fin_fun`); it is a null row of order `q`. ~100.
- `gN_dense_of_rows`: `deg ≤ K'+1` (`natDegree` of `polyJ`), value 0 at 0 (`RKShort.pair_polyJ_eval_zero`), order:
  `∑_i bᵢ C(kᵢ(t)) = polyJ (∑_d X^d (B_d k)(t)) = polyJ (∑_{d ≤ K'} X^d coeff_d(y'(t))) = polyJ (y'(t)) = ysol t`
  (`gN_kdot`, `Polynomial.as_sum_range'` with `deg y'(t) = |t|-1 ≤ K'`). ~100.
- `gN_dense_step`: (1) `HasDense q s₀`; (2) choose `q+1` distinct nonzero nodes (`Infinite K` from `CharZero`;
  `Infinite.exists_notMem_finset`), add predictor stages at `s₀, …, s₀+q` (iterate `gL_extend`; agreement lemmas);
  (3) `S = {0} ∪ Ico s₀ (s₀+q+1)`: injective nodes, `Acc … q`, (a), (c); (4) `gL_pipeline_tri gN_nlNotion` with
  `L = q`, `hfit : K' ≤ 2q+1`, `Avoid = ∅`; (5) `B_d` from `FrontA … K'` with `μ = lcoeff d`; supports in
  `range (s₀+q+1+Δ+τ)`; `gN_dense_of_rows`. ~150.
- `gN_hasDense_Dcount`: strong induction; `n ≤ 2` base cases; `n ≥ 3`: `q = (n+1)/2 - 1 ≥ 1`, `K' = n-1`,
  `q < K' ≤ 2q+1` (`omega`), unfold `Dcount`. ~60.
Section total ~730 lines.

## 5. Step 5: the endpoint (`Endpoint.lean`, lines 69–81)

### 5.1 Line-by-line translation

| line | PROOF.md | tree calculus / Lean |
|---|---|---|
| 70 | second system: step 3, linear sense, `q = 0`, `S = {1}`, `K' = e`, nodes `≠ 1`, `n2 = 1 + Δ(0,e) + e` | `gN_second_system` (bpL's `gL_linear_system`, `Avoid = {1}`; `e = 0`: one stage) — no series |
| 70 | `x_1 = 0`, …, `π`, `ψ(f) = ⟨π(t) f(1-t)⟩` | `EndData.xs`, `piPoly`, `gN_psi` (polynomials only) |
| 71 | row `ρ`, `ρ_s ≠ 0`, generic `x` | `gN_exists_xs_rho`, `gN_pairing_nondeg` (polynomials and linear algebra; E5, E6) |
| 72 | `F = h f(Y) - Y'`, `M = h f'(Y)` | `Fs = defect Ys`, `hfLin Ys` |
| 72 | evaluate `f` at `Y(x_i)`; `F(x_i)` | `user_pred`: `U = Y(x_i)` exactly, so `k = hf(evalSer x Y) = evalSer x (hf Y)`; `F(x_1)` from stage 0 (`Y(0) = 0`) |
| 72 | `F_π` interpolant | `EndData.Fpi` (`Lagrange.interpolate`); `Fpi_eq`: `= F(t) %ₘ π` exactly |
| 72 | reflection `A2, X2, ρ, b2`; `Bt_d`; `y(a)` | `A2`, `X2`, `gN_act2`, `ycol` |
| 73 | (2) | `gN_refl_row` + `gN_adj_ang` (+ `gN_adjAct_natDegree`), for any polynomial `a` |
| 74–75 | `z_s`, `U_s`, `G_s`, `w`, `y₁` | `z2`, `secRow`, `Gcoef`, `Wcoef`, `weights`, `tab` (explicit: `secRow_supp`) |
| 76 | `D(n) + n + n2` stages | `EndData.stages` |
| 77 | `F, w, Z = O(h^(n+1))` | `vanBelow_FwZ` (induction on `σ` for `w`) |
| 77 | `Z' = F + MZ`, `Z(0) = 0` (mod `h^(p+1)`) | `Z_ode`: `hf_add_eq` with `v = n+1`, `p ≤ 2n+2` |
| 77 | `k_s - Y'(X2_s) = F(X2_s) + M(X2_s) w_s/z_s` | `user_sec`, `hf_add_eq`, `evalSer_hf`, `hfLin` linear in `Z` |
| 77 | `deg [h^m] F, M ≤ m-1` | `IsDense.defect_natDegree`; for `M`: `deg ∏_{k≠c} Y(t_k) ≤ |t| - 1 - |t_c|` |
| 77 | `F - F_π = πQ`, `deg Q_m ≤ m-n-2`, `Q_{n+1} = 0` | `Q_spec` (`modByMonic_add_div`, `natDegree_modByMonic_lt`, `Lagrange.nodal_monic`) |
| 78 | `G = P + Q(X2)ρ`, `w = y(JF) + A2P - ξ`, `y₁ = …` | finite-sum identities in the proof of `key` and `hasOrder` |
| 79 | last bracket 0 by (2) | (2b) with `u = C^i`, `i ≤ deg Q ≤ e` |
| 80 | insert `w` repeatedly; `b2 u y(JF_m) = ⟨u J F_m⟩`; `b2 u ξ_m = 0` | `key` (E7) |
| 81 | `y₁ = Y(1) + ⟨F + MZ⟩ = y(1)` | `hasOrder` (`ang (derivative P) = P(1) - P(0)`) |

### 5.2 Reflection and (2)
- `gN_refl_row`: `∑_{σ<n2} act2 u (r ∘ rev) σ = ν(adjAct u 1)` for `|u| ≤ e`. Proof: induction on `u` from the
  right (`List.reverseRecOn`), generalizing over `(r, ν, j)`: if `r` has order `j` (linear sense) with `ν`, then
  `r A` has order `j-1` with `ν ∘ J` and `r(I - C)` has order `j-1` with `ν((1-t)·)` (from `gL_LinRow` with the words
  `A :: w`, `C :: w`; requested from bpL or proved here with prefix `gN_`); index reversal on `range n2`
  (`Finset.sum_range_reflect`). ~150.
- `gN_adj_ang`: generalize to `ang ((adjAct u f)(1-X) · a) = ang (f(1-X) · wpoly u a)`; letter `C`: `((1-X)f)(1-X) =
  X f(1-X)`; letter `A`: `(polyJ f)(1-X) = Jstar (f(1-X))` (`RKShort.refl_Jstar_comp`) and
  `ang (Jstar P · Q) = ang (P · polyJ Q)` (`RKShort.ang_mul_polyJ`). ~80.
- (2a) `∑ act2 u (ycol a) = ang (wpoly u a)`: `ycol` linear, `gN_refl_row` for `Bt_d`, `∑_d ang((1-X)^d a) coeff_d P =
  ang (P(1-X) a)` for `deg P ≤ e`. (2b) `∑ act2 u (ρ ∘ rev) = ψ(adjAct u 1) = ang (wpoly u π)`. ~80.

### 5.3 The row `ρ` and the nodes (line 71)
- `gN_pairing_nondeg` (E6). Route A (algebraic, every `K` of characteristic 0): put `u = X·g(1-X)`; if
  `ang(X^k u) = 0` for `k ≤ e`, then `V = J^(e+1) u` has `V^(i)(1) = 0` for `i ≤ e` (`J^m u (1) = ang(Jstar^(m-1)(1)·u)`
  by `ang_mul_polyJ`, `pair_natDegree_Jstar_le`), so `X^(e+1)(X-1)^(e+1) ∣ V` (`lt_rootMultiplicity_iff_isRoot_iterate_derivative`,
  `X_pow_dvd_iff`), `V = c X^(e+1)(X-1)^(e+1)` by degree, and `u(0) = (e+1)!·coeff_(e+1) V = ±(e+1)! c = 0` forces
  `c = 0`, `u = 0`. Route B: over `ℚ` via `ℝ` (`integral_pow`, `integral_pos_iff_support_of_nonneg_ae`) and the
  rational Gram matrix `1/(k+l+2)` (det ≠ 0 over `ℚ` ⇒ over `K`). Route A is preferred (~250 lines).
- `gN_exists_xs_rho` (E5), ~350 lines:
  1. For each stage `s < n2`: either some null row of order `e` is nonzero at `s` (set `A`), or (set `B`) the entry
     `r_s` of a row depends only on its functional: `r_s = ν(g_s)` with `g_s = ∑_d β_d X^d`, `β_d` = entry `s` of a row
     for `lcoeff d` (FrontA); `g_s ≠ 0` by FrontB.
  2. Nodes `x_1, …, x_n` one at a time (E5): invariant "the functional `a ↦ ang(X·∏_{i≤m}(X-x_i)·a·g_s(1-X))` on
     `P_{n-m}` is nonzero for all `s ∈ B`"; it holds for `m = 0` by `gN_pairing_nondeg`; a step fails for at most one
     value of `x_{m+1}` per `s` (if it failed at `x ≠ x'`, the functional would vanish on
     `(X-x)P_{n-m-1} + (X-x')P_{n-m-1} = P_{n-m}`); also avoid `0`, earlier nodes, `1 - ct_s`
     (`Infinite.exists_notMem_finset`). At `m = n`: `ψ(g_s) ≠ 0`.
  3. `ρ = ρ₀ + ∑_{s∈A} θ_s ε^(s)`, `θ_s` chosen one at a time, each avoiding finitely many values (affine functions with
     nonzero value at 0 or nonzero slope); coordinates in `B` do not move.
- Second system (`gN_second_system`, ~40 lines): `gL_linear_system e he {1}` for `e ≥ 1`; `e = 0`: the tableau `0`,
  one stage, `δ₀` has order 0 with any functional scaled (`ν(1) δ₀`).

### 5.4 Stage identities (exact on all trees)
`secRow_supp`, `weights_supp` (explicitness), `user_pred`, `Fpi_eq`, `user_sec`; plus "linear combination ↦ series"
lemmas: `∑_j Ycoef τ j k_j(t) = Y(t)(τ)`, same for `Ydcoef` (`derivative`), `Fpi` (`Lagrange.interpolate` is linear;
values `F(t)(x_i)` exactly, then `eq_interpolate_of_eval_eq` for `F(t) %ₘ π`), `ycol` linear. ~350 lines.

### 5.5 The order argument (lines 77–81)
Notation: `t` with `|t| ≤ p = n+e+2`; `R_c(t) = ∏_{k≠c} Y(t_k) = ∑_l r_{c,l} X^l`, `l ≤ |t| - 1 - |t_c|`.
- `vanBelow_FwZ`, `Z_ode`, `Q_spec` (~280 lines together).
- **`key`** (E7): `∀ u t, |t| + |u| + 1 ≤ p → ∑_σ act2 u (w(t)) σ = ang (wpoly u (Z t))`. Strong induction on `|t|`
  (all `u` at once):
  1. `w(t) = ycol(J F(t)) + A2 P(t) - ξ(t)` with `P_σ(t) = hfLin (evalSer X2_σ Y) (w_σ)(t)` and
     `ξ_σ(t) = ycol(J π Q(t)) - ∑_{σ'<σ} A2 ρ_σ' Q(t)(X2_σ')` (from `user_sec`, `hf_add_eq` with `v = n+1`,
     `Fpi_eq`, `Q_spec`, `z2 σ · π(X2_σ) = ρ_σ`).
  2. `y(JF)` term: (2a) if `|u| ≤ e`; otherwise `|t| ≤ n` and `F(t) = 0`.
  3. `ξ` term is 0: if `Q(t) ≠ 0` then `|t| ≥ n+2`, so `|u| ≤ e-1` and `|u A C^i| ≤ e` for `i ≤ deg Q(t)`; (2a), (2b).
  4. `P` term: `∑_σ act2 (u ++ [A]) P(t) = ∑_c ∑_l r_{c,l} ∑_σ act2 (u ++ A :: C^l) (w(t_c))` (`linL_eq_sum`,
     `act2` of `u ++ v`), then the induction hypothesis at `t_c` (`|t_c| + |u| + l + 2 ≤ |t| + |u| + 1`), and
     `∑_c R_c Z(t_c) = hfLin Y Z t`.
  5. Sum: `ang (wpoly u (J (F + MZ)(t))) = ang (wpoly u (Z t))` by `Z_ode` (`polyJ ∘ derivative = id` on `Z(0) = 0`).
  ~400 lines (the riskiest bookkeeping of this part).
- **`hasOrder`**: `y₁(t) = Y(t)(1) + ang F(t) - ang(πQ(t)) + ∑_σ P_σ(t) + ∑_σ ρ_σ Q(t)(X2_σ)`; the `Q` terms cancel by
  (2b) with `u = C^i`; `∑_σ P_σ(t) = ang (hfLin Y Z t)` by `key` with `u = C^l` on the children; so
  `y₁(t) = Y(t)(1) + ang(Z'(t)) = Y(t)(1) + Z(t)(1) = ysol t (1) = 1/γ(t)`. ~200.

## 6. Assembly (`Endpoint.lean`)
- `gN_endpoint`: from `HasDense K n s₀`, `gN_second_system e`, `gN_exists_xs_rho`, rows `Bt_d` (FrontA with
  `lcoeff d`), `EndData.Valid`, `EndData.hasOrder`; then `M = RK.ofTab N tab`, `b = RK.ofVec N weights`,
  `RK.strictLower_ofTab`, `RK.mHasOrder_iff`, `RK.toTab_ofTab`, and a congruence lemma for `RK.HasOrder` (`ew_congr`,
  `dot` over `range N`). Stage count `s₀ + n + (1 + Δ(0,e) + e)`. ~150.
- `general_exact_field : GeneralExactFieldStatement`: `n = (p-1)/2 ≥ 1`, `e = p - n - 2 ≤ n`, `p = n + e + 2`,
  `gN_hasDense_Dcount`, `gN_endpoint`, `ga_Ngen_eq_Dcount` (for `e = 0`: `Delta 0 0 = 0`). ~60.
- `general_exact : GeneralExactStatement`: `K = ℚ` (`ratStages_eq_stages`). ~5.

## 7. Test of the definitions [X]
`lean/notes/gen/bpN_test_endpoint.py` (sympy, exact rationals; one core, under a minute) builds `EndData.tab` and
`EndData.weights` exactly as defined in `Endpoint.lean` (same indices: `xs 0 = 0` at stage 0, predictor stages
`s₀ + i - 1`, reflected second-system stages `s₀ + n + σ`, `Lagrange` interpolant, `ycol`, `Gcoef`, `Wcoef`,
`secRow`), with dense base methods `n = 1, 2` (E4), a random second system whose rows `Bt_d`, `ρ` are found by
solving the linear-sense conditions, and random valid nodes, and evaluates all rooted trees of order `≤ p + 1`.
Results: `(n,e) = (1,0), (1,1), (2,0), (2,1), (2,2)` (p = 3..6), seeds 1, 2, 3 (15 runs; also seeds 7, 11 for
`(1,1), (2,1), (2,2)`): all conditions of order `≤ p` hold and some condition of order `p + 1` fails in every run.
At `p = 3` the method has 3 stages, `N(3)`. Negative controls: dropping `A2 G` from `w` gives a
failure at order 5 (p = 6); doubling `z` at order 4; a node with `π(X2_σ) = 0` (violating `Valid.xs_ne`) fails at
order 1. Run: `python3 bpN_test_endpoint.py n e seed`.
Not tested: step 4 with the pipeline (needs bpL's pipeline implementation).

## 8. Estimates and risks [H]

| file | lines |
|---|---|
| `Series.lean` | ~350 |
| `NonlinRows.lean` | ~650 |
| `Dense.lean` | ~730 |
| `Endpoint.lean` | ~2,300 |
| **total** | **about 4,000 (range 3,500–5,500)** |

Risks: (1) `key` and the "linear combination ↦ series" lemmas (sum swaps, `eraseIdx` products, `act2` of appended
words): bookkeeping-heavy but elementary; split into the five steps of 5.5. (2) `gN_pairing_nondeg` over a general
field (Route A needs root multiplicities in characteristic 0). (3) `gN_exists_xs_rho`: three nested sequential
choices. (4) Elaboration cost of the piecewise `EndData.tab`; give each block its own `simp` lemma. (5) Dependence on
bpL's `gL_pipeline_tri` / `gL_linear_system` exactly as stated now; if their statements change, `gN_dense_step` and
`gN_second_system` change accordingly.

Requests to bpL: the two "row times letter" lemmas for `gL_LinRow` (`r A` has order `j-1` with `ν ∘ J`, `r(I - C)`
with `ν((1-t)·)`), unless bpL prefers that bpN proves them with prefix `gN_`.
