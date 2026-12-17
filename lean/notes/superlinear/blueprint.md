# Blueprint: the superlinear lower bound (FINDINGS 50) in Lean

Date: 2026-12-18. Source: `realization/superlinear/PROOF.md` (Theorem 1 with j+1 <= delta^2 + 3 delta + 1, Corollary 2),
checked in `realization/checks/superlinear/CHECK.md`. Lean folder: `lean/RKShort/Superlinear/` (library `RKShort`, helper
prefix `sl_`, public names `SL…`/`sl…` in namespace `RKShort`). Field: every field `K` of characteristic 0.

Notation (as in PROOF.md, 0-based stages in Lean): stages are `Fin n`; `M_s` (`slM n s`) is the space of columns that
vanish at the stages `< s`; for a subspace `U`, `slDim U s = dim (U ⊓ M_s)`. `E_i, F_i` are `GTab.E i, GTab.F i`; `phi` is
the column polynomial map; `J` is `RK.polyJ`; `d_k = dim F_k`. `a_i(s) = slDim E_i s - slDim F_i s` is `dim A_s(i)` of
PROOF.md (the dimension of the polynomials of degree <= i that occur after stage s).

## 0. Reformulation used in Lean (no pivot sets)

PROOF.md speaks of pivot sets; Lean uses only the dimension functions `s ↦ slDim U s`:
`|piv(U) ∩ [s, s')| = slDim U s - slDim U s'`. A stage `k` is a *new pivot of E* if
`slDim E_{j+2}` drops at `k` and `slDim E_j` does not; similarly for F. A *block* is an interval `[s, s')` such that
`slDim E_j s - slDim E_j s' = slDim E_{j+2} s - slDim E_{j+2} s'` and the same for F (no new pivots in it). The sum of
Step 6 over blocks is replaced by a downward induction on `s` with an explicit potential (Section 4); this gives
exactly the bound a + (a+1)(delta+1) of Step 6.

## 1. Abstract data (file `Data.lean`)

`SLData K n j` (structure): `A` (strictly lower, `RK.StrictLower`), `c` (C = `diagonal c`), `E F : ℕ → Submodule`,
`φ : (Fin n → K) →ₗ[K] K[X]`, and for `i ∈ {j, j+1, j+2}`:
* `E_mono`: `E i ≤ E (i+1)` (i < j+2); `F_le`: `F i ≤ E i`;
* `F_iff`: for `x ∈ E i`, `x ∈ F i ↔ φ x = 0`;
* `deg`: `x ∈ E i → (φ x).natDegree ≤ i`; `onto`: every `P` with `natDegree P ≤ i` is `φ x` for some `x ∈ E i`;
* `A_mem`, `C_mem` (i < j+2): `x ∈ E i → A x ∈ E (i+1) ∧ φ (A x) = J (φ x)`, and `C x ∈ E (i+1) ∧ φ (C x) = X * φ x`.

Derived: `F_mono`, `dim E_i = i + 1 + dim F_i` (`sl_finrank_E`), `F i ⊓ M_s` is the kernel of `φ` on `E i ⊓ M_s`,
`a_i(s) = dim φ(E_i ⊓ M_s)` (`sl_a_eq_finrank_map`).

Column instance (`Instances.lean`, `sl_colData`): from `GTab.HasOrder.exists_polyE` at level `j+2` (RKShort, `Sep.lean`),
extended to all columns by `LinearMap.exists_extend`; `A_mem`, `C_mem` from `colPoly` of the expression with `A` or `C`
prepended (`Finsupp.lmapDomain (List.cons Z)`, `RK.wpoly` equations), `F_iff`, `onto` from `exists_polyE` at levels j, j+1,
j+2 (agreement on `exprLE` by `colPoly`). Needs `2(j+2) <= p`, `0 < n`, `η₀ ≠ 0`.
Row instance (`sl_rowData`): stages reversed by `reflVec` (RKShort `Reflect.lean`), `A' = refl_tr A` (strictly lower),
`c' = 1 - c ∘ rev`, `E' i = (Ehat i).map reflVec`, `F' i = (Fhat i).map reflVec`, `φ' = (·.comp (1 - X)) ∘ φ̂ ∘ reflVec`,
with `φ̂` from `HasOrder.exists_polyEhat`; uses `refl_tr_mulVec`, `refl_Jstar_comp`. Needs `2(j+2) + 1 <= p`, no `h = 0`
and no minimality (as in PROOF.md, Setting).

## 2. Pivot facts (file `Pivot.lean`)

| Lean | content | source |
|---|---|---|
| `slM n s`, `slDim U s` | `M_s`, `dim (U ⊓ M_s)` | Setting, "Pivots" |
| `sl_dim_zero`, `sl_dim_n` | `slDim U 0 = dim U`, `slDim U n = 0` | |
| `sl_dim_succ_le` | `slDim U s <= slDim U (s+1) + 1` (kernel of `x ↦ x_s` on `U ⊓ M_s`) | |
| `sl_dim_antitone` | `slDim U (s+1) <= slDim U s` | |
| `sl_dim_step_mono` | `U ≤ W → slDim U s - slDim U (s+1) <= slDim W s - slDim W (s+1)` (piv U ⊆ piv W) | |
| `slRestr s s'` | `ρ`: keep the coordinates in `[s, s')`, zero elsewhere | Step 2 |
| `sl_finrank_restr` | `dim ρ(U ⊓ M_s) = slDim U s - slDim U s'` (kernel `U ⊓ M_s'`) | Setting, last sentence of "Pivots" |

## 3. The block lemma (Steps 2–5; files `Nilp.lean`, `Block.lean`)

* `sl_eigen_decomp` (Nilp): `T` a vector space, `S : Finset K`, `∏_{μ∈S} (C - μ) = 0`; then every `t` is `∑_{μ∈S} t_μ` with
  `C t_μ = μ t_μ` (Lagrange basis, `Lagrange.sum_basis`). This is the form of "C is diagonalizable on T" used below.
* `sl_sq_eq_zero` (Nilp) = **Lemma** of PROOF.md: `T` finite-dimensional over char 0, `∏_{μ∈S}(C - μ) = 0`,
  `A` nilpotent, `C A - A C = A^2`; then `A^2 = 0`. Proof used (equivalent to the ad argument, without `ad`): with
  `C A^m - A^m C = m A^(m+1)` and `N >= 2` maximal with `A^N ≠ 0`, take an eigenvector `x` (from `sl_eigen_decomp`) with
  `A^N x ≠ 0`; `y = A^(N-1) x` has `(C - λ) y = (N-1) A^N x ≠ 0` and `(C - λ)^2 y = 0`, impossible since
  `q(C) w = q(λ) w` for `q = ∏_{μ∈S, μ≠λ}(X - μ)` and `w = (C - λ) y` gives `w = 0`.
* `SLData.R_eq` (Step 2, first paragraph): on a block `[s, s')`, `ρ(E_i ⊓ M_s)` is the same for `i = j, j+1, j+2`, and
  `ρ(F_i ⊓ M_s)` too (nested, equal dimensions by `sl_finrank_restr`).
* `sl_restr_A`, `sl_restr_C`: for `x ∈ M_s`, `ρ(A x) = ρ A ρ x` and `ρ(C x) = C ρ x`; `A x ∈ M_s`.
* `SLData.A2_in_G` (Step 2, end): for `x ∈ E_j ⊓ M_s`, `ρ(A^2 x) ∈ ρ(F_j ⊓ M_s)`. As implemented, the quotient
  `T = R/G` is not formed: the Lemma is proved in a relative form, `sl_sq_rel` (Nilp.lean): for `G ≤ W` invariant under
  `C` and `A`, `p(C) = 0`, `A` nilpotent and `C A - A C - A^2` mapping `W` into `G`, `A^2` maps `W` into `G`. It is
  applied with `W = R`, `C = diag(c)` (`slDiag`, `p = ∏_{μ ∈ c(stages)} (X - μ)`, `sl_aeval_diag_prod`) and the block
  operator `ρ A` (`slBlockA`, nilpotent by `sl_blockA_nilpotent`). The relation comes from `tJ - Jt = J^2`
  (`SLData.sl_X_polyJ`, from `RK.polyJ_X_mul`). `sl_sq_eq_zero` (the Lemma on a whole space) is proved too but not used.
* `SLData.J2_incl` (Step 3, (2)): `x ∈ E_j ⊓ M_s → ∃ z ∈ E_{j+2} ⊓ M_s', φ z = J (J (φ x))`.
* `SLData.decomp` (Step 4, decomposition; since `R` itself is `C`-invariant, the eigenvector decomposition
  `sl_eigen_decomp_mem` is taken in `R`, not in `T`, which gives the statement with exact eigenvectors): for `x ∈ E_j ⊓ M_s`, `φ x = v + ∑_{λ∈S} u_λ` with `v ∈ φ(E_j ⊓ M_s')`,
  `u_λ ∈ φ(E_j ⊓ M_s)`, `(X - λ) u_λ ∈ φ(E_{j+1} ⊓ M_s')`.
* `SLData.strict` (Step 4): if `a_j(s) > 0`, then `a_j(s) + 1 <= a_{j+2}(s')`. Vanishing order at 0 is expressed by divisibility:
  `X^m ∣ u` for all `u ∈ U_j`, `X^(m+1) ∤ u₀`; `X^k ∣ P → X^(k+1) ∣ J P` (`sl_X_pow_dvd_J`).
* **`SLData.block`** (Step 5): on a block with `a_j(s) > 0`, `a_j(s) - a_j(s') + 1 <= a_{j+2}(s) - a_j(s)` (in ℤ).

## 4. Counting (Step 6; file `Combin.lean`, pure arithmetic)

Potential (ℕ, truncated subtraction), stored doubled to avoid division: `slPsi2 u d z = 2Ψ(u,d,z) =
2u + 2u(d-u) + u(u-1) + 2z(d-1) + (d-1)(d-2)`, where after stage `s` `u` = new pivots of F only, `d` = of E only,
`z` = of both, so that `f(s) = a_{j+2}(s) - a_j(s) = d - u`. Step inequalities (checked numerically for all
u <= d < 20, z < 10 before proving; all proved in Lean, all doubled):
up `2(1 + (d-u)) + Ψ₂(u-1,d,z) <= Ψ₂(u,d,z)` (`sl_psi_up`); down `2(d-u-2) + Ψ₂(u,d-1,z) <= Ψ₂(u,d,z)` for d-1 >= u
(`sl_psi_down`); both `2(d-u-1) + Ψ₂(u,d,z-1) <= Ψ₂(u,d,z)` (`sl_psi_both`); final
`2 + Ψ₂(a, a+2, c) <= 2(δ² + 3δ + 1)`, δ = a + c (`sl_psi_final`; in fact `1 + Ψ(a,a+2,c) = a + (a+1)(a+c+1)`).
Counting helpers: `slCnt n P s` (number of `k ∈ [s, n)` with `P k`), `slNew X Y k` (stage `k` is a drop of `Y`
but not of `X`).
* **`sl_count`**: for antitone `eJ eJ2 fJ fJ2 : ℕ → ℕ` vanishing at `n`, with per-stage drops `<= 1`, `ΔeJ <= ΔeJ2`,
  `ΔfJ <= ΔfJ2`, `fJ <= eJ`, `aJ <= aJ2` and the block bound as hypothesis, and with
  `eJ2 0 - eJ 0 = δ + 2`, `fJ2 0 - fJ 0 = δ`: `eJ 0 - fJ 0 <= δ^2 + 3δ + 1`. Proof: downward induction
  `2 aJ s <= 2 (f(s) - 1)⁺ + Ψ₂(u s, d s, z s)`, using the block bound from `s` to the next new pivot, and `ΔaJ(k) <= 1`,
  `= 0` at a new pivot of E (D_j contains no stage of N_E, Step 6).

## 5. Theorem 1 and Corollary 2 (files `Thm1.lean`, `Instances.lean`, `Cor.lean`)

* `SLData.thm1`: `dim F_{j+2} = dim F_j + δ → j + 1 <= δ^2 + 3δ + 1` (from `SLData.block`, `sl_count`, `sl_finrank_E`).
* `GTab.HasOrder.sl_thm1_cols` (`2(j+2) <= p`, `0 < n`, `η₀ ≠ 0`), `GTab.HasOrder.sl_thm1_rows` (`2(j+2)+1 <= p`, Fhat).
* `sl_cor_real` (Corollary 2, first part, real form, `x^(3/2) = x * sqrt x`): if `d : ℕ → ℕ` satisfies
  `k+1 <= δ^2+3δ+1` whenever `d (k+2) = d k + δ`, for `k + 2 <= K0`, then `(k-2)√(k-2)/3 - 3k/4 <= d k` for `2 <= k <= K0`.
  Proof by two-step induction: `(x√x - (x-2)√(x-2))/3 <= √x` (with `a = √x, b = √(x-2)`: `2b² <= a² + ab`) and
  `δ >= (√(4j+9) - 3)/2 >= √(j+2) - 3/2`.
* `GTab.HasOrder.sl_stages` (Corollary 2, second part): every generalized tableau of order `p`, `q = p/2 >= 3`, has
  `s >= (2/3)(q-3)√(q-3) - q/2`; from a minimal one (`exists_isMinimal`, `IsMinimal.pos`, `IsMinimal.eta_first_ne`),
  `HasOrder.cut_E` (`n >= dim E_q + dim F̂_{q-1}` for even p, `dim E_q + dim F̂_q` for odd p), `HasOrder.finrank_E`,
  `HasOrder.finrank_Ehat`.
* `sl_classical_stages`: the same for `RK.MHasOrder M b p` (via `RK.MHasOrder.mCaterpillarOrder`,
  `hasOrder_classicalTab_iff`).
* `sl_classical_superlinear`: `∀ C : ℝ, ∃ p0, ∀ p >= p0, ∀ s M b, StrictLower M → MHasOrder M b p → C * p < s`.

## Gaps in the source

None found so far. PROOF.md's sum over blocks (Step 6) is replaced by the potential of Section 4, which gives the same
bound; empty blocks and the first/last block need no special treatment there. PROOF.md's `|N_E| = δ + 2` uses
`dim E_i = i + 1 + d_i` for `i = j, j+2`, i.e. surjectivity of `φ` onto `P_i` (CHECK.md, "phi and (1)").

## Size estimate

Combin ~200 lines, Pivot ~200, Nilp ~200, Data ~100, Block ~500, Thm1 ~100, Instances ~300, Cor ~250: about 1800 lines.

## Statement changes after the skeleton

* `slPsi` (potential) replaced by `slPsi2 = 2 slPsi`, with the four step inequalities doubled (before the check;
  internal helper statements only). No public statement changed.

## Status

**2026-12-18, 01:10 (+03): complete.** All 8 files compile (`lake build RKShort.Superlinear.Cor` in the workstation copy);
`grep sorry` finds nothing; no `axiom`, `native_decide`, `implemented_by`, `ofReduceBool`, `unsafe`. `#print axioms` of
every public theorem: `[propext, Classical.choice, Quot.sound]`. Over every field of characteristic 0.

Public theorems (frozen after the blueprint check; the last two were added afterwards, at the checker's suggestion):

| Lean | content |
|---|---|
| `GTab.HasOrder.sl_thm1_cols` | Theorem 1, columns: `2(j+2) <= p`, `η₁ ≠ 0`, `d_{j+2} = d_j + δ` ⇒ `j+1 <= δ²+3δ+1` |
| `GTab.HasOrder.sl_thm1_rows` | Theorem 1, rows (`F̂`): `2(j+2)+1 <= p` |
| `sl_cor_real` | the recursion gives `(k-2)√(k-2)/3 - 3k/4 <= d_k` |
| `GTab.HasOrder.sl_stages` | Corollary 2: `s >= (2/3)(q-3)√(q-3) - q/2`, `q = ⌊p/2⌋ >= 3`, any generalized tableau |
| `sl_classical_stages_cat`, `sl_classical_stages` | the same for `RK.MCaterpillarOrder` and `RK.MHasOrder` |
| `sl_classical_superlinear` | `∀ C, ∃ p0, ∀ p >= p0`, every explicit method of order `p` has more than `C p` stages |
| `GTab.HasOrder.sl_dF_bound`, `sl_dFhat_bound` | Corollary 2, first part, for `F_k` (with `η₁ ≠ 0`) and `F̂_k` |

Internal statement changes after the skeleton (no public statement changed): `slPsi` → `slPsi2` (doubled);
`sl_eigen_decomp` returns also `t μ = q(C) v`; new helpers `sl_aeval_mem`, `sl_eigen_decomp_mem`, `sl_aeval_mod`,
`sl_ker_sq_rel`, `sl_sq_rel` (Nilp), `sl_A_mem_M_succ`, `sl_restr_mem_M`, `sl_derivative_polyJ`, `sl_polyJ_injective`,
`slDiag`, `sl_aeval_diag(_prod)`, `slBlockA`, `sl_blockA_nilpotent`, `SLData.E_le'`, `F_le'`, `A_mem_F`, `C_mem_F`, `R_C`
(Block), `SLData.inf_ker`, `map_E` (Data), `sl_M_zero`, `sl_M_ge`, `sl_finrank_map_add` (Pivot), `slCnt`, `slNew` (Combin),
`slPre`, `slComp`, `sl_col_pre`, `sl_row_reflAppend`, `sl_E_mono`, `sl_Ehat_mono` (Instances).

Gaps in the source: none. Size: 1829 lines. Remaining warnings are linter and deprecation warnings only.
The library root `RKShort.lean` imports `RKShort.Superlinear.Cor` (added by the supervisor). Final check:
`CHECK-final.md`.
