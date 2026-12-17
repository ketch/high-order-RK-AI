import RKGen.NonlinRows
import RKGen.Pipeline
import RKGen.Count

/-!
# Dense order (PROOF.md step 4; part bpN)

Blueprint: `lean/notes/gen/nonlinear_blueprint.md`, Section 4. Source: `realization/nonlinear/PROOF.md`
lines 64–67.

A method has dense order `n` (`IsDense`, `Series.lean`) if `Y = y₀ + ∑ bᵢ(τ) kᵢ`, `deg bᵢ ≤ n`,
`bᵢ(0) = 0`, `Y = y mod h^(n+1)`. Step 4: from dense order `q ≥ 1` with `s₀` stages to dense order
`K' + 1` (`q < K' ≤ 2q + 1`) with `s₀ + (q + 1) + Δ(q, K') + τ(q, K')` stages:
1. predictor stages `U = Y(x_s)` at `q + 1` distinct nonzero nodes (`predictor_*`);
2. `S` = these and stage 1: (a) by interpolation, (c) by the divided difference (`predictor_a`,
   `predictor_c`);
3. step 3' in the nonlinear sense: bpL's `gL_pipeline_tri` for `gN_nlNotion` with level `L = q`;
4. the new dense output `y₀ + J ∑_{d ≤ K'} t^d B_d k` (`dense_of_rows`, by (1)).
The recursion `D(n)` of step 4/7 is the arith part's `Dcount` (`RKGen/Count.lean`).
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RKGen

open RK (RTree Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-- Some method with `s` stages has dense order `n`. -/
def HasDense (K : Type*) [Field K] (n s : ℕ) : Prop :=
  ∃ (a : Tab K) (bp : ℕ → K[X]), IsDense a s bp n

/-! ## Base cases (`D(1) = 1`, `D(2) = 2`, PROOF line 67: `E(1) = 0`, `E(2) = -1`) -/

/-- Euler: `Y = y₀ + τ k₁`. -/
theorem gN_hasDense_one : HasDense K 1 1 := by
  sorry

/-- Two stages, `c₂ = 1`: `Y = y₀ + (τ - τ²/2) k₁ + (τ²/2) k₂`. -/
theorem gN_hasDense_two [CharZero K] : HasDense K 2 2 := by
  sorry

/-! ## Predictor stages (PROOF line 66) -/

/-- The `A`-row of the predictor stage `U = Y(x)`: `bⱼ(x)` on the dense stages `j < s₀`. -/
def gN_predRow (s₀ : ℕ) (bp : ℕ → K[X]) (x : K) : ℕ →₀ K :=
  ∑ j ∈ range s₀, Finsupp.single j ((bp j).eval x)

/-- A predictor stage `U = Y(x)` (added at index `N ≥ s₀`) has node `x` (this needs `q ≥ 1`: the one-vertex
tree), `U = Y(x)` exactly, and `v ≥ q + 1`. -/
theorem gN_predictor_stage {a : Tab K} {s₀ q N : ℕ} {bp : ℕ → K[X]} (hY : IsDense a s₀ bp q)
    (hq : 1 ≤ q) (hN : s₀ ≤ N) (x : K) :
    let a' := gL_extend a N (gN_predRow s₀ bp x)
    RK.nodes a' N = x ∧ user a' N = evalSer x (Yser a s₀ bp) ∧ gN_Acc a' N q := by
  sorry

/-- A stage with `v ≥ q + 1` gives the row `δ_s` of order `q` with the functional `f ↦ f(c_s)`. -/
theorem gN_unit_row {a : Tab K} {q s : ℕ} (hv : gN_Acc a s q) :
    gN_IsRowN a (Finsupp.single s 1) q (gL_evalFn (RK.nodes a s)) := by
  sorry

/-- (a) for `S` = stage 0 and `q + 1` predictor stages with distinct nodes: every functional on `P_q` is a
combination of the evaluations at `q + 1` distinct nodes (Lagrange: `Lagrange.interpolate`,
`Lagrange.eq_interpolate`). -/
theorem gN_predictor_frontA [CharZero K] {a : Tab K} {q : ℕ} (S : Finset ℕ) (hcard : q + 1 ≤ S.card)
    (hnodes : Set.InjOn (RK.nodes a) ↑S) (hv : ∀ s ∈ S, gN_Acc a s q) :
    FrontA gN_nlNotion a S q := by
  sorry

/-- (c): with `q + 2` distinct nodes the `q + 2` evaluations are dependent on `P_q`; a nonzero dependency (the
divided difference) is a null row of order `q` (`LinearMap.ker_ne_bot_of_finrank_lt` for `(S → K) → K^(q+1)`,
`s ↦ (c_s^d)_{d ≤ q}`). -/
theorem gN_predictor_frontC [CharZero K] {a : Tab K} {q : ℕ} (S : Finset ℕ) (hcard : q + 2 ≤ S.card)
    (hv : ∀ s ∈ S, gN_Acc a s q) :
    FrontC gN_nlNotion a S q := by
  sorry

/-! ## The new dense output (PROOF line 66, last sentence) -/

/-- The weights `J ∑_{d ≤ K'} t^d (B_d)ᵢ` of the new dense output. -/
def gN_denseFromRows (K' : ℕ) (B : ℕ → ℕ →₀ K) : ℕ → K[X] :=
  fun i => RK.polyJ (∑ d ∈ range (K' + 1), C (B d i) * X ^ d)

/-- If `B_d` (on the stages `< N`) is a row of order `K'` for the coefficient of `t^d` (`d ≤ K'`), then
`Y = y₀ + J ∑ t^d B_d k` has dense order `K' + 1`, by (1) (`gN_kdot`): `B_d k` is the coefficient of `t^d` in
`y'` modulo `h^(K'+2)`. -/
theorem gN_dense_of_rows [CharZero K] {a : Tab K} {N K' : ℕ} {B : ℕ → ℕ →₀ K}
    (hB : ∀ d ≤ K', gN_IsRowN a (B d) K' (Polynomial.lcoeff K d))
    (hsupp : ∀ d ≤ K', ∀ i ∈ (B d).support, i < N) :
    IsDense a N (gN_denseFromRows K' B) (K' + 1) := by
  sorry

/-! ## Step 4 and the recursion -/

/-- **Step 4** (PROOF lines 65–66): dense order `q ≥ 1` with `s₀` stages gives dense order
`K' + 1` with `s₀ + (q + 1) + Δ(q, K') + τ(q, K')` stages, for `q < K' ≤ 2q + 1`. -/
theorem gN_dense_step [CharZero K] {q K' s₀ : ℕ} (hq : 1 ≤ q) (hK : q < K') (hK2 : K' ≤ 2 * q + 1)
    (h : HasDense K q s₀) :
    HasDense K (K' + 1) (s₀ + (q + 1) + (Delta q K' + tauCnt q K')) := by
  sorry

/-- **D(n) ≤ Dcount n** (PROOF line 67 and step 7): dense order `n ≥ 1` with exactly `Dcount n`
stages, by strong induction on `n` (`K' = n - 1`, `q = ⌊(n+1)/2⌋ - 1`). -/
theorem gN_hasDense_Dcount [CharZero K] (n : ℕ) (hn : 1 ≤ n) : HasDense K n (Dcount n) := by
  sorry

end RKGen

end
