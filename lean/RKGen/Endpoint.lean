import RKGen.Dense
import RKShort.Reflect

/-!
# The endpoint (PROOF.md step 5) and the assembly (step 7); part bpN

Blueprint: `lean/notes/gen/nonlinear_blueprint.md`, Sections 5 and 6. Source:
`realization/nonlinear/PROOF.md` lines 69–81 (step 5) and 85–87 (step 7).

* Rows in the linear sense are bpL's `gL_LinRow` (rows `ℕ →₀ K`); `gN_second_system` is the second system
  (step 3, linear sense, `q = 0`, `S = {0}`, `K' = e`: bpL's `gL_linear_system` for `e ≥ 1`, one stage for
  `e = 0`) with (a), (b), nodes `≠ 1`, `1 + Δ(0, e) + e` stages.
* `gN_act2`: words in `A2 = Π Atᵀ Π`, `X2 = 1 - Π Ct Π` acting on columns of the reflected second
  system; `gN_adjAct`: the polynomial side; `refl_row` and `adj_ang`: the two halves of (2).
* `EndData`: the data of the construction (dense method, second system, rows `Bt_d`, `ρ`, nodes
  `x_i`), and the explicit method `EndData.tab`, `EndData.weights` with `s₀ + n + n₂` stages
  (PROOF lines 72–76): dense stages, then `U = Y(x_i)` (`i = 2..n+1`), then the second-system
  stages `U_s = Y(X2_s) + w_s/z_s` in reflected order.
* `EndData.hasOrder`: classical order `n + e + 2` (PROOF lines 77–81).
* `endpoint`, `general_exact_field`, `general_exact`.

Index conventions (0-based): `x_1 = 0` is `xs 0` and belongs to stage `0` (`k₁ = h f(y₀)`);
`x_i` for `i = 1..n` (PROOF's `x_2..x_{n+1}`) is the node of stage `s₀ + i - 1`; the reflected
second-system stage `σ < n₂` is the original stage `n₂ - 1 - σ` and sits at index `s₀ + n + σ`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RKGen

open RK (RTree Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-! ## The second system (PROOF line 70) -/

/-- The second system (PROOF line 70): step 3 in the linear sense with `q = 0`, `S = {stage 0}`, `K' = e`
(bpL's `gL_linear_system` for `e ≥ 1`; for `e = 0` the one-stage system). A tableau with `n₂ = 1 + Δ(0, e) + e`
stages and nodes `≠ 1` with (a) and (b) at `e` on all its stages. -/
theorem gN_second_system [CharZero K] (e : ℕ) :
    ∃ aT : Tab K, (∀ s < 1 + (Delta 0 e + e), RK.nodes aT s ≠ 1) ∧
      FrontA gL_linNotion aT (range (1 + (Delta 0 e + e))) e ∧
      FrontB gL_linNotion aT (range (1 + (Delta 0 e + e))) e := by
  sorry

/-! ## Reflection and (2) (PROOF lines 72–73) -/

/-- Words acting on columns of the reflected second system (`σ < n₂`): `A ↦ A2`,
`A2 σ σ' = At (n₂-1-σ') (n₂-1-σ)` for `σ' < σ`, and `C ↦ X2 = 1 - c(n₂-1-σ)`. -/
def gN_act2 (aT : Tab K) (n2 : ℕ) : Word → Vec K → Vec K
  | [], v => v
  | Letter.A :: w, v => fun σ =>
      ∑ σ' ∈ range σ, aT (n2 - 1 - σ') (n2 - 1 - σ) * gN_act2 aT n2 w v σ'
  | Letter.C :: w, v => fun σ => (1 - RK.nodes aT (n2 - 1 - σ)) * gN_act2 aT n2 w v σ

/-- The polynomial side of the reflection: for `u = Z₁ ⋯ Zₗ`, `gN_adjAct u f = Zₗ(⋯(Z₁ f))` with
`A ↦ J`, `C ↦ (1 - t)·` (the word read backwards, `C` replaced by `1 - C`). -/
def gN_adjAct : Word → K[X] → K[X]
  | [], f => f
  | Letter.A :: u, f => gN_adjAct u (RK.polyJ f)
  | Letter.C :: u, f => gN_adjAct u ((1 - X) * f)

/-- `f ↦ f(1 - t)` as a linear map. -/
def gN_reflPoly : K[X] →ₗ[K] K[X] := (Polynomial.aeval (1 - X : K[X])).toLinearMap

/-- `ψ(f) = ⟨π(t) f(1 - t)⟩` (PROOF line 70). -/
def gN_psi (π : K[X]) : K[X] →ₗ[K] K :=
  RKShort.ang ∘ₗ (LinearMap.mulLeft K π) ∘ₗ gN_reflPoly

/-- (2), row side: a row `r` of order `e` (linear sense), read backwards, satisfies
`b2 u(A2, X2) r = ν(u^rev(J, 1 - t) 1)` for `|u| ≤ e` (`b2 = (1, …, 1)`). -/
theorem gN_refl_row {aT : Tab K} {n2 e : ℕ} {r : ℕ →₀ K} {ν : Fnl K}
    (hr : gL_LinRow aT r e ν) (hsupp : ∀ s ∈ r.support, s < n2) (u : Word) (hu : u.length ≤ e) :
    ∑ σ ∈ range n2, gN_act2 aT n2 u (fun σ => r (n2 - 1 - σ)) σ = ν (gN_adjAct u 1) := by
  sorry

/-- (2), polynomial side: `⟨(u^rev(J, 1 - t) 1)(1 - t) · a⟩ = ⟨u(J, t) a⟩`
(`RKShort.refl_Jstar_comp`, `RKShort.ang_mul_polyJ`). -/
theorem gN_adj_ang [CharZero K] (u : Word) (a : K[X]) :
    RKShort.ang (gN_reflPoly (gN_adjAct u 1) * a) = RKShort.ang (RK.wpoly u a) := by
  sorry

/-- The adjoint polynomial has degree `≤ |u|`. -/
theorem gN_adjAct_natDegree (u : Word) : (gN_adjAct u (1 : K[X])).natDegree ≤ u.length := by
  sorry

/-! ## The row `ρ` (PROOF line 71) -/

/-- The pairing `(a, g) ↦ ⟨t a(t) g(1 - t)⟩` on `P_n × P_e` (`e ≤ n`) is nondegenerate in `g`
(over `ℚ`: `a = g(1 - t)` gives `⟨t g(1-t)²⟩ > 0`; over any `K` of characteristic 0 since the Gram
matrix is rational). -/
theorem gN_pairing_nondeg [CharZero K] {e n : ℕ} (he : e ≤ n) {g : K[X]} (hg : g.natDegree ≤ e)
    (hg0 : g ≠ 0) :
    ∃ a : K[X], a.natDegree ≤ n ∧ RKShort.ang (X * a * gN_reflPoly g) ≠ 0 := by
  sorry

/-- **PROOF line 71**: for generic nodes `x_2, …, x_{n+1}` (with `x_1 = 0`; distinct, and different
from the numbers `1 - ct_s`) there is a row `ρ` of order `e` for `ψ` with `ρ_s ≠ 0` for all `s`. -/
theorem gN_exists_xs_rho [CharZero K] {aT : Tab K} {n2 e n : ℕ} (he : e ≤ n)
    (hA : FrontA gL_linNotion aT (range n2) e) (hB : FrontB gL_linNotion aT (range n2) e)
    (hnode : ∀ s < n2, RK.nodes aT s ≠ 1) :
    ∃ xs : ℕ → K, xs 0 = 0 ∧ Set.InjOn xs ↑(range (n + 1)) ∧
      (∀ i ∈ range (n + 1), ∀ s < n2, xs i ≠ 1 - RK.nodes aT s) ∧
      ∃ ρ : ℕ →₀ K, ρ.support ⊆ range n2 ∧
        gL_LinRow aT ρ e (gN_psi (∏ i ∈ range (n + 1), (X - C (xs i)))) ∧ ∀ s < n2, ρ s ≠ 0 := by
  sorry

/-! ## The construction (PROOF lines 72–76) -/

/-- Data of the endpoint construction. -/
structure EndData (K : Type*) [Field K] where
  /-- dense order of the predictor -/
  n : ℕ
  /-- order of the second system -/
  e : ℕ
  /-- number of stages of the dense method -/
  s0 : ℕ
  /-- the dense method -/
  a0 : Tab K
  /-- its dense-output weights `bⱼ(τ)` -/
  bp : ℕ → K[X]
  /-- number of stages of the second system -/
  n2 : ℕ
  /-- the second system (`At`, with `ct = At 1`), unreflected -/
  aT : Tab K
  /-- `Bt_d`: rows of order `e` for the coefficient of `t^d` -/
  Bt : ℕ → ℕ →₀ K
  /-- the row `ρ` of order `e` for `ψ` -/
  ρ : ℕ →₀ K
  /-- the nodes `x_1 = 0, x_2, …, x_{n+1}` (`xs 0, …, xs n`) -/
  xs : ℕ → K

namespace EndData

variable (D : EndData K)

/-- `X2_σ = 1 - ct_{n₂-1-σ}`. -/
def X2 (σ : ℕ) : K := 1 - RK.nodes D.aT (D.n2 - 1 - σ)

/-- `A2 σ σ' = At_{n₂-1-σ', n₂-1-σ}` (used for `σ' < σ`). -/
def A2 (σ σ' : ℕ) : K := D.aT (D.n2 - 1 - σ') (D.n2 - 1 - σ)

/-- `π(t) = ∏ (t - x_i)`. -/
def piPoly : K[X] := ∏ i ∈ range (D.n + 1), (X - C (D.xs i))

/-- `z_σ = ρ_σ / π(X2_σ)` (reflected). -/
def z2 (σ : ℕ) : K := D.ρ (D.n2 - 1 - σ) / D.piPoly.eval (D.X2 σ)

/-- The column `y(a)_σ = ∑_{d ≤ e} ⟨(1 - t)^d a⟩ (Bt_d)_{n₂-1-σ}` (PROOF line 72). -/
def ycol (P : K[X]) (σ : ℕ) : K :=
  ∑ d ∈ range (D.e + 1), RKShort.ang ((1 - X) ^ d * P) * D.Bt d (D.n2 - 1 - σ)

/-- `Y(τ) - y₀` as a combination of the `k_j`. -/
def Ycoef (τ : K) : Vec K := fun j => if j < D.s0 then (D.bp j).eval τ else 0

/-- `Y'(τ)` as a combination of the `k_j`. -/
def Ydcoef (τ : K) : Vec K := fun j => if j < D.s0 then (derivative (D.bp j)).eval τ else 0

/-- The stage that evaluates `f` at `x_i`: stage `0` for `x_1 = 0`, stage `s₀ + i - 1` for `i ≥ 1`. -/
def xStage (i : ℕ) : ℕ := if i = 0 then 0 else D.s0 + i - 1

/-- `F(x_i) = k_{xStage i} - Y'(x_i)`. -/
def Fcoef (i : ℕ) : Vec K := fun j => (if j = D.xStage i then 1 else 0) - D.Ydcoef (D.xs i) j

/-- `F_π`, the interpolant of degree `≤ n` of the `F(x_i)`, coefficient of `k_j`. -/
def Fpi (j : ℕ) : K[X] := Lagrange.interpolate (range (D.n + 1)) D.xs (fun i => D.Fcoef i j)

/-- Index of the reflected second-system stage `σ`. -/
def sStage (σ : ℕ) : ℕ := D.s0 + D.n + σ

/-- `G_σ = z_σ (k_σ - Y'(X2_σ) - F_π(X2_σ))`. -/
def Gcoef (σ : ℕ) : Vec K := fun j =>
  D.z2 σ * ((if j = D.sStage σ then 1 else 0) - D.Ydcoef (D.X2 σ) j - (D.Fpi j).eval (D.X2 σ))

/-- `w_σ = y(J F_π)_σ + (A2 G)_σ`. -/
def Wcoef (σ : ℕ) : Vec K := fun j =>
  D.ycol (RK.polyJ (D.Fpi j)) σ + ∑ σ' ∈ range σ, D.A2 σ σ' * D.Gcoef σ' j

/-- The `A`-row of the stage `U_σ = Y(X2_σ) + w_σ / z_σ`. -/
def secRow (σ : ℕ) : Vec K := fun j => D.Ycoef (D.X2 σ) j + D.Wcoef σ j / D.z2 σ

/-- The method: dense stages, then `U = Y(x_i)`, then the second-system stages. -/
def tab : Tab K := fun i j =>
  if i < D.s0 then D.a0 i j
  else if i < D.s0 + D.n then gN_predRow D.s0 D.bp (D.xs (i - D.s0 + 1)) j
  else D.secRow (i - D.s0 - D.n) j

/-- `y₁ = Y(1) + ⟨F_π⟩ + b2 G`. -/
def weights : Vec K := fun j =>
  D.Ycoef 1 j + RKShort.ang (D.Fpi j) + ∑ σ ∈ range D.n2, D.Gcoef σ j

/-- `D(n) + n + n₂` stages. -/
def stages : ℕ := D.s0 + D.n + D.n2

/-- Hypotheses of PROOF step 5. -/
structure Valid : Prop where
  hn : 1 ≤ D.n
  he : D.e ≤ D.n
  dense : IsDense D.a0 D.s0 D.bp D.n
  n2pos : 1 ≤ D.n2
  Brow : ∀ d ≤ D.e, gL_LinRow D.aT (D.Bt d) D.e (Polynomial.lcoeff K d)
  Bsupp : ∀ d ≤ D.e, (D.Bt d).support ⊆ range D.n2
  rhoRow : gL_LinRow D.aT D.ρ D.e (gN_psi D.piPoly)
  rhosupp : D.ρ.support ⊆ range D.n2
  rho_ne : ∀ s < D.n2, D.ρ s ≠ 0
  xs0 : D.xs 0 = 0
  xs_inj : Set.InjOn D.xs ↑(range (D.n + 1))
  xs_ne : ∀ i ∈ range (D.n + 1), ∀ s < D.n2, D.xs i ≠ 1 - RK.nodes D.aT s

/-! ### Series of the construction (PROOF line 77) -/

/-- `Y`. -/
def Ys : RTree → K[X] := Yser D.a0 D.s0 D.bp

/-- `Z = y - Y`. -/
def Zs : RTree → K[X] := fun t => ysol t - D.Ys t

/-- `F = h f(Y) - Y'`. -/
def Fs : RTree → K[X] := defect D.Ys

/-- `k_j` of the method. -/
def kS (j : ℕ) : RTree → K := kser D.tab j

/-- `w_σ` as a series. -/
def wS (σ : ℕ) : RTree → K := fun t => ∑ j ∈ range D.stages, D.Wcoef σ j * D.kS j t

/-- `Q` with `F - F_π = π Q` (PROOF line 77). -/
def Qs : RTree → K[X] := fun t => D.Fs t /ₘ D.piPoly

/-! ### Explicitness and the stage values -/

/-- The method is explicit: the row of the second-system stage `σ` vanishes at `j ≥ s₀ + n + σ`
(so the stage identities below hold for `RK.RTree.ew`, which reads only `j < i`). -/
theorem secRow_supp (σ j : ℕ) (hj : D.sStage σ ≤ j) : D.secRow σ j = 0 := by
  sorry

/-- The weights vanish beyond the last stage. -/
theorem weights_supp (j : ℕ) (hj : D.stages ≤ j) : D.weights j = 0 := by
  sorry

/-- `U = Y(x_i)` exactly at the stages `s₀ + i - 1`, and these have node `x_i`. -/
theorem user_pred (hD : D.Valid) {i : ℕ} (hi1 : 1 ≤ i) (hin : i ≤ D.n) :
    user D.tab (D.xStage i) = evalSer (D.xs i) D.Ys := by
  sorry

/-- `F_π` is the interpolant of `F`, i.e. `F mod π`, exactly (on every tree). -/
theorem Fpi_eq (hD : D.Valid) (t : RTree) :
    ∑ j ∈ range D.stages, D.Fpi j * C (D.kS j t) = D.Fs t %ₘ D.piPoly := by
  sorry

/-- `U_σ = Y(X2_σ) + w_σ / z_σ` (by definition and `tab_explicit`). -/
theorem user_sec (hD : D.Valid) {σ : ℕ} (hσ : σ < D.n2) (t : RTree) :
    user D.tab (D.sStage σ) t = (D.Ys t).eval (D.X2 σ) + D.wS σ t / D.z2 σ := by
  sorry

/-! ### The order argument (PROOF lines 77–81), with `p = n + e + 2` -/

/-- `F, w, Z = O(h^(n+1))`. -/
theorem vanBelow_FwZ [CharZero K] (hD : D.Valid) :
    VanBelow (D.n + 1) D.Fs ∧ (∀ σ < D.n2, VanBelow (D.n + 1) (D.wS σ)) ∧
      VanBelow (D.n + 1) D.Zs := by
  sorry

/-- `Z' = F + M Z`, `Z(0) = 0` modulo `h^(p+1)` (`hf_add_eq` with `v = n + 1`, `p ≤ 2n + 2`). -/
theorem Z_ode [CharZero K] (hD : D.Valid) (t : RTree) (ht : t.order ≤ D.n + D.e + 2) :
    derivative (D.Zs t) = D.Fs t + hfLin D.Ys D.Zs t ∧ (D.Zs t).eval 0 = 0 := by
  sorry

/-- `F - F_π = π Q` with `deg Q_m ≤ m - n - 2` and `Q_{m} = 0` for `m ≤ n + 1`. -/
theorem Q_spec [CharZero K] (hD : D.Valid) (t : RTree) :
    D.Fs t = D.Fs t %ₘ D.piPoly + D.piPoly * D.Qs t ∧
      (D.Qs t = 0 ∨ (D.Qs t).natDegree + D.n + 2 ≤ t.order) := by
  sorry

/-- **"Insert `w` repeatedly"** (PROOF line 80), as one strong induction on the tree:
`b2 u w = ⟨u(J, t) Z⟩` on trees `t` with `|t| + |u| ≤ p - 1`. The step expands `w = y(JF) + A2 P - ξ`,
`P = M(X2) w` (`linL_eq_sum`), uses (2) for `y(JF)` and for `ξ` (`b2 u ξ = 0`), and the induction
hypothesis on the children. -/
theorem key [CharZero K] (hD : D.Valid) (u : Word) (t : RTree)
    (ht : t.order + u.length + 1 ≤ D.n + D.e + 2) :
    ∑ σ ∈ range D.n2, gN_act2 D.aT D.n2 u (fun σ => D.wS σ t) σ =
      RKShort.ang (RK.wpoly u (D.Zs t)) := by
  sorry

/-- **Step 5, order** (PROOF line 81): `y₁ = Y(1) + ⟨F + M Z⟩ = y(1) mod h^(p+1)`. -/
theorem hasOrder [CharZero K] (hD : D.Valid) :
    RK.HasOrder D.tab D.weights D.stages (D.n + D.e + 2) := by
  sorry

end EndData

/-! ## Step 5 and the assembly -/

/-- **Step 5** (PROOF line 69): `a(n + e + 2) ≤ D(n) + n + 1 + Δ(0, e) + e` for `0 ≤ e ≤ n`,
`n ≥ 1`, in the form: a dense method of order `n` with `s₀` stages gives a method of order
`n + e + 2` with `s₀ + n + (1 + Δ(0, e) + e)` stages. -/
theorem gN_endpoint [CharZero K] {n e s₀ : ℕ} (hn : 1 ≤ n) (he : e ≤ n) (hD : HasDense K n s₀) :
    s₀ + n + (1 + (Delta 0 e + e)) ∈ Stages K (n + e + 2) := by
  sorry

/-- **The construction over every field of characteristic 0** (steps 3', 4, 5, 7). -/
theorem general_exact_field : GeneralExactFieldStatement := by
  sorry

/-- **The construction** (GENERAL_PLAN.md Section 1, `general_exact`). -/
theorem general_exact : GeneralExactStatement := by
  sorry

end RKGen

end
