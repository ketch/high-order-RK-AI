import RKShort.Dirk.Alg

/-!
# `lem:step` for `M = 1` with zeros (TeX 361–370, 382)

Blueprint: `lean/notes/dirk/blueprint.md`. Helper prefix `dk_`.

* `dk_step1_core`: the conclusions of `lem:step` (`M = 1`) from eq. `eq:N` at four consecutive values
  `T₀ + i` and, if `κ' = 0`, the Step-3 equation at three consecutive values `T₁ + i`.
* `dk_E1_nonzero`, `dk_E1_zero0`, `dk_E1_zero1`: eq. `eq:N` at an index `j` with `X_j ≠ 0`, at `j = σ`
  (`X_σ = 0`, TeX 369) and at `j = σ - 1` (`X_{σ-1} = X_σ = 0`, TeX 368).
* `dk_F1_nonzero`, `dk_F1_zero`: the Step-3 equation (TeX 381–382) at `X_j ≠ 0` and at `j = σ`.
-/

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-- The Step-3 polynomial of `lem:step` for `M = 1` (TeX 381, `κ' = 0`, `e = -λ'`). -/
def dkF1 (lam' μ β0 β1 ξ σ T : K) : K := ξ * T * (β0 - (σ + 1) * μ - μ * T) + ξ ^ 2 * β1 + lam' * μ * T * (T - 1)

/-- **`lem:step` (`M = 1`) from the polynomial identities** (TeX 371–384). -/
theorem dk_step1_core [CharZero K] {T0 T1 κ' lam' μ β0 β1 ξ σ : K}
    (hξ : ξ ≠ 0) (heig : ¬ (μ = 0 ∧ β0 = 0 ∧ β1 = 0))
    (hE : ∀ i : ℕ, i ≤ 3 → dkE κ' lam' μ β0 β1 ξ σ (T0 + i) = 0)
    (hF : κ' = 0 → ∀ i : ℕ, i ≤ 2 → dkF1 lam' μ β0 β1 ξ σ (T1 + i) = 0) :
    κ' = 0 ∧ μ ≠ 0 ∧ lam' = ξ ∧ β1 = 0 ∧ β0 = (σ + 2) * μ := by
  have E0 := hE 0 (by norm_num)
  have E1 := hE 1 (by norm_num)
  have E2 := hE 2 (by norm_num)
  have E3 := hE 3 le_rfl
  push_cast at E0 E1 E2 E3
  simp only [dkE, dkN] at E0 E1 E2 E3
  by_cases hκ' : κ' = 0
  · have F0 := hF hκ' 0 (by norm_num)
    have F1 := hF hκ' 1 (by norm_num)
    have F2 := hF hκ' 2 le_rfl
    push_cast at F0 F1 F2
    simp only [dkF1] at F0 F1 F2
    have hc0 : ξ ^ 2 * β1 = 0 := by linear_combination (T1^2/2 + 3*T1/2 + 1) * F0 + (T1*(-T1 - 2)) * F1 + (T1*(T1 + 1)/2) * F2
    have hc1 : ξ * (β0 - (σ + 1) * μ) - lam' * μ = 0 := by linear_combination (-T1 - 3/2) * F0 + (2*T1 + 2) * F1 + (-T1 - 1/2) * F2
    have hc2 : μ * (lam' - ξ) = 0 := by linear_combination (1/2) * F0 + (-1) * F1 + (1/2) * F2
    have hβ1 : β1 = 0 := (mul_eq_zero.mp hc0).resolve_left (pow_ne_zero 2 hξ)
    have hμ : μ ≠ 0 := by
      intro h0
      apply heig
      refine ⟨h0, ?_, hβ1⟩
      rw [h0] at hc1
      have : ξ * β0 = 0 := by linear_combination hc1
      exact (mul_eq_zero.mp this).resolve_left hξ
    have hl : lam' = ξ := sub_eq_zero.mp ((mul_eq_zero.mp hc2).resolve_left hμ)
    refine ⟨hκ', hμ, hl, hβ1, ?_⟩
    rw [hl] at hc1
    have : ξ * (β0 - (σ + 2) * μ) = 0 := by linear_combination hc1
    exact sub_eq_zero.mp ((mul_eq_zero.mp this).resolve_left hξ)
  · exfalso
    have hm : κ' ^ 2 * μ * ξ ^ 3 = 0 := by linear_combination (T0^3*κ'^3/6 + T0^2*κ'^3*σ/2 + 2*T0^2*κ'^3 - T0^2*κ'^2*lam'/2 + T0*κ'^3*σ^2/2 + 4*T0*κ'^3*σ + 47*T0*κ'^3/6 - T0*κ'^2*lam'*σ - 4*T0*κ'^2*lam' - T0*κ'^2*ξ/2 + T0*κ'*lam'^2/2 + κ'^3*σ^3/6 + 2*κ'^3*σ^2 + 47*κ'^3*σ/6 + 10*κ'^3 - κ'^2*lam'*σ^2/2 - 4*κ'^2*lam'*σ - 47*κ'^2*lam'/6 - κ'^2*σ*ξ/3 - 5*κ'^2*ξ/3 + κ'*lam'^2*σ/2 + 2*κ'*lam'^2 + κ'*lam'*ξ/3 + κ'*ξ^2/6 - lam'^3/6) * E0 + (-T0^3*κ'^3/2 - 3*T0^2*κ'^3*σ/2 - 11*T0^2*κ'^3/2 + 3*T0^2*κ'^2*lam'/2 - 3*T0*κ'^3*σ^2/2 - 11*T0*κ'^3*σ - 19*T0*κ'^3 + 3*T0*κ'^2*lam'*σ + 11*T0*κ'^2*lam' + 3*T0*κ'^2*ξ/2 - 3*T0*κ'*lam'^2/2 - κ'^3*σ^3/2 - 11*κ'^3*σ^2/2 - 19*κ'^3*σ - 20*κ'^3 + 3*κ'^2*lam'*σ^2/2 + 11*κ'^2*lam'*σ + 19*κ'^2*lam' + κ'^2*σ*ξ + 9*κ'^2*ξ/2 - 3*κ'*lam'^2*σ/2 - 11*κ'*lam'^2/2 - κ'*lam'*ξ - κ'*ξ^2/2 + lam'^3/2) * E1 + (T0^3*κ'^3/2 + 3*T0^2*κ'^3*σ/2 + 5*T0^2*κ'^3 - 3*T0^2*κ'^2*lam'/2 + 3*T0*κ'^3*σ^2/2 + 10*T0*κ'^3*σ + 31*T0*κ'^3/2 - 3*T0*κ'^2*lam'*σ - 10*T0*κ'^2*lam' - 3*T0*κ'^2*ξ/2 + 3*T0*κ'*lam'^2/2 + κ'^3*σ^3/2 + 5*κ'^3*σ^2 + 31*κ'^3*σ/2 + 15*κ'^3 - 3*κ'^2*lam'*σ^2/2 - 10*κ'^2*lam'*σ - 31*κ'^2*lam'/2 - κ'^2*σ*ξ - 4*κ'^2*ξ + 3*κ'*lam'^2*σ/2 + 5*κ'*lam'^2 + κ'*lam'*ξ + κ'*ξ^2/2 - lam'^3/2) * E2 + (-T0^3*κ'^3/6 - T0^2*κ'^3*σ/2 - 3*T0^2*κ'^3/2 + T0^2*κ'^2*lam'/2 - T0*κ'^3*σ^2/2 - 3*T0*κ'^3*σ - 13*T0*κ'^3/3 + T0*κ'^2*lam'*σ + 3*T0*κ'^2*lam' + T0*κ'^2*ξ/2 - T0*κ'*lam'^2/2 - κ'^3*σ^3/6 - 3*κ'^3*σ^2/2 - 13*κ'^3*σ/3 - 4*κ'^3 + κ'^2*lam'*σ^2/2 + 3*κ'^2*lam'*σ + 13*κ'^2*lam'/3 + κ'^2*σ*ξ/3 + 7*κ'^2*ξ/6 - κ'*lam'^2*σ/2 - 3*κ'*lam'^2/2 - κ'*lam'*ξ/3 - κ'*ξ^2/6 + lam'^3/6) * E3
    have hμ : μ = 0 := by
      rcases mul_eq_zero.mp hm with h | h
      · exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 2 hκ')
      · exact absurd (pow_eq_zero_iff (n := 3) (by norm_num) |>.mp h) hξ
    have hb0 : κ' ^ 2 * β0 * ξ ^ 3 = 0 := by linear_combination (T0^3*κ'^3*σ/6 + T0^2*κ'^3*σ^2/2 + 2*T0^2*κ'^3*σ - T0^2*κ'^2*lam'*σ/2 - T0^2*κ'^2*ξ/2 + T0*κ'^3*σ^3/2 + 4*T0*κ'^3*σ^2 + 47*T0*κ'^3*σ/6 - T0*κ'^2*lam'*σ^2 - 4*T0*κ'^2*lam'*σ - T0*κ'^2*σ*ξ - 7*T0*κ'^2*ξ/2 + T0*κ'*lam'^2*σ/2 + T0*κ'*lam'*ξ/2 + T0*κ'*ξ^2/2 + κ'^3*σ^4/6 + 2*κ'^3*σ^3 + 47*κ'^3*σ^2/6 + 10*κ'^3*σ - κ'^2*lam'*σ^3/2 - 4*κ'^2*lam'*σ^2 - 47*κ'^2*lam'*σ/6 - κ'^2*σ^2*ξ/2 - 7*κ'^2*σ*ξ/2 - 6*κ'^2*ξ + κ'*lam'^2*σ^2/2 + 2*κ'*lam'^2*σ + 2*κ'*lam'*σ*ξ/3 + 11*κ'*lam'*ξ/6 + κ'*σ*ξ^2/3 + 5*κ'*ξ^2/3 - lam'^3*σ/6 - lam'^2*ξ/6 - lam'*ξ^2/6) * E0 + (-T0^3*κ'^3*σ/2 - 3*T0^2*κ'^3*σ^2/2 - 11*T0^2*κ'^3*σ/2 + 3*T0^2*κ'^2*lam'*σ/2 + 3*T0^2*κ'^2*ξ/2 - 3*T0*κ'^3*σ^3/2 - 11*T0*κ'^3*σ^2 - 19*T0*κ'^3*σ + 3*T0*κ'^2*lam'*σ^2 + 11*T0*κ'^2*lam'*σ + 3*T0*κ'^2*σ*ξ + 19*T0*κ'^2*ξ/2 - 3*T0*κ'*lam'^2*σ/2 - 3*T0*κ'*lam'*ξ/2 - 3*T0*κ'*ξ^2/2 - κ'^3*σ^4/2 - 11*κ'^3*σ^3/2 - 19*κ'^3*σ^2 - 20*κ'^3*σ + 3*κ'^2*lam'*σ^3/2 + 11*κ'^2*lam'*σ^2 + 19*κ'^2*lam'*σ + 3*κ'^2*σ^2*ξ/2 + 19*κ'^2*σ*ξ/2 + 14*κ'^2*ξ - 3*κ'*lam'^2*σ^2/2 - 11*κ'*lam'^2*σ/2 - 2*κ'*lam'*σ*ξ - 5*κ'*lam'*ξ - κ'*σ*ξ^2 - 9*κ'*ξ^2/2 + lam'^3*σ/2 + lam'^2*ξ/2 + lam'*ξ^2/2) * E1 + (T0^3*κ'^3*σ/2 + 3*T0^2*κ'^3*σ^2/2 + 5*T0^2*κ'^3*σ - 3*T0^2*κ'^2*lam'*σ/2 - 3*T0^2*κ'^2*ξ/2 + 3*T0*κ'^3*σ^3/2 + 10*T0*κ'^3*σ^2 + 31*T0*κ'^3*σ/2 - 3*T0*κ'^2*lam'*σ^2 - 10*T0*κ'^2*lam'*σ - 3*T0*κ'^2*σ*ξ - 17*T0*κ'^2*ξ/2 + 3*T0*κ'*lam'^2*σ/2 + 3*T0*κ'*lam'*ξ/2 + 3*T0*κ'*ξ^2/2 + κ'^3*σ^4/2 + 5*κ'^3*σ^3 + 31*κ'^3*σ^2/2 + 15*κ'^3*σ - 3*κ'^2*lam'*σ^3/2 - 10*κ'^2*lam'*σ^2 - 31*κ'^2*lam'*σ/2 - 3*κ'^2*σ^2*ξ/2 - 17*κ'^2*σ*ξ/2 - 11*κ'^2*ξ + 3*κ'*lam'^2*σ^2/2 + 5*κ'*lam'^2*σ + 2*κ'*lam'*σ*ξ + 9*κ'*lam'*ξ/2 + κ'*σ*ξ^2 + 4*κ'*ξ^2 - lam'^3*σ/2 - lam'^2*ξ/2 - lam'*ξ^2/2) * E2 + (-T0^3*κ'^3*σ/6 - T0^2*κ'^3*σ^2/2 - 3*T0^2*κ'^3*σ/2 + T0^2*κ'^2*lam'*σ/2 + T0^2*κ'^2*ξ/2 - T0*κ'^3*σ^3/2 - 3*T0*κ'^3*σ^2 - 13*T0*κ'^3*σ/3 + T0*κ'^2*lam'*σ^2 + 3*T0*κ'^2*lam'*σ + T0*κ'^2*σ*ξ + 5*T0*κ'^2*ξ/2 - T0*κ'*lam'^2*σ/2 - T0*κ'*lam'*ξ/2 - T0*κ'*ξ^2/2 - κ'^3*σ^4/6 - 3*κ'^3*σ^3/2 - 13*κ'^3*σ^2/3 - 4*κ'^3*σ + κ'^2*lam'*σ^3/2 + 3*κ'^2*lam'*σ^2 + 13*κ'^2*lam'*σ/3 + κ'^2*σ^2*ξ/2 + 5*κ'^2*σ*ξ/2 + 3*κ'^2*ξ - κ'*lam'^2*σ^2/2 - 3*κ'*lam'^2*σ/2 - 2*κ'*lam'*σ*ξ/3 - 4*κ'*lam'*ξ/3 - κ'*σ*ξ^2/3 - 7*κ'*ξ^2/6 + lam'^3*σ/6 + lam'^2*ξ/6 + lam'*ξ^2/6) * E3
    have hβ0 : β0 = 0 := by
      rcases mul_eq_zero.mp hb0 with h | h
      · exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 2 hκ')
      · exact absurd (pow_eq_zero_iff (n := 3) (by norm_num) |>.mp h) hξ
    subst hμ hβ0
    have hb1 : κ' ^ 2 * ξ * β1 = 0 := by linear_combination (-T0/2 - 1) * E0 + (3*T0/2 + 5/2) * E1 + (-3*T0/2 - 2) * E2 + (T0/2 + 1/2) * E3
    have hβ1 : β1 = 0 := (mul_eq_zero.mp hb1).resolve_left (mul_ne_zero (pow_ne_zero 2 hκ') hξ)
    exact heig ⟨rfl, rfl, hβ1⟩

variable {X v : ℕ → K} {κ' lam' μ β0 β1 ξ σ : K}

/-- eq. `eq:N` (`M = 1`) at an index with `X_j ≠ 0` (TeX 355–359). -/
theorem dk_E1_nonzero {j : ℕ} (hXj : X j ≠ 0)
    (hcj : ((j : K) - σ) * X (j + 1) = ξ * X j)
    (hcj1 : ((j : K) + 1 - σ) * X (j + 2) = ξ * X (j + 1))
    (haj : v (j + 1) = κ' * v j + μ * X j)
    (hbj : (((j : K) + 1) * κ' - lam') * v j = β0 * X j + β1 * X (j + 1) - ((j : K) + 1) * μ * X j)
    (hbj1 : (((j : K) + 2) * κ' - lam') * v (j + 1) =
      β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 2) * μ * X (j + 1)) :
    dkE κ' lam' μ β0 β1 ξ σ ((j : K) - σ) = 0 := by
  have B0 : ((j : K) - σ) * (κ' * ((j : K) - σ) + ((σ + 1) * κ' - lam')) * v j = dkN μ β0 β1 ξ σ ((j : K) - σ) * X j := by
    simp only [dkN]; linear_combination ((j : K) - σ) * hbj + β1 * hcj
  have B1 : (((j : K) - σ) + 1) * (κ' * ((j : K) - σ) + κ' + ((σ + 1) * κ' - lam')) * v (j + 1) =
      dkN μ β0 β1 ξ σ (((j : K) - σ) + 1) * X (j + 1) := by
    simp only [dkN]; linear_combination (((j : K) - σ) + 1) * hbj1 + β1 * hcj1
  have : dkE κ' lam' μ β0 β1 ξ σ ((j : K) - σ) * X j = 0 := by
    simp only [dkE]
    linear_combination (-(κ' * ((j : K) - σ) + ((σ + 1) * κ' - lam')) * dkN μ β0 β1 ξ σ (((j : K) - σ) + 1)) * hcj -
      ((κ' * ((j : K) - σ) + ((σ + 1) * κ' - lam')) * ((j : K) - σ)) * B1 +
      ((κ' * ((j : K) - σ) + ((σ + 1) * κ' - lam')) * ((j : K) - σ) * (((j : K) - σ) + 1) * (κ' * ((j : K) - σ) + κ' + ((σ + 1) * κ' - lam'))) * haj +
      ((((j : K) - σ) + 1) * (κ' * ((j : K) - σ) + κ' + ((σ + 1) * κ' - lam')) * κ') * B0
  exact (mul_eq_zero.mp this).resolve_right hXj

/-- eq. `eq:N` (`M = 1`) at `j = σ` with `X_σ = 0` (TeX 369). -/
theorem dk_E1_zero0 {j : ℕ} (hσ : σ = (j : K)) (hXj : X j = 0) (hX1 : X (j + 1) ≠ 0)
    (hcj1 : ((j : K) + 1 - σ) * X (j + 2) = ξ * X (j + 1))
    (haj : v (j + 1) = κ' * v j + μ * X j)
    (hbj : (((j : K) + 1) * κ' - lam') * v j = β0 * X j + β1 * X (j + 1) - ((j : K) + 1) * μ * X j)
    (hbj1 : (((j : K) + 2) * κ' - lam') * v (j + 1) =
      β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 2) * μ * X (j + 1)) :
    dkE κ' lam' μ β0 β1 ξ σ ((j : K) - σ) = 0 := by
  subst hσ
  simp only [hXj] at haj hbj
  have : dkE κ' lam' μ β0 β1 ξ (j : K) ((j : K) - (j : K)) * X (j + 1) = 0 := by
    simp only [dkE, dkN]
    linear_combination (-(ξ * (((j : K) + 1) * κ' - lam'))) * hbj1 - (ξ * (((j : K) + 1) * κ' - lam') * β1) * hcj1 +
      (ξ * (((j : K) + 1) * κ' - lam') * (κ' + (((j : K) + 1) * κ' - lam'))) * haj + (κ' * (κ' + (((j : K) + 1) * κ' - lam')) * ξ) * hbj
  exact (mul_eq_zero.mp this).resolve_right hX1

/-- eq. `eq:N` (`M = 1`) at `j = σ - 1` with `X_{σ-1} = X_σ = 0` (TeX 368). -/
theorem dk_E1_zero1 {j : ℕ} (hσ : σ = (j : K) + 1) (hXj : X j = 0) (hXj1 : X (j + 1) = 0)
    (hX2 : X (j + 2) ≠ 0)
    (haj : v (j + 1) = κ' * v j + μ * X j)
    (hbj : (((j : K) + 1) * κ' - lam') * v j = β0 * X j + β1 * X (j + 1) - ((j : K) + 1) * μ * X j)
    (hbj1 : (((j : K) + 2) * κ' - lam') * v (j + 1) =
      β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 2) * μ * X (j + 1)) :
    dkE κ' lam' μ β0 β1 ξ σ ((j : K) - σ) = 0 := by
  subst hσ
  simp only [hXj, hXj1] at haj hbj hbj1
  have : dkE κ' lam' μ β0 β1 ξ ((j : K) + 1) ((j : K) - ((j : K) + 1)) * X (j + 2) = 0 := by
    simp only [dkE, dkN]
    linear_combination (-(ξ ^ 2 * (((((j : K) + 1) + 1) * κ' - lam') - κ'))) * hbj1 +
      (ξ ^ 2 * (((((j : K) + 1) + 1) * κ' - lam') - κ') * ((((j : K) + 1) + 1) * κ' - lam')) * haj +
      (ξ ^ 2 * ((((j : K) + 1) + 1) * κ' - lam') * κ') * hbj
  exact (mul_eq_zero.mp this).resolve_right hX2

/-- The Step-3 equation (`M = 1`, `κ' = 0`) at an index with `X_j ≠ 0` (TeX 381). -/
theorem dk_F1_nonzero {j : ℕ} (hXj : X (j + 1) ≠ 0)
    (hcj' : ((j : K) - σ) * X (j + 1) = ξ * X j)
    (hcj : ((j : K) + 1 - σ) * X (j + 2) = ξ * X (j + 1))
    (haj : v (j + 1) = 0 * v j + μ * X j)
    (hbj : (((j : K) + 1 + 1) * 0 - lam') * v (j + 1) =
      β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 1 + 1) * μ * X (j + 1)) :
    dkF1 lam' μ β0 β1 ξ σ ((j : K) + 1 - σ) = 0 := by
  have : dkF1 lam' μ β0 β1 ξ σ ((j : K) + 1 - σ) * X (j + 1) = 0 := by
    simp only [dkF1]
    linear_combination (-(ξ * ((j : K) + 1 - σ))) * hbj - (ξ * β1) * hcj -
      (lam' * ξ * ((j : K) + 1 - σ)) * haj + (lam' * ((j : K) + 1 - σ) * μ) * hcj'
  exact (mul_eq_zero.mp this).resolve_right hXj

/-- The Step-3 equation (`M = 1`, `κ' = 0`) at `j = σ` with `X_{σ-1} = X_σ = 0` (TeX 382). -/
theorem dk_F1_zero {j : ℕ} (hσ : σ = (j : K) + 1) (hXj : X j = 0) (hX1 : X (j + 1) = 0)
    (hX2 : X (j + 2) ≠ 0)
    (haj : v (j + 1) = 0 * v j + μ * X j)
    (hbj : (((j : K) + 1 + 1) * 0 - lam') * v (j + 1) =
      β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 1 + 1) * μ * X (j + 1)) :
    dkF1 lam' μ β0 β1 ξ σ ((j : K) + 1 - σ) = 0 := by
  rw [hXj] at haj
  rw [hX1, haj] at hbj
  have : β1 * X (j + 2) = 0 := by linear_combination -hbj
  have hβ1 := (mul_eq_zero.mp this).resolve_right hX2
  simp only [dkF1, hσ, hβ1]
  ring

/-- **`lem:step`, `M = 1`, zero pattern** (TeX 361–370, 382): `σ = s` is a natural number,
`X_{s-1} = X_s = 0` and `X_j ≠ 0` for `s < j ≤ s + 3`; the equations on `s - 1 ≤ j ≤ s + 3` give
the conclusions of `lem:step`. -/
theorem dk_step1_zero_alg [CharZero K] {r : ℕ} (hσ : σ = (r : K) + 1)
    (hξ : ξ ≠ 0) (heig : ¬ (μ = 0 ∧ β0 = 0 ∧ β1 = 0))
    (hX0 : X r = 0) (hX1 : X (r + 1) = 0) (hXp : ∀ j, r + 2 ≤ j → j ≤ r + 4 → X j ≠ 0)
    (hc : ∀ j, r ≤ j → j ≤ r + 4 → ((j : K) - σ) * X (j + 1) = ξ * X j)
    (ha : ∀ j, r ≤ j → j ≤ r + 4 → v (j + 1) = κ' * v j + μ * X j)
    (hb : ∀ j, r ≤ j → j ≤ r + 4 →
      (((j : K) + 1) * κ' - lam') * v j = β0 * X j + β1 * X (j + 1) - ((j : K) + 1) * μ * X j) :
    κ' = 0 ∧ μ ≠ 0 ∧ lam' = ξ ∧ β1 = 0 ∧ β0 = (σ + 2) * μ := by
  -- shifted forms of the hypotheses at `j + 1`
  have hb2 : ∀ j, r ≤ j → j + 1 ≤ r + 4 → (((j : K) + 2) * κ' - lam') * v (j + 1) =
      β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 2) * μ * X (j + 1) := by
    intro j h1 h2
    have h := hb (j + 1) (by omega) h2
    rw [show j + 1 + 1 = j + 2 from rfl] at h
    push_cast at h
    linear_combination h
  have hc2 : ∀ j, r ≤ j → j + 1 ≤ r + 4 → ((j : K) + 1 - σ) * X (j + 2) = ξ * X (j + 1) := by
    intro j h1 h2
    have h := hc (j + 1) (by omega) h2
    rw [show j + 1 + 1 = j + 2 from rfl] at h
    push_cast at h
    exact h
  have hT : ∀ i : ℕ, (r : K) - σ + i = ((r + i : ℕ) : K) - σ := fun i => by push_cast; ring
  refine dk_step1_core (T0 := (r : K) - σ) (T1 := (r : K) + 1 - σ) hξ heig ?_ ?_
  · intro i hi
    rw [hT i]
    interval_cases i
    · exact dk_E1_zero1 hσ hX0 hX1 (hXp _ le_rfl (by omega)) (ha r le_rfl (by omega))
        (hb r le_rfl (by omega)) (hb2 r le_rfl (by omega))
    · exact dk_E1_zero0 (by rw [hσ]; push_cast; ring) hX1 (hXp _ le_rfl (by omega))
        (hc2 _ (by omega) (by omega)) (ha _ (by omega) (by omega)) (hb _ (by omega) (by omega))
        (hb2 _ (by omega) (by omega))
    · exact dk_E1_nonzero (hXp _ (by omega) (by omega)) (hc _ (by omega) (by omega))
        (hc2 _ (by omega) (by omega)) (ha _ (by omega) (by omega)) (hb _ (by omega) (by omega))
        (hb2 _ (by omega) (by omega))
    · exact dk_E1_nonzero (hXp _ (by omega) (by omega)) (hc _ (by omega) (by omega))
        (hc2 _ (by omega) (by omega)) (ha _ (by omega) (by omega)) (hb _ (by omega) (by omega))
        (hb2 _ (by omega) (by omega))
  · intro hκ i hi
    subst hκ
    have hT1 : (r : K) + 1 - σ + i = ((r + i : ℕ) : K) + 1 - σ := by push_cast; ring
    rw [hT1]
    have hb2' : ∀ j, r ≤ j → j + 1 ≤ r + 4 → (((j : K) + 1 + 1) * 0 - lam') * v (j + 1) =
        β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 1 + 1) * μ * X (j + 1) := by
      intro j h1 h2
      have := hb2 j h1 h2
      linear_combination this
    interval_cases i
    · exact dk_F1_zero hσ hX0 hX1 (hXp _ le_rfl (by omega)) (ha r le_rfl (by omega))
        (hb2' r le_rfl (by omega))
    · exact dk_F1_nonzero (hXp _ (by omega) (by omega)) (hc _ (by omega) (by omega))
        (hc2 _ (by omega) (by omega)) (ha _ (by omega) (by omega)) (hb2' _ (by omega) (by omega))
    · exact dk_F1_nonzero (hXp _ (by omega) (by omega)) (hc _ (by omega) (by omega))
        (hc2 _ (by omega) (by omega)) (ha _ (by omega) (by omega)) (hb2' _ (by omega) (by omega))

/-- **`lem:step`, `M = 1`, zero pattern starting at the window** (TeX 361–370, `σ = j₀`): `σ = r`,
`X_r = 0`, `X_j ≠ 0` for `r < j ≤ r + 3`; the equations on `r ≤ j ≤ r + 4`. -/
theorem dk_step1_zero_alg' [CharZero K] {r : ℕ} (hσ : σ = (r : K))
    (hξ : ξ ≠ 0) (heig : ¬ (μ = 0 ∧ β0 = 0 ∧ β1 = 0))
    (hX0 : X r = 0) (hXp : ∀ j, r + 1 ≤ j → j ≤ r + 3 → X j ≠ 0)
    (hc : ∀ j, r ≤ j → j ≤ r + 4 → ((j : K) - σ) * X (j + 1) = ξ * X j)
    (ha : ∀ j, r ≤ j → j ≤ r + 4 → v (j + 1) = κ' * v j + μ * X j)
    (hb : ∀ j, r ≤ j → j ≤ r + 4 →
      (((j : K) + 1) * κ' - lam') * v j = β0 * X j + β1 * X (j + 1) - ((j : K) + 1) * μ * X j) :
    κ' = 0 ∧ μ ≠ 0 ∧ lam' = ξ ∧ β1 = 0 ∧ β0 = (σ + 2) * μ := by
  have hb2 : ∀ j, r ≤ j → j + 1 ≤ r + 4 → (((j : K) + 2) * κ' - lam') * v (j + 1) =
      β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 2) * μ * X (j + 1) := by
    intro j h1 h2
    have h := hb (j + 1) (by omega) h2
    rw [show j + 1 + 1 = j + 2 from rfl] at h
    push_cast at h
    linear_combination h
  have hc2 : ∀ j, r ≤ j → j + 1 ≤ r + 4 → ((j : K) + 1 - σ) * X (j + 2) = ξ * X (j + 1) := by
    intro j h1 h2
    have h := hc (j + 1) (by omega) h2
    rw [show j + 1 + 1 = j + 2 from rfl] at h
    push_cast at h
    exact h
  have hT : ∀ i : ℕ, (r : K) - σ + i = ((r + i : ℕ) : K) - σ := fun i => by push_cast; ring
  refine dk_step1_core (T0 := (r : K) - σ) (T1 := (r : K) + 1 - σ) hξ heig ?_ ?_
  · intro i hi
    rw [hT i]
    interval_cases i
    · exact dk_E1_zero0 (by rw [hσ]; push_cast; ring) hX0 (hXp _ le_rfl (by omega))
        (hc2 _ (by omega) (by omega)) (ha _ (by omega) (by omega)) (hb _ (by omega) (by omega))
        (hb2 _ (by omega) (by omega))
    all_goals
      exact dk_E1_nonzero (hXp _ (by omega) (by omega)) (hc _ (by omega) (by omega))
        (hc2 _ (by omega) (by omega)) (ha _ (by omega) (by omega)) (hb _ (by omega) (by omega))
        (hb2 _ (by omega) (by omega))
  · intro hκ i hi
    subst hκ
    have hT1 : (r : K) + 1 - σ + i = ((r + i : ℕ) : K) + 1 - σ := by push_cast; ring
    rw [hT1]
    have hb2' : ∀ j, r ≤ j → j + 1 ≤ r + 4 → (((j : K) + 1 + 1) * 0 - lam') * v (j + 1) =
        β0 * X (j + 1) + β1 * X (j + 2) - ((j : K) + 1 + 1) * μ * X (j + 1) := by
      intro j h1 h2
      have := hb2 j h1 h2
      linear_combination this
    interval_cases i
    all_goals
      exact dk_F1_nonzero (hXp _ (by omega) (by omega)) (hc _ (by omega) (by omega))
        (hc2 _ (by omega) (by omega)) (ha _ (by omega) (by omega)) (hb2' _ (by omega) (by omega))

/-- **`lem:twice`, the case `α = 0`, `α₁ = 1`** (TeX 466): with `κ ≠ 0`, the identity
`κ (u - θ₁)((u+1)κ - λ) = ξ₁ (uκ - λ)` cannot hold for three consecutive `u` (the left side has
degree two). -/
theorem dk_twice_alpha0_a [CharZero K] {U θ1 κ lam ξ1 : K} (hκ : κ ≠ 0)
    (h : ∀ i : ℕ, i ≤ 2 →
      κ * (U + i - θ1) * ((U + i + 1) * κ - lam) = ξ1 * ((U + i) * κ - lam)) : False := by
  have P0 := h 0 (by norm_num)
  have P1 := h 1 (by norm_num)
  have P2 := h 2 le_rfl
  push_cast at P0 P1 P2
  have : κ ^ 2 = 0 := by linear_combination (1 / 2 : K) * (P2 - 2 * P1 + P0)
  exact hκ (pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this)

/-- **`lem:twice`, the case `α = 0`, `α₁ = 0`** (TeX 466): with `κ ≠ 0`, the identity
`κ ((u+1)κ - λ) = κ₁ (uκ - λ)` cannot hold for two consecutive `u`. -/
theorem dk_twice_alpha0_b [CharZero K] {U κ κ1 lam : K} (hκ : κ ≠ 0)
    (h : ∀ i : ℕ, i ≤ 1 → κ * ((U + i + 1) * κ - lam) = κ1 * ((U + i) * κ - lam)) : False := by
  have P0 := h 0 (by norm_num)
  have P1 := h 1 le_rfl
  push_cast at P0 P1
  have h1 : κ * (κ - κ1) = 0 := by linear_combination P1 - P0
  have hk1 : κ1 = κ := (sub_eq_zero.mp ((mul_eq_zero.mp h1).resolve_left hκ)).symm
  rw [hk1] at P0
  have : κ ^ 2 = 0 := by linear_combination P0
  exact hκ (pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this)

/-- **`lem:twice`, `ξ ≠ 0`, `α₁ = 0`** (TeX 474): the identity
`ξ (ξ - κ - κT) = κ₁ (T+1)(ξ - κT)` cannot hold for three consecutive `T` when `ξ ≠ 0`. -/
theorem dk_twice_alpha1zero [CharZero K] {T ξ κ κ1 : K} (hξ : ξ ≠ 0)
    (h : ∀ i : ℕ, i ≤ 2 →
      ξ * (ξ - κ - κ * (T + i)) = κ1 * (T + i + 1) * (ξ - κ * (T + i))) : False := by
  have P0 := h 0 (by norm_num)
  have P1 := h 1 (by norm_num)
  have P2 := h 2 le_rfl
  push_cast at P0 P1 P2
  have q2 : κ1 * κ = 0 := by linear_combination (1 / 2 : K) * (P2 - 2 * P1 + P0)
  rcases mul_eq_zero.mp q2 with h1 | h1
  · subst h1
    have : ξ * κ = 0 := by linear_combination P0 - P1
    have hκ : κ = 0 := (mul_eq_zero.mp this).resolve_left hξ
    subst hκ
    have : ξ ^ 2 = 0 := by linear_combination P0
    exact hξ (pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this)
  · subst h1
    have : κ1 * ξ = 0 := by linear_combination P0 - P1
    have hk1 : κ1 = 0 := (mul_eq_zero.mp this).resolve_right hξ
    subst hk1
    have : ξ ^ 2 = 0 := by linear_combination P0
    exact hξ (pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this)

end RKShort

end
