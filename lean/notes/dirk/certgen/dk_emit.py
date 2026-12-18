import json
c = json.load(open('dk_certs.json'))
T = "((j:K) - σ)"
e = "((σ + 1) * κ' - lam')"
lean = f'''
/-- `N(T)` of `lem:step` for `M = 1` (TeX 346): `(β₀ - (σ+1)μ - μT) T + β₁ ξ`. -/
def dkN (μ β0 β1 ξ σ T : K) : K := (β0 - (σ + 1) * μ - μ * T) * T + β1 * ξ

/-- The polynomial of eq. `eq:N` for `M = 1` (TeX 353), `e = (σ+1)κ' - λ'`. -/
def dkE (κ' lam' μ β0 β1 ξ σ T : K) : K :=
  ξ * dkN μ β0 β1 ξ σ (T + 1) * (κ' * T + ((σ + 1) * κ' - lam')) -
    (κ' * dkN μ β0 β1 ξ σ T + μ * T * (κ' * T + ((σ + 1) * κ' - lam'))) * (T + 1) *
      (κ' * T + κ' + ((σ + 1) * κ' - lam'))

/-- **`lem:step` for `M = 1`, no zero `X_j`** (TeX 333–385): sequences with
`(j - σ) X_{{j+1}} = ξ X_j`, `v_{{j+1}} = κ' v_j + μ X_j` and
`((j+1)κ' - λ') v_j = β₀ X_j + β₁ X_{{j+1}} - (j+1) μ X_j` on five consecutive indices give
`κ' = 0`, `μ ≠ 0`, `λ' = ξ`, `β₁ = 0`, `β₀ = (σ+2) μ`, unless `μ = β₀ = β₁ = 0` (excluded by the
eigenrow rule). Certificates: finite differences, cofactors from Singular `lift`. -/
theorem dk_step1_alg [CharZero K] {{jl : ℕ}} {{X v : ℕ → K}} {{κ' lam' μ β0 β1 ξ σ : K}}
    (hξ : ξ ≠ 0) (heig : ¬ (μ = 0 ∧ β0 = 0 ∧ β1 = 0))
    (hX : ∀ j, jl ≤ j → j ≤ jl + 4 → X j ≠ 0)
    (hc : ∀ j, jl ≤ j → j ≤ jl + 4 → ((j : K) - σ) * X (j + 1) = ξ * X j)
    (ha : ∀ j, jl ≤ j → j ≤ jl + 4 → v (j + 1) = κ' * v j + μ * X j)
    (hb : ∀ j, jl ≤ j → j ≤ jl + 4 →
      (((j : K) + 1) * κ' - lam') * v j = β0 * X j + β1 * X (j + 1) - ((j : K) + 1) * μ * X j) :
    κ' = 0 ∧ μ ≠ 0 ∧ lam' = ξ ∧ β1 = 0 ∧ β0 = (σ + 2) * μ := by
  have hE : ∀ j, jl ≤ j → j + 1 ≤ jl + 4 → dkE κ' lam' μ β0 β1 ξ σ ((j : K) - σ) = 0 := by
    intro j h1 h2
    have hcj := hc j h1 (by omega)
    have hcj1 := hc (j + 1) (by omega) h2
    have haj := ha j h1 (by omega)
    have hbj := hb j h1 (by omega)
    have hbj1 := hb (j + 1) (by omega) h2
    push_cast at hcj1 hbj1
    have B0 : {T} * (κ' * {T} + {e}) * v j = dkN μ β0 β1 ξ σ {T} * X j := by
      simp only [dkN]; linear_combination {T} * hbj + β1 * hcj
    have B1 : ({T} + 1) * (κ' * {T} + κ' + {e}) * v (j + 1) =
        dkN μ β0 β1 ξ σ ({T} + 1) * X (j + 1) := by
      simp only [dkN]; linear_combination ({T} + 1) * hbj1 + β1 * hcj1
    have : dkE κ' lam' μ β0 β1 ξ σ {T} * X j = 0 := by
      simp only [dkE]
      linear_combination (-(κ' * {T} + {e}) * dkN μ β0 β1 ξ σ ({T} + 1)) * hcj -
        ((κ' * {T} + {e}) * {T}) * B1 +
        ((κ' * {T} + {e}) * {T} * ({T} + 1) * (κ' * {T} + κ' + {e})) * haj +
        (({T} + 1) * (κ' * {T} + κ' + {e}) * κ') * B0
    exact (mul_eq_zero.mp this).resolve_right (hX j h1 (by omega))
  have E0 := hE jl le_rfl (by omega)
  have E1 := hE (jl + 1) (by omega) (by omega)
  have E2 := hE (jl + 2) (by omega) (by omega)
  have E3 := hE (jl + 3) (by omega) (by omega)
  push_cast at E1 E2 E3
  simp only [dkE, dkN] at E0 E1 E2 E3
  by_cases hκ' : κ' = 0
  · subst hκ'
    have hF : ∀ j, jl + 1 ≤ j → j ≤ jl + 3 →
        ξ * {T} * (β0 - (σ + 1) * μ - μ * {T}) + ξ ^ 2 * β1 + lam' * μ * {T} * ({T} - 1) = 0 := by
      intro j h1 h2
      obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
      have haj := ha j' (by omega) (by omega)
      have hbj := hb (j' + 1) (by omega) (by omega)
      have hcj' := hc j' (by omega) (by omega)
      have hcj := hc (j' + 1) (by omega) (by omega)
      push_cast at hbj hcj ⊢
      have : (ξ * ((j' : K) + 1 - σ) * (β0 - (σ + 1) * μ - μ * ((j' : K) + 1 - σ)) + ξ ^ 2 * β1 +
          lam' * μ * ((j' : K) + 1 - σ) * ((j' : K) + 1 - σ - 1)) * X (j' + 1) = 0 := by
        linear_combination (-(ξ * ((j' : K) + 1 - σ))) * hbj - (ξ * β1) * hcj -
          (lam' * ξ * ((j' : K) + 1 - σ)) * haj + (lam' * ((j' : K) + 1 - σ) * μ) * hcj'
      exact (mul_eq_zero.mp this).resolve_right (hX (j' + 1) (by omega) (by omega))
    have F1 := hF (jl + 1) le_rfl (by omega)
    have F2 := hF (jl + 2) (by omega) (by omega)
    have F3 := hF (jl + 3) (by omega) le_rfl
    push_cast at F1 F2 F3
    have hc0 : ξ ^ 2 * β1 = 0 := by linear_combination {c['D0']}
    have hc1 : ξ * (β0 - (σ + 1) * μ) - lam' * μ = 0 := by linear_combination {c['D1']}
    have hc2 : μ * (lam' - ξ) = 0 := by linear_combination {c['D2']}
    have hβ1 : β1 = 0 := (mul_eq_zero.mp hc0).resolve_left (pow_ne_zero 2 hξ)
    have hμ : μ ≠ 0 := by
      intro h0
      apply heig
      refine ⟨h0, ?_, hβ1⟩
      rw [h0] at hc1
      have : ξ * β0 = 0 := by linear_combination hc1
      exact (mul_eq_zero.mp this).resolve_left hξ
    have hl : lam' = ξ := sub_eq_zero.mp ((mul_eq_zero.mp hc2).resolve_left hμ)
    refine ⟨rfl, hμ, hl, hβ1, ?_⟩
    rw [hl] at hc1
    have : ξ * (β0 - (σ + 2) * μ) = 0 := by linear_combination hc1
    exact sub_eq_zero.mp ((mul_eq_zero.mp this).resolve_left hξ)
  · exfalso
    have hm : κ' ^ 2 * μ * ξ ^ 3 = 0 := by linear_combination {c['C1']}
    have hμ : μ = 0 := by
      rcases mul_eq_zero.mp hm with h | h
      · exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 2 hκ')
      · exact absurd (pow_eq_zero_iff (n := 3) (by norm_num) |>.mp h) hξ
    have hb0 : κ' ^ 2 * β0 * ξ ^ 3 = 0 := by linear_combination {c['C2']}
    have hβ0 : β0 = 0 := by
      rcases mul_eq_zero.mp hb0 with h | h
      · exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 2 hκ')
      · exact absurd (pow_eq_zero_iff (n := 3) (by norm_num) |>.mp h) hξ
    subst hμ hβ0
    have hb1 : κ' ^ 2 * ξ * β1 = 0 := by linear_combination {c['C3']}
    have hβ1 : β1 = 0 := (mul_eq_zero.mp hb1).resolve_left (mul_ne_zero (pow_ne_zero 2 hκ') hξ)
    exact heig ⟨rfl, rfl, hβ1⟩
'''
import sys
p=sys.argv[1]  # path to RKShort/Dirk/Alg.lean
s=open(p).read()
s=s.replace('\nend RKShort', lean + '\nend RKShort')
s=s.replace("* `dk_alpha0_alg` (the case `α = 0`, TeX 300–318, the algebra of the claim).","* `dk_alpha0_alg` (the case `α = 0`, TeX 300–318, the algebra of the claim).\n* `dk_step1_alg` (`lem:step` for `M = 1` without zero `X_j`, TeX 333–385).")
open(p,'w').write(s)
