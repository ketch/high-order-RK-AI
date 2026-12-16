import RKShort.Poly

/-!
# `lem:two`: the scalar algebra (TeX 1250–1310)

The field computations in Steps 2–5 of the proof of `lem:two` (`RKShort/Two.lean`), in moments
(`s_j = j! a_j`, see the docstring of `Two.lean`): consequences of `eq:rec` (`two_rec_alg`),
`eq:quad` (`two_quad_alg`), `eq:three` (`two_three_alg`), the elimination of `γ, ε` in Step 5
(`two_step5_alg`), and coefficient formulas for `P(ξ)`, `P'(ξ)`.

Blueprint: `lean/notes/short/two_blueprint.md`. Helper lemmas carry the prefix `two_`.
-/

open Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]
/-! ## Scalar algebra -/

/-- Step 2, after `eq:rec` (TeX 1252–1254): `ξ ≠ 0`, `s_j ≠ 0` for `2 ≤ j ≤ k` and `j + 1 - θ ≠ 0`
for `3 ≤ j ≤ k`, from `eq:rec` and Step 1 (no two consecutive zeros). -/
theorem two_rec_alg [CharZero K] {k : ℕ} (hk : 5 ≤ k) {s : ℕ → K} {θ ξ : K}
    (hrec : ∀ j : ℕ, 2 ≤ j → j ≤ k → ((j : K) + 1 - θ) * s j = ξ * j * s (j - 1))
    (hcons : ∀ l : ℕ, 1 ≤ l → l + 1 ≤ k → ¬ (s l = 0 ∧ s (l + 1) = 0)) :
    ξ ≠ 0 ∧ (∀ j : ℕ, 2 ≤ j → j ≤ k → s j ≠ 0) ∧
      (∀ j : ℕ, 3 ≤ j → j ≤ k → (j : K) + 1 - θ ≠ 0) := by
  have hξ : ξ ≠ 0 := by
    intro hξ0
    have e : ∀ j : ℕ, 2 ≤ j → j ≤ 5 → ((j : K) + 1 - θ) * s j = 0 := fun j h1 h2 => by
      rw [hrec j h1 (by omega), hξ0, zero_mul, zero_mul]
    have e2 := e 2 le_rfl (by norm_num)
    have e3 := e 3 (by norm_num) (by norm_num)
    have e4 := e 4 (by norm_num) (by norm_num)
    have e5 := e 5 (by norm_num) (by norm_num)
    push_cast at e2 e3 e4 e5
    have c2 := hcons 2 (by norm_num) (by omega)
    have c4 := hcons 4 (by norm_num) (by omega)
    rcases mul_eq_zero.mp e2 with h2 | h2
    · refine c4 ⟨?_, ?_⟩
      · linear_combination (e4 - s 4 * h2) / 2
      · show s 5 = 0
        linear_combination (e5 - s 5 * h2) / 3
    · rcases mul_eq_zero.mp e3 with h3 | h3
      · refine c4 ⟨?_, ?_⟩
        · linear_combination e4 - s 4 * h3
        · show s 5 = 0
          linear_combination (e5 - s 5 * h3) / 2
      · exact c2 ⟨h2, h3⟩
  have hs : ∀ j : ℕ, 2 ≤ j → j ≤ k → s j ≠ 0 := by
    intro j h1 h2 hsj
    have h := hrec j h1 h2
    rw [hsj, mul_zero] at h
    have hj : (j : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hs1 : s (j - 1) = 0 := by
      rcases mul_eq_zero.mp h.symm with h' | h'
      · rcases mul_eq_zero.mp h' with h'' | h''
        · exact absurd h'' hξ
        · exact absurd h'' hj
      · exact h'
    exact hcons (j - 1) (by omega) (by omega) ⟨hs1, by rw [Nat.sub_add_cancel (by omega)]; exact hsj⟩
  refine ⟨hξ, hs, fun j h1 h2 hθ0 => ?_⟩
  have h := hrec j (by omega) h2
  rw [hθ0, zero_mul] at h
  have hj : (j : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  exact mul_ne_zero (mul_ne_zero hξ hj) (hs (j - 1) (by omega) (by omega)) h.symm

/-- `eq:quad` (TeX 1263–1272), in moments: the identities for `j = 3, 4, 5` force
`β = γ = 0` if `λ = 0`, and `χ = ξ`, `β = λ (1 + θ)`, `γ = 0` otherwise. -/
theorem two_quad_alg [CharZero K] {s : ℕ → K} {θ ξ χ lam β γ : K} (hξ : ξ ≠ 0)
    (hrec : ∀ j : ℕ, 2 ≤ j → j ≤ 5 → ((j : K) + 1 - θ) * s j = ξ * j * s (j - 1))
    (hs : ∀ j : ℕ, 2 ≤ j → j ≤ 4 → s j ≠ 0)
    (heq : ∀ j : ℕ, 3 ≤ j → j ≤ 5 →
      ((j : K) + 1) * j * lam * s (j - 1) - χ * j * ((j : K) - 1) * lam * s (j - 2) =
        β * j * s (j - 1) + γ * s j) :
    (lam = 0 → β = 0 ∧ γ = 0) ∧ (lam ≠ 0 → χ = ξ ∧ β = lam * (1 + θ) ∧ γ = 0) := by
  have r2 := hrec 2 le_rfl (by norm_num)
  have r3 := hrec 3 (by norm_num) (by norm_num)
  have r4 := hrec 4 (by norm_num) (by norm_num)
  have r5 := hrec 5 (by norm_num) (by norm_num)
  have q3 := heq 3 le_rfl (by norm_num)
  have q4 := heq 4 (by norm_num) (by norm_num)
  have q5 := heq 5 (by norm_num) (by norm_num)
  have s2 := hs 2 le_rfl (by norm_num)
  have s3 := hs 3 (by norm_num) (by norm_num)
  have s4 := hs 4 (by norm_num) le_rfl
  simp only [Nat.cast_ofNat, Nat.reduceSub] at r2 r3 r4 r5 q3 q4 q5
  have Q3 : (3 * s 2) * (ξ * (3 + 1 - θ) * ((3 + 1) * lam - β) - χ * lam * (3 + 1 - θ) * (3 - θ)
      - γ * ξ ^ 2) = 0 := by
    linear_combination ξ * (3 + 1 - θ) * q3 - χ * 3 * lam * (3 + 1 - θ) * r2 + γ * ξ * r3
  have Q4 : (4 * s 3) * (ξ * (4 + 1 - θ) * ((4 + 1) * lam - β) - χ * lam * (4 + 1 - θ) * (4 - θ)
      - γ * ξ ^ 2) = 0 := by
    linear_combination ξ * (4 + 1 - θ) * q4 - χ * 4 * lam * (4 + 1 - θ) * r3 + γ * ξ * r4
  have Q5 : (5 * s 4) * (ξ * (5 + 1 - θ) * ((5 + 1) * lam - β) - χ * lam * (5 + 1 - θ) * (5 - θ)
      - γ * ξ ^ 2) = 0 := by
    linear_combination ξ * (5 + 1 - θ) * q5 - χ * 5 * lam * (5 + 1 - θ) * r4 + γ * ξ * r5
  have q3' := (mul_eq_zero.mp Q3).resolve_left (mul_ne_zero (by norm_num) s2)
  have q4' := (mul_eq_zero.mp Q4).resolve_left (mul_ne_zero (by norm_num) s3)
  have q5' := (mul_eq_zero.mp Q5).resolve_left (mul_ne_zero (by norm_num) s4)
  have hA : lam * (ξ - χ) = 0 := by linear_combination (q5' - 2 * q4' + q3') / 2
  have hξ2 : ξ ^ 2 ≠ 0 := pow_ne_zero 2 hξ
  refine ⟨fun hl => ?_, fun hl => ?_⟩
  · subst hl
    have hβ : ξ * β = 0 := by linear_combination q3' - q4'
    have hβ0 := (mul_eq_zero.mp hβ).resolve_left hξ
    have hγ : ξ ^ 2 * γ = 0 := by linear_combination -q3' - ξ * (3 + 1 - θ) * hβ0
    exact ⟨hβ0, (mul_eq_zero.mp hγ).resolve_left hξ2⟩
  · have hχ : χ = ξ := by
      have := (mul_eq_zero.mp hA).resolve_left hl
      linear_combination -this
    subst hχ
    have hβ : χ * (β - lam * (1 + θ)) = 0 := by linear_combination q3' - q4'
    have hβ0 : β = lam * (1 + θ) := by
      have := (mul_eq_zero.mp hβ).resolve_left hξ
      linear_combination this
    have hγ : χ ^ 2 * γ = 0 := by linear_combination -q3' - χ * (3 + 1 - θ) * hβ0
    exact ⟨rfl, hβ0, (mul_eq_zero.mp hγ).resolve_left hξ2⟩

/-- `eq:three` (TeX 1284–1290), in moments: with `θ = -1`, the moments of `r_1, r_2, r_3` are
`c ξ^(j+2)/((j+1)(j+2))`, `c ξ^(j+1)/(j+1)`, `c ξ^j` for `1 ≤ j ≤ k`, with `c ≠ 0`. -/
theorem two_three_alg [CharZero K] {k : ℕ} (hk : 2 ≤ k) {s t2 t3 : ℕ → K} {ξ : K}
    (hξ : ξ ≠ 0) (hs2 : s 2 ≠ 0)
    (hrec : ∀ j : ℕ, 2 ≤ j → j ≤ k → ((j : K) + 2) * s j = ξ * j * s (j - 1))
    (h2A : ∀ j : ℕ, 1 ≤ j → j ≤ k → t2 (j + 1) = ((j : K) + 1) * s j)
    (h2D : ∀ j : ℕ, t2 (j + 1) - ξ * t2 j = -s j)
    (h3A : ∀ j : ℕ, 1 ≤ j → j ≤ k → t3 (j + 1) = ((j : K) + 1) * t2 j)
    (h3D : ∀ j : ℕ, t3 (j + 1) = ξ * t3 j) :
    ∃ c : K, c ≠ 0 ∧ ∀ j : ℕ, 1 ≤ j → j ≤ k →
      s j = c * ξ ^ (j + 2) / (((j : K) + 1) * ((j : K) + 2)) ∧
      t2 j = c * ξ ^ (j + 1) / ((j : K) + 1) ∧ t3 j = c * ξ ^ j := by
  have hr2 := hrec 2 le_rfl hk
  simp only [Nat.cast_ofNat, Nat.reduceSub] at hr2
  have hs1 : s 1 ≠ 0 := fun h => hs2 (by rw [h] at hr2; linear_combination hr2 / 4)
  set c := 6 * s 1 / ξ ^ 3 with hc
  have hc3 : c * ξ ^ 3 = 6 * s 1 := by rw [hc]; field_simp
  have hc0 : c ≠ 0 := div_ne_zero (mul_ne_zero (by norm_num) hs1) (pow_ne_zero 3 hξ)
  -- multiplied forms
  have Ps : ∀ j : ℕ, 1 ≤ j → j ≤ k → s j * (((j : K) + 1) * ((j : K) + 2)) = c * ξ ^ (j + 2) := by
    intro j hj1
    induction j, hj1 using Nat.le_induction with
    | base =>
      intro _
      push_cast
      linear_combination -hc3
    | succ j hj ih =>
      intro hjk
      have h := hrec (j + 1) (by omega) hjk
      rw [Nat.add_sub_cancel] at h
      have ih' := ih (by omega)
      push_cast at h ⊢
      linear_combination ((j : K) + 2) * h + ξ * ih'
  have P2 : ∀ j : ℕ, 1 ≤ j → j ≤ k → t2 j * ((j : K) + 1) = c * ξ ^ (j + 1) := by
    intro j hj1 hjk
    rcases Nat.lt_or_ge j 2 with hj | hj
    · obtain rfl : j = 1 := by omega
      have a := h2D 1
      have b := h2A 1 le_rfl (by omega)
      have hx : ξ * (t2 1 * ((1 : ℕ) + 1) - c * ξ ^ (1 + 1)) = 0 := by
        push_cast at a b ⊢
        linear_combination -2 * a + 2 * b - hc3
      exact sub_eq_zero.mp ((mul_eq_zero.mp hx).resolve_left hξ)
    · obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
      have a := h2A i (by omega) (by omega)
      have b := Ps i (by omega) (by omega)
      push_cast at a b ⊢
      linear_combination ((i : K) + 2) * a + b
  have P3 : ∀ j : ℕ, 2 ≤ j → j ≤ k → t3 j = c * ξ ^ j := by
    intro j hj hjk
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
    have a := h3A i (by omega) (by omega)
    have b := P2 i (by omega) (by omega)
    linear_combination a + b
  have P31 : t3 1 = c * ξ ^ 1 := by
    have a := h3D 1
    have b := P3 2 le_rfl hk
    have hx : ξ * (t3 1 - c * ξ ^ 1) = 0 := by linear_combination -a + b
    exact sub_eq_zero.mp ((mul_eq_zero.mp hx).resolve_left hξ)
  refine ⟨c, hc0, fun j hj1 hjk => ⟨?_, ?_, ?_⟩⟩
  · have hd : ((j : K) + 1) * ((j : K) + 2) ≠ 0 := by
      have h1 : ((j + 1 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
      have h2 : ((j + 2 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
      push_cast at h1 h2
      exact mul_ne_zero h1 h2
    rw [eq_div_iff hd]
    exact Ps j hj1 hjk
  · have hd : ((j : K) + 1) ≠ 0 := by
      have h1 : ((j + 1 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
      push_cast at h1
      exact h1
    rw [eq_div_iff hd]
    exact P2 j hj1 hjk
  · rcases Nat.lt_or_ge j 2 with hj | hj
    · obtain rfl : j = 1 := by omega
      exact P31
    · exact P3 j hj hjk

/-- Step 5, `γ = ε = 0` (TeX 1301–1310): the moment identities `E_j` for `j = 2, …, 5`, combined
as for `P = t²(t-ξ)²` and `P = t³(t-ξ)²`. -/
theorem two_step5_alg [CharZero K] {ξ c lam χ β γ ε : K} (hξ : ξ ≠ 0) (hc : c ≠ 0)
    (hE : ∀ j : ℕ, 2 ≤ j → j ≤ 5 →
      lam * c * (((j : K) + 1) * ξ ^ j - χ * j * ξ ^ (j - 1)) =
        β * (c * ξ ^ j) + γ * (c * ξ ^ (j + 1) / ((j : K) + 1)) +
          ε * (c * ξ ^ (j + 2) / (((j : K) + 1) * ((j : K) + 2)))) :
    γ = 0 ∧ ε = 0 := by
  have E2 := hE 2 le_rfl (by norm_num)
  have E3 := hE 3 (by norm_num) (by norm_num)
  have E4 := hE 4 (by norm_num) (by norm_num)
  have E5 := hE 5 (by norm_num) le_rfl
  simp only [Nat.cast_ofNat, Nat.reduceSub, Nat.reduceAdd] at E2 E3 E4 E5
  have e1 : (c * ξ ^ 5) * (ε * ξ + 2 * γ) = 0 := by
    linear_combination (-60) * (E4 - 2 * ξ * E3 + ξ ^ 2 * E2)
  have e2 : (c * ξ ^ 6) * (3 * ε * ξ + 7 * γ) = 0 := by
    linear_combination (-420) * (E5 - 2 * ξ * E4 + ξ ^ 2 * E3)
  have f1 := (mul_eq_zero.mp e1).resolve_left (mul_ne_zero hc (pow_ne_zero 5 hξ))
  have f2 := (mul_eq_zero.mp e2).resolve_left (mul_ne_zero hc (pow_ne_zero 6 hξ))
  have hγ : γ = 0 := by linear_combination f2 - 3 * f1
  have hεξ : ε * ξ = 0 := by linear_combination f1 - 2 * hγ
  exact ⟨hγ, (mul_eq_zero.mp hεξ).resolve_right hξ⟩

/-- `P(ξ)` from the coefficients, for `deg P ≤ 4`. -/
theorem two_eval_sum {P : K[X]} (hdeg : P.natDegree ≤ 4) (ξ : K) :
    P.eval ξ = ∑ j ∈ Finset.range 5, P.coeff j * ξ ^ j :=
  eval_eq_sum_range' (by omega) ξ

/-- `P'(ξ)` from the coefficients, for `deg P ≤ 4`. -/
theorem two_deriv_sum {P : K[X]} (hdeg : P.natDegree ≤ 4) (ξ : K) :
    (derivative P).eval ξ = ∑ j ∈ Finset.range 5, P.coeff j * ((j : K) * ξ ^ (j - 1)) := by
  rw [eval_eq_sum_range' (n := 5) (lt_of_le_of_lt (natDegree_derivative_le P) (by omega))]
  have h5 : P.coeff 5 = 0 := coeff_eq_zero_of_natDegree_lt (by omega)
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, coeff_derivative, Nat.reduceAdd,
    Nat.reduceSub, h5]
  push_cast
  ring

end RKShort

end
