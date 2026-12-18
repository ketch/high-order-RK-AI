import RKShort.Dirk.Defs

/-!
# Pure algebra of Sections 4–5 (sequences of moments)

Blueprint: `lean/notes/dirk/blueprint.md`, step F ("pure algebra"). Helper prefix `dk_`.
Sequences are `ℕ → K` (normalized moments `ν_j`); the tableau does not appear.

* `dk_rec` (eq. `eq:rec`, TeX 257–260).
* `dk_rtwo_a` (`lem:rtwo` (a), TeX 265, 271).
* `dk_rtwo_b` (`lem:rtwo` (b), TeX 266, 273).
* `dk_rtwo_c` (`lem:rtwo` (c), TeX 267, 275).
* `dk_alpha0_alg` (the case `α = 0`, TeX 300–318, the algebra of the claim).
* `dk_step1_alg` (`lem:step` for `M = 1` without zero `X_j`, TeX 333–385).
-/

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-- **eq. `eq:rec`** (TeX 257–260): from `x_{j+1} = κ x_j + a_j` and
`(j+1) x_{j+1} = λ x_j + θ a_j`, `(j+1-θ) x_{j+1} = ξ x_j` with `ξ = λ - θκ`. -/
theorem dk_rec {x a : ℕ → K} {κ lam θ : K} {j : ℕ} (h1 : x (j + 1) = κ * x j + a j)
    (h2 : ((j : K) + 1) * x (j + 1) = lam * x j + θ * a j) :
    ((j : K) + 1 - θ) * x (j + 1) = (lam - θ * κ) * x j := by
  linear_combination h2 - θ * h1

/-- **`lem:rtwo` (a)** (TeX 265, 271): if `α = 0` (`x_{j+1} = κ x_j`) and `θ ≠ 0` (the eigenrow
rule), then `κ ≠ 0`, `x_ι ≠ 0`, `x_j = κ^(j-ι) x_ι` and `θ a_j = ((j+1)κ - λ) x_j`. -/
theorem dk_rtwo_a {ι k : ℕ} {x a : ℕ → K} {κ lam θ : K}
    (hrec1 : ∀ j, ι ≤ j → j ≤ k → x (j + 1) = κ * x j)
    (hrec2 : ∀ j, ι ≤ j → j ≤ k → ((j : K) + 1) * x (j + 1) = lam * x j + θ * a j)
    (hzero : ∀ l, ι ≤ l → l + 2 ≤ k → ¬ (a l = 0 ∧ a (l + 1) = 0 ∧ a (l + 2) = 0))
    (hK : ι + 3 ≤ k) (hθ : θ ≠ 0) :
    κ ≠ 0 ∧ x ι ≠ 0 ∧ (∀ j, ι ≤ j → j ≤ k + 1 → x j = κ ^ (j - ι) * x ι) ∧
      ∀ j, ι ≤ j → j ≤ k → θ * a j = (((j : K) + 1) * κ - lam) * x j := by
  have hpow : ∀ j, ι ≤ j → j ≤ k + 1 → x j = κ ^ (j - ι) * x ι := by
    intro j hj1 hj2
    induction j, hj1 using Nat.le_induction with
    | base => simp
    | succ j hj ih =>
      rw [hrec1 j hj (by omega), ih (by omega), show j + 1 - ι = (j - ι) + 1 by omega, pow_succ]
      ring
  have ha : ∀ j, ι ≤ j → j ≤ k → θ * a j = (((j : K) + 1) * κ - lam) * x j := by
    intro j h1 h2
    have := hrec2 j h1 h2
    rw [hrec1 j h1 h2] at this
    linear_combination -this
  -- if `κ x_ι = 0`, then `a_j = 0` for `ι < j ≤ k`
  have hnz : κ * x ι ≠ 0 := by
    intro h0
    have hx : ∀ j, ι < j → j ≤ k + 1 → x j = 0 := fun j h1 h2 => by
      rw [hpow j h1.le h2, show j - ι = (j - ι - 1) + 1 by omega, pow_succ]
      rw [show κ ^ (j - ι - 1) * κ * x ι = κ ^ (j - ι - 1) * (κ * x ι) by ring, h0, mul_zero]
    have ha0 : ∀ j, ι < j → j ≤ k → a j = 0 := fun j h1 h2 => by
      have := ha j h1.le h2
      rw [hx j h1 (by omega), mul_zero] at this
      exact (mul_eq_zero.mp this).resolve_left hθ
    exact hzero (ι + 1) (by omega) (by omega)
      ⟨ha0 _ (by omega) (by omega), ha0 _ (by omega) (by omega), ha0 _ (by omega) (by omega)⟩
  exact ⟨left_ne_zero_of_mul hnz, right_ne_zero_of_mul hnz, hpow, ha⟩

/-- **`lem:rtwo` (b)** (TeX 266, 273): if `α = 1` and `ξ ≠ 0`, either no `x_j` (`ι ≤ j ≤ k+1`)
is zero, or `θ = s` for an integer `ι + 1 ≤ s ≤ ι + 3` and `x_j = 0` exactly for `j < s`. The
zero rule is the hypothesis `hzero`. -/
theorem dk_rtwo_b {ι k : ℕ} {x a : ℕ → K} {κ lam θ : K}
    (hrec1 : ∀ j, ι ≤ j → j ≤ k → x (j + 1) = κ * x j + a j)
    (hrec2 : ∀ j, ι ≤ j → j ≤ k → ((j : K) + 1) * x (j + 1) = lam * x j + θ * a j)
    (hzero : ∀ l, ι ≤ l → l + 2 ≤ k → ¬ (a l = 0 ∧ a (l + 1) = 0 ∧ a (l + 2) = 0))
    (hK : ι + 2 ≤ k) (hξ : lam - θ * κ ≠ 0) :
    (∀ j, ι ≤ j → j ≤ k + 1 → x j ≠ 0) ∨
      ∃ s : ℕ, ι + 1 ≤ s ∧ s ≤ ι + 3 ∧ θ = (s : K) ∧
        ∀ j, ι ≤ j → j ≤ k + 1 → (x j = 0 ↔ j < s) := by
  classical
  have hr : ∀ j, ι ≤ j → j ≤ k → ((j : K) + 1 - θ) * x (j + 1) = (lam - θ * κ) * x j :=
    fun j h1 h2 => dk_rec (hrec1 j h1 h2) (hrec2 j h1 h2)
  have hback : ∀ j, ι ≤ j → j ≤ k → x (j + 1) = 0 → x j = 0 := by
    intro j h1 h2 h0
    have := hr j h1 h2
    rw [h0, mul_zero] at this
    exact (mul_eq_zero.mp this.symm).resolve_left hξ
  -- zeros are closed downwards
  have hdown : ∀ j₀, ι ≤ j₀ → j₀ ≤ k + 1 → x j₀ = 0 → ∀ j, ι ≤ j → j ≤ j₀ → x j = 0 := by
    intro j₀ h1 h2 h0 j hj1 hj2
    induction j₀, h1 using Nat.le_induction with
    | base => rwa [show j = ι by omega]
    | succ j₀ hj₀ ih =>
      rcases Nat.lt_or_ge j (j₀ + 1) with h | h
      · exact ih (by omega) (hback j₀ hj₀ (by omega) h0) (by omega)
      · rwa [show j = j₀ + 1 by omega]
  -- some `x_j` is nonzero
  have hex : ∃ j, ι ≤ j ∧ j ≤ k + 1 ∧ x j ≠ 0 := by
    by_contra hall
    push_neg at hall
    have ha : ∀ l, ι ≤ l → l ≤ k → a l = 0 := fun l h1 h2 => by
      have := hrec1 l h1 h2
      rw [hall l h1 (by omega), hall (l + 1) (by omega) (by omega), mul_zero, zero_add] at this
      exact this.symm
    exact hzero ι le_rfl hK ⟨ha ι le_rfl (by omega), ha (ι + 1) (by omega) (by omega),
      ha (ι + 2) (by omega) (by omega)⟩
  by_cases hall : ∀ j, ι ≤ j → j ≤ k + 1 → x j ≠ 0
  · exact Or.inl hall
  right
  push_neg at hall
  obtain ⟨j₀, hj₀1, hj₀2, hj₀⟩ := hall
  set s := Nat.find hex with hs
  obtain ⟨hs1, hs2, hs0⟩ := Nat.find_spec hex
  have hlt : ∀ j, j < s → ι ≤ j → x j = 0 := fun j hj hj1 => by
    by_contra h
    exact Nat.find_min hex hj ⟨hj1, by omega, h⟩
  have hs_gt : j₀ < s := by
    by_contra h
    exact hs0 (hdown j₀ hj₀1 hj₀2 hj₀ s hs1 (by omega))
  have hiff : ∀ j, ι ≤ j → j ≤ k + 1 → (x j = 0 ↔ j < s) := by
    intro j hj1 hj2
    constructor
    · intro h0
      by_contra h
      exact hs0 (hdown j hj1 hj2 h0 s hs1 (by omega))
    · intro h; exact hlt j h hj1
  have hθ : θ = (s : K) := by
    obtain ⟨s', hs'⟩ : ∃ s', s = s' + 1 := ⟨s - 1, by omega⟩
    have h := hr s' (by omega) (by omega)
    rw [hlt s' (by omega) (by omega), mul_zero, ← hs'] at h
    have := (mul_eq_zero.mp h).resolve_right hs0
    rw [hs']
    push_cast
    linear_combination -this
  refine ⟨s, by omega, ?_, hθ, hiff⟩
  by_contra hs3
  have ha : ∀ l, ι ≤ l → l ≤ ι + 2 → a l = 0 := fun l h1 h2 => by
    have := hrec1 l h1 (by omega)
    rw [hlt l (by omega) h1, hlt (l + 1) (by omega) (by omega), mul_zero, zero_add] at this
    exact this.symm
  exact hzero ι le_rfl hK ⟨ha ι le_rfl (by omega), ha (ι + 1) (by omega) (by omega),
    ha (ι + 2) (by omega) le_rfl⟩

/-- **`lem:rtwo` (c)** (TeX 267, 275): if `α = 1` and `ξ = 0`, then `θ = s` for an integer
`ι + 1 ≤ s ≤ min (ι + 4) (k + 1)` with `k ≤ s + 2`, `x_s ≠ 0`, and `x_j = 0` for the other
`ι < j ≤ k + 1`. -/
theorem dk_rtwo_c [CharZero K] {ι k : ℕ} {x a : ℕ → K} {κ lam θ : K}
    (hrec1 : ∀ j, ι ≤ j → j ≤ k → x (j + 1) = κ * x j + a j)
    (hrec2 : ∀ j, ι ≤ j → j ≤ k → ((j : K) + 1) * x (j + 1) = lam * x j + θ * a j)
    (hzero : ∀ l, ι ≤ l → l + 2 ≤ k → ¬ (a l = 0 ∧ a (l + 1) = 0 ∧ a (l + 2) = 0))
    (hK : ι + 3 ≤ k) (hξ : lam - θ * κ = 0) :
    ∃ s : ℕ, ι + 1 ≤ s ∧ s ≤ ι + 4 ∧ s ≤ k + 1 ∧ k ≤ s + 2 ∧ θ = (s : K) ∧ x s ≠ 0 ∧
      ∀ j, ι < j → j ≤ k + 1 → j ≠ s → x j = 0 := by
  classical
  have hr : ∀ j, ι ≤ j → j ≤ k → ((j : K) + 1 - θ) * x (j + 1) = 0 := fun j h1 h2 => by
    rw [dk_rec (hrec1 j h1 h2) (hrec2 j h1 h2), hξ, zero_mul]
  -- `x_{j+1} = 0` unless `θ = j + 1`
  have hx0 : ∀ j, ι < j → j ≤ k + 1 → θ ≠ (j : K) → x j = 0 := by
    intro j h1 h2 hθ
    obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
    have := hr j' (by omega) (by omega)
    refine (mul_eq_zero.mp this).resolve_left fun h => hθ ?_
    push_cast; linear_combination -h
  have ha0 : ∀ j, ι ≤ j → j ≤ k → x j = 0 → x (j + 1) = 0 → a j = 0 := fun j h1 h2 h3 h4 => by
    have := hrec1 j h1 h2
    rw [h3, h4, mul_zero, zero_add] at this
    exact this.symm
  -- some `ι < s ≤ k + 1` has `θ = s` and `x_s ≠ 0`
  have hex : ∃ s, ι < s ∧ s ≤ k + 1 ∧ θ = (s : K) ∧ x s ≠ 0 := by
    by_contra hno
    push_neg at hno
    have hall : ∀ j, ι < j → j ≤ k + 1 → x j = 0 := fun j h1 h2 => by
      by_cases hθ : θ = (j : K)
      · by_contra h; exact h (hno j h1 h2 hθ)
      · exact hx0 j h1 h2 hθ
    exact hzero (ι + 1) (by omega) (by omega)
      ⟨ha0 _ (by omega) (by omega) (hall _ (by omega) (by omega)) (hall _ (by omega) (by omega)),
       ha0 _ (by omega) (by omega) (hall _ (by omega) (by omega)) (hall _ (by omega) (by omega)),
       ha0 _ (by omega) (by omega) (hall _ (by omega) (by omega)) (hall _ (by omega) (by omega))⟩
  obtain ⟨s, hs1, hs2, hθ, hxs⟩ := hex
  have hother : ∀ j, ι < j → j ≤ k + 1 → j ≠ s → x j = 0 := fun j h1 h2 hj =>
    hx0 j h1 h2 (fun h => hj (by rw [hθ] at h; exact_mod_cast h.symm))
  refine ⟨s, hs1, ?_, hs2, ?_, hθ, hxs, hother⟩
  · by_contra h
    exact hzero (ι + 1) (by omega) (by omega)
      ⟨ha0 _ (by omega) (by omega) (hother _ (by omega) (by omega) (by omega))
          (hother _ (by omega) (by omega) (by omega)),
       ha0 _ (by omega) (by omega) (hother _ (by omega) (by omega) (by omega))
          (hother _ (by omega) (by omega) (by omega)),
       ha0 _ (by omega) (by omega) (hother _ (by omega) (by omega) (by omega))
          (hother _ (by omega) (by omega) (by omega))⟩
  · by_contra h
    exact hzero (s + 1) (by omega) (by omega)
      ⟨ha0 _ (by omega) (by omega) (hother _ (by omega) (by omega) (by omega))
          (hother _ (by omega) (by omega) (by omega)),
       ha0 _ (by omega) (by omega) (hother _ (by omega) (by omega) (by omega))
          (hother _ (by omega) (by omega) (by omega)),
       ha0 _ (by omega) (by omega) (hother _ (by omega) (by omega) (by omega))
          (hother _ (by omega) (by omega) (by omega))⟩

/-- **The case `α = 0`, algebra** (TeX 300–318). Index `u = j + 1`; `W u` is `ν_j(r₃)/x_j`,
`φ(u) = α₁(uκ - λ) + α₂`, `ω(u) = (β₁ - α₁u)(uκ - λ) + β₂ - α₂u` (eq. `eq:W`, with the factor `κ` of
the TeX's `u - l` kept). For at least five consecutive values of `u`: `α₁ = 0`, and there is `c`
with `κc = κ'c + α₂` and `W u = c` for `u₀ + 1 ≤ u ≤ u₁ + 1`. -/
theorem dk_alpha0_alg [CharZero K] {u0 u1 : ℕ} {W : ℕ → K} {κ κ' lam lam' α1 α2 β1 β2 : K}
    (hκ : κ ≠ 0) (hK : u0 + 4 ≤ u1)
    (h1 : ∀ u : ℕ, u0 ≤ u → u ≤ u1 →
      κ * W (u + 1) = κ' * W u + (α1 * ((u : K) * κ - lam) + α2))
    (h2 : ∀ u : ℕ, u0 ≤ u → u ≤ u1 →
      (κ' * (u : K) - lam') * W u = (β1 - α1 * u) * ((u : K) * κ - lam) + β2 - α2 * u) :
    α1 = 0 ∧ ∃ c : K, κ * c = κ' * c + α2 ∧ ∀ u : ℕ, u0 + 1 ≤ u → u ≤ u1 + 1 → W u = c := by
  rcases eq_or_ne κ' 0 with hκ' | hκ'
  · -- `κ' = 0`
    subst hκ'
    have hQ : ∀ v : ℕ, u0 ≤ v → v + 1 ≤ u1 →
        κ * ((β1 - α1 * ((v : K) + 1)) * (((v : K) + 1) * κ - lam) + β2 - α2 * ((v : K) + 1)) +
          lam' * (α1 * ((v : K) * κ - lam) + α2) = 0 := by
      intro v hv1 hv2
      have a := h1 v hv1 (by omega)
      have b := h2 (v + 1) (by omega) hv2
      push_cast at b
      linear_combination -κ * b - lam' * a
    have Q0 := hQ u0 le_rfl (by omega)
    have Q1 := hQ (u0 + 1) (by omega) (by omega)
    have Q2 := hQ (u0 + 2) (by omega) (by omega)
    push_cast at Q1 Q2
    have hα : α1 * κ ^ 2 = 0 := by linear_combination (-1 / 2 : K) * (Q2 - 2 * Q1 + Q0)
    have hα1 : α1 = 0 := (mul_eq_zero.mp hα).resolve_right (pow_ne_zero 2 hκ)
    subst hα1
    refine ⟨rfl, α2 / κ, by field_simp; ring, fun u hu1 hu2 => ?_⟩
    obtain ⟨v, rfl⟩ : ∃ v, u = v + 1 := ⟨u - 1, by omega⟩
    have := h1 v (by omega) (by omega)
    field_simp
    linear_combination this
  · -- `κ' ≠ 0`
    have hE : ∀ u : ℕ, u0 ≤ u → u + 1 ≤ u1 →
        κ * ((β1 - α1 * ((u : K) + 1)) * (((u : K) + 1) * κ - lam) + β2 - α2 * ((u : K) + 1)) *
            (κ' * u - lam') =
          (κ' * u + κ' - lam') * (κ' * ((β1 - α1 * u) * ((u : K) * κ - lam) + β2 - α2 * u) +
            (α1 * ((u : K) * κ - lam) + α2) * (κ' * u - lam')) := by
      intro u hu1 hu2
      have a := h1 u hu1 (by omega)
      have b := h2 u hu1 (by omega)
      have c := h2 (u + 1) (by omega) hu2
      push_cast at c
      linear_combination (-(κ * (κ' * (u : K) - lam'))) * c +
        ((κ' * ((u : K) + 1) - lam') * (κ' * u - lam')) * a + ((κ' * ((u : K) + 1) - lam') * κ') * b
    have E0 := hE u0 le_rfl (by omega)
    have E1 := hE (u0 + 1) (by omega) (by omega)
    have E2 := hE (u0 + 2) (by omega) (by omega)
    have E3 := hE (u0 + 3) (by omega) (by omega)
    push_cast at E1 E2 E3
    have hα : κ ^ 2 * κ' * α1 = 0 := by
      linear_combination (-1 / 6 : K) * (E3 - 3 * E2 + 3 * E1 - E0)
    have hα1 : α1 = 0 := (mul_eq_zero.mp hα).resolve_left (mul_ne_zero (pow_ne_zero 2 hκ) hκ')
    subst hα1
    -- `ω(λ'/κ') = 0`: Lagrange interpolation of the quadratic `E` at `κ' t = λ' - κ'`
    have hroot : κ * κ' ^ 2 * ((β1 * κ - α2) * lam' + (β2 - β1 * lam) * κ') = 0 := by
      linear_combination
        (-(1 / 2 : K) * (lam' - κ' - κ' * ((u0 : K) + 1)) * (lam' - κ' - κ' * ((u0 : K) + 2))) * E0 +
        ((lam' - κ' - κ' * (u0 : K)) * (lam' - κ' - κ' * ((u0 : K) + 2))) * E1 +
        (-(1 / 2 : K) * (lam' - κ' - κ' * (u0 : K)) * (lam' - κ' - κ' * ((u0 : K) + 1))) * E2
    have hroot' : (β1 * κ - α2) * lam' + (β2 - β1 * lam) * κ' = 0 :=
      (mul_eq_zero.mp hroot).resolve_left (mul_ne_zero hκ (pow_ne_zero 2 hκ'))
    have hWc : ∀ u : ℕ, u0 ≤ u → u ≤ u1 → κ' * (u : K) ≠ lam' →
        W u = (β1 * κ - α2) / κ' := by
      intro u hu1 hu2 hne
      have := h2 u hu1 hu2
      have hne' : κ' * (u : K) - lam' ≠ 0 := sub_ne_zero.mpr hne
      rw [eq_div_iff hκ']
      apply mul_left_cancel₀ hne'
      linear_combination κ' * this + hroot'
    set c := (β1 * κ - α2) / κ' with hc
    have hdist : ∀ a b : ℕ, a ≠ b → κ' * (a : K) = lam' → κ' * (b : K) ≠ lam' := by
      intro a b hab ha hb
      have : κ' * ((a : K) - b) = 0 := by linear_combination ha - hb
      rcases mul_eq_zero.mp this with h | h
      · exact hκ' h
      · exact hab (by exact_mod_cast sub_eq_zero.mp h)
    obtain ⟨g, hg1, hg2, hgA, hgB⟩ : ∃ g : ℕ, u0 ≤ g ∧ g + 1 ≤ u0 + 3 ∧
        κ' * (g : K) ≠ lam' ∧ κ' * ((g + 1 : ℕ) : K) ≠ lam' := by
      by_cases hA : κ' * ((u0 + 2 : ℕ) : K) = lam' ∨ κ' * ((u0 + 3 : ℕ) : K) = lam'
      · refine ⟨u0, le_rfl, by omega, ?_, ?_⟩
        · rcases hA with h | h
          · exact hdist (u0 + 2) u0 (by omega) h
          · exact hdist (u0 + 3) u0 (by omega) h
        · rcases hA with h | h
          · exact hdist (u0 + 2) (u0 + 1) (by omega) h
          · exact hdist (u0 + 3) (u0 + 1) (by omega) h
      · push_neg at hA
        exact ⟨u0 + 2, by omega, by omega, hA.1, hA.2⟩
    have hWg := hWc g hg1 (by omega) hgA
    have hWg1 := hWc (g + 1) (by omega) (by omega) hgB
    have hkc : κ * c = κ' * c + α2 := by
      have := h1 g hg1 (by omega)
      rw [hWg, hWg1] at this
      linear_combination this
    refine ⟨rfl, c, hkc, ?_⟩
    have hfwd : ∀ m : ℕ, g + m ≤ u1 + 1 → W (g + m) = c := by
      intro m
      induction m with
      | zero => intro _; simpa using hWg
      | succ m ih =>
        intro hm
        have := h1 (g + m) (by omega) (by omega)
        rw [ih (by omega)] at this
        apply mul_left_cancel₀ hκ
        rw [show g + (m + 1) = g + m + 1 by omega, this]
        linear_combination -hkc
    have hbwd : ∀ m : ℕ, m ≤ g - u0 → W (g - m) = c := by
      intro m
      induction m with
      | zero => intro _; simpa using hWg
      | succ m ih =>
        intro hm
        have := h1 (g - (m + 1)) (by omega) (by omega)
        rw [show g - (m + 1) + 1 = g - m by omega, ih (by omega)] at this
        apply mul_left_cancel₀ hκ'
        linear_combination -this + hkc
    intro u hu1 hu2
    rcases Nat.lt_or_ge u g with h | h
    · have := hbwd (g - u) (by omega)
      rwa [show g - (g - u) = u by omega] at this
    · have := hfwd (u - g) (by omega)
      rwa [show g + (u - g) = u by omega] at this


/-- **The case `ξ = 0`, `θ = ι + 4`** (TeX 421–429), algebra: with `x_ι = g`, `x_θ = 1` and the other
`x_j = 0` (`ι < j ≤ ι + 6`), the moments `w_j` of `r₃` with `w_{j+1} = κ' w_j + μ x_j` and
`(j+1) w_{j+1} = λ' w_j + β x_j + γ x_{j+1}` (`ι ≤ j ≤ ι + 5`) force `μ = β = γ = 0` (excluded by the
eigenrow rule) or `g = 0` (excluded by the zero rule). -/
theorem dk_xi0_theta4_alg [CharZero K] {i0 : ℕ} {x w : ℕ → K} {κ' lam' μ β γ g : K}
    (hx0 : x i0 = g) (hx1 : x (i0 + 1) = 0) (hx2 : x (i0 + 2) = 0) (hx3 : x (i0 + 3) = 0)
    (hx4 : x (i0 + 4) = 1) (hx5 : x (i0 + 5) = 0) (hx6 : x (i0 + 6) = 0)
    (h1 : ∀ j, i0 ≤ j → j ≤ i0 + 5 → w (j + 1) = κ' * w j + μ * x j)
    (h2 : ∀ j, i0 ≤ j → j ≤ i0 + 5 →
      ((j : K) + 1) * w (j + 1) = lam' * w j + β * x j + γ * x (j + 1)) :
    (μ = 0 ∧ β = 0 ∧ γ = 0) ∨ g = 0 := by
  have a1 := h1 (i0 + 1) (by omega) (by omega)
  have b1 := h2 (i0 + 1) (by omega) (by omega)
  have a2 := h1 (i0 + 2) (by omega) (by omega)
  have b2 := h2 (i0 + 2) (by omega) (by omega)
  have a3 := h1 (i0 + 3) (by omega) (by omega)
  have b3 := h2 (i0 + 3) (by omega) (by omega)
  have a4 := h1 (i0 + 4) (by omega) (by omega)
  have b4 := h2 (i0 + 4) (by omega) (by omega)
  have a5 := h1 (i0 + 5) (by omega) le_rfl
  have b5 := h2 (i0 + 5) (by omega) le_rfl
  have a0 := h1 i0 le_rfl (by omega)
  have b0 := h2 i0 le_rfl (by omega)
  simp only [show i0 + 1 + 1 = i0 + 2 by omega, show i0 + 2 + 1 = i0 + 3 by omega,
    show i0 + 3 + 1 = i0 + 4 by omega, show i0 + 4 + 1 = i0 + 5 by omega,
    show i0 + 5 + 1 = i0 + 6 by omega] at a1 b1 a2 b2 a3 b3 a4 b4 a5 b5
  simp only [hx0, hx1, hx2, hx3, hx4, hx5, hx6] at a0 b0 a1 b1 a2 b2 a3 b3 a4 b4 a5 b5
  push_cast at b0 b1 b2 b3 b4 b5
  -- `w_{ι+2} = 0`
  have hw2 : w (i0 + 2) = 0 := by
    by_contra hne
    have hw1 : w (i0 + 1) ≠ 0 := fun h => hne (by rw [a1, h]; ring)
    have hk : κ' ≠ 0 := fun h => hne (by rw [a1, h]; ring)
    have e1 : (lam' - ((i0 : K) + 2) * κ') * w (i0 + 1) = 0 := by
      linear_combination -b1 + ((i0 : K) + 1 + 1) * a1
    have e2 : (lam' - ((i0 : K) + 3) * κ') * w (i0 + 2) = 0 := by
      linear_combination -b2 + ((i0 : K) + 2 + 1) * a2
    have f1 := sub_eq_zero.mp ((mul_eq_zero.mp e1).resolve_right hw1)
    have f2 := sub_eq_zero.mp ((mul_eq_zero.mp e2).resolve_right hne)
    exact hk (by linear_combination f1 - f2)
  have hw3 : w (i0 + 3) = 0 := by rw [a2, hw2]; ring
  have hw4 : w (i0 + 4) = 0 := by rw [a3, hw3]; ring
  have hγ : γ = 0 := by rw [hw4, hw3] at b3; linear_combination -b3
  have hw5 : w (i0 + 5) = μ := by rw [a4, hw4]; ring
  have hβ : β = ((i0 : K) + 5) * μ := by
    rw [hw5, hw4] at b4; linear_combination -b4
  by_cases hμ : μ = 0
  · left; exact ⟨hμ, by rw [hβ, hμ, mul_zero], hγ⟩
  right
  have hw6 : w (i0 + 6) = κ' * μ := by rw [a5, hw5]; ring
  have hl : lam' = ((i0 : K) + 6) * κ' := by
    rw [hw6, hw5] at b5
    have : (lam' - ((i0 : K) + 6) * κ') * μ = 0 := by linear_combination -b5
    exact sub_eq_zero.mp ((mul_eq_zero.mp this).resolve_right hμ)
  by_cases hk : κ' = 0
  · rw [hk] at a0 hl
    rw [hl, hβ] at b0
    rw [a0] at b0
    have : (4 : K) * (μ * g) = 0 := by linear_combination -b0
    have := (mul_eq_zero.mp this).resolve_left (by norm_num)
    exact (mul_eq_zero.mp this).resolve_left hμ
  · have hw1 : w (i0 + 1) = 0 := by
      have : κ' * w (i0 + 1) = 0 := by rw [hw2] at a1; linear_combination -a1
      exact (mul_eq_zero.mp this).resolve_left hk
    rw [hw1, hl, hβ] at b0
    rw [hw1] at a0
    have : μ * g = 0 := by linear_combination b0 - ((i0 : K) + 6) * a0
    exact (mul_eq_zero.mp this).resolve_left hμ

/-- **The case `ξ = 0`, `θ = ι + 3`, `K = 6`** (TeX 431–439), algebra: with `x_ι = g`, `x_θ = 1`, the
other `x_j = 0` (`ι < j ≤ ι + 6`), and `w_{j+1} = κ' w_j + μ x_j`,
`(j+1) w_{j+1} = λ' w_j + B x_j + γ x_{j+1}` (`ι ≤ j ≤ ι + 5`; `B` is the TeX's `β*`): either
`μ = B = γ = 0` (excluded by the eigenrow rule) or `κ' = λ' = 0`, `γ = 0`, `B = (θ+1) μ`, `g = 0`. -/
theorem dk_xi0_theta3_alg [CharZero K] {i0 : ℕ} {x w : ℕ → K} {κ' lam' μ B γ g : K}
    (hx0 : x i0 = g) (hx1 : x (i0 + 1) = 0) (hx2 : x (i0 + 2) = 0) (hx3 : x (i0 + 3) = 1)
    (hx4 : x (i0 + 4) = 0) (hx5 : x (i0 + 5) = 0) (hx6 : x (i0 + 6) = 0)
    (h1 : ∀ j, i0 ≤ j → j ≤ i0 + 5 → w (j + 1) = κ' * w j + μ * x j)
    (h2 : ∀ j, i0 ≤ j → j ≤ i0 + 5 →
      ((j : K) + 1) * w (j + 1) = lam' * w j + B * x j + γ * x (j + 1)) :
    (μ = 0 ∧ B = 0 ∧ γ = 0) ∨
      (κ' = 0 ∧ lam' = 0 ∧ γ = 0 ∧ B = ((i0 : K) + 4) * μ ∧ g = 0) := by
  have a0 := h1 i0 le_rfl (by omega)
  have b0 := h2 i0 le_rfl (by omega)
  have a1 := h1 (i0 + 1) (by omega) (by omega)
  have b1 := h2 (i0 + 1) (by omega) (by omega)
  have a2 := h1 (i0 + 2) (by omega) (by omega)
  have b2 := h2 (i0 + 2) (by omega) (by omega)
  have a3 := h1 (i0 + 3) (by omega) (by omega)
  have b3 := h2 (i0 + 3) (by omega) (by omega)
  have a4 := h1 (i0 + 4) (by omega) (by omega)
  have b4 := h2 (i0 + 4) (by omega) (by omega)
  have a5 := h1 (i0 + 5) (by omega) le_rfl
  have b5 := h2 (i0 + 5) (by omega) le_rfl
  simp only [show i0 + 1 + 1 = i0 + 2 by omega, show i0 + 2 + 1 = i0 + 3 by omega,
    show i0 + 3 + 1 = i0 + 4 by omega, show i0 + 4 + 1 = i0 + 5 by omega,
    show i0 + 5 + 1 = i0 + 6 by omega] at a1 b1 a2 b2 a3 b3 a4 b4 a5 b5
  simp only [hx0, hx1, hx2, hx3, hx4, hx5, hx6] at a0 b0 a1 b1 a2 b2 a3 b3 a4 b4 a5 b5
  push_cast at b0 b1 b2 b3 b4 b5
  -- `w_{θ+2} = 0`
  have hw5 : w (i0 + 5) = 0 := by
    by_contra hne
    have hw4 : w (i0 + 4) ≠ 0 := fun h => hne (by rw [a4, h]; ring)
    have hk : κ' ≠ 0 := fun h => hne (by rw [a4, h]; ring)
    have e1 : (lam' - ((i0 : K) + 5) * κ') * w (i0 + 4) = 0 := by
      linear_combination -b4 + ((i0 : K) + 4 + 1) * a4
    have e2 : (lam' - ((i0 : K) + 6) * κ') * w (i0 + 5) = 0 := by
      linear_combination -b5 + ((i0 : K) + 5 + 1) * a5
    have f1 := sub_eq_zero.mp ((mul_eq_zero.mp e1).resolve_right hw4)
    have f2 := sub_eq_zero.mp ((mul_eq_zero.mp e2).resolve_right hne)
    exact hk (by linear_combination f1 - f2)
  have hk4 : κ' * w (i0 + 4) = 0 := by rw [hw5] at a4; linear_combination -a4
  have hl4 : lam' * w (i0 + 4) = 0 := by rw [hw5] at b4; linear_combination -b4
  by_cases hkl : κ' = 0 ∧ lam' = 0
  · obtain ⟨hk, hl⟩ := hkl
    subst hk hl
    have hw3 : w (i0 + 3) = 0 := by rw [a2]; ring
    have hγ : γ = 0 := by rw [hw3] at b2; linear_combination -b2
    have hw4 : w (i0 + 4) = μ := by rw [a3]; ring
    have hB : B = ((i0 : K) + 4) * μ := by rw [hw4] at b3; linear_combination -b3
    have hw1 : w (i0 + 1) = μ * g := by rw [a0]; ring
    rw [hw1, hB] at b0
    have : (3 : K) * (μ * g) = 0 := by linear_combination -b0
    have hmg := (mul_eq_zero.mp this).resolve_left (by norm_num)
    rcases mul_eq_zero.mp hmg with hμ | hg
    · left; exact ⟨hμ, by rw [hB, hμ, mul_zero], hγ⟩
    · right; exact ⟨rfl, rfl, hγ, hB, hg⟩
  · left
    have hw4 : w (i0 + 4) = 0 := by
      by_contra h
      exact hkl ⟨(mul_eq_zero.mp hk4).resolve_right h, (mul_eq_zero.mp hl4).resolve_right h⟩
    rw [hw4] at a3 b3
    -- `μ = -κ' w_θ`, `B = -λ' w_θ`
    by_cases hw1 : w (i0 + 1) = 0
    · have hw2 : w (i0 + 2) = 0 := by rw [a1, hw1]; ring
      have hw3 : w (i0 + 3) = 0 := by rw [a2, hw2]; ring
      have hγ : γ = 0 := by rw [hw3, hw2] at b2; linear_combination -b2
      refine ⟨by rw [hw3] at a3; linear_combination -a3, by rw [hw3] at b3; linear_combination -b3, hγ⟩
    · exfalso
      have hl : lam' = ((i0 : K) + 2) * κ' := by
        rw [a1] at b1
        have : (lam' - ((i0 : K) + 2) * κ') * w (i0 + 1) = 0 := by linear_combination -b1
        exact sub_eq_zero.mp ((mul_eq_zero.mp this).resolve_right hw1)
      have hw3 : w (i0 + 3) = κ' ^ 2 * w (i0 + 1) := by rw [a2, a1]; ring
      have hμ : μ = -(κ' ^ 3 * w (i0 + 1)) := by rw [hw3] at a3; linear_combination -a3
      have hB : B = -(((i0 : K) + 2) * κ' ^ 3 * w (i0 + 1)) := by
        rw [hw3, hl] at b3; linear_combination -b3
      rw [hl, hB] at b0
      rw [hμ] at a0
      have : w (i0 + 1) = 0 := by linear_combination ((i0 : K) + 2) * a0 - b0
      exact hw1 this

/-- **eq. `eq:T` of `lem:twice`** (TeX 469–472), algebra: if
`(T+τ) ξ (ξ - κ - κT) = ξ₁ (T+1)(ξ - κT)` for three consecutive values `T₀, T₀+1, T₀+2` and `ξ ≠ 0`,
then `κ = 0`, `ξ₁ = ξ` and `τ = 1`. -/
theorem dk_twice_T_alg [CharZero K] {T0 τ ξ κ ξ1 : K} (hξ : ξ ≠ 0)
    (h : ∀ i : ℕ, i ≤ 2 →
      (T0 + i + τ) * ξ * (ξ - κ - κ * (T0 + i)) = ξ1 * (T0 + i + 1) * (ξ - κ * (T0 + i))) :
    κ = 0 ∧ ξ1 = ξ ∧ τ = 1 := by
  have P0 := h 0 (by norm_num)
  have P1 := h 1 (by norm_num)
  have P2 := h 2 le_rfl
  push_cast at P0 P1 P2
  have q2 : κ * (ξ1 - ξ) = 0 := by linear_combination (1 / 2 : K) * P0 - P1 + (1 / 2 : K) * P2
  have q1 : -κ * τ * ξ - κ * ξ + κ * ξ1 + ξ ^ 2 - ξ * ξ1 = 0 := by
    linear_combination (-T0 - 3 / 2) * P0 + (2 * T0 + 2) * P1 + (-T0 - 1 / 2) * P2
  have q0 : -ξ * (κ * τ - τ * ξ + ξ1) = 0 := by
    linear_combination (T0 ^ 2 / 2 + 3 * T0 / 2 + 1) * P0 + (T0 * (-T0 - 2)) * P1 +
      (T0 * (T0 + 1) / 2) * P2
  by_cases hκ : κ = 0
  · subst hκ
    have h1 : ξ * (ξ - ξ1) = 0 := by linear_combination q1
    have hξ1 : ξ = ξ1 := sub_eq_zero.mp ((mul_eq_zero.mp h1).resolve_left hξ)
    subst hξ1
    have h0 : ξ * (ξ * (τ - 1)) = 0 := by linear_combination q0
    have := (mul_eq_zero.mp ((mul_eq_zero.mp h0).resolve_left hξ)).resolve_left hξ
    exact ⟨rfl, rfl, sub_eq_zero.mp this⟩
  · exfalso
    have hξ1 : ξ = ξ1 := (sub_eq_zero.mp ((mul_eq_zero.mp q2).resolve_left hκ)).symm
    subst hξ1
    have h1 : κ * ξ * τ = 0 := by linear_combination -q1
    have hτ : τ = 0 := (mul_eq_zero.mp h1).resolve_left (mul_ne_zero hκ hξ)
    subst hτ
    have : ξ ^ 2 = 0 := by linear_combination -q0
    exact hξ (pow_eq_zero_iff (n := 2) (by norm_num) |>.mp this)

/-- `N(T)` of `lem:step` for `M = 1` (TeX 346): `(β₀ - (σ+1)μ - μT) T + β₁ ξ`. -/
def dkN (μ β0 β1 ξ σ T : K) : K := (β0 - (σ + 1) * μ - μ * T) * T + β1 * ξ

/-- The polynomial of eq. `eq:N` for `M = 1` (TeX 353), `e = (σ+1)κ' - λ'`. -/
def dkE (κ' lam' μ β0 β1 ξ σ T : K) : K :=
  ξ * dkN μ β0 β1 ξ σ (T + 1) * (κ' * T + ((σ + 1) * κ' - lam')) -
    (κ' * dkN μ β0 β1 ξ σ T + μ * T * (κ' * T + ((σ + 1) * κ' - lam'))) * (T + 1) *
      (κ' * T + κ' + ((σ + 1) * κ' - lam'))

/-- **`lem:step` for `M = 1`, no zero `X_j`** (TeX 333–385): sequences with
`(j - σ) X_{j+1} = ξ X_j`, `v_{j+1} = κ' v_j + μ X_j` and
`((j+1)κ' - λ') v_j = β₀ X_j + β₁ X_{j+1} - (j+1) μ X_j` on five consecutive indices give
`κ' = 0`, `μ ≠ 0`, `λ' = ξ`, `β₁ = 0`, `β₀ = (σ+2) μ`, unless `μ = β₀ = β₁ = 0` (excluded by the
eigenrow rule). Certificates: finite differences, cofactors from Singular `lift`. -/
theorem dk_step1_alg [CharZero K] {jl : ℕ} {X v : ℕ → K} {κ' lam' μ β0 β1 ξ σ : K}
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
    have B0 : ((j:K) - σ) * (κ' * ((j:K) - σ) + ((σ + 1) * κ' - lam')) * v j = dkN μ β0 β1 ξ σ ((j:K) - σ) * X j := by
      simp only [dkN]; linear_combination ((j:K) - σ) * hbj + β1 * hcj
    have B1 : (((j:K) - σ) + 1) * (κ' * ((j:K) - σ) + κ' + ((σ + 1) * κ' - lam')) * v (j + 1) =
        dkN μ β0 β1 ξ σ (((j:K) - σ) + 1) * X (j + 1) := by
      simp only [dkN]; linear_combination (((j:K) - σ) + 1) * hbj1 + β1 * hcj1
    have : dkE κ' lam' μ β0 β1 ξ σ ((j:K) - σ) * X j = 0 := by
      simp only [dkE]
      linear_combination (-(κ' * ((j:K) - σ) + ((σ + 1) * κ' - lam')) * dkN μ β0 β1 ξ σ (((j:K) - σ) + 1)) * hcj -
        ((κ' * ((j:K) - σ) + ((σ + 1) * κ' - lam')) * ((j:K) - σ)) * B1 +
        ((κ' * ((j:K) - σ) + ((σ + 1) * κ' - lam')) * ((j:K) - σ) * (((j:K) - σ) + 1) * (κ' * ((j:K) - σ) + κ' + ((σ + 1) * κ' - lam'))) * haj +
        ((((j:K) - σ) + 1) * (κ' * ((j:K) - σ) + κ' + ((σ + 1) * κ' - lam')) * κ') * B0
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
        ξ * ((j:K) - σ) * (β0 - (σ + 1) * μ - μ * ((j:K) - σ)) + ξ ^ 2 * β1 + lam' * μ * ((j:K) - σ) * (((j:K) - σ) - 1) = 0 := by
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
    have hc0 : ξ ^ 2 * β1 = 0 := by linear_combination ((jl:K)^2/2 - (jl:K)*σ + 5*(jl:K)/2 + σ^2/2 - 5*σ/2 + 3) * F1 + (-(jl:K)^2 + 2*(jl:K)*σ - 4*(jl:K) - σ^2 + 4*σ - 3) * F2 + ((jl:K)^2/2 - (jl:K)*σ + 3*(jl:K)/2 + σ^2/2 - 3*σ/2 + 1) * F3
    have hc1 : ξ * (β0 - (σ + 1) * μ) - lam' * μ = 0 := by linear_combination (-(jl:K) + σ - 5/2) * F1 + (2*(jl:K) - 2*σ + 4) * F2 + (-(jl:K) + σ - 3/2) * F3
    have hc2 : μ * (lam' - ξ) = 0 := by linear_combination (1/2) * F1 + (-1) * F2 + (1/2) * F3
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
    have hm : κ' ^ 2 * μ * ξ ^ 3 = 0 := by linear_combination ((jl:K)^3*κ'^3/6 + 2*(jl:K)^2*κ'^3 - (jl:K)^2*κ'^2*lam'/2 + 47*(jl:K)*κ'^3/6 - 4*(jl:K)*κ'^2*lam' - (jl:K)*κ'^2*ξ/2 + (jl:K)*κ'*lam'^2/2 + 10*κ'^3 - 47*κ'^2*lam'/6 + κ'^2*σ*ξ/6 - 5*κ'^2*ξ/3 + 2*κ'*lam'^2 + κ'*lam'*ξ/3 + κ'*ξ^2/6 - lam'^3/6) * E0 + (-(jl:K)^3*κ'^3/2 - 11*(jl:K)^2*κ'^3/2 + 3*(jl:K)^2*κ'^2*lam'/2 - 19*(jl:K)*κ'^3 + 11*(jl:K)*κ'^2*lam' + 3*(jl:K)*κ'^2*ξ/2 - 3*(jl:K)*κ'*lam'^2/2 - 20*κ'^3 + 19*κ'^2*lam' - κ'^2*σ*ξ/2 + 9*κ'^2*ξ/2 - 11*κ'*lam'^2/2 - κ'*lam'*ξ - κ'*ξ^2/2 + lam'^3/2) * E1 + ((jl:K)^3*κ'^3/2 + 5*(jl:K)^2*κ'^3 - 3*(jl:K)^2*κ'^2*lam'/2 + 31*(jl:K)*κ'^3/2 - 10*(jl:K)*κ'^2*lam' - 3*(jl:K)*κ'^2*ξ/2 + 3*(jl:K)*κ'*lam'^2/2 + 15*κ'^3 - 31*κ'^2*lam'/2 + κ'^2*σ*ξ/2 - 4*κ'^2*ξ + 5*κ'*lam'^2 + κ'*lam'*ξ + κ'*ξ^2/2 - lam'^3/2) * E2 + (-(jl:K)^3*κ'^3/6 - 3*(jl:K)^2*κ'^3/2 + (jl:K)^2*κ'^2*lam'/2 - 13*(jl:K)*κ'^3/3 + 3*(jl:K)*κ'^2*lam' + (jl:K)*κ'^2*ξ/2 - (jl:K)*κ'*lam'^2/2 - 4*κ'^3 + 13*κ'^2*lam'/3 - κ'^2*σ*ξ/6 + 7*κ'^2*ξ/6 - 3*κ'*lam'^2/2 - κ'*lam'*ξ/3 - κ'*ξ^2/6 + lam'^3/6) * E3
    have hμ : μ = 0 := by
      rcases mul_eq_zero.mp hm with h | h
      · exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 2 hκ')
      · exact absurd (pow_eq_zero_iff (n := 3) (by norm_num) |>.mp h) hξ
    have hb0 : κ' ^ 2 * β0 * ξ ^ 3 = 0 := by linear_combination ((jl:K)^3*κ'^3*σ/6 + 2*(jl:K)^2*κ'^3*σ - (jl:K)^2*κ'^2*lam'*σ/2 - (jl:K)^2*κ'^2*ξ/2 + 47*(jl:K)*κ'^3*σ/6 - 4*(jl:K)*κ'^2*lam'*σ - 7*(jl:K)*κ'^2*ξ/2 + (jl:K)*κ'*lam'^2*σ/2 + (jl:K)*κ'*lam'*ξ/2 + (jl:K)*κ'*ξ^2/2 + 10*κ'^3*σ - 47*κ'^2*lam'*σ/6 - 6*κ'^2*ξ + 2*κ'*lam'^2*σ + κ'*lam'*σ*ξ/6 + 11*κ'*lam'*ξ/6 - κ'*σ*ξ^2/6 + 5*κ'*ξ^2/3 - lam'^3*σ/6 - lam'^2*ξ/6 - lam'*ξ^2/6) * E0 + (-(jl:K)^3*κ'^3*σ/2 - 11*(jl:K)^2*κ'^3*σ/2 + 3*(jl:K)^2*κ'^2*lam'*σ/2 + 3*(jl:K)^2*κ'^2*ξ/2 - 19*(jl:K)*κ'^3*σ + 11*(jl:K)*κ'^2*lam'*σ + 19*(jl:K)*κ'^2*ξ/2 - 3*(jl:K)*κ'*lam'^2*σ/2 - 3*(jl:K)*κ'*lam'*ξ/2 - 3*(jl:K)*κ'*ξ^2/2 - 20*κ'^3*σ + 19*κ'^2*lam'*σ + 14*κ'^2*ξ - 11*κ'*lam'^2*σ/2 - κ'*lam'*σ*ξ/2 - 5*κ'*lam'*ξ + κ'*σ*ξ^2/2 - 9*κ'*ξ^2/2 + lam'^3*σ/2 + lam'^2*ξ/2 + lam'*ξ^2/2) * E1 + ((jl:K)^3*κ'^3*σ/2 + 5*(jl:K)^2*κ'^3*σ - 3*(jl:K)^2*κ'^2*lam'*σ/2 - 3*(jl:K)^2*κ'^2*ξ/2 + 31*(jl:K)*κ'^3*σ/2 - 10*(jl:K)*κ'^2*lam'*σ - 17*(jl:K)*κ'^2*ξ/2 + 3*(jl:K)*κ'*lam'^2*σ/2 + 3*(jl:K)*κ'*lam'*ξ/2 + 3*(jl:K)*κ'*ξ^2/2 + 15*κ'^3*σ - 31*κ'^2*lam'*σ/2 - 11*κ'^2*ξ + 5*κ'*lam'^2*σ + κ'*lam'*σ*ξ/2 + 9*κ'*lam'*ξ/2 - κ'*σ*ξ^2/2 + 4*κ'*ξ^2 - lam'^3*σ/2 - lam'^2*ξ/2 - lam'*ξ^2/2) * E2 + (-(jl:K)^3*κ'^3*σ/6 - 3*(jl:K)^2*κ'^3*σ/2 + (jl:K)^2*κ'^2*lam'*σ/2 + (jl:K)^2*κ'^2*ξ/2 - 13*(jl:K)*κ'^3*σ/3 + 3*(jl:K)*κ'^2*lam'*σ + 5*(jl:K)*κ'^2*ξ/2 - (jl:K)*κ'*lam'^2*σ/2 - (jl:K)*κ'*lam'*ξ/2 - (jl:K)*κ'*ξ^2/2 - 4*κ'^3*σ + 13*κ'^2*lam'*σ/3 + 3*κ'^2*ξ - 3*κ'*lam'^2*σ/2 - κ'*lam'*σ*ξ/6 - 4*κ'*lam'*ξ/3 + κ'*σ*ξ^2/6 - 7*κ'*ξ^2/6 + lam'^3*σ/6 + lam'^2*ξ/6 + lam'*ξ^2/6) * E3
    have hβ0 : β0 = 0 := by
      rcases mul_eq_zero.mp hb0 with h | h
      · exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 2 hκ')
      · exact absurd (pow_eq_zero_iff (n := 3) (by norm_num) |>.mp h) hξ
    subst hμ hβ0
    have hb1 : κ' ^ 2 * ξ * β1 = 0 := by linear_combination (-(jl:K)/2 + σ/2 - 1) * E0 + (3*(jl:K)/2 - 3*σ/2 + 5/2) * E1 + (-3*(jl:K)/2 + 3*σ/2 - 2) * E2 + ((jl:K)/2 - σ/2 + 1/2) * E3
    have hβ1 : β1 = 0 := (mul_eq_zero.mp hb1).resolve_left (mul_ne_zero (pow_ne_zero 2 hκ') hξ)
    exact heig ⟨rfl, rfl, hβ1⟩

end RKShort

end
