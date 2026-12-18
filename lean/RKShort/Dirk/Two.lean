import RKShort.Dirk.Rows
import RKShort.Dirk.Alg

/-!
# Growth by at least two: the case `α = 0` (TeX 298–320)

Blueprint: `lean/notes/dirk/blueprint.md`, step F. Helper prefix `dk_`.

* `IsMinimal.dk_alpha_ne`: in the situation of Section 4 with `K = k + 1 - ι ≥ 5`, the coefficient
  `α` of `r₁` in `r₂ A` (on the relevant stages) is not zero. (TeX: "This case is impossible already
  for `K ≥ 5`.")
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace DTab

variable {n p : ℕ}

theorem dk_sum_single0 (β : Fin 5 → K) (r : Fin 5 → Fin n → K) (hβ : ∀ s : Fin 5, 1 ≤ (s : ℕ) → β s = 0) :
    ∑ s, β s • r s = β 0 • r 0 := by
  rw [Finset.sum_eq_single 0]
  · intro s _ hs
    rw [hβ s (by have : (s : ℕ) ≠ 0 := fun h => hs (Fin.ext h); omega), zero_smul]
  · intro h; exact absurd (Finset.mem_univ _) h

theorem dk_sum_single01 (β : Fin 5 → K) (r : Fin 5 → Fin n → K)
    (hβ : ∀ s : Fin 5, 2 ≤ (s : ℕ) → β s = 0) :
    ∑ s, β s • r s = β 0 • r 0 + β 1 • r 1 := by
  rw [Fin.sum_univ_five, hβ 2 (by decide), hβ 3 (by decide), hβ 4 (by decide)]
  simp

theorem dk_restr_apply {s0 : ℕ} (v : Fin n → K) (i : Fin n) (hi : s0 ≤ (i : ℕ)) :
    restrFrom s0 v i = v i := by
  simp [restrFrom, not_lt.mpr hi]

/-- **The case `α = 0` is impossible for `K ≥ 5`** (TeX 298–320). -/
theorem IsMinimal.dk_alpha_ne [CharZero K] {T : DTab K n} (hT : T.IsMinimal p)
    (hN : T.Normalized) (hp : 9 ≤ p) {k : ℕ} (hk1 : T.iota + 4 ≤ k) (hk2 : k + 6 ≤ p)
    (hF : T.F k ≠ ⊥) (hd : finrank K (T.F (k + 1)) = finrank K (T.F k) + 1)
    (hn : T.iota + finrank K (T.F k) + 5 ≤ n) (r : Fin 5 → Fin n → K)
    (hend : ∀ i : Fin 5, ∀ j : Fin n, T.iota + finrank K (T.F k) + (i : ℕ) < j → r i j = 0)
    (hne : ∀ i : Fin 5, ∃ j : Fin n, (j : ℕ) = T.iota + finrank K (T.F k) + i ∧ r i j ≠ 0)
    (hrel : ∀ i : Fin 5, T.Relevant (r i))
    (horth0 : ∀ x ∈ T.F k, r 0 ⬝ᵥ x = 0)
    (horth : ∀ i : Fin 5, 1 ≤ (i : ℕ) → ∀ x ∈ T.F (k + 1), r i ⬝ᵥ x = 0)
    (κ α : K) (hA1 : restrFrom T.iota (r 1 ᵥ* T.A) = κ • r 1 + α • r 0) : α ≠ 0 := by
  intro hα
  subst hα
  set d := finrank K (T.F k) with hdd
  have hι := T.iota_le_one
  -- the `C` relation of `r 1`
  obtain ⟨-, ⟨γ, hγ, hC1⟩⟩ := hT.dk_ladder hN (by omega) (by omega) hd r hend hne hrel horth0 horth
    1 (by decide) (by simp; omega)
  rw [dk_sum_single0 γ r (fun s hs => hγ s (by simpa using hs))] at hC1
  set lam := T.c ⟨T.iota + d + ((1 : Fin 5) : ℕ), by simp; omega⟩
  set θ := γ 0
  have hr1F := horth 1 (by decide)
  have hr2F := horth 2 (by decide)
  -- `θ ≠ 0` by the eigenrow rule
  have hθ : θ ≠ 0 := by
    intro h0
    obtain ⟨j1, hj1, hr1j⟩ := hne 1
    refine hr1j (congrFun (hT.row_eigen hN (κ := κ) (l := lam) (hrel 1)
      (fun x hx => hr1F x (T.F_mono (by omega) hx)) (fun i hi => ?_) (fun i hi => ?_)) j1)
    · have := congrFun hA1 i
      rw [dk_restr_apply _ i hi] at this
      rw [this]; simp
    · have := congrFun hC1 i
      rw [this, h0]; simp
  -- moments of `r 1` and `r 0`
  set x : ℕ → K := fun j => T.nu (r 1) j with hx
  set a : ℕ → K := fun j => T.nu (r 0) j with ha
  have hrec : ∀ j, T.iota ≤ j → j ≤ k →
      x (j + 1) = κ * x j ∧ ((j : K) + 1) * x (j + 1) = lam * x j + θ * a j := by
    intro j hj1 hj2
    have := dk_nu_rec hN hr1F hA1 hC1 hj1 hj2
    simp only [nu_smul, zero_mul, add_zero] at this
    exact this
  have hzero : ∀ l, T.iota ≤ l → l + 2 ≤ k → ¬ (a l = 0 ∧ a (l + 1) = 0 ∧ a (l + 2) = 0) := by
    intro l hl1 hl2 ⟨h0, h1, h2⟩
    obtain ⟨j0, hj0, hr0⟩ := hne 0
    have hnu : ∀ m, a m = 0 → r 0 ⬝ᵥ (T.C ^ m *ᵥ T.η) = 0 := fun m hm => by
      simp only [ha, nu] at hm
      exact (div_eq_zero_iff.mp hm).resolve_right (Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero m))
    exact hT.zero_rule hN hp (by omega) hk2 hF hd (fun j hj => hend 0 j (by simpa using hj))
      ⟨j0, by simpa using hj0, hr0⟩ horth0 hl1 hl2 ⟨hnu _ h0, hnu _ h1, hnu _ h2⟩
  obtain ⟨hκ, hxι, hpow, hax⟩ := dk_rtwo_a (fun j h1 h2 => (hrec j h1 h2).1)
    (fun j h1 h2 => (hrec j h1 h2).2) hzero (by omega) hθ
  have hxne : ∀ j, T.iota ≤ j → j ≤ k + 1 → x j ≠ 0 := fun j h1 h2 => by
    rw [hpow j h1 h2]; exact mul_ne_zero (pow_ne_zero _ hκ) hxι
  -- the row `r 2`
  obtain ⟨⟨β', hβ', hA2⟩, ⟨γ', hγ', hC2⟩⟩ :=
    hT.dk_ladder hN (by omega) (by omega) hd r hend hne hrel horth0 horth 2 (by decide)
      (by simp; omega)
  rw [dk_sum_single01 β' r (fun s hs => hβ' s (by simpa using hs))] at hA2
  rw [dk_sum_single01 γ' r (fun s hs => hγ' s (by simpa using hs))] at hC2
  set κ' := T.A ⟨T.iota + d + ((2 : Fin 5) : ℕ), by simp; omega⟩
    ⟨T.iota + d + ((2 : Fin 5) : ℕ), by simp; omega⟩
  set lam' := T.c ⟨T.iota + d + ((2 : Fin 5) : ℕ), by simp; omega⟩
  set w : ℕ → K := fun j => T.nu (r 2) j with hw
  have hrec2 : ∀ j, T.iota ≤ j → j ≤ k →
      w (j + 1) = κ' * w j + (β' 0 * a j + β' 1 * x j) ∧
      ((j : K) + 1) * w (j + 1) = lam' * w j + (γ' 0 * a j + γ' 1 * x j) := by
    intro j hj1 hj2
    have := dk_nu_rec hN hr2F hA2 hC2 hj1 hj2
    simp only [nu_add, nu_smul] at this
    exact this
  -- `W(u) = w_{u-1} / x_{u-1}` satisfies the hypotheses of `dk_alpha0_alg`
  set W : ℕ → K := fun u => w (u - 1) / x (u - 1) with hW
  have hW1 : ∀ u : ℕ, T.iota + 1 ≤ u → u ≤ k + 1 →
      κ * W (u + 1) = κ' * W u + (β' 0 / θ * ((u : K) * κ - lam) + β' 1) := by
    intro u hu1 hu2
    obtain ⟨j, rfl⟩ : ∃ j, u = j + 1 := ⟨u - 1, by omega⟩
    have e1 := (hrec2 j (by omega) (by omega)).1
    have ex := (hrec j (by omega) (by omega)).1
    have e2 := hax j (by omega) (by omega)
    have hxj := hxne j (by omega) (by omega)
    simp only [hW, Nat.add_sub_cancel]
    rw [ex, e1, show a j = (((j : K) + 1) * κ - lam) * x j / θ by
      rw [eq_div_iff hθ]; linear_combination e2]
    field_simp
    push_cast
    ring
  have hW2 : ∀ u : ℕ, T.iota + 1 ≤ u → u ≤ k + 1 →
      (κ' * (u : K) - lam') * W u =
        (γ' 0 / θ - β' 0 / θ * u) * ((u : K) * κ - lam) + γ' 1 - β' 1 * u := by
    intro u hu1 hu2
    obtain ⟨j, rfl⟩ : ∃ j, u = j + 1 := ⟨u - 1, by omega⟩
    have e1 := (hrec2 j (by omega) (by omega)).1
    have e1' := (hrec2 j (by omega) (by omega)).2
    have e2 := hax j (by omega) (by omega)
    have hxj := hxne j (by omega) (by omega)
    have e3 : (((j : K) + 1) * κ' - lam') * w j =
        (γ' 0 - ((j : K) + 1) * β' 0) * a j + (γ' 1 - ((j : K) + 1) * β' 1) * x j := by
      linear_combination e1' - ((j : K) + 1) * e1
    simp only [hW, Nat.add_sub_cancel]
    push_cast
    rw [show (κ' * ((j : K) + 1) - lam') * (w j / x j) =
      ((((j : K) + 1) * κ' - lam') * w j) / x j by ring, e3,
      show a j = (((j : K) + 1) * κ - lam) * x j / θ by
        rw [eq_div_iff hθ]; linear_combination e2]
    field_simp
    ring
  obtain ⟨hα1, c, hkc, hWc⟩ := dk_alpha0_alg (u0 := T.iota + 1) (u1 := k + 1) hκ (by omega)
    hW1 hW2
  have hβ0 : β' 0 = 0 := by
    have := hα1; rwa [div_eq_zero_iff, or_iff_left hθ] at this
  have hwc : ∀ j, T.iota + 1 ≤ j → j ≤ k + 1 → w j = c * x j := by
    intro j hj1 hj2
    have := hWc (j + 1) (by omega) (by omega)
    simp only [hW, Nat.add_sub_cancel] at this
    rw [div_eq_iff (hxne j (by omega) hj2)] at this
    exact this
  -- `P = γ'₀ - cθ` and `Q = γ'₁ + c(λ' - λ)` vanish
  have hPQ : ∀ j, T.iota + 1 ≤ j → j ≤ k →
      (γ' 0 - c * θ) * (((j : K) + 1) * κ - lam) + θ * (γ' 1 + c * (lam' - lam)) = 0 := by
    intro j hj1 hj2
    have e1' := (hrec2 j (by omega) (by omega)).2
    have f2 := (hrec j (by omega) (by omega)).2
    have e2 := hax j (by omega) (by omega)
    rw [hwc j hj1 (by omega), hwc (j + 1) (by omega) (by omega)] at e1'
    have h0 : (γ' 0 - c * θ) * a j + (γ' 1 + c * (lam' - lam)) * x j = 0 := by
      linear_combination -e1' + c * f2
    have h1 : ((γ' 0 - c * θ) * (((j : K) + 1) * κ - lam) +
        θ * (γ' 1 + c * (lam' - lam))) * x j = 0 := by
      linear_combination θ * h0 - (γ' 0 - c * θ) * e2
    exact (mul_eq_zero.mp h1).resolve_right (hxne j (by omega) (by omega))
  have hP0 : γ' 0 - c * θ = 0 := by
    have q1 := hPQ (T.iota + 1) le_rfl (by omega)
    have q2 := hPQ (T.iota + 2) (by omega) (by omega)
    push_cast at q1 q2
    have : (γ' 0 - c * θ) * κ = 0 := by linear_combination q2 - q1
    exact (mul_eq_zero.mp this).resolve_right hκ
  have hQ0 : γ' 1 + c * (lam' - lam) = 0 := by
    have q1 := hPQ (T.iota + 1) le_rfl (by omega)
    rw [hP0, zero_mul, zero_add] at q1
    exact (mul_eq_zero.mp q1).resolve_left hθ
  -- the eigenrow `r = r 2 - c r 1`
  have hr := hT.row_eigen hN (u := r 2 - c • r 1) (κ := κ') (l := lam')
    (fun i hi => by rw [Pi.sub_apply, Pi.smul_apply, hrel 2 i hi, hrel 1 i hi]; simp)
    (fun x hx => by
      rw [sub_dotProduct, smul_dotProduct, hr2F x (T.F_mono (by omega) hx),
        hr1F x (T.F_mono (by omega) hx), smul_zero, sub_zero])
    (fun i hi => by
      have a2 := congrFun hA2 i
      have a1 := congrFun hA1 i
      rw [dk_restr_apply _ i hi] at a1 a2
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at a1 a2
      rw [sub_vecMul, smul_vecMul, Pi.sub_apply, Pi.smul_apply, smul_eq_mul, a1, a2, hβ0,
        Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
      linear_combination -(r 1 i) * hkc)
    (fun i hi => by
      have c2 := congrFun hC2 i
      have c1 := congrFun hC1 i
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at c1 c2
      rw [sub_vecMul, smul_vecMul, Pi.sub_apply, Pi.smul_apply, smul_eq_mul, c1, c2,
        Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
      linear_combination (r 0 i) * hP0 + (r 1 i) * hQ0)
  obtain ⟨j2, hj2, hr2j⟩ := hne 2
  have := congrFun hr j2
  rw [Pi.sub_apply, Pi.smul_apply, hend 1 j2 (by simp at hj2 ⊢; omega), smul_zero, sub_zero,
    Pi.zero_apply] at this
  exact hr2j this

end DTab

end RKShort

end
