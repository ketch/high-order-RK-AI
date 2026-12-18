import RKShort.Dirk.Ladder

/-!
# Row-level tools of Section 4 (TeX 215–238)

Blueprint: `lean/notes/dirk/blueprint.md`, step F ("row-level tools"). Helper prefix `dk_`.

* `dk_ladder_span` (eq. `eq:ladder`, TeX 215–222): a relevant row that annihilates `F_k` and
  ends at or before the end of `r i` is a combination of `r 0, …, r i`. Applied to
  `r_i (A - κ_i)` and `r_i (C - λ_i)` this is `eq:ladder`.
* `dk_shift_A`, `dk_shift_C` (eq. `eq:shift`, TeX 230–233), in unnormalized form: for a row `r`
  orthogonal to `F_{k+1}` and `j ≤ k`, `(j+1) · r A C^j η = r C^{j+1} η` and
  `r C · C^j η = r C^{j+1} η`.
* `dk_diag_entry` (the diagonal rule, TeX 226): the entry of `u (C - λ)` at `i` is `u_i (c_i - λ)`.
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace DTab

variable {n p : ℕ}

/-- **eq. `eq:shift`, `A`** (TeX 230–233): `(j+1) r A C^j η = r C^{j+1} η` for `r ⊥ F_{k+1}`,
`j ≤ k`. -/
theorem dk_shift_A [CharZero K] (T : DTab K n) {k : ℕ} {r : Fin n → K}
    (hr : ∀ x ∈ T.F (k + 1), r ⬝ᵥ x = 0) {j : ℕ} (hj : j ≤ k) :
    ((j : K) + 1) * (r ⬝ᵥ (T.A *ᵥ (T.C ^ j *ᵥ T.η))) = r ⬝ᵥ (T.C ^ (j + 1) *ᵥ T.η) := by
  have := hr _ (T.F_mono (by omega) (T.resid_mem_F j))
  rw [dotProduct_sub, dotProduct_smul, smul_eq_mul, sub_eq_zero] at this
  exact this

/-- **eq. `eq:shift`, `C`**: `(r C) C^j η = r C^{j+1} η`. -/
theorem dk_shift_C (T : DTab K n) (r : Fin n → K) (j : ℕ) :
    (r ᵥ* T.C) ⬝ᵥ (T.C ^ j *ᵥ T.η) = r ⬝ᵥ (T.C ^ (j + 1) *ᵥ T.η) := by
  rw [← dotProduct_mulVec, mulVec_mulVec, ← pow_succ']

/-- **The diagonal rule** (TeX 226): `(u (C - λ))_i = u_i (c_i - λ)`. -/
theorem dk_diag_entry (T : DTab K n) (u : Fin n → K) (l : K) (i : Fin n) :
    (u ᵥ* (T.C - l • 1)) i = u i * (T.c i - l) := by
  rw [dk_vecMul_sub_apply, T.vecMul_C]; ring

/-- Moments of `r A` on the relevant stages (eq. `eq:shift`, TeX 232, unnormalized):
`(j+1) · (r A)|_rel · C^j η = r C^{j+1} η` for `r ⊥ F_{k+1}` and `ι ≤ j ≤ k`. -/
theorem dk_moment_A [CharZero K] {T : DTab K n} (hN : T.Normalized) {k : ℕ} {r : Fin n → K}
    (hr : ∀ x ∈ T.F (k + 1), r ⬝ᵥ x = 0) {j : ℕ} (hj1 : T.iota ≤ j) (hj : j ≤ k) :
    ((j : K) + 1) * (restrFrom T.iota (r ᵥ* T.A) ⬝ᵥ (T.C ^ j *ᵥ T.η)) =
      r ⬝ᵥ (T.C ^ (j + 1) *ᵥ T.η) := by
  have hv : ∀ i : Fin n, (i : ℕ) < T.iota → (T.C ^ j *ᵥ T.η) i = 0 := by
    intro i hi
    cases j with
    | zero => omega
    | succ j => rw [pow_succ', ← mulVec_mulVec]; exact dk_vanish_C hN _ i hi
  rw [two_restrFrom_dot _ hv, ← dotProduct_mulVec]
  exact T.dk_shift_A hr hj

/-- Moments of `r C` on the relevant stages: `(r C)|_rel · C^j η = r C^{j+1} η` for `j ≥ ι`. -/
theorem dk_moment_C {T : DTab K n} (hN : T.Normalized) (r : Fin n → K) {j : ℕ}
    (hj1 : T.iota ≤ j) :
    restrFrom T.iota (r ᵥ* T.C) ⬝ᵥ (T.C ^ j *ᵥ T.η) = r ⬝ᵥ (T.C ^ (j + 1) *ᵥ T.η) := by
  have hv : ∀ i : Fin n, (i : ℕ) < T.iota → (T.C ^ j *ᵥ T.η) i = 0 := by
    intro i hi
    cases j with
    | zero => omega
    | succ j => rw [pow_succ', ← mulVec_mulVec]; exact dk_vanish_C hN _ i hi
  rw [two_restrFrom_dot _ hv]
  exact T.dk_shift_C r j


/-- The normalized moment `ν_j(y) = y C^j η / j!` (TeX 230). -/
def nu (T : DTab K n) (y : Fin n → K) (j : ℕ) : K := (y ⬝ᵥ (T.C ^ j *ᵥ T.η)) / (j.factorial : K)

theorem nu_add (T : DTab K n) (y z : Fin n → K) (j : ℕ) : T.nu (y + z) j = T.nu y j + T.nu z j := by
  simp only [nu, add_dotProduct, add_div]

theorem nu_smul (T : DTab K n) (a : K) (y : Fin n → K) (j : ℕ) : T.nu (a • y) j = a * T.nu y j := by
  simp only [nu, smul_dotProduct, smul_eq_mul, mul_div_assoc]

theorem nu_sum (T : DTab K n) {m : ℕ} (β : Fin m → K) (y : Fin m → Fin n → K) (j : ℕ) :
    T.nu (∑ s, β s • y s) j = ∑ s, β s * T.nu (y s) j := by
  simp only [nu, sum_dotProduct, smul_dotProduct, smul_eq_mul, Finset.sum_div, mul_div_assoc]

/-- **eq. `eq:shift` in normalized form** (TeX 232): if `r ⊥ F_{k+1}`, `(r A)|_rel = κ r + v` and
`r C = λ r + v'`, then `ν_{j+1}(r) = κ ν_j(r) + ν_j(v)` and `(j+1) ν_{j+1}(r) = λ ν_j(r) + ν_j(v')`
for `ι ≤ j ≤ k`. -/
theorem dk_nu_rec [CharZero K] {T : DTab K n} (hN : T.Normalized) {k : ℕ} {r v v' : Fin n → K}
    {κ l : K} (hr : ∀ x ∈ T.F (k + 1), r ⬝ᵥ x = 0)
    (hA : restrFrom T.iota (r ᵥ* T.A) = κ • r + v) (hC : r ᵥ* T.C = l • r + v') {j : ℕ}
    (hj1 : T.iota ≤ j) (hj : j ≤ k) :
    T.nu r (j + 1) = κ * T.nu r j + T.nu v j ∧
      ((j : K) + 1) * T.nu r (j + 1) = l * T.nu r j + T.nu v' j := by
  have hf : (j.factorial : K) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero j)
  have hj1' : ((j : K) + 1) ≠ 0 := Nat.cast_add_one_ne_zero j
  have hfs : ((j + 1).factorial : K) = ((j : K) + 1) * (j.factorial : K) := by
    rw [Nat.factorial_succ]; push_cast; ring
  have h1 := dk_moment_A hN hr hj1 hj
  rw [hA, add_dotProduct, smul_dotProduct, smul_eq_mul] at h1
  have h2 := T.dk_shift_C r j
  rw [hC, add_dotProduct, smul_dotProduct, smul_eq_mul] at h2
  simp only [nu]
  rw [hfs]
  constructor
  · field_simp
    linear_combination -h1
  · field_simp
    linear_combination -h2

/-- **eq. `eq:ladder`** (TeX 215–222): with the rows of `exists_rows`, a relevant row that
annihilates `F_k` and vanishes after index `ι + d_k + i` is a combination of `r 0, …, r i`. -/
theorem IsMinimal.dk_ladder_span [CharZero K] {T : DTab K n} (hT : T.IsMinimal p)
    (hN : T.Normalized) {k : ℕ} (hk1 : T.iota + 2 ≤ k) (hk2 : k + 2 ≤ p)
    (hd : finrank K (T.F (k + 1)) = finrank K (T.F k) + 1) (r : Fin 5 → Fin n → K)
    (hend : ∀ i : Fin 5, ∀ j : Fin n, T.iota + finrank K (T.F k) + (i : ℕ) < j → r i j = 0)
    (hne : ∀ i : Fin 5, ∃ j : Fin n, (j : ℕ) = T.iota + finrank K (T.F k) + i ∧ r i j ≠ 0)
    (hrel : ∀ i : Fin 5, T.Relevant (r i))
    (horth0 : ∀ x ∈ T.F k, r 0 ⬝ᵥ x = 0)
    (horth : ∀ i : Fin 5, 1 ≤ (i : ℕ) → ∀ x ∈ T.F (k + 1), r i ⬝ᵥ x = 0) :
    ∀ i : Fin 5, ∀ u : Fin n → K, T.Relevant u →
      (∀ j : Fin n, T.iota + finrank K (T.F k) + (i : ℕ) < j → u j = 0) →
      (∀ x ∈ T.F k, u ⬝ᵥ x = 0) →
      ∃ β : Fin 5 → K, (∀ t : Fin 5, (i : ℕ) < t → β t = 0) ∧ u = ∑ t, β t • r t := by
  classical
  obtain ⟨h1, -, -⟩ := hT.dk_onestep hN hk1 (by omega) hd
  set d := finrank K (T.F k) with hdd
  have hann : ∀ t : Fin 5, ∀ x ∈ T.F k, r t ⬝ᵥ x = 0 := by
    intro t x hx
    rcases Nat.eq_zero_or_pos (t : ℕ) with h | h
    · rw [show t = 0 from Fin.ext h]; exact horth0 x hx
    · exact horth t h x (T.F_mono (Nat.le_succ k) hx)
  -- one elimination step: subtract a multiple of `r t` to clear the entry `ι + d + t`
  have hstep : ∀ (t : Fin 5) (u : Fin n → K), T.Relevant u →
      (∀ j : Fin n, T.iota + d + (t : ℕ) < j → u j = 0) → ∃ c : K,
      T.Relevant (u - c • r t) ∧ ∀ j : Fin n, T.iota + d + (t : ℕ) ≤ j → (u - c • r t) j = 0 := by
    intro t u hu he
    obtain ⟨j0, hj0, hr0⟩ := hne t
    refine ⟨u j0 / r t j0, fun j hj => ?_, fun j hj => ?_⟩
    · rw [Pi.sub_apply, Pi.smul_apply, hu j hj, hrel t j hj, smul_zero, sub_zero]
    · rw [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
      rcases Nat.lt_or_ge (T.iota + d + (t : ℕ)) (j : ℕ) with h | h
      · rw [he j h, hend t j h]; ring
      · rw [show j = j0 from Fin.ext (by omega)]
        field_simp
        ring
  have hsum : ∀ (t0 : Fin 5) (c : K), ∑ t, (Pi.single t0 c : Fin 5 → K) t • r t = c • r t0 := by
    intro t0 c
    rw [Finset.sum_eq_single t0]
    · simp
    · intro b _ hb; rw [Pi.single_eq_of_ne hb, zero_smul]
    · intro h; exact absurd (Finset.mem_univ _) h
  suffices H : ∀ i : ℕ, (hi : i < 5) → ∀ u : Fin n → K, T.Relevant u →
      (∀ j : Fin n, T.iota + d + i < j → u j = 0) → (∀ x ∈ T.F k, u ⬝ᵥ x = 0) →
      ∃ β : Fin 5 → K, (∀ t : Fin 5, i < (t : ℕ) → β t = 0) ∧ u = ∑ t, β t • r t from
    fun i u hu he ha => H i i.isLt u hu he ha
  intro i
  induction i with
  | zero =>
    intro hi u hu he ha
    obtain ⟨c, hcr, hce⟩ := hstep 0 u hu (by simpa using he)
    have hz : u - c • r 0 = 0 := by
      refine dk_annih_zero_of_surj (T.F k) _ (dk_surj_of_iso h1) (fun j hj => ?_)
        (fun x hx => ?_)
      · by_cases hj' : (j : ℕ) < T.iota
        · exact hcr j hj'
        · exact hce j (by
            by_contra h
            exact hj ⟨by omega, by simp at h; omega⟩)
      · rw [sub_dotProduct, smul_dotProduct, ha x hx, hann 0 x hx, smul_zero, sub_zero]
    refine ⟨Pi.single 0 c, fun t ht => Pi.single_eq_of_ne (fun h => by subst h; simp at ht) _, ?_⟩
    rw [hsum]
    exact sub_eq_zero.mp hz
  | succ i ih =>
    intro hi u hu he ha
    set ti : Fin 5 := ⟨i + 1, hi⟩ with hti
    obtain ⟨c, hcr, hce⟩ := hstep ti u hu (fun j hj => he j (by simpa [hti] using hj))
    obtain ⟨β, hβ, hβu⟩ := ih (by omega) (u - c • r ti) hcr
      (fun j hj => hce j (by simp [hti]; omega))
      (fun x hx => by rw [sub_dotProduct, smul_dotProduct, ha x hx, hann ti x hx, smul_zero,
        sub_zero])
    refine ⟨β + Pi.single ti c, fun t ht => ?_, ?_⟩
    · rw [Pi.add_apply, hβ t (by omega),
        Pi.single_eq_of_ne (fun h => by subst h; simp [hti] at ht), add_zero]
    · simp only [Pi.add_apply, add_smul, Finset.sum_add_distrib]
      rw [hsum, ← hβu]
      abel


/-- **eq. `eq:ladder`, both letters** (TeX 219–222): for `1 ≤ i`, with `t = ι + d_k + i` the end of
`r i`, `(r i A)|_rel = a_tt r i + ∑_{s < i} β_s r s` and `r i C = c_t r i + ∑_{s < i} γ_s r s`. -/
theorem IsMinimal.dk_ladder [CharZero K] {T : DTab K n} (hT : T.IsMinimal p)
    (hN : T.Normalized) {k : ℕ} (hk1 : T.iota + 2 ≤ k) (hk2 : k + 2 ≤ p)
    (hd : finrank K (T.F (k + 1)) = finrank K (T.F k) + 1) (r : Fin 5 → Fin n → K)
    (hend : ∀ i : Fin 5, ∀ j : Fin n, T.iota + finrank K (T.F k) + (i : ℕ) < j → r i j = 0)
    (hne : ∀ i : Fin 5, ∃ j : Fin n, (j : ℕ) = T.iota + finrank K (T.F k) + i ∧ r i j ≠ 0)
    (hrel : ∀ i : Fin 5, T.Relevant (r i))
    (horth0 : ∀ x ∈ T.F k, r 0 ⬝ᵥ x = 0)
    (horth : ∀ i : Fin 5, 1 ≤ (i : ℕ) → ∀ x ∈ T.F (k + 1), r i ⬝ᵥ x = 0)
    (i : Fin 5) (hi : 1 ≤ (i : ℕ)) (ht : T.iota + finrank K (T.F k) + (i : ℕ) < n) :
    (∃ β : Fin 5 → K, (∀ s : Fin 5, (i : ℕ) ≤ s → β s = 0) ∧
      restrFrom T.iota (r i ᵥ* T.A) =
        T.A ⟨_, ht⟩ ⟨_, ht⟩ • r i + ∑ s, β s • r s) ∧
    (∃ γ : Fin 5 → K, (∀ s : Fin 5, (i : ℕ) ≤ s → γ s = 0) ∧
      r i ᵥ* T.C = T.c ⟨_, ht⟩ • r i + ∑ s, γ s • r s) := by
  set d := finrank K (T.F k)
  set t : ℕ := T.iota + d + (i : ℕ) - 1 with htdef
  have htt : T.iota + d + (i : ℕ) = t + 1 := by omega
  have hsupp : T.DkSupp (r i) (T.iota + d + (i : ℕ) + 1) :=
    ⟨hrel i, fun j hj => hend i j (by omega)⟩
  have hspan := hT.dk_ladder_span hN hk1 hk2 hd r hend hne hrel horth0 horth
  -- the predecessor index `i - 1`
  obtain ⟨i', hi'⟩ : ∃ i' : Fin 5, (i' : ℕ) + 1 = i := ⟨⟨(i : ℕ) - 1, by omega⟩, by simp; omega⟩
  have hF := horth i hi
  constructor
  · have h1 := T.dk_supp_A hsupp ht
    have h2 := dk_annih_A hN (T.A ⟨_, ht⟩ ⟨_, ht⟩) hF
    obtain ⟨β, hβ, hβu⟩ := hspan i' _ h1.1 (fun j hj => h1.2 j (by omega)) h2
    refine ⟨β, fun s hs => hβ s (by omega), ?_⟩
    rw [← hβu]
    funext j
    simp only [restrFrom, Pi.add_apply, Pi.smul_apply, smul_eq_mul, dk_vecMul_sub_apply]
    split_ifs with h
    · rw [hrel i j h]; ring
    · ring
  · have h1 := T.dk_supp_C hsupp ht
    have h2 := dk_annih_C (T.c ⟨_, ht⟩) hF
    obtain ⟨γ, hγ, hγu⟩ := hspan i' _ h1.1 (fun j hj => h1.2 j (by omega)) h2
    refine ⟨γ, fun s hs => hγ s (by omega), ?_⟩
    rw [← hγu, vecMul_sub, vecMul_smul, vecMul_one]
    abel

end DTab

end RKShort

end
