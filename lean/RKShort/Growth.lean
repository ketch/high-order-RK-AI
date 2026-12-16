import RKShort.Sep
import RKShort.Minimal

/-!
# Growth of `F_j` and `F̂_j` (`lem:growth`, TeX 475–498)

Blueprint: `lean/notes/short/cnt_blueprint.md`.

* `F_one`: `F_1 = 0`; `Fhat_one`: `F̂_1 = span {b μ̂₁}` (both straight from the definitions).
* `IsMinimal.F_ne_F_succ`, `IsMinimal.Fhat_ne_Fhat_succ`: for `1 ≤ j ≤ p - 2` (written
  `j + 2 ≤ p`), `F_j ≠ F_{j+1}` and `F̂_j ≠ F̂_{j+1}`.
* `IsMinimal.finrank_F_ge`, `IsMinimal.finrank_Fhat_ge`: for `1 ≤ j ≤ p - 1` (written
  `j + 1 ≤ p`), `dim F_j ≥ j - 1` and `dim F̂_j ≥ j - 1 + [b μ̂₁ ≠ 0]`, stated without natural
  subtraction as `j ≤ dim F_j + 1` and `j + [b μ̂₁ ≠ 0] ≤ dim F̂_j + 1`.

The row `b μ̂₁` is `T.b ᵥ* T.muHat 1`.
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

variable {n : ℕ}

/-! ## Monotonicity (helpers) -/

theorem cnt_F_mono (T : GTab K n) {k ℓ : ℕ} (h : k ≤ ℓ) : T.F k ≤ T.F ℓ := by
  unfold F
  apply Submodule.span_mono
  rintro x ⟨w, j, hj, hl, rfl⟩
  exact ⟨w, j, hj, by omega, rfl⟩

theorem cnt_Fhat_mono (T : GTab K n) {k ℓ : ℕ} (h : k ≤ ℓ) : T.Fhat k ≤ T.Fhat ℓ := by
  unfold Fhat
  apply Submodule.span_mono
  rintro v ⟨j, w, hj, hl, rfl⟩
  exact ⟨j, w, hj, by omega, rfl⟩

/-! ## `F_1` and `F̂_1` (TeX 476, 483) -/

/-- `F_1 = 0` (TeX 476, 483): no `j ≥ 2` has `|w| + j ≤ 1`. -/
theorem F_one (T : GTab K n) : T.F 1 = ⊥ := by
  unfold F
  rw [Submodule.span_eq_bot]
  rintro x ⟨w, j, hj, hl, rfl⟩
  omega

/-- `F̂_1 = span {b μ̂₁}` (TeX 476, 483): the only generator has `j = 1`, `w = []`. -/
theorem Fhat_one (T : GTab K n) : T.Fhat 1 = Submodule.span K {T.b ᵥ* T.muHat 1} := by
  unfold Fhat
  congr 1
  ext v
  simp only [Set.mem_ofPred_eq, Set.mem_singleton_iff]
  constructor
  · rintro ⟨j, w, hj, hl, rfl⟩
    obtain rfl : j = 1 := by omega
    obtain rfl : w = [] := List.eq_nil_of_length_eq_zero (by omega)
    simp
  · rintro rfl
    exact ⟨1, [], le_rfl, by simp, by simp⟩

/-! ## Strict growth (TeX 476–498) -/

variable {p : ℕ}

/-- **`lem:growth`, columns** (TeX 476, 485–489): `F_j ≠ F_{j+1}` for `1 ≤ j ≤ p - 2`. -/
theorem IsMinimal.F_ne_F_succ [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {j : ℕ}
    (hj1 : 1 ≤ j) (hjp : j + 2 ≤ p) : T.F j ≠ T.F (j + 1) := by
  intro hEq
  have hinv : ∀ (w : Word) (x : Fin n → K), x ∈ T.F j → T.word w *ᵥ x ∈ T.F j := by
    intro w
    induction w with
    | nil => intro x hx; simpa using hx
    | cons Z w ih =>
      intro x hx
      rw [word_cons, ← mulVec_mulVec]
      have := T.base_letter_mulVec_mem_F Z (ih x hx)
      rwa [← hEq] at this
  have hb : ∀ y ∈ T.F j, T.b ⬝ᵥ y = 0 := fun y hy =>
    hT.1.Ehat_orth_F (k := 0) (ℓ := j) (by omega) T.b
      (Submodule.subset_span ⟨[], by simp, by simp⟩) y hy
  have hzero : ∀ x ∈ T.F j, x = 0 := by
    intro x hx
    apply hT.eq_zero_of_orth_rows
    intro w
    rw [← dotProduct_mulVec]
    exact hb _ (hinv w x hx)
  have hn2 : 2 ≤ n := hT.two_le (by omega)
  have hmem : T.mu 2 *ᵥ T.η ∈ T.F (j + 1) :=
    cnt_F_mono T (show 2 ≤ j + 1 by omega)
      (Submodule.subset_span ⟨[], 2, le_rfl, by simp, by simp⟩)
  rw [← hEq] at hmem
  have h0 := hzero _ hmem
  have h2 := (hT.mu_two_second hn2).2
  rw [h0] at h2
  exact h2 rfl

/-- `(1 - C)(1 - C) - 2 (1 - C) A = 2 μ̂₂ - 2 μ̂₁` (TeX 494). -/
theorem cnt_muHat_identity [CharZero K] (T : GTab K n) :
    (1 - T.C) * (1 - T.C) - (2 : K) • ((1 - T.C) * T.A) =
      (2 : K) • T.muHat 2 - (2 : K) • T.muHat 1 := by
  have h2 : (2 : K) • T.muHat 2 = (2 : K) • (T.C * T.A) - (1 - T.C ^ 2) := by
    simp only [muHat, smul_sub, smul_smul]
    norm_num
  have h1 : T.muHat 1 = T.A - (1 - T.C) := by simp [muHat]
  rw [h2, h1]
  simp only [sub_mul, mul_sub, one_mul, mul_one, smul_sub, sq, two_smul]
  abel

/-- **`lem:growth`, rows** (TeX 476, 490–497): `F̂_j ≠ F̂_{j+1}` for `1 ≤ j ≤ p - 2`. -/
theorem IsMinimal.Fhat_ne_Fhat_succ [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {j : ℕ}
    (hj1 : 1 ≤ j) (hjp : j + 2 ≤ p) : T.Fhat j ≠ T.Fhat (j + 1) := by
  intro hEq
  have hinv : ∀ (w : Word) (u : Fin n → K), u ∈ T.Fhat j → u ᵥ* T.word w ∈ T.Fhat j := by
    intro w
    induction w with
    | nil => intro u hu; simpa using hu
    | cons Z w ih =>
      intro u hu
      rw [word_cons, ← vecMul_vecMul]
      apply ih
      have := T.base_vecMul_letter_mem_Fhat Z hu
      rwa [← hEq] at this
  have heta : ∀ v ∈ T.Fhat j, v ⬝ᵥ T.η = 0 := fun v hv =>
    hT.1.Fhat_orth_E (k := j) (ℓ := 0) (by omega) v hv T.η
      (Submodule.subset_span ⟨[], by simp, by simp⟩)
  have hzero : ∀ u ∈ T.Fhat j, u = 0 := by
    intro u hu
    apply hT.eq_zero_of_orth_cols
    intro w
    rw [dotProduct_mulVec]
    exact heta _ (hinv w u hu)
  -- the row `2 b μ̂₂ - 2 b μ̂₁` lies in `F̂_2 ≤ F̂_j`
  have hmem : T.b ᵥ* ((2 : K) • T.muHat 2 - (2 : K) • T.muHat 1) ∈ T.Fhat (j + 1) := by
    apply cnt_Fhat_mono T (show 2 ≤ j + 1 by omega)
    rw [vecMul_sub, vecMul_smul, vecMul_smul]
    refine Submodule.sub_mem _ (Submodule.smul_mem _ _ ?_) (Submodule.smul_mem _ _ ?_)
    · exact Submodule.subset_span ⟨2, [], by norm_num, by simp, by simp⟩
    · exact cnt_Fhat_mono T (by norm_num : 1 ≤ 2)
        (Submodule.subset_span ⟨1, [], le_rfl, by simp, by simp⟩)
  rw [← hEq] at hmem
  have hrow := hzero _ hmem
  rw [← cnt_muHat_identity] at hrow
  -- z = b (1 - C)
  set z : Fin n → K := T.b ᵥ* (1 - T.C) with hz
  have hrow' : z ᵥ* (1 - T.C) - (2 : K) • (z ᵥ* T.A) = 0 := by
    rw [hz, vecMul_vecMul, vecMul_vecMul, ← vecMul_smul, ← vecMul_sub]
    exact hrow
  have hzeta : z ⬝ᵥ T.η = 1 / 2 := by
    have e0 := hT.1 [] (by simp; omega)
    have e1 := hT.1 [Letter.C] (by simp; omega)
    have g0 := base_gamma_bush 0
    have g1 := base_gamma_bush 1
    simp only [List.replicate] at g0 g1
    simp only [word_nil, one_mulVec, word_cons, letter_C, mul_one, g0, g1] at e0 e1
    rw [hz, ← dotProduct_mulVec, sub_mulVec, one_mulVec, dotProduct_sub, e0, e1]
    norm_num
  have hz0 : z ≠ 0 := by
    intro h; rw [h, zero_dotProduct] at hzeta; norm_num at hzeta
  -- the last index with `z i ≠ 0`
  classical
  have hS : (Finset.univ.filter fun i => z i ≠ 0).Nonempty := by
    by_contra hS
    apply hz0
    funext i
    by_contra hi
    exact hS ⟨i, by simpa using hi⟩
  set i := (Finset.univ.filter fun i => z i ≠ 0).max' hS with hi
  have hzi : z i ≠ 0 := by
    have := Finset.max'_mem _ hS
    rw [← hi] at this
    simpa using this
  have hzk : ∀ k, i < k → z k = 0 := by
    intro k hk
    by_contra h
    have := Finset.le_max' (Finset.univ.filter fun i => z i ≠ 0) k (by simpa using h)
    rw [← hi] at this
    exact absurd hk (not_lt.2 this)
  have hzA : (z ᵥ* T.A) i = 0 := by
    simp only [vecMul, dotProduct]
    refine Finset.sum_eq_zero fun k _ => ?_
    rcases le_or_gt k i with hk | hk
    · rw [T.strictLower k i hk, mul_zero]
    · rw [hzk k hk, zero_mul]
  have hzi' : z i = T.b i * (1 - T.c i) := by
    rw [hz, vecMul_sub, vecMul_one, Pi.sub_apply, vecMul_C]
    ring
  have h1c : 1 - T.c i ≠ 0 := by
    intro h; rw [hzi', h, mul_zero] at hzi; exact hzi rfl
  have := congrFun hrow' i
  rw [Pi.sub_apply, Pi.smul_apply, hzA, smul_zero, sub_zero, vecMul_sub, vecMul_one,
    Pi.sub_apply, vecMul_C, Pi.zero_apply] at this
  apply h1c
  have h' : z i * (1 - T.c i) = 0 := by linear_combination this
  exact (mul_eq_zero.1 h').resolve_left hzi

/-- **`lem:growth`, dimension of `F_j`** (TeX 476–481): `dim F_j ≥ j - 1` for `1 ≤ j ≤ p - 1`,
written `j ≤ dim F_j + 1`. -/
theorem IsMinimal.finrank_F_ge [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {j : ℕ}
    (hj1 : 1 ≤ j) (hjp : j + 1 ≤ p) : j ≤ finrank K (T.F j) + 1 := by
  induction j, hj1 using Nat.le_induction with
  | base => simp
  | succ j hj ih =>
    have hlt : T.F j < T.F (j + 1) :=
      lt_of_le_of_ne (cnt_F_mono T (by omega)) (hT.F_ne_F_succ hj (by omega))
    have h1 := Submodule.finrank_lt_finrank_of_lt hlt
    have h2 := ih (by omega)
    omega

open Classical in
/-- **`lem:growth`, dimension of `F̂_j`** (TeX 476–481): `dim F̂_j ≥ j - 1 + [b μ̂₁ ≠ 0]` for
`1 ≤ j ≤ p - 1`, written `j + [b μ̂₁ ≠ 0] ≤ dim F̂_j + 1`. -/
theorem IsMinimal.finrank_Fhat_ge [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {j : ℕ}
    (hj1 : 1 ≤ j) (hjp : j + 1 ≤ p) :
    j + (if T.b ᵥ* T.muHat 1 ≠ 0 then 1 else 0) ≤ finrank K (T.Fhat j) + 1 := by
  induction j, hj1 using Nat.le_induction with
  | base =>
    rw [Fhat_one]
    by_cases hv : T.b ᵥ* T.muHat 1 = 0
    · simp [hv]
    · rw [finrank_span_singleton hv]
      simp [hv]
  | succ j hj ih =>
    have hlt : T.Fhat j < T.Fhat (j + 1) :=
      lt_of_le_of_ne (cnt_Fhat_mono T (by omega)) (hT.Fhat_ne_Fhat_succ hj (by omega))
    have h1 := Submodule.finrank_lt_finrank_of_lt hlt
    have h2 := ih (by omega)
    omega

end GTab

end RKShort

end
