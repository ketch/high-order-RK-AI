import RKShort.Residual

/-!
# Cutting the order conditions (TeX 245–316)

* Spanning claims (TeX 258–260, 285–286): `E_ℓ = F_ℓ ⊔ span {C^i η : i ≤ ℓ}`,
  `A F_ℓ, C F_ℓ ⊆ F_{ℓ+1}`, `Ê_k = F̂_k ⊔ span {b C^i : i ≤ k}`, `F̂_k A, F̂_k C ⊆ F̂_{k+1}`.
  These hold for every generalized tableau (no order conditions, any field).
* Orthogonality (TeX 305–307): for `k + ℓ ≤ p - 1`, `Ê_k F_ℓ = 0` and `F̂_k E_ℓ = 0`.
* Cut bounds (eq. `eq:cut-bounds`, TeX 309–316): `dim E_ℓ + dim F̂_k ≤ n` and
  `dim F_ℓ + dim Ê_k ≤ n`, from the general fact `finrank_add_finrank_le_of_orth`.
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K] {n : ℕ}

/-- If every row of `V` annihilates every column of `U`, then `dim U + dim V ≤ n`
(TeX 309–310: the rows annihilating a `d`-dimensional space form a space of dimension `n - d`). -/
theorem finrank_add_finrank_le_of_orth (U V : Submodule K (Fin n → K))
    (h : ∀ v ∈ V, ∀ x ∈ U, v ⬝ᵥ x = 0) : finrank K U + finrank K V ≤ n := by
  let e := dotProductEquiv K (Fin n)
  have hle : V.map (e : (Fin n → K) →ₗ[K] Module.Dual K (Fin n → K)) ≤ U.dualAnnihilator := by
    rintro _ ⟨v, hv, rfl⟩
    rw [Submodule.mem_dualAnnihilator]
    intro x hx
    simpa [e] using h v hv x hx
  have h1 := Submodule.finrank_mono hle
  rw [LinearEquiv.finrank_map_eq] at h1
  have h2 := Subspace.finrank_add_finrank_dualAnnihilator_eq U
  rw [Module.finrank_fintype_fun_eq_card, Fintype.card_fin] at h2
  omega

/-- Orthogonality of spanning sets gives orthogonality of the spans. -/
theorem base_orth_span {S X : Set (Fin n → K)} (h : ∀ v ∈ S, ∀ x ∈ X, v ⬝ᵥ x = 0) :
    ∀ v ∈ Submodule.span K S, ∀ x ∈ Submodule.span K X, v ⬝ᵥ x = 0 := by
  have h1 : ∀ v ∈ S, ∀ x ∈ Submodule.span K X, v ⬝ᵥ x = 0 := by
    intro v hv x hx
    induction hx using Submodule.span_induction with
    | mem x hx => exact h v hv x hx
    | zero => exact dotProduct_zero v
    | add x y _ _ hx hy => rw [dotProduct_add, hx, hy, add_zero]
    | smul a x _ hx => rw [dotProduct_smul, hx, smul_zero]
  intro v hv x hx
  induction hv using Submodule.span_induction with
  | mem v hv => exact h1 v hv x hx
  | zero => exact zero_dotProduct x
  | add v y _ _ hv hy => rw [add_dotProduct, hv, hy, add_zero]
  | smul a v _ hv => rw [smul_dotProduct, hv, smul_zero]

namespace GTab

variable (T : GTab K n)

/-! ## Spanning claims -/

/-- Adjoining the columns `C^i η`, `0 ≤ i ≤ ℓ`, to `F_ℓ` spans `E_ℓ` (TeX 258–259). -/
theorem E_eq_F_sup (ℓ : ℕ) :
    T.E ℓ = T.F ℓ ⊔ Submodule.span K {x | ∃ i : ℕ, i ≤ ℓ ∧ T.C ^ i *ᵥ T.η = x} := by
  apply le_antisymm
  · rw [E, Submodule.span_le]
    rintro _ ⟨w, hw, rfl⟩
    suffices H : ∀ (m : ℕ) (w : Word), w.count Letter.A = m → w.length ≤ ℓ →
        T.word w *ᵥ T.η ∈
          T.F ℓ ⊔ Submodule.span K {x | ∃ i : ℕ, i ≤ ℓ ∧ T.C ^ i *ᵥ T.η = x} from
      H _ w rfl hw
    intro m
    induction m using Nat.strong_induction_on with
    | _ m ih =>
      intro w hm hw
      rcases Nat.eq_zero_or_pos m with h0 | hpos
      · subst h0
        rw [base_eq_replicate_C w hm, T.word_replicate_C]
        exact Submodule.mem_sup_right (Submodule.subset_span ⟨w.length, hw, rfl⟩)
      · obtain ⟨u, j, hj, rfl⟩ := base_split_last_A w (hm ▸ hpos)
        have hlen : (u ++ Letter.A :: List.replicate (j - 1) Letter.C).length = u.length + j := by
          simp only [List.length_append, List.length_cons, List.length_replicate]; omega
        have hc := base_count_last u j
        have e : T.word (u ++ Letter.A :: List.replicate (j - 1) Letter.C) =
            T.word u * T.mu j + (1 / (j : K)) • T.word (u ++ List.replicate j Letter.C) := by
          rw [T.base_word_mu]; abel
        rw [e, add_mulVec, smul_mulVec]
        refine add_mem ?_ (Submodule.smul_mem _ _ (ih _ (by omega) _ hc.2 ?_))
        · rcases Nat.lt_or_ge j 2 with hj2 | hj2
          · obtain rfl : j = 1 := by omega
            rw [← mulVec_mulVec, T.mu_one_eta, mulVec_zero]
            exact zero_mem _
          · exact Submodule.mem_sup_left (Submodule.subset_span ⟨u, j, hj2, by omega, rfl⟩)
        · simp only [List.length_append, List.length_replicate]; omega
  · refine sup_le ?_ ?_
    · rw [F, Submodule.span_le]
      rintro _ ⟨w, j, hj, hl, rfl⟩
      rw [T.base_word_mu, sub_mulVec, smul_mulVec]
      refine sub_mem (Submodule.subset_span ⟨_, ?_, rfl⟩)
        (Submodule.smul_mem _ _ (Submodule.subset_span ⟨_, ?_, rfl⟩))
      · simp only [List.length_append, List.length_cons, List.length_replicate]; omega
      · simp only [List.length_append, List.length_replicate]; omega
    · rw [Submodule.span_le]
      rintro _ ⟨i, hi, rfl⟩
      exact Submodule.subset_span ⟨List.replicate i Letter.C, by simpa using hi,
        by rw [T.word_replicate_C]⟩

/-- `A F_ℓ ⊆ F_{ℓ+1}` (TeX 260). -/
theorem base_letter_mulVec_mem_F (Z : Letter) {ℓ : ℕ} {x : Fin n → K} (hx : x ∈ T.F ℓ) :
    T.letter Z *ᵥ x ∈ T.F (ℓ + 1) := by
  induction hx using Submodule.span_induction with
  | mem x hx =>
    obtain ⟨w, j, hj, hl, rfl⟩ := hx
    refine Submodule.subset_span ⟨Z :: w, j, hj, by simp only [List.length_cons]; omega, ?_⟩
    rw [T.word_cons, Matrix.mul_assoc, ← mulVec_mulVec]
  | zero => rw [mulVec_zero]; exact zero_mem _
  | add x y _ _ hx hy => rw [mulVec_add]; exact add_mem hx hy
  | smul a x _ hx => rw [mulVec_smul]; exact Submodule.smul_mem _ a hx

theorem A_mulVec_mem_F {ℓ : ℕ} {x : Fin n → K} (hx : x ∈ T.F ℓ) : T.A *ᵥ x ∈ T.F (ℓ + 1) :=
  T.base_letter_mulVec_mem_F Letter.A hx

/-- `C F_ℓ ⊆ F_{ℓ+1}` (TeX 260). -/
theorem C_mulVec_mem_F {ℓ : ℕ} {x : Fin n → K} (hx : x ∈ T.F ℓ) : T.C *ᵥ x ∈ T.F (ℓ + 1) :=
  T.base_letter_mulVec_mem_F Letter.C hx

/-- Adjoining the rows `b C^i`, `0 ≤ i ≤ k`, to `F̂_k` spans `Ê_k` (TeX 285–286). -/
theorem Ehat_eq_Fhat_sup (k : ℕ) :
    T.Ehat k = T.Fhat k ⊔ Submodule.span K {v | ∃ i : ℕ, i ≤ k ∧ T.b ᵥ* T.C ^ i = v} := by
  apply le_antisymm
  · rw [Ehat, Submodule.span_le]
    rintro _ ⟨w, hw, rfl⟩
    suffices H : ∀ (m : ℕ) (w : Word), w.count Letter.A = m → w.length ≤ k →
        T.b ᵥ* T.word w ∈
          T.Fhat k ⊔ Submodule.span K {v | ∃ i : ℕ, i ≤ k ∧ T.b ᵥ* T.C ^ i = v} from
      H _ w rfl hw
    intro m
    induction m using Nat.strong_induction_on with
    | _ m ih =>
      intro w hm hw
      rcases Nat.eq_zero_or_pos m with h0 | hpos
      · subst h0
        rw [base_eq_replicate_C w hm, T.word_replicate_C]
        exact Submodule.mem_sup_right (Submodule.subset_span ⟨w.length, hw, rfl⟩)
      · obtain ⟨j, u, hj, rfl⟩ := base_split_first_A w (hm ▸ hpos)
        have hlen : (List.replicate (j - 1) Letter.C ++ Letter.A :: u).length = j + u.length := by
          simp only [List.length_append, List.length_cons, List.length_replicate]; omega
        have hc := base_count_first u j
        have e : T.word (List.replicate (j - 1) Letter.C ++ Letter.A :: u) =
            T.muHat j * T.word u +
              (1 / (j : K)) • (T.word u - T.word (List.replicate j Letter.C ++ u)) := by
          rw [T.base_muHat_word]; abel
        rw [e, vecMul_add, vecMul_smul, vecMul_sub]
        refine add_mem (Submodule.mem_sup_left (Submodule.subset_span ⟨j, u, hj, by omega, rfl⟩))
          (Submodule.smul_mem _ _ (sub_mem (ih _ (by omega) _ rfl (by omega))
            (ih _ (by omega) _ hc.2 ?_)))
        simp only [List.length_append, List.length_replicate]; omega
  · refine sup_le ?_ ?_
    · rw [Fhat, Submodule.span_le]
      rintro _ ⟨j, w, hj, hl, rfl⟩
      rw [T.base_muHat_word, vecMul_sub, vecMul_smul, vecMul_sub]
      refine sub_mem (Submodule.subset_span ⟨_, ?_, rfl⟩)
        (Submodule.smul_mem _ _ (sub_mem (Submodule.subset_span ⟨w, by omega, rfl⟩)
          (Submodule.subset_span ⟨_, ?_, rfl⟩)))
      · simp only [List.length_append, List.length_cons, List.length_replicate]; omega
      · simp only [List.length_append, List.length_replicate]; omega
    · rw [Submodule.span_le]
      rintro _ ⟨i, hi, rfl⟩
      exact Submodule.subset_span ⟨List.replicate i Letter.C, by simpa using hi,
        by rw [T.word_replicate_C]⟩

/-- `F̂_k A ⊆ F̂_{k+1}` (row analogue of TeX 260; used in Table `tab:rows`, 299). -/
theorem base_vecMul_letter_mem_Fhat (Z : Letter) {k : ℕ} {v : Fin n → K} (hv : v ∈ T.Fhat k) :
    v ᵥ* T.letter Z ∈ T.Fhat (k + 1) := by
  induction hv using Submodule.span_induction with
  | mem v hv =>
    obtain ⟨j, w, hj, hl, rfl⟩ := hv
    refine Submodule.subset_span ⟨j, w ++ [Z], hj, ?_, ?_⟩
    · simp only [List.length_append, List.length_cons, List.length_nil]; omega
    rw [T.word_append, T.word_cons, T.word_nil, Matrix.mul_one, vecMul_vecMul, Matrix.mul_assoc]
  | zero => rw [zero_vecMul]; exact zero_mem _
  | add x y _ _ hx hy => rw [add_vecMul]; exact add_mem hx hy
  | smul a x _ hx => rw [smul_vecMul]; exact Submodule.smul_mem _ a hx

theorem vecMul_A_mem_Fhat {k : ℕ} {v : Fin n → K} (hv : v ∈ T.Fhat k) :
    v ᵥ* T.A ∈ T.Fhat (k + 1) :=
  T.base_vecMul_letter_mem_Fhat Letter.A hv

/-- `F̂_k C ⊆ F̂_{k+1}` (row analogue of TeX 260). -/
theorem vecMul_C_mem_Fhat {k : ℕ} {v : Fin n → K} (hv : v ∈ T.Fhat k) :
    v ᵥ* T.C ∈ T.Fhat (k + 1) :=
  T.base_vecMul_letter_mem_Fhat Letter.C hv

theorem F_le_E (ℓ : ℕ) : T.F ℓ ≤ T.E ℓ := by
  rw [E_eq_F_sup]; exact le_sup_left

theorem Fhat_le_Ehat (k : ℕ) : T.Fhat k ≤ T.Ehat k := by
  rw [Ehat_eq_Fhat_sup]; exact le_sup_left

/-! ## Orthogonality and the cut bounds -/

variable {T}

/-- `Ê_k F_ℓ = 0` for `k + ℓ ≤ p - 1` (TeX 305–306, from the column residual conditions). -/
theorem HasOrder.Ehat_orth_F [CharZero K] {p : ℕ} (hT : T.HasOrder p) {k ℓ : ℕ}
    (hkl : k + ℓ + 1 ≤ p) : ∀ v ∈ T.Ehat k, ∀ x ∈ T.F ℓ, v ⬝ᵥ x = 0 := by
  apply base_orth_span
  rintro _ ⟨u, hu, rfl⟩ _ ⟨w, j, hj, hl, rfl⟩
  rw [← dotProduct_mulVec, mulVec_mulVec, ← Matrix.mul_assoc, ← T.word_append]
  exact hT.col_residual (u ++ w) j hj (by simp only [List.length_append]; omega)

/-- `F̂_k E_ℓ = 0` for `k + ℓ ≤ p - 1` (TeX 305–307, from the row residual conditions). -/
theorem HasOrder.Fhat_orth_E [CharZero K] {p : ℕ} (hT : T.HasOrder p) {k ℓ : ℕ}
    (hkl : k + ℓ + 1 ≤ p) : ∀ v ∈ T.Fhat k, ∀ x ∈ T.E ℓ, v ⬝ᵥ x = 0 := by
  apply base_orth_span
  rintro _ ⟨j, u, hj, hu, rfl⟩ _ ⟨w, hw, rfl⟩
  rw [← dotProduct_mulVec, mulVec_mulVec, Matrix.mul_assoc, ← T.word_append]
  exact hT.row_residual j (u ++ w) hj (by simp only [List.length_append]; omega)

/-- **Cut bound `eq:cut-E`** (TeX 313): `n ≥ dim E_ℓ + dim F̂_k` for `k + ℓ ≤ p - 1`. -/
theorem HasOrder.cut_E [CharZero K] {p : ℕ} (hT : T.HasOrder p) {k ℓ : ℕ}
    (hkl : k + ℓ + 1 ≤ p) : finrank K (T.E ℓ) + finrank K (T.Fhat k) ≤ n :=
  finrank_add_finrank_le_of_orth _ _ (hT.Fhat_orth_E hkl)

/-- **Cut bound `eq:cut-F`** (TeX 314): `n ≥ dim F_ℓ + dim Ê_k` for `k + ℓ ≤ p - 1`. -/
theorem HasOrder.cut_F [CharZero K] {p : ℕ} (hT : T.HasOrder p) {k ℓ : ℕ}
    (hkl : k + ℓ + 1 ≤ p) : finrank K (T.F ℓ) + finrank K (T.Ehat k) ≤ n :=
  finrank_add_finrank_le_of_orth _ _ (hT.Ehat_orth_F hkl)

end GTab

end RKShort

end
