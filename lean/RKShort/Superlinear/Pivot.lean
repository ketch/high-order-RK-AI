import Mathlib

/-!
# Superlinear bound: pivots as dimension functions

Blueprint: `lean/notes/superlinear/blueprint.md`, Section 2. Source: `realization/superlinear/PROOF.md`,
Setting, "Pivots".

Stages are `Fin n` (0-based). `slM n s` is the space `M_s` of columns that vanish at the stages `< s`;
`slDim U s = dim (U ⊓ M_s)` is the number of pivots of `U` at the stages `≥ s`. `slRestr n s s'` keeps the
coordinates in `[s, s')` and zeros the others (restriction to a block).
-/

open Module

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-- `M_s`: the columns that vanish at the stages `< s`. -/
def slM (n s : ℕ) : Submodule K (Fin n → K) where
  carrier := {x | ∀ i : Fin n, i.val < s → x i = 0}
  add_mem' hx hy i hi := by simp [hx i hi, hy i hi]
  zero_mem' i _ := rfl
  smul_mem' a x hx i hi := by simp [hx i hi]

/-- `dim (U ⊓ M_s)`: the number of pivots of `U` at the stages `≥ s`. -/
def slDim (U : Submodule K (Fin n → K)) (s : ℕ) : ℕ := finrank K ↥(U ⊓ slM n s)

/-- The restriction to the block `[s, s')`: keep the coordinates `s ≤ i < s'`, zero the others. -/
def slRestr (n s s' : ℕ) : (Fin n → K) →ₗ[K] (Fin n → K) where
  toFun x i := if s ≤ i.val ∧ i.val < s' then x i else 0
  map_add' x y := by
    funext i
    simp only [Pi.add_apply]
    split_ifs <;> simp
  map_smul' a x := by
    funext i
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]
    split_ifs <;> simp

theorem sl_mem_M {s : ℕ} {x : Fin n → K} : x ∈ (slM n s : Submodule K (Fin n → K)) ↔
    ∀ i : Fin n, i.val < s → x i = 0 := Iff.rfl

theorem sl_restr_apply (s s' : ℕ) (x : Fin n → K) (i : Fin n) :
    slRestr n s s' x i = if s ≤ i.val ∧ i.val < s' then x i else 0 := rfl

theorem sl_M_anti {s s' : ℕ} (h : s ≤ s') : (slM n s' : Submodule K (Fin n → K)) ≤ slM n s :=
  fun _ hx i hi => hx i (by omega)

theorem sl_M_zero : (slM n 0 : Submodule K (Fin n → K)) = ⊤ := by
  ext x
  simp only [Submodule.mem_top, iff_true]
  intro i hi
  omega

theorem sl_M_ge {s : ℕ} (hs : n ≤ s) : (slM n s : Submodule K (Fin n → K)) = ⊥ := by
  ext x
  rw [Submodule.mem_bot]
  constructor
  · intro hx
    funext i
    exact hx i (by omega)
  · rintro rfl i _
    rfl

/-- Rank–nullity for a map restricted to a subspace. -/
theorem sl_finrank_map_add {V V' : Type*} [AddCommGroup V] [Module K V] [FiniteDimensional K V]
    [AddCommGroup V'] [Module K V'] (W : Submodule K V) (f : V →ₗ[K] V') :
    finrank K ↥(W.map f) + finrank K ↥(W ⊓ LinearMap.ker f) = finrank K W := by
  have h := LinearMap.finrank_range_add_finrank_ker (f.domRestrict W)
  rw [LinearMap.range_domRestrict, LinearMap.ker_domRestrict] at h
  have e : (LinearMap.ker f).comap W.subtype = (W ⊓ LinearMap.ker f).comap W.subtype := by
    ext x
    simp
  rw [e, (Submodule.comapSubtypeEquivOfLe (inf_le_left : W ⊓ LinearMap.ker f ≤ W)).finrank_eq] at h
  exact h

theorem sl_dim_zero (U : Submodule K (Fin n → K)) : slDim U 0 = finrank K U := by
  unfold slDim
  rw [sl_M_zero, inf_top_eq]

theorem sl_dim_ge (U : Submodule K (Fin n → K)) {s : ℕ} (hs : n ≤ s) : slDim U s = 0 := by
  unfold slDim
  rw [sl_M_ge hs, inf_bot_eq, finrank_bot]

theorem sl_dim_antitone (U : Submodule K (Fin n → K)) {s s' : ℕ} (h : s ≤ s') :
    slDim U s' ≤ slDim U s :=
  Submodule.finrank_mono (inf_le_inf_left U (sl_M_anti h))

theorem sl_dim_mono {U W : Submodule K (Fin n → K)} (h : U ≤ W) (s : ℕ) : slDim U s ≤ slDim W s :=
  Submodule.finrank_mono (inf_le_inf_right _ h)

/-- At most one pivot per stage. -/
theorem sl_dim_succ_le (U : Submodule K (Fin n → K)) (s : ℕ) : slDim U s ≤ slDim U (s + 1) + 1 := by
  rcases Nat.lt_or_ge s n with hs | hs
  · let f : (Fin n → K) →ₗ[K] K := LinearMap.proj (⟨s, hs⟩ : Fin n)
    have e : U ⊓ slM n (s + 1) = (U ⊓ slM n s) ⊓ LinearMap.ker f := by
      ext x
      simp only [Submodule.mem_inf, LinearMap.mem_ker, f, LinearMap.coe_proj,
        Function.eval, sl_mem_M]
      constructor
      · rintro ⟨hU, hx⟩
        exact ⟨⟨hU, fun i hi => hx i (by omega)⟩, hx ⟨s, hs⟩ (by simp)⟩
      · rintro ⟨⟨hU, hx⟩, h0⟩
        refine ⟨hU, fun i hi => ?_⟩
        rcases Nat.lt_or_ge i.val s with h | h
        · exact hx i h
        · have : i = ⟨s, hs⟩ := Fin.ext (by simp only [Fin.val_mk]; omega)
          rw [this]; exact h0
    have h1 := Submodule.finrank_sup_add_finrank_inf_eq (U ⊓ slM n s) (LinearMap.ker f)
    have h2 := LinearMap.finrank_range_add_finrank_ker f
    have h3 : finrank K (LinearMap.range f) ≤ 1 :=
      (Submodule.finrank_le _).trans (by rw [finrank_self])
    have h4 := Submodule.finrank_le ((U ⊓ slM n s) ⊔ LinearMap.ker f)
    unfold slDim
    rw [e]
    omega
  · rw [sl_dim_ge U hs]
    exact Nat.zero_le _

/-- `piv U ⊆ piv W` for `U ≤ W`, stage by stage. -/
theorem sl_dim_step_mono {U W : Submodule K (Fin n → K)} (h : U ≤ W) (s : ℕ) :
    slDim U s - slDim U (s + 1) ≤ slDim W s - slDim W (s + 1) := by
  by_cases hU : U ⊓ slM n s ≤ slM n (s + 1)
  · have : U ⊓ slM n s = U ⊓ slM n (s + 1) :=
      le_antisymm (le_inf inf_le_left hU) (inf_le_inf_left U (sl_M_anti (Nat.le_succ s)))
    unfold slDim
    rw [this, Nat.sub_self]
    exact Nat.zero_le _
  · obtain ⟨x, hx, hx'⟩ := IsConcreteLE.not_le_iff_exists.mp hU
    have hlt : W ⊓ slM n (s + 1) < W ⊓ slM n s := by
      refine lt_of_le_of_ne (inf_le_inf_left W (sl_M_anti (Nat.le_succ s))) fun heq => hx' ?_
      have : x ∈ W ⊓ slM n s := ⟨h (Submodule.mem_inf.mp hx).1, (Submodule.mem_inf.mp hx).2⟩
      rw [← heq] at this
      exact (Submodule.mem_inf.mp this).2
    have h1 := Submodule.finrank_lt_finrank_of_lt hlt
    have h2 := sl_dim_succ_le U s
    unfold slDim at h2 ⊢
    omega

/-- A column in `M_s` whose restriction to `[s, s')` vanishes is in `M_s'`. -/
theorem sl_mem_M_of_restr {s s' : ℕ} {x : Fin n → K} (hx : x ∈ (slM n s : Submodule K (Fin n → K)))
    (h0 : slRestr n s s' x = 0) : x ∈ (slM n s' : Submodule K (Fin n → K)) := by
  intro i hi
  rcases Nat.lt_or_ge i.val s with h | h
  · exact hx i h
  · have := congrFun h0 i
    rw [sl_restr_apply, if_pos ⟨h, hi⟩] at this
    exact this

/-- The restriction of `U ⊓ M_s` to `[s, s')` has dimension `slDim U s - slDim U s'` (its kernel is
`U ⊓ M_s'`). -/
theorem sl_finrank_restr (U : Submodule K (Fin n → K)) {s s' : ℕ} (h : s ≤ s') :
    finrank K ↥((U ⊓ slM n s).map (slRestr n s s')) + slDim U s' = slDim U s := by
  have e : (U ⊓ slM n s) ⊓ LinearMap.ker (slRestr n s s') = U ⊓ slM n s' := by
    ext x
    simp only [Submodule.mem_inf, LinearMap.mem_ker]
    constructor
    · rintro ⟨⟨hU, hx⟩, h0⟩
      exact ⟨hU, sl_mem_M_of_restr hx h0⟩
    · rintro ⟨hU, hx⟩
      refine ⟨⟨hU, sl_M_anti h hx⟩, ?_⟩
      funext i
      rw [sl_restr_apply]
      split_ifs with hi
      · exact hx i hi.2
      · rfl
  have := sl_finrank_map_add (U ⊓ slM n s) (slRestr n s s')
  rw [e] at this
  exact this

end RKShort

end
