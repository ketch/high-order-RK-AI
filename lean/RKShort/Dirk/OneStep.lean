import RKShort.Dirk.Facts
import RKShort.OneStep

/-!
# `lem:onestep` for DIRK tableaux (TeX 201–206; port of `RKShort/OneStep.lean`)

Blueprint: `lean/notes/dirk/blueprint.md`, step F. The tableau-independent helpers of
`RKShort/OneStep.lean` (`RestrictsIso`, `restrFrom`, `two_surj_of_rows`, the counting lemmas) are
reused. The two changes of TeX 205: a row `u` ending at index `t` is replaced by
`u (A - a_tt)` (on the relevant stages), and a column `y` starting at index `U` by
`(A - a_UU) y`; the eigen facts are `IsMinimal.F_eigen` and `IsMinimal.row_eigen`.
Relevant stages: indices `≥ ι` (`s0 = T.iota`), for a normalized tableau.
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace DTab

variable {n p : ℕ}

/-- In a normalized tableau the columns of `F_k` vanish at the irrelevant stage. -/
theorem dk_F_irrel {T : DTab K n} (hN : T.Normalized) {k : ℕ} {y : Fin n → K} (hy : y ∈ T.F k)
    (i : Fin n) (hi : (i : ℕ) < T.iota) : y i = 0 := by
  have h1 : T.iota = 1 := by have := T.iota_le_one; omega
  obtain ⟨hn, -, -⟩ := hN (dk_iota_one h1)
  have : i = ⟨0, hn⟩ := Fin.ext (by simp; omega)
  subst this
  obtain ⟨z, -, hz0, rfl⟩ := (T.mem_F_iff).1 hy
  rw [dk_col_apply_zero hN h1 hn, hz0, Polynomial.eval_zero, zero_mul]

/-- `u` is a row on the relevant stages that vanishes at the indices `≥ t`. -/
def DkSupp (T : DTab K n) (u : Fin n → K) (t : ℕ) : Prop :=
  (∀ i : Fin n, (i : ℕ) < T.iota → u i = 0) ∧ ∀ i : Fin n, t ≤ (i : ℕ) → u i = 0

theorem dk_vecMul_sub_apply (u : Fin n → K) (M : Matrix (Fin n) (Fin n) K) (χ : K) (i : Fin n) :
    (u ᵥ* (M - χ • (1 : Matrix (Fin n) (Fin n) K))) i = (u ᵥ* M) i - χ * u i := by
  rw [vecMul_sub, vecMul_smul, vecMul_one, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]

theorem dk_sub_mulVec_apply (M : Matrix (Fin n) (Fin n) K) (χ : K) (y : Fin n → K) (i : Fin n) :
    ((M - χ • (1 : Matrix (Fin n) (Fin n) K)) *ᵥ y) i = (M *ᵥ y) i - χ * y i := by
  rw [sub_mulVec, smul_mulVec, one_mulVec, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]

/-- `u (A - a_tt)` ends earlier than `u`. -/
theorem dk_supp_A (T : DTab K n) {u : Fin n → K} {t : ℕ} (hu : T.DkSupp u (t + 1)) (ht : t < n) :
    T.DkSupp (restrFrom T.iota (u ᵥ* (T.A - T.A ⟨t, ht⟩ ⟨t, ht⟩ • 1))) t := by
  refine ⟨fun i hi => by simp [restrFrom, hi], fun j hj => ?_⟩
  simp only [restrFrom]
  split_ifs
  · rfl
  rw [dk_vecMul_sub_apply]
  simp only [vecMul, dotProduct]
  rw [Finset.sum_eq_single ⟨t, ht⟩]
  · rcases Nat.lt_or_ge t j with h | h
    · rw [T.lowerTri ⟨t, ht⟩ j (Fin.lt_def.mpr h), hu.2 j (by omega)]; ring
    · rw [show j = ⟨t, ht⟩ from Fin.ext (by simp; omega)]; ring
  · intro i _ hi
    rcases Nat.lt_or_ge (i : ℕ) t with h | h
    · rw [T.lowerTri i j (Fin.lt_def.mpr (by omega)), mul_zero]
    · rw [hu.2 i (by have : (i : ℕ) ≠ t := fun e => hi (Fin.ext e); omega), zero_mul]
  · intro h; exact absurd (Finset.mem_univ _) h

/-- `u (C - c_t)` ends earlier than `u`. -/
theorem dk_supp_C (T : DTab K n) {u : Fin n → K} {t : ℕ} (hu : T.DkSupp u (t + 1)) (ht : t < n) :
    T.DkSupp (u ᵥ* (T.C - T.c ⟨t, ht⟩ • 1)) t := by
  refine ⟨fun i hi => by rw [dk_vecMul_sub_apply, T.vecMul_C, hu.1 i hi]; ring, fun i hi => ?_⟩
  rw [dk_vecMul_sub_apply, T.vecMul_C]
  by_cases h : (i : ℕ) = t
  · rw [show i = ⟨t, ht⟩ from Fin.ext h]; ring
  · rw [hu.2 i (by omega)]; ring

theorem dk_annih_A {T : DTab K n} (hN : T.Normalized) {k : ℕ} {r : Fin n → K} (χ : K)
    (hF : Annihilates r (T.F (k + 1))) :
    Annihilates (restrFrom T.iota (r ᵥ* (T.A - χ • 1))) (T.F k) := by
  intro x hx
  rw [two_restrFrom_dot _ (fun i hi => dk_F_irrel hN hx i hi), ← dotProduct_mulVec, sub_mulVec,
    smul_mulVec, one_mulVec, dotProduct_sub, dotProduct_smul, hF _ (T.A_mulVec_mem_F hx),
    hF _ (T.F_mono (Nat.le_succ k) hx), smul_zero, sub_zero]

theorem dk_annih_C {T : DTab K n} {k : ℕ} {r : Fin n → K} (χ : K)
    (hF : Annihilates r (T.F (k + 1))) : Annihilates (r ᵥ* (T.C - χ • 1)) (T.F k) := by
  intro x hx
  rw [← dotProduct_mulVec, sub_mulVec, smul_mulVec, one_mulVec, dotProduct_sub, dotProduct_smul,
    hF _ (T.C_mulVec_mem_F hx), hF _ (T.F_mono (Nat.le_succ k) hx), smul_zero, sub_zero]

theorem dk_F_sup_span {T : DTab K n} {k : ℕ}
    (hdim : finrank K (T.F (k + 1)) = finrank K (T.F k) + 1)
    {y : Fin n → K} (hy : y ∈ T.F (k + 1)) (hy' : y ∉ T.F k) :
    ∀ x ∈ T.F (k + 1), ∃ x' ∈ T.F k, ∃ c : K, x = x' + c • y := by
  set W := T.F k ⊔ Submodule.span K {y}
  have hle : W ≤ T.F (k + 1) := sup_le (T.F_mono (Nat.le_succ k))
    (by rw [Submodule.span_le, Set.singleton_subset_iff]; exact hy)
  have hlt : T.F k < W := lt_of_le_of_ne le_sup_left (fun h => hy' (by
    rw [h]; exact Submodule.mem_sup_right (Submodule.mem_span_singleton_self y)))
  have h1 := Submodule.finrank_lt_finrank_of_lt hlt
  have h2 := Submodule.finrank_mono hle
  have hW : W = T.F (k + 1) := Submodule.eq_of_le_of_finrank_eq hle (by omega)
  intro x hx
  rw [← hW] at hx
  obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.mp hx
  obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.mp hb
  exact ⟨a, ha, c, rfl⟩

/-- Rows vanishing after `T₀` that annihilate `F_k` and hence `F_{k+1}` are zero (TeX 205). -/
theorem IsMinimal.dk_rows_zero [CharZero K] {T : DTab K n} (hT : T.IsMinimal p)
    (hN : T.Normalized) {k : ℕ} (hk : T.iota + 2 ≤ k) {T₀ : ℕ}
    (hT₀ : ∀ u : Fin n → K, (∀ i : Fin n, (i : ℕ) < T.iota → u i = 0) →
      (∀ i : Fin n, T₀ ≤ (i : ℕ) → u i = 0) → Annihilates u (T.F k) → Annihilates u (T.F (k + 1)))
    (u : Fin n → K) (hrel : ∀ i : Fin n, (i : ℕ) < T.iota → u i = 0)
    (hu : ∀ i : Fin n, T₀ ≤ (i : ℕ) → u i = 0) (huF : Annihilates u (T.F k)) : u = 0 := by
  suffices H : ∀ t : ℕ, t ≤ T₀ → ∀ u : Fin n → K, T.DkSupp u t → Annihilates u (T.F k) → u = 0
    from H T₀ le_rfl u ⟨hrel, hu⟩ huF
  intro t
  induction t with
  | zero =>
    intro _ u hu _
    funext i
    exact hu.2 i (Nat.zero_le _)
  | succ t ih =>
    intro ht u hu huF
    have huF1 : Annihilates u (T.F (k + 1)) :=
      hT₀ u hu.1 (fun i hi => hu.2 i (by omega)) huF
    by_cases htn : t < n
    · have hA0 := ih (by omega) _ (T.dk_supp_A hu htn) (dk_annih_A hN _ huF1)
      have hC0 := ih (by omega) _ (T.dk_supp_C hu htn) (dk_annih_C _ huF1)
      refine hT.row_eigen hN (κ := T.A ⟨t, htn⟩ ⟨t, htn⟩) (l := T.c ⟨t, htn⟩) hu.1
        (fun x hx => huF x (T.F_mono hk hx)) (fun i hi => ?_) (fun i hi => ?_)
      · have := congrFun hA0 i
        simp only [restrFrom, if_neg (show ¬ (i : ℕ) < T.iota by omega), Pi.zero_apply,
          dk_vecMul_sub_apply] at this
        exact sub_eq_zero.mp this
      · have := congrFun hC0 i
        rw [dk_vecMul_sub_apply, Pi.zero_apply] at this
        exact sub_eq_zero.mp this
    · exact ih (by omega) u ⟨hu.1, fun i hi => by have := i.isLt; omega⟩ huF

/-- No nonzero column of `F_k` vanishes before `T₀` (TeX 205, with `(A - a_ττ) y`). -/
theorem IsMinimal.dk_tail_zero [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {k : ℕ}
    (hk1 : k + 1 ≤ p) {T₀ : ℕ}
    (hmax : ∀ t : ℕ, T₀ < t → ∀ y ∈ T.F (k + 1), (∀ i : Fin n, (i : ℕ) < t → y i = 0) →
      y ∈ T.F k) :
    ∀ y ∈ T.F k, (∀ i : Fin n, (i : ℕ) < T₀ → y i = 0) → y = 0 := by
  classical
  intro y0 hy0 hy0T
  by_contra hne
  let G : ℕ → Prop := fun t => ∃ y ∈ T.F k, y ≠ 0 ∧ ∀ i : Fin n, (i : ℕ) < t → y i = 0
  have hGT : G T₀ := ⟨y0, hy0, hne, hy0T⟩
  have hGn : ¬ G n := fun ⟨y, _, hy, hyv⟩ => hy (funext fun i => hyv i i.isLt)
  have hTn : T₀ ≤ n := by
    by_contra h
    exact hGn ⟨y0, hy0, hne, fun i hi => hy0T i (by omega)⟩
  have hGU : G (Nat.findGreatest G n) := Nat.findGreatest_spec hTn hGT
  have hUn : Nat.findGreatest G n < n :=
    lt_of_le_of_ne (Nat.findGreatest_le n) (fun h => hGn (h ▸ hGU))
  have hmaxU : ¬ G (Nat.findGreatest G n + 1) :=
    Nat.findGreatest_is_greatest (Nat.lt_succ_self _) (by omega)
  have hTU : T₀ ≤ Nat.findGreatest G n := Nat.le_findGreatest hTn hGT
  set U := Nat.findGreatest G n
  obtain ⟨y, hy, hyne, hyU⟩ := hGU
  set iU : Fin n := ⟨U, hUn⟩
  have hcol : ∀ w ∈ T.F (k + 1), (∀ i : Fin n, (i : ℕ) < U + 1 → w i = 0) → w = 0 := by
    intro w hw hw0
    by_contra hw'
    by_cases hwk : w ∈ T.F k
    · exact hmaxU ⟨w, hwk, hw', hw0⟩
    · exact hwk (hmax (U + 1) (by omega) w hw hw0)
  have hyk1 : y ∈ T.F (k + 1) := T.F_mono (Nat.le_succ k) hy
  have hA : (T.A - T.A iU iU • 1) *ᵥ y = 0 := by
    refine hcol _ (by
      rw [sub_mulVec, smul_mulVec, one_mulVec]
      exact sub_mem (T.A_mulVec_mem_F hy) (Submodule.smul_mem _ _ hyk1)) (fun i hi => ?_)
    rw [dk_sub_mulVec_apply]
    simp only [mulVec, dotProduct]
    rw [Finset.sum_eq_single iU]
    · by_cases h : (i : ℕ) = U
      · rw [show i = iU from Fin.ext h]; ring
      · rw [T.lowerTri i iU (Fin.lt_def.mpr (by simp [iU]; omega)), hyU i (by omega)]; ring
    · intro l _ hl
      rcases Nat.lt_or_ge (l : ℕ) U with h | h
      · rw [hyU l h, mul_zero]
      · rw [T.lowerTri i l (Fin.lt_def.mpr (by
          have : (l : ℕ) ≠ U := fun e => hl (Fin.ext e); omega)), zero_mul]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hC : (T.C - T.c iU • 1) *ᵥ y = 0 := by
    refine hcol _ (by
      rw [sub_mulVec, smul_mulVec, one_mulVec]
      exact sub_mem (T.C_mulVec_mem_F hy) (Submodule.smul_mem _ _ hyk1)) (fun i hi => ?_)
    rw [dk_sub_mulVec_apply, T.C_mulVec]
    by_cases h : (i : ℕ) = U
    · rw [show i = iU from Fin.ext h]; ring
    · rw [hyU i (by omega)]; ring
  rw [sub_mulVec, smul_mulVec, one_mulVec, sub_eq_zero] at hA hC
  exact hyne (hT.F_eigen hk1 hy hA hC)

/-- **`lem:onestep`** for a normalized minimal tableau (TeX 201–206), in the form of RKShort:
`F_k` restricts isomorphically to the first `d_k` relevant stages and `F_{k+1}` to the first
`d_k + 1`, and these stages exist. Needs `ι + 2 ≤ k ≤ p - 1` only. -/
theorem IsMinimal.dk_onestep [CharZero K] {T : DTab K n} (hT : T.IsMinimal p)
    (hN : T.Normalized) {k : ℕ} (hk : T.iota + 2 ≤ k) (hkp : k + 1 ≤ p)
    (hdim : finrank K (T.F (k + 1)) = finrank K (T.F k) + 1) :
    RestrictsIso T.iota (finrank K (T.F k)) (T.F k) ∧
    RestrictsIso T.iota (finrank K (T.F k) + 1) (T.F (k + 1)) ∧
    T.iota + finrank K (T.F k) + 1 ≤ n := by
  classical
  have hlt : T.F k < T.F (k + 1) :=
    lt_of_le_of_ne (T.F_mono (Nat.le_succ k)) (fun h => by rw [h] at hdim; omega)
  obtain ⟨y1, hy1, hy1'⟩ := IsConcreteLE.exists_of_lt hlt
  let G : ℕ → Prop := fun t =>
    ∃ y ∈ T.F (k + 1), y ∉ T.F k ∧ ∀ i : Fin n, (i : ℕ) < t → y i = 0
  have hG0 : G 0 := ⟨y1, hy1, hy1', fun i hi => absurd hi (Nat.not_lt_zero _)⟩
  have hGn : ¬ G n := fun ⟨y, _, hy, hyv⟩ =>
    hy (by rw [show y = 0 from funext fun i => hyv i i.isLt]; exact zero_mem _)
  have hGT : G (Nat.findGreatest G n) := Nat.findGreatest_spec (Nat.zero_le n) hG0
  have hTn : Nat.findGreatest G n < n :=
    lt_of_le_of_ne (Nat.findGreatest_le n) (fun h => hGn (h ▸ hGT))
  have hs0T : T.iota ≤ Nat.findGreatest G n :=
    Nat.le_findGreatest (by have := T.iota_le_one; omega)
      ⟨y1, hy1, hy1', fun i hi => dk_F_irrel hN hy1 i hi⟩
  have hmax : ∀ t : ℕ, Nat.findGreatest G n < t → ∀ y ∈ T.F (k + 1),
      (∀ i : Fin n, (i : ℕ) < t → y i = 0) → y ∈ T.F k := by
    intro t ht y hy hy0
    by_contra hyk
    by_cases htn : t ≤ n
    · exact Nat.findGreatest_is_greatest ht htn ⟨y, hy, hyk, hy0⟩
    · exact hyk (by
        rw [show y = 0 from funext fun i => hy0 i (by have := i.isLt; omega)]; exact zero_mem _)
  set T₀ := Nat.findGreatest G n
  set d := finrank K (T.F k)
  obtain ⟨ys, hys, hys', hysT⟩ := hGT
  have hagree : ∀ u : Fin n → K, (∀ i : Fin n, (i : ℕ) < T.iota → u i = 0) →
      (∀ i : Fin n, T₀ ≤ (i : ℕ) → u i = 0) → Annihilates u (T.F k) →
      Annihilates u (T.F (k + 1)) := by
    intro u _ huT huF x hx
    obtain ⟨x', hx', c, rfl⟩ := dk_F_sup_span hdim hys hys' x hx
    have : u ⬝ᵥ ys = 0 := by
      simp only [dotProduct]
      refine Finset.sum_eq_zero fun i _ => ?_
      rcases Nat.lt_or_ge i T₀ with h | h
      · rw [hysT i h, mul_zero]
      · rw [huT i h, zero_mul]
    rw [dotProduct_add, dotProduct_smul, huF x' hx', this, smul_zero, add_zero]
  have hsurj : ∀ g : Fin n → K, ∃ y ∈ T.F k,
      ∀ i : Fin n, T.iota ≤ (i : ℕ) → (i : ℕ) < T₀ → y i = g i := by
    intro g
    obtain ⟨y, hy, hyg⟩ := two_surj_of_rows (T.F k)
      (fun i : Fin n => T.iota ≤ (i : ℕ) ∧ (i : ℕ) < T₀)
      (fun u hu huF => hT.dk_rows_zero hN hk hagree u (fun i hi => hu i (by omega))
        (fun i hi => hu i (by omega)) huF) g
    exact ⟨y, hy, fun i h1 h2 => hyg i ⟨h1, h2⟩⟩
  have hle1 : T₀ - T.iota ≤ d := two_le_finrank_of_surj (T.F k) hTn.le hsurj
  have htail := hT.dk_tail_zero (by omega) hmax
  have hinj : ∀ y ∈ T.F k, (∀ i : Fin n, T.iota ≤ (i : ℕ) → (i : ℕ) < T₀ → y i = 0) → y = 0 :=
    fun y hy h0 => htail y hy (fun i hi =>
      if h : T.iota ≤ (i : ℕ) then h0 i h hi else dk_F_irrel hN hy i (by omega))
  have hle2 : d ≤ T₀ - T.iota := two_finrank_le_of_inj (T.F k) hTn.le hinj
  have hT0 : T₀ = T.iota + d := by omega
  have hinj1 : ∀ y ∈ T.F (k + 1),
      (∀ i : Fin n, T.iota ≤ (i : ℕ) → (i : ℕ) < T.iota + (d + 1) → y i = 0) → y = 0 := by
    intro y hy h0
    have hy0 : ∀ i : Fin n, (i : ℕ) < T₀ + 1 → y i = 0 := fun i hi =>
      if h : T.iota ≤ (i : ℕ) then h0 i h (by omega) else dk_F_irrel hN hy i (by omega)
    exact htail y (hmax (T₀ + 1) (by omega) y hy hy0) (fun i hi => hy0 i (by omega))
  refine ⟨two_restrictsIso_of (fun g => ?_) (fun y hy h0 => hinj y hy fun i h1 h2 =>
    h0 i h1 (by omega)), two_restrictsIso_of (fun g => ?_) hinj1, by omega⟩
  · obtain ⟨y, hy, hyg⟩ := hsurj g
    exact ⟨y, hy, fun i h1 h2 => hyg i h1 (by omega)⟩
  · exact two_exists_of_inj (T.F (k + 1)) (by omega) (by omega) hinj1 g

end DTab

end RKShort

end
