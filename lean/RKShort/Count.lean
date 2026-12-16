import RKShort.End
import RKShort.Bridge

/-!
# Counting dimensions: orders 5, 6, 7 and `thm:count` (TeX 521–578)

Blueprint: `lean/notes/short/cnt_blueprint.md`.

For a minimal generalized tableau of order `p` with `n` stages (`T.IsMinimal p`):

* `IsMinimal.order5_dims` (TeX 528–531): for `p = 5`, `dim F_2 = 1` and `dim E_2 = 4`.
* `IsMinimal.order5` (TeX 521–540): `p = 5` needs `n ≥ 6`.
* `IsMinimal.count_even`, `IsMinimal.count_odd` (`thm:count`, TeX 544–560), for `p ≥ 4`:
  `p = 2q` gives `n ≥ p - 1 + dim F_q + [b μ̂₁ ≠ 0]` and `n ≥ 3p/2 - 2` (written `3p ≤ 2n + 4`);
  `p = 2q + 1` gives `n ≥ p + dim F_q` and `n ≥ 3(p-1)/2` (written `3(p-1) ≤ 2n`).
* `IsMinimal.order6`, `IsMinimal.order7`: orders 6 and 7 need 7 and 9 stages.

Consequences for every generalized tableau with `HasOrder p` (through a minimal one,
`exists_isMinimal`) and for classical explicit methods with caterpillar order `p`
(`RK.MCaterpillarOrder`, through `hasOrder_classicalTab_iff`), with `s` stages:
`3p ≤ 2s + 4` (`p` even), `3(p-1) ≤ 2s` (`p` odd), and `s ≥ 6, 7, 9` at orders `5, 6, 7`.
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-! ## The order-five bound (TeX 521–540) -/

/-- For `p = 5`: `dim F_2 = 1` (`F_2 = span {μ₂ η}`, TeX 529–530) and `dim E_2 = 4` (TeX 528–531). -/
theorem IsMinimal.order5_dims [CharZero K] {T : GTab K n} (hT : T.IsMinimal 5) :
    finrank K (T.F 2) = 1 ∧ finrank K (T.E 2) = 4 := by
  have hn := hT.pos (by norm_num)
  have hη := hT.eta_first_ne hn
  have hspan : T.F 2 = Submodule.span K {T.mu 2 *ᵥ T.η} := by
    unfold F
    congr 1
    ext x
    simp only [Set.mem_ofPred_eq, Set.mem_singleton_iff]
    constructor
    · rintro ⟨w, j, hj, hl, rfl⟩
      obtain rfl : j = 2 := by omega
      obtain rfl : w = [] := List.eq_nil_of_length_eq_zero (by omega)
      simp
    · rintro rfl
      exact ⟨[], 2, le_rfl, by simp, by simp⟩
  have hle : finrank K (T.F 2) ≤ 1 := by
    rw [hspan]
    by_cases h0 : T.mu 2 *ᵥ T.η = 0
    · rw [h0, Submodule.span_singleton_eq_bot.mpr rfl, finrank_bot]; omega
    · rw [finrank_span_singleton h0]
  have hge := hT.finrank_F_ge (j := 2) (by norm_num) (by norm_num)
  have hE := hT.1.finrank_E hn hη (ℓ := 2) (by norm_num)
  omega

/-! ## `thm:count` (TeX 544–560) -/

open Classical in
/-- **`thm:count`, even order** (TeX 544–548, 556–558): for `p = 2q ≥ 4`,
`n ≥ p - 1 + dim F_q + [b μ̂₁ ≠ 0] ≥ 3p/2 - 2`. -/
theorem IsMinimal.count_even [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 4 ≤ p) :
    p - 1 + finrank K (T.F q) + (if T.b ᵥ* T.muHat 1 ≠ 0 then 1 else 0) ≤ n ∧
      3 * p ≤ 2 * n + 4 := by
  subst hpq
  have hn := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  have hcut := hT.1.cut_E (k := q - 1) (ℓ := q) (by omega)
  have hE := hT.1.finrank_E hn hη (ℓ := q) (by omega)
  have hFh := hT.finrank_Fhat_ge (j := q - 1) (by omega) (by omega)
  have hF := hT.finrank_F_ge (j := q) (by omega) (by omega)
  split_ifs at hFh ⊢ <;> constructor <;> omega

/-- **`thm:count`, odd order** (TeX 549–552, 556–560): for `p = 2q + 1 ≥ 4`,
`n ≥ p + dim F_q ≥ 3(p-1)/2`. -/
theorem IsMinimal.count_odd [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 4 ≤ p) :
    p + finrank K (T.F q) ≤ n ∧ 3 * (p - 1) ≤ 2 * n := by
  subst hpq
  have hn := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  have hE := hT.1.finrank_E hn hη (ℓ := q) (by omega)
  have hF := hT.finrank_F_ge (j := q) (by omega) (by omega)
  have hFh := hT.finrank_Fhat_ge (j := q) (by omega) (by omega)
  have key : 2 * q + 1 + finrank K (T.F q) ≤ n := by
    by_cases hb : T.b ᵥ* T.muHat 1 = 0
    · obtain ⟨-, hA, hC⟩ := hT.end_a hn hb
      have he0 : (Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) : Fin n → K) ≠ 0 := by
        intro h
        have := congrFun h ⟨n - 1, by omega⟩
        simp at this
      obtain ⟨hnot, horth⟩ := hT.end_b (q := q) (by omega) he0 hA hC
      have h1 := finrank_add_finrank_le_of_orth _ _ horth
      rw [cnt_finrank_sup_span hnot] at h1
      simp only [hb, ne_eq, not_true_eq_false, ite_false] at hFh
      omega
    · have hcut := hT.1.cut_E (k := q) (ℓ := q) (by omega)
      simp only [hb, ne_eq, not_false_eq_true, ite_true] at hFh
      omega
  constructor <;> omega

/-- **The order-five bound** (TeX 521–540): a minimal generalized tableau of order 5 has at least
6 stages. Proved as the case `p = 5` of `count_odd`, not by the TeX's separate argument; the
dimension facts of that argument are `order5_dims`. -/
theorem IsMinimal.order5 [CharZero K] {T : GTab K n} (hT : T.IsMinimal 5) : 6 ≤ n := by
  have := (hT.count_odd (q := 2) rfl (by norm_num)).2; omega

/-- **`thm:count`, order 6** (TeX 553): a minimal generalized tableau of order 6 has at least
7 stages. -/
theorem IsMinimal.order6 [CharZero K] {T : GTab K n} (hT : T.IsMinimal 6) : 7 ≤ n := by
  have := (hT.count_even (q := 3) rfl (by norm_num)).2; omega

/-- **`thm:count`, order 7** (TeX 553): a minimal generalized tableau of order 7 has at least
9 stages. -/
theorem IsMinimal.order7 [CharZero K] {T : GTab K n} (hT : T.IsMinimal 7) : 9 ≤ n := by
  have := (hT.count_odd (q := 3) rfl (by norm_num)).2; omega

/-! ## Every generalized tableau of order `p` -/

/-- `thm:count` for any generalized tableau with `s` stages and order `p = 2q ≥ 4`: `3p ≤ 2s + 4`. -/
theorem HasOrder.count_even [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q) (hp : 4 ≤ p) : 3 * p ≤ 2 * s + 4 := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := (hT'.count_even hpq hp).2; omega

/-- `thm:count` for any generalized tableau with `s` stages and order `p = 2q + 1 ≥ 4`:
`3(p-1) ≤ 2s`. -/
theorem HasOrder.count_odd [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hp : 4 ≤ p) : 3 * (p - 1) ≤ 2 * s := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := (hT'.count_odd hpq hp).2; omega

/-- Orders 5, 6, 7 need at least 6, 7, 9 stages, for any generalized tableau. -/
theorem HasOrder.stages_567 [CharZero K] {s : ℕ} {T : GTab K s} :
    (T.HasOrder 5 → 6 ≤ s) ∧ (T.HasOrder 6 → 7 ≤ s) ∧ (T.HasOrder 7 → 9 ≤ s) := by
  refine ⟨fun h => ?_, fun h => ?_, fun h => ?_⟩
  · have := h.count_odd (q := 2) rfl (by norm_num); omega
  · have := h.count_even (q := 3) rfl (by norm_num); omega
  · have := h.count_odd (q := 3) rfl (by norm_num); omega

end GTab

/-! ## Classical explicit methods (caterpillar conditions, `RK.MCaterpillarOrder`) -/

variable {s p : ℕ}

/-- `thm:count` for a classical explicit method (strictly lower triangular `M`, `s` stages)
satisfying the caterpillar conditions through order `p = 2q ≥ 4`: `3p ≤ 2s + 4`. -/
theorem classical_count_even [CharZero K] {M : Matrix (Fin s) (Fin s) K} (hM : RK.StrictLower M)
    {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ} (hpq : p = 2 * q) (hp : 4 ≤ p) :
    3 * p ≤ 2 * s + 4 :=
  ((hasOrder_classicalTab_iff M hM b p).2 h).count_even hpq hp

/-- `thm:count` for a classical explicit method satisfying the caterpillar conditions through
order `p = 2q + 1 ≥ 4`: `3(p-1) ≤ 2s`. -/
theorem classical_count_odd [CharZero K] {M : Matrix (Fin s) (Fin s) K} (hM : RK.StrictLower M)
    {b : Fin s → K} (h : RK.MCaterpillarOrder M b p) {q : ℕ} (hpq : p = 2 * q + 1) (hp : 4 ≤ p) :
    3 * (p - 1) ≤ 2 * s :=
  ((hasOrder_classicalTab_iff M hM b p).2 h).count_odd hpq hp

/-- **Orders 5, 6, 7** (TeX 521–540, 553): an explicit method satisfying the caterpillar
conditions through order 5, 6 or 7 has at least 6, 7 or 9 stages. -/
theorem classical_stages_567 [CharZero K] {M : Matrix (Fin s) (Fin s) K} (hM : RK.StrictLower M)
    {b : Fin s → K} :
    (RK.MCaterpillarOrder M b 5 → 6 ≤ s) ∧ (RK.MCaterpillarOrder M b 6 → 7 ≤ s) ∧
      (RK.MCaterpillarOrder M b 7 → 9 ≤ s) := by
  obtain ⟨h5, h6, h7⟩ := (GTab.HasOrder.stages_567 (T := classicalTab M hM b))
  exact ⟨fun h => h5 ((hasOrder_classicalTab_iff M hM b 5).2 h),
    fun h => h6 ((hasOrder_classicalTab_iff M hM b 6).2 h),
    fun h => h7 ((hasOrder_classicalTab_iff M hM b 7).2 h)⟩

end RKShort

end
