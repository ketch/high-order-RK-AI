import RKShort.Situation
import RKShort.SitNoEig
import RKShort.Growth
import RKShort.Minimal
import RKShort.Algebra.Differentiation

/-!
# `lem:typezero` (TeX 1094–1126)

`writeup/proof/short_proofs.tex`, Section "Order 11 and higher": if `b μ̂₁ ≠ 0` and
`ker A ∩ ker (I - C) = 0`, then `dim F̂₄ ≥ 5`.

The TeX proof is that of `lem:opening` and `lem:six` with all indices lowered by one, in the
transposed and reversed coordinates of situation (iii) (TeX 1100–1102). We follow it literally:

* `Sit.typezero`: the proof in those coordinates, for any `S : Sit K n` with all stages relevant
  (`s0 = 0`), `p ≥ 9`, and `δ = A z - D z` nonzero at the first stage. Besides `δ₁ ≠ 0` (which gives
  part (a) for `r = 1`), the proof uses only the fields of `Sit`: `strictLower`, `F_mono`, `A_mem`,
  `D_mem`, `resid`, `delta`, fact (b) `row_eig` (part (a) for `r ≥ 2`, parts (d) and (f)), fact (c)
  `pow_notMem` (part (c), and `n ≥ 5`), `growth`.
* `IsMinimal.typezero`: the statement for a minimal tableau, from the `Sit` of situation (iii)
  (`exists_sit_noEig`) with its explicit `A`, `d`, `z`; there `δ₁ = -(1 - c_n) b_n ≠ 0`, since
  `b_n ≠ 0` (`b_last_ne`) and `c_n = 1` would make `e_n` a nonzero column with `A e_n = 0`,
  `C e_n = e_n`.

Indices are 0-based: the TeX's stage `i` is the index `i - 1`. A row "on stages `1, …, r`" is a row
whose entries at the indices `≥ r` vanish. Instead of `ν_k(u) = u D^k z / k!` the proof uses the
moments `u D^k z` (no factorials).

Blueprint: `lean/notes/short/tz_blueprint.md`. Helper prefix `tz_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-! ## Linear algebra helpers -/

section Helpers

variable {n : ℕ}

theorem tz_restrFrom_zero (v : Fin n → K) : restrFrom 0 v = v := by
  funext i
  simp [restrFrom]

/-- A row on stages `1, …, r + 1` times a strictly lower triangular matrix is on stages
`1, …, r`. -/
theorem tz_vecMul_on {A : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A) {u : Fin n → K}
    {r : ℕ} (hu : ∀ i : Fin n, r + 1 ≤ (i : ℕ) → u i = 0) :
    ∀ j : Fin n, r ≤ (j : ℕ) → (u ᵥ* A) j = 0 := by
  intro j hj
  simp only [vecMul, dotProduct]
  refine Finset.sum_eq_zero fun i _ => ?_
  by_cases hi : r + 1 ≤ (i : ℕ)
  · rw [hu i hi, zero_mul]
  · rw [hA i j (by rw [Fin.le_iff_val_le_val]; omega), mul_zero]

/-- For a row `u` on stages `1, …, r + 1`, `u (D - d_{r+1})` is on stages `1, …, r`. -/
theorem tz_diag_on (d : Fin n → K) {u : Fin n → K} {r : ℕ} (hr : r < n)
    (hu : ∀ i : Fin n, r + 1 ≤ (i : ℕ) → u i = 0) :
    ∀ j : Fin n, r ≤ (j : ℕ) → (u ᵥ* diagonal d - d ⟨r, hr⟩ • u) j = 0 := by
  intro j hj
  rw [Pi.sub_apply, vecMul_diagonal, Pi.smul_apply, smul_eq_mul]
  rcases Nat.eq_or_lt_of_le hj with h | h
  · have : j = ⟨r, hr⟩ := Fin.ext h.symm
    subst this
    ring
  · rw [hu j h]
    ring

/-- A strictly lower triangular matrix keeps the columns that vanish at the indices `< r`. -/
theorem tz_A_vanish {A : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A) {y : Fin n → K}
    {r : ℕ} (hy : ∀ i : Fin n, (i : ℕ) < r → y i = 0) :
    ∀ l : Fin n, (l : ℕ) < r → (A *ᵥ y) l = 0 := by
  intro l hl
  simp only [mulVec, dotProduct]
  refine Finset.sum_eq_zero fun m _ => ?_
  by_cases hm : (m : ℕ) < r
  · rw [hy m hm, mul_zero]
  · rw [hA l m (by rw [Fin.le_iff_val_le_val]; omega), zero_mul]

/-- Duality (as `six_surj_of_rows`, for the stages `1, …, r`): if every row on these stages that
annihilates `W` is zero, every assignment of values at these stages is attained in `W`. -/
theorem tz_surj (W : Submodule K (Fin n → K)) (r : ℕ)
    (h : ∀ u : Fin n → K, (∀ i : Fin n, r ≤ (i : ℕ) → u i = 0) → Annihilates u W → u = 0)
    (y : Fin n → K) : ∃ x ∈ W, ∀ i : Fin n, (i : ℕ) < r → x i = y i := by
  classical
  let P : Fin n → Prop := fun i => (i : ℕ) < r
  let π : (Fin n → K) →ₗ[K] (Fin n → K) :=
    { toFun := fun x i => if P i then x i else 0
      map_add' := fun x x' => by funext i; simp only [Pi.add_apply]; split_ifs <;> simp
      map_smul' := fun a x => by
        funext i; simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; split_ifs <;> simp }
  have hπ : ∀ x i, π x i = if P i then x i else 0 := fun _ _ => rfl
  by_cases hy : π y ∈ W.map π
  · obtain ⟨x, hx, hxy⟩ := hy
    refine ⟨x, hx, fun i hi => ?_⟩
    have := congrFun hxy i
    rwa [hπ, hπ, ite_eq_left hi, ite_eq_left hi] at this
  · exfalso
    obtain ⟨f, hf, hfW⟩ := Submodule.exists_dual_map_eq_bot_of_notMem hy inferInstance
    let u : Fin n → K := fun i => if P i then f (Pi.single i 1) else 0
    have hu : ∀ x, u ⬝ᵥ x = f (π x) := by
      intro x
      conv_rhs => rw [← Finset.univ_sum_single (π x)]
      rw [map_sum, dotProduct]
      refine Finset.sum_congr rfl fun i _ => ?_
      have e : (Pi.single i ((π x) i) : Fin n → K) = (π x) i • Pi.single i 1 := by
        funext j
        rw [Pi.smul_apply, Pi.single_apply, Pi.single_apply]
        split_ifs <;> simp
      rw [e, map_smul, smul_eq_mul, hπ]
      simp only [u]
      split_ifs <;> ring
    have hu0 : u = 0 := by
      refine h u (fun i hi => ?_) (fun x hx => ?_)
      · simp only [u]
        exact ite_eq_right (not_lt.2 hi)
      · rw [hu]
        have := Submodule.mem_map_of_mem (f := f) (Submodule.mem_map_of_mem (f := π) hx)
        rwa [hfW, Submodule.mem_bot] at this
    exact hf (by rw [← hu, hu0, zero_dotProduct])

/-- The restriction of `W` to the stages `1, …, r`. -/
def tz_restr (W : Submodule K (Fin n → K)) (r : ℕ) (hr : r ≤ n) : W →ₗ[K] (Fin r → K) where
  toFun x k := (x : Fin n → K) ⟨k, lt_of_lt_of_le k.isLt hr⟩
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

theorem tz_restr_surj (W : Submodule K (Fin n → K)) {r : ℕ} (hr : r ≤ n)
    (h : ∀ u : Fin n → K, (∀ i : Fin n, r ≤ (i : ℕ) → u i = 0) → Annihilates u W → u = 0) :
    Function.Surjective (tz_restr W r hr) := by
  intro y
  obtain ⟨x, hx, hxy⟩ := tz_surj W r h (fun i => if hi : (i : ℕ) < r then y ⟨i, hi⟩ else 0)
  refine ⟨⟨x, hx⟩, funext fun k => ?_⟩
  show x ⟨k, _⟩ = y k
  rw [hxy _ k.isLt]
  simp

/-- If every row on stages `1, …, r` (`r ≤ n`) annihilating `W` is zero, `dim W ≥ r`. -/
theorem tz_finrank_of_rows (W : Submodule K (Fin n → K)) {r : ℕ} (hr : r ≤ n)
    (h : ∀ u : Fin n → K, (∀ i : Fin n, r ≤ (i : ℕ) → u i = 0) → Annihilates u W → u = 0) :
    r ≤ finrank K W := by
  have h' := LinearMap.finrank_range_le (tz_restr W r hr)
  rwa [LinearMap.range_eq_top.2 (tz_restr_surj W hr h), finrank_top,
    Module.finrank_fin_fun] at h'

/-- If moreover `dim W = r`, a column of `W` vanishing at the stages `1, …, r` is zero. -/
theorem tz_col_det (W : Submodule K (Fin n → K)) {r : ℕ} (hr : r ≤ n)
    (h : ∀ u : Fin n → K, (∀ i : Fin n, r ≤ (i : ℕ) → u i = 0) → Annihilates u W → u = 0)
    (hdim : finrank K W = r) {x : Fin n → K} (hx : x ∈ W)
    (h0 : ∀ i : Fin n, (i : ℕ) < r → x i = 0) : x = 0 := by
  have hinj : Function.Injective (tz_restr W r hr) :=
    (LinearMap.injective_iff_surjective_of_finrank_eq_finrank
      (by rw [hdim, Module.finrank_fin_fun])).2 (tz_restr_surj W hr h)
  have e : tz_restr W r hr ⟨x, hx⟩ = tz_restr W r hr 0 := by
    rw [map_zero]
    funext k
    exact h0 _ k.isLt
  exact congrArg Subtype.val (hinj e)

/-- If `dim W ≤ j < n`, a nonzero row on stages `1, …, j + 1` annihilates `W`. -/
theorem tz_exists_row (W : Submodule K (Fin n → K)) {j : ℕ} (hj : j + 1 ≤ n)
    (hW : finrank K W ≤ j) :
    ∃ u : Fin n → K, u ≠ 0 ∧ (∀ i : Fin n, j + 1 ≤ (i : ℕ) → u i = 0) ∧ Annihilates u W := by
  by_contra hne
  push Not at hne
  have := tz_finrank_of_rows W hj (fun u hu hA => by
    by_contra h0
    exact hne u h0 hu hA)
  omega

/-- The first nonzero entry argument of Step 1 of `lem:opening` (TeX 701–705): if `D y = y'` and
`D y' = c A y'` with `D` diagonal and `A` strictly lower triangular, then `y' = 0`. -/
theorem tz_first_zero {A : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A) {d y y' : Fin n → K}
    {c : K} (h1 : diagonal d *ᵥ y = y') (h2 : diagonal d *ᵥ y' = c • (A *ᵥ y')) : y' = 0 := by
  classical
  by_contra hne
  have hex : (Finset.univ.filter fun i => y' i ≠ 0).Nonempty := by
    obtain ⟨i, hi⟩ := Function.ne_iff.1 hne
    exact ⟨i, by simpa using hi⟩
  have hl : y' ((Finset.univ.filter fun i => y' i ≠ 0).min' hex) ≠ 0 := by
    have := Finset.min'_mem _ hex
    simpa using this
  set l := (Finset.univ.filter fun i => y' i ≠ 0).min' hex
  have hlt : ∀ m, m < l → y' m = 0 := by
    intro m hm
    by_contra h
    exact absurd (Finset.min'_le _ m (by simpa using h)) (not_le.2 hm)
  have hAy : (A *ᵥ y') l = 0 := by
    simp only [mulVec, dotProduct]
    refine Finset.sum_eq_zero fun m _ => ?_
    by_cases hm : m < l
    · rw [hlt m hm, mul_zero]
    · rw [hA l m (not_lt.1 hm), zero_mul]
  have e1 := congrFun h1 l
  have e2 := congrFun h2 l
  rw [mulVec_diagonal] at e1 e2
  rw [Pi.smul_apply, hAy, smul_zero] at e2
  have hd : d l ≠ 0 := fun h => hl (by rw [← e1, h, zero_mul])
  exact hl ((mul_eq_zero.1 e2).resolve_left hd)

/-- `u M = c u` gives `u P(M) = P(c) u`. -/
theorem tz_vecMul_aeval {M : Matrix (Fin n) (Fin n) K} {w : Fin n → K} {c : K}
    (h : w ᵥ* M = c • w) (P : K[X]) : w ᵥ* aeval M P = P.eval c • w := by
  have hpow : ∀ k : ℕ, w ᵥ* M ^ k = c ^ k • w := by
    intro k
    induction k with
    | zero => simp
    | succ k ih => rw [pow_succ, ← vecMul_vecMul, ih, smul_vecMul, h, smul_smul, pow_succ]
  induction P using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, vecMul_add, hp, hq, eval_add, add_smul]
  | monomial k a =>
    rw [aeval_monomial, eval_monomial, Algebra.algebraMap_eq_smul_one, smul_mul_assoc, one_mul,
      vecMul_smul, hpow, smul_smul]

/-- The scalar algebra of Step 3 of `lem:opening` with indices lowered by one (TeX 1118–1120), in
moments `s_k = u₂ D^k z` and with `θ = β₃/α₃`, `θ' = β₂/α₂` multiplied out: the four forms of
eq:two and part (c) force `d₂ = d₃`. -/
theorem tz_step3_alg [CharZero K] {a a' b b' s₀ s₁ s₂ d₂ d₃ : K} (ha : a ≠ 0) (ha' : a' ≠ 0)
    (E1 : (2 * a - b) * s₁ = d₃ * a * s₀) (E2 : (3 * a - b) * s₂ = 2 * d₃ * a * s₁)
    (E3 : (a' - b') * s₁ = a' * d₂ * s₀) (E4 : (2 * a' - b') * s₂ = 2 * a' * d₂ * s₁)
    (h01 : ¬ (s₀ = 0 ∧ s₁ = 0)) : d₂ = d₃ := by
  set G := a * a' - a' * b + a * b' with hG
  have f1 : G * s₁ = a * a' * (d₃ - d₂) * s₀ := by linear_combination a' * E1 - a * E3
  have f2 : G * s₂ = 2 * a * a' * (d₃ - d₂) * s₁ := by linear_combination a' * E2 - a * E4
  by_contra hne
  have hd : d₃ - d₂ ≠ 0 := sub_ne_zero.2 (Ne.symm hne)
  have hk : a * a' * (d₃ - d₂) ≠ 0 := mul_ne_zero (mul_ne_zero ha ha') hd
  have h2 : (2 : K) ≠ 0 := two_ne_zero
  by_cases hG0 : G = 0
  · apply h01
    rw [hG0, zero_mul] at f1 f2
    refine ⟨(mul_eq_zero.1 f1.symm).resolve_left hk, ?_⟩
    have : 2 * (a * a' * (d₃ - d₂)) * s₁ = 0 := by linear_combination -f2
    exact (mul_eq_zero.1 this).resolve_left (mul_ne_zero h2 hk)
  · have hs0 : s₀ ≠ 0 := by
      intro h0
      apply h01
      refine ⟨h0, ?_⟩
      rw [h0, mul_zero] at f1
      exact (mul_eq_zero.1 f1).resolve_left hG0
    have hs1 : s₁ ≠ 0 := by
      intro h1
      rw [h1, mul_zero] at f1
      exact hs0 ((mul_eq_zero.1 f1.symm).resolve_left hk)
    have k1 : (G * d₃ - (2 * a - b) * a' * (d₃ - d₂)) * (a * s₀) = 0 := by
      linear_combination (2 * a - b) * f1 - G * E1
    have k2 : (G * d₃ - (3 * a - b) * a' * (d₃ - d₂)) * (2 * a * s₁) = 0 := by
      linear_combination (3 * a - b) * f2 - G * E2
    have m1 := (mul_eq_zero.1 k1).resolve_right (mul_ne_zero ha hs0)
    have m2 := (mul_eq_zero.1 k2).resolve_right (mul_ne_zero (mul_ne_zero h2 ha) hs1)
    exact hk (by linear_combination m1 - m2)

end Helpers

/-! ## The proof in the coordinates of situation (iii) (TeX 1100–1126) -/

namespace Sit

variable {n : ℕ}

theorem tz_F_le (S : Sit K n) {a b : ℕ} (h : a ≤ b) : S.F a ≤ S.F b := by
  induction b, h using Nat.le_induction with
  | base => exact le_rfl
  | succ b _ ih => exact ih.trans (S.F_mono b)

theorem tz_ann_A (S : Sit K n) {u : Fin n → K} {k : ℕ} (hu : Annihilates u (S.F (k + 1))) :
    Annihilates (u ᵥ* S.A) (S.F k) := by
  intro y hy
  rw [← dotProduct_mulVec]
  exact hu _ (S.A_mem k y hy)

theorem tz_ann_D (S : Sit K n) {u : Fin n → K} {k : ℕ} (c : K)
    (hu : Annihilates u (S.F (k + 1))) : Annihilates (u ᵥ* diagonal S.d - c • u) (S.F k) := by
  intro y hy
  rw [sub_dotProduct, ← dotProduct_mulVec, smul_dotProduct, hu _ (S.D_mem k y hy),
    hu _ (S.F_mono k hy), smul_zero, sub_zero]

/-- **Part (a)** of the proof of `lem:typezero` (TeX 1104–1106), for every `r`: a row on stages
`1, …, r` that annihilates `F_r` is zero. `r = 1` is `δ₁ ≠ 0`; `r ≥ 2` is induction and fact (b). -/
theorem tz_rows_zero (S : Sit K n) (hs0 : S.s0 = 0)
    (hδ : ∀ i : Fin n, (i : ℕ) = 0 → (S.A *ᵥ S.z - diagonal S.d *ᵥ S.z) i ≠ 0) :
    ∀ r : ℕ, ∀ u : Fin n → K, (∀ i : Fin n, r ≤ (i : ℕ) → u i = 0) →
      Annihilates u (S.F r) → u = 0 := by
  have hr0 : ∀ v : Fin n → K, restrFrom S.s0 v = v := fun v => by
    rw [hs0]
    exact tz_restrFrom_zero v
  intro r
  induction r with
  | zero =>
    intro u hu _
    funext i
    exact hu i (Nat.zero_le _)
  | succ r ih =>
    intro u hu hF
    rcases Nat.eq_zero_or_pos r with rfl | hr
    · have h1 := hF _ S.delta
      funext i
      by_cases hi : (i : ℕ) = 0
      · have e : u ⬝ᵥ (S.A *ᵥ S.z - diagonal S.d *ᵥ S.z) =
            u i * (S.A *ᵥ S.z - diagonal S.d *ᵥ S.z) i := by
          rw [dotProduct]
          refine Finset.sum_eq_single i (fun j _ hj => ?_) (by simp)
          rw [hu j (by have : (j : ℕ) ≠ (i : ℕ) := fun h => hj (Fin.ext h); omega), zero_mul]
        rw [e] at h1
        exact (mul_eq_zero.1 h1).resolve_right (hδ i hi)
      · exact hu i (by omega)
    · by_cases hrn : r < n
      · have hA := ih _ (tz_vecMul_on S.strictLower hu) (S.tz_ann_A hF)
        have hD := ih _ (tz_diag_on S.d hrn hu) (S.tz_ann_D _ hF)
        refine S.row_eig u (S.d ⟨r, hrn⟩) (fun i hi => by rw [hs0] at hi; omega)
          (fun y hy => hF y (S.tz_F_le (by omega) hy)) ?_ ?_
        · rw [hr0, hA]
        · rw [hr0]
          exact sub_eq_zero.1 hD
      · exact ih u (fun i _ => (by have := i.isLt; omega : False).elim)
          (fun y hy => hF y (S.F_mono r hy))

/-- A nonzero row on stages `1, …, j + 1` annihilating `F_j` has a nonzero entry at stage
`j + 1` (index `j`). -/
theorem tz_entry_ne (S : Sit K n) (hs0 : S.s0 = 0)
    (hδ : ∀ i : Fin n, (i : ℕ) = 0 → (S.A *ᵥ S.z - diagonal S.d *ᵥ S.z) i ≠ 0) {j : ℕ}
    {u : Fin n → K} (hu : ∀ i : Fin n, j + 1 ≤ (i : ℕ) → u i = 0) (hF : Annihilates u (S.F j))
    (h0 : u ≠ 0) : ∀ i : Fin n, (i : ℕ) = j → u i ≠ 0 := by
  intro i hi h
  apply h0
  refine S.tz_rows_zero hs0 hδ j u (fun l hl => ?_) hF
  rcases Nat.eq_or_lt_of_le hl with h' | h'
  · rw [show l = i from Fin.ext (h'.symm.trans hi.symm)]
    exact h
  · exact hu l h'

/-- Uniqueness up to a factor (TeX 1106–1107, eq:ab): two rows on stages `1, …, j + 1` annihilating
`F_j`, the first nonzero, are proportional. -/
theorem tz_unique (S : Sit K n) (hs0 : S.s0 = 0)
    (hδ : ∀ i : Fin n, (i : ℕ) = 0 → (S.A *ᵥ S.z - diagonal S.d *ᵥ S.z) i ≠ 0) {j : ℕ}
    (hj : j < n) {u₀ u : Fin n → K} (hu₀ : ∀ i : Fin n, j + 1 ≤ (i : ℕ) → u₀ i = 0)
    (hF₀ : Annihilates u₀ (S.F j)) (h₀ : u₀ ≠ 0) (hu : ∀ i : Fin n, j + 1 ≤ (i : ℕ) → u i = 0)
    (hF : Annihilates u (S.F j)) : ∃ a : K, u = a • u₀ := by
  have he := S.tz_entry_ne hs0 hδ hu₀ hF₀ h₀ ⟨j, hj⟩ rfl
  refine ⟨u ⟨j, hj⟩ / u₀ ⟨j, hj⟩, ?_⟩
  rw [← sub_eq_zero]
  refine S.tz_rows_zero hs0 hδ j _ (fun i hi => ?_) (fun x hx => ?_)
  · rw [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    rcases Nat.eq_or_lt_of_le hi with h' | h'
    · rw [show i = ⟨j, hj⟩ from Fin.ext h'.symm, div_mul_cancel₀ _ he, sub_self]
    · rw [hu i h', hu₀ i h', mul_zero, sub_zero]
  · rw [sub_dotProduct, smul_dotProduct, hF x hx, hF₀ x hx, smul_zero, sub_zero]

/-- eq:nu in moments (TeX 1108–1110, with eq:resid and `δ ∈ F₁`): if `u ⊥ F_j`,
`u A = α u'` and `u (D - c) = β u'`, then for `0 ≤ k ≤ j - 1`,
`u D^(k+1) z = (k+1) α u' D^k z` and `u D^(k+1) z - c u D^k z = β u' D^k z`. -/
theorem tz_nu (S : Sit K n) {j : ℕ} {u u' : Fin n → K} {α β c : K}
    (hF : Annihilates u (S.F j)) (hA : u ᵥ* S.A = α • u')
    (hD : u ᵥ* diagonal S.d - c • u = β • u') {k : ℕ} (hk : k + 1 ≤ j) :
    u ⬝ᵥ (diagonal S.d ^ (k + 1) *ᵥ S.z) =
        ((k : K) + 1) * α * (u' ⬝ᵥ (diagonal S.d ^ k *ᵥ S.z)) ∧
      u ⬝ᵥ (diagonal S.d ^ (k + 1) *ᵥ S.z) - c * (u ⬝ᵥ (diagonal S.d ^ k *ᵥ S.z)) =
        β * (u' ⬝ᵥ (diagonal S.d ^ k *ᵥ S.z)) := by
  have hAx : ∀ x, u ⬝ᵥ (S.A *ᵥ x) = α * (u' ⬝ᵥ x) := fun x => by
    rw [dotProduct_mulVec, hA, smul_dotProduct, smul_eq_mul]
  constructor
  · rcases Nat.eq_zero_or_pos k with rfl | hk0
    · have h := hF _ (S.tz_F_le (by omega) S.delta)
      rw [dotProduct_sub, sub_eq_zero, hAx] at h
      simp only [zero_add, pow_one, pow_zero, one_mulVec, Nat.cast_zero, one_mul]
      exact h.symm
    · have h := hF _ (S.tz_F_le hk (S.resid k hk0))
      rw [dotProduct_sub, sub_eq_zero, dotProduct_smul, ← mulVec_mulVec, hAx, smul_eq_mul] at h
      rw [← h]
      ring
  · have := congrArg (fun v => v ⬝ᵥ (diagonal S.d ^ k *ᵥ S.z)) hD
    simp only [sub_dotProduct, smul_dotProduct, smul_eq_mul] at this
    rw [pow_succ', ← mulVec_mulVec, dotProduct_mulVec]
    exact this

/-- `P(D) z - A P'(D) z - P(0) z ∈ F₄` for `deg P ≤ 4` (eq:resid and `δ ∈ F₁`; TeX 1123). -/
theorem tz_resid4 [CharZero K] (S : Sit K n) {P : K[X]} (hP : P.natDegree ≤ 4) :
    aeval (diagonal S.d) P *ᵥ S.z - S.A *ᵥ (aeval (diagonal S.d) (derivative P) *ᵥ S.z) -
      P.coeff 0 • S.z ∈ S.F 4 := by
  refine GTab.pair_poly_induction (m := 4) (fun P : K[X] => aeval (diagonal S.d) P *ᵥ S.z -
      S.A *ᵥ (aeval (diagonal S.d) (derivative P) *ᵥ S.z) - P.coeff 0 • S.z ∈ S.F 4)
    ?_ ?_ ?_ ?_ hP
  · simp
  · intro P Q hP hQ
    have e : aeval (diagonal S.d) (P + Q) *ᵥ S.z -
        S.A *ᵥ (aeval (diagonal S.d) (derivative (P + Q)) *ᵥ S.z) - (P + Q).coeff 0 • S.z =
        (aeval (diagonal S.d) P *ᵥ S.z - S.A *ᵥ (aeval (diagonal S.d) (derivative P) *ᵥ S.z) -
          P.coeff 0 • S.z) +
        (aeval (diagonal S.d) Q *ᵥ S.z - S.A *ᵥ (aeval (diagonal S.d) (derivative Q) *ᵥ S.z) -
          Q.coeff 0 • S.z) := by
      simp only [map_add, add_mulVec, mulVec_add, coeff_add, add_smul]
      abel
    show _ ∈ _
    rw [e]
    exact add_mem hP hQ
  · intro a P hP
    have e : aeval (diagonal S.d) (a • P) *ᵥ S.z -
        S.A *ᵥ (aeval (diagonal S.d) (derivative (a • P)) *ᵥ S.z) - (a • P).coeff 0 • S.z =
        a • (aeval (diagonal S.d) P *ᵥ S.z -
          S.A *ᵥ (aeval (diagonal S.d) (derivative P) *ᵥ S.z) - P.coeff 0 • S.z) := by
      simp only [map_smul, smul_mulVec, mulVec_smul, smul_sub]
      rw [Polynomial.smul_eq_C_mul (p := P) a, coeff_C_mul, mul_smul]
    show _ ∈ _
    rw [e]
    exact Submodule.smul_mem _ a hP
  · intro i hi
    show _ ∈ _
    rcases i with _ | _ | j
    · simp
    · have h := neg_mem (S.tz_F_le (show 1 ≤ 4 by norm_num) S.delta)
      convert h using 1
      simp
    · have h := neg_mem (S.tz_F_le (show j + 1 + 1 ≤ 4 by omega) (S.resid (j + 1) (by omega)))
      convert h using 1
      rw [derivative_X_pow, map_mul, aeval_C, aeval_X_pow, aeval_X_pow,
        Algebra.algebraMap_eq_smul_one, smul_mul_assoc, one_mul, smul_mulVec, mulVec_smul,
        coeff_X_pow, ite_eq_right (by omega), zero_smul, sub_zero, neg_sub, mulVec_mulVec,
        show j + 2 - 1 = j + 1 by omega, show j + 1 + 1 = j + 2 by omega]
      push_cast
      ring_nf

/-- **Part (c)** of the proof of `lem:typezero` (TeX 1112–1114): for `i ≤ 1`, the moments
`u₂ D^i z` and `u₂ D^(i+1) z` are not both zero. -/
theorem tz_step_c (S : Sit K n) (hs0 : S.s0 = 0)
    (hδ : ∀ i : Fin n, (i : ℕ) = 0 → (S.A *ᵥ S.z - diagonal S.d *ᵥ S.z) i ≠ 0) (hp : 3 ≤ S.p)
    (h3 : finrank K (S.F 3) = 3) (hn : 3 ≤ n) {u : Fin n → K}
    (hu : ∀ i : Fin n, 3 ≤ (i : ℕ) → u i = 0) (huF : Annihilates u (S.F 2))
    (hu2 : ∀ i : Fin n, (i : ℕ) = 2 → u i ≠ 0) {i : ℕ} (hi : i ≤ 1)
    (h1 : u ⬝ᵥ (diagonal S.d ^ i *ᵥ S.z) = 0)
    (h2 : u ⬝ᵥ (diagonal S.d ^ (i + 1) *ᵥ S.z) = 0) : False := by
  set D := diagonal S.d with hD
  have hrows2 := S.tz_rows_zero hs0 hδ 2
  have hrows3 := S.tz_rows_zero hs0 hδ 3
  -- a column vanishing at stages 1, 2 and annihilated by `u` vanishes at stages 1, 2, 3
  have hval : ∀ x : Fin n → K, (∀ l : Fin n, (l : ℕ) < 2 → x l = 0) → u ⬝ᵥ x = 0 →
      ∀ l : Fin n, (l : ℕ) < 3 → x l = 0 := by
    intro x hx hux l hl
    have e : u ⬝ᵥ x = u ⟨2, by omega⟩ * x ⟨2, by omega⟩ := by
      rw [dotProduct]
      refine Finset.sum_eq_single _ (fun m _ hm => ?_) (by simp)
      by_cases hm2 : (m : ℕ) < 2
      · rw [hx m hm2, mul_zero]
      · rw [hu m (by have : (m : ℕ) ≠ 2 := fun h => hm (Fin.ext h); omega), zero_mul]
    rw [e] at hux
    have h2' := (mul_eq_zero.1 hux).resolve_left (hu2 _ rfl)
    rcases Nat.lt_or_ge (l : ℕ) 2 with h | h
    · exact hx l h
    · rw [show l = ⟨2, by omega⟩ from Fin.ext (show (l : ℕ) = 2 by omega)]
      exact h2'
  obtain ⟨f, hf, hfy⟩ := tz_surj (S.F 2) 2 hrows2 (D ^ i *ᵥ S.z)
  obtain ⟨g, hg, hgy⟩ := tz_surj (S.F 2) 2 hrows2 (D ^ (i + 1) *ᵥ S.z)
  have hy : ∀ l : Fin n, (l : ℕ) < 3 → (D ^ i *ᵥ S.z - f) l = 0 := by
    refine hval _ (fun l hl => ?_) ?_
    · rw [Pi.sub_apply, hfy l hl, sub_self]
    · rw [dotProduct_sub, h1, huF f hf, sub_self]
  have hy' : ∀ l : Fin n, (l : ℕ) < 3 → (D ^ (i + 1) *ᵥ S.z - g) l = 0 := by
    refine hval _ (fun l hl => ?_) ?_
    · rw [Pi.sub_apply, hgy l hl, sub_self]
    · rw [dotProduct_sub, h2, huF g hg, sub_self]
  -- `D y_i - y_{i+1} = 0`
  have hw1 : D *ᵥ (D ^ i *ᵥ S.z - f) - (D ^ (i + 1) *ᵥ S.z - g) = 0 := by
    refine tz_col_det (S.F 3) hn hrows3 h3 ?_ (fun l hl => ?_)
    · have e : D *ᵥ (D ^ i *ᵥ S.z - f) - (D ^ (i + 1) *ᵥ S.z - g) = g - D *ᵥ f := by
        rw [mulVec_sub, mulVec_mulVec, ← pow_succ']
        abel
      rw [e]
      exact sub_mem (S.F_mono 2 hg) (S.D_mem 2 f hf)
    · rw [Pi.sub_apply, hD, mulVec_diagonal, hy l hl, hy' l hl, mul_zero, sub_zero]
  -- `D y_{i+1} - (i+2) A y_{i+1} = 0`
  set c : K := ((i + 1 : ℕ) : K) + 1
  have hw2 : D *ᵥ (D ^ (i + 1) *ᵥ S.z - g) - c • (S.A *ᵥ (D ^ (i + 1) *ᵥ S.z - g)) = 0 := by
    refine tz_col_det (S.F 3) hn hrows3 h3 ?_ (fun l hl => ?_)
    · have e : D *ᵥ (D ^ (i + 1) *ᵥ S.z - g) - c • (S.A *ᵥ (D ^ (i + 1) *ᵥ S.z - g)) =
          -(c • ((S.A * D ^ (i + 1)) *ᵥ S.z) - D ^ (i + 1 + 1) *ᵥ S.z) - D *ᵥ g +
            c • (S.A *ᵥ g) := by
        rw [mulVec_sub, mulVec_sub, mulVec_mulVec, mulVec_mulVec, ← pow_succ', smul_sub]
        abel
      rw [e]
      refine add_mem (sub_mem (neg_mem ?_) (S.D_mem 2 g hg))
        (Submodule.smul_mem _ _ (S.A_mem 2 g hg))
      exact S.tz_F_le (by omega) (S.resid (i + 1) (by omega))
    · rw [Pi.sub_apply, Pi.smul_apply, hD, mulVec_diagonal, hy' l hl,
        tz_A_vanish S.strictLower hy' l hl, mul_zero, smul_zero, sub_zero]
  have hy0 := tz_first_zero S.strictLower (sub_eq_zero.1 hw1) (sub_eq_zero.1 hw2)
  have hmem : D ^ (i + 1) *ᵥ S.z ∈ S.F 2 := by
    rw [sub_eq_zero] at hy0
    rw [hy0]
    exact hg
  exact S.pow_notMem (i + 1) 2 (by omega) (by omega) hmem

end Sit

/-- **`lem:typezero` in the coordinates of its proof** (TeX 1100–1126): for a `Sit` with all
stages relevant (`s0 = 0`), `p ≥ 9`, and `δ = A z - D z` nonzero at the first stage (index `0`),
`dim F₄ ≥ 5`. Parts (a)–(f) of the TeX proof; `δ₁ ≠ 0` is part (a) for `r = 1`. -/
theorem Sit.typezero [CharZero K] {n : ℕ} (S : Sit K n) (hs0 : S.s0 = 0) (hp : 9 ≤ S.p)
    (hδ : ∀ i : Fin n, (i : ℕ) = 0 → (S.A *ᵥ S.z - diagonal S.d *ᵥ S.z) i ≠ 0) :
    5 ≤ finrank K (S.F 4) := by
  by_contra hlt
  push Not at hlt
  have hr0 : ∀ v : Fin n → K, restrFrom S.s0 v = v := fun v => by
    rw [hs0]
    exact tz_restrFrom_zero v
  have hirr : ∀ (u : Fin n → K) (i : Fin n), (i : ℕ) < S.s0 → u i = 0 := fun u i hi => by
    rw [hs0] at hi
    omega
  -- `z ∉ F₄` (fact (c)), so `n > 0`; `δ ≠ 0`
  have hz4 : S.z ∉ S.F 4 := by
    have := S.pow_notMem 0 4 (by omega) (by omega)
    rwa [pow_zero, one_mulVec] at this
  have hn0 : 0 < n := by
    rcases Nat.eq_zero_or_pos n with h | h
    · exfalso
      apply hz4
      have : S.z = 0 := funext fun i => (Fin.cast h i).elim0
      rw [this]
      exact zero_mem _
    · exact h
  have hδ0 : S.A *ᵥ S.z - diagonal S.d *ᵥ S.z ≠ 0 := fun h =>
    hδ ⟨0, hn0⟩ rfl (by rw [h]; rfl)
  -- `dim F_j = j` for `1 ≤ j ≤ 4` (`lem:growth`), and `n ≥ 5`
  have hF1 : 1 ≤ finrank K (S.F 1) := by
    have h := Submodule.finrank_mono (Submodule.span_le.2 (Set.singleton_subset_iff.2 S.delta))
    rwa [finrank_span_singleton hδ0] at h
  have hgr : ∀ j, 1 ≤ j → j ≤ 3 → finrank K (S.F j) < finrank K (S.F (j + 1)) := fun j h1 h3 =>
    Submodule.finrank_lt_finrank_of_lt (lt_of_le_of_ne (S.F_mono j) (S.growth j h1 (by omega)))
  have g1 : finrank K (S.F 1) < finrank K (S.F 2) := hgr 1 le_rfl (by norm_num)
  have g2 : finrank K (S.F 2) < finrank K (S.F 3) := hgr 2 (by norm_num) (by norm_num)
  have g3 : finrank K (S.F 3) < finrank K (S.F 4) := hgr 3 (by norm_num) le_rfl
  have d2 : finrank K (S.F 2) = 2 := by omega
  have d3 : finrank K (S.F 3) = 3 := by omega
  have hn : 5 ≤ n := by
    by_contra h
    apply hz4
    have : S.F 4 = ⊤ := Submodule.eq_top_of_finrank_eq (by
      have := Submodule.finrank_le (S.F 4)
      rw [Module.finrank_fin_fun] at this ⊢
      omega)
    rw [this]
    exact Submodule.mem_top
  have hn2 : 2 < n := by omega
  have hn3 : 3 < n := by omega
  have hn4 : 4 < n := by omega
  -- part (a): the rows `u₁, u₂, u₃`
  obtain ⟨u1, hu1n, hu1, hF1u⟩ := tz_exists_row (S.F 1) (j := 1) (by omega) (by omega)
  obtain ⟨u2, hu2n, hu2, hF2u⟩ := tz_exists_row (S.F 2) (j := 2) (by omega) (by omega)
  obtain ⟨u3, hu3n, hu3, hF3u⟩ := tz_exists_row (S.F 3) (j := 3) (by omega) (by omega)
  have he2 := S.tz_entry_ne hs0 hδ hu2 hF2u hu2n
  -- part (b): eq:ab
  obtain ⟨α2, hA2⟩ := S.tz_unique hs0 hδ (j := 1) (by omega) hu1 hF1u hu1n
    (tz_vecMul_on S.strictLower hu2) (S.tz_ann_A hF2u)
  obtain ⟨β2, hD2⟩ := S.tz_unique hs0 hδ (j := 1) (by omega) hu1 hF1u hu1n
    (tz_diag_on S.d hn2 hu2) (S.tz_ann_D _ hF2u)
  obtain ⟨α3, hA3⟩ := S.tz_unique hs0 hδ (j := 2) hn2 hu2 hF2u hu2n
    (tz_vecMul_on S.strictLower hu3) (S.tz_ann_A hF3u)
  obtain ⟨β3, hD3⟩ := S.tz_unique hs0 hδ (j := 2) hn2 hu2 hF2u hu2n
    (tz_diag_on S.d hn3 hu3) (S.tz_ann_D _ hF3u)
  -- eq:nu in moments
  have n20 := S.tz_nu hF2u hA2 hD2 (k := 0) (by norm_num)
  have n21 := S.tz_nu hF2u hA2 hD2 (k := 1) (by norm_num)
  have n30 := S.tz_nu hF3u hA3 hD3 (k := 0) (by norm_num)
  have n31 := S.tz_nu hF3u hA3 hD3 (k := 1) (by norm_num)
  have n32 := S.tz_nu hF3u hA3 hD3 (k := 2) (by norm_num)
  simp only [Nat.cast_zero, Nat.cast_one, Nat.cast_ofNat, zero_add, Nat.reduceAdd]
    at n20 n21 n30 n31 n32
  -- part (c)
  have hc0 : ¬ (u2 ⬝ᵥ (diagonal S.d ^ 0 *ᵥ S.z) = 0 ∧ u2 ⬝ᵥ (diagonal S.d ^ 1 *ᵥ S.z) = 0) :=
    fun h => S.tz_step_c hs0 hδ (by omega) d3 (by omega) hu2 hF2u he2 (i := 0) (by norm_num)
      h.1 h.2
  have hc1 : ¬ (u2 ⬝ᵥ (diagonal S.d ^ 1 *ᵥ S.z) = 0 ∧ u2 ⬝ᵥ (diagonal S.d ^ 2 *ᵥ S.z) = 0) :=
    fun h => S.tz_step_c hs0 hδ (by omega) d3 (by omega) hu2 hF2u he2 (i := 1) le_rfl h.1 h.2
  set r0 := u1 ⬝ᵥ (diagonal S.d ^ 0 *ᵥ S.z)
  set r1 := u1 ⬝ᵥ (diagonal S.d ^ 1 *ᵥ S.z)
  set s0 := u2 ⬝ᵥ (diagonal S.d ^ 0 *ᵥ S.z)
  set s1 := u2 ⬝ᵥ (diagonal S.d ^ 1 *ᵥ S.z)
  set s2 := u2 ⬝ᵥ (diagonal S.d ^ 2 *ᵥ S.z)
  set t0 := u3 ⬝ᵥ (diagonal S.d ^ 0 *ᵥ S.z) with ht0
  set t1 := u3 ⬝ᵥ (diagonal S.d ^ 1 *ᵥ S.z) with ht1
  set t2 := u3 ⬝ᵥ (diagonal S.d ^ 2 *ᵥ S.z)
  set t3 := u3 ⬝ᵥ (diagonal S.d ^ 3 *ᵥ S.z)
  set d₂ := S.d ⟨2, hn2⟩
  set d₃ := S.d ⟨3, hn3⟩
  -- part (d): `α₂ ≠ 0`, `α₃ ≠ 0`
  have hα2 : α2 ≠ 0 := fun h => hc1 ⟨by rw [n20.1, h]; ring, by rw [n21.1, h]; ring⟩
  have hα3 : α3 ≠ 0 := by
    intro h
    have hb : β3 = 0 := by
      by_contra hb
      apply hc1
      have e1 : β3 * s1 = 0 := by
        linear_combination -n31.2 + n31.1 - d₃ * n30.1 + (2 * s1 - d₃ * s0) * h
      have e2 : β3 * s2 = 0 := by
        linear_combination -n32.2 + n32.1 - d₃ * n31.1 + (3 * s2 - 2 * d₃ * s1) * h
      exact ⟨(mul_eq_zero.1 e1).resolve_left hb, (mul_eq_zero.1 e2).resolve_left hb⟩
    apply hu3n
    refine S.row_eig u3 d₃ (hirr u3) (fun y hy => hF3u y (S.F_mono 2 hy)) ?_ ?_
    · rw [hr0, hA3, h, zero_smul]
    · rw [hr0]
      rw [hb, zero_smul] at hD3
      exact sub_eq_zero.1 hD3
  -- part (e): Steps 3 and 4 of `lem:opening`
  have E1 : (2 * α3 - β3) * s1 = d₃ * α3 * s0 := by linear_combination n31.2 - n31.1 + d₃ * n30.1
  have E2 : (3 * α3 - β3) * s2 = 2 * d₃ * α3 * s1 := by
    linear_combination n32.2 - n32.1 + d₃ * n31.1
  have E3 : (α2 - β2) * s1 = α2 * d₂ * s0 := by linear_combination α2 * n20.2 - β2 * n20.1
  have E4 : (2 * α2 - β2) * s2 = 2 * α2 * d₂ * s1 := by
    linear_combination 2 * α2 * n21.2 - β2 * n21.1
  have hd23 : d₂ = d₃ := tz_step3_alg hα3 hα2 E1 E2 E3 E4 hc0
  have hβ3 : β3 = 0 := by
    have e := congrFun hD3 ⟨2, hn2⟩
    rw [Pi.sub_apply, vecMul_diagonal, Pi.smul_apply, Pi.smul_apply, smul_eq_mul, smul_eq_mul]
      at e
    have : β3 * u2 ⟨2, hn2⟩ = 0 := by linear_combination -e + u3 ⟨2, hn2⟩ * hd23
    exact (mul_eq_zero.1 this).resolve_right (he2 _ rfl)
  have heig3 : u3 ᵥ* diagonal S.d = d₃ • u3 := by
    rw [hβ3, zero_smul] at hD3
    exact sub_eq_zero.1 hD3
  rw [hβ3] at E1 E2
  have F1 : α3 * (2 * s1 - d₃ * s0) = 0 := by linear_combination E1
  have F2 : α3 * (3 * s2 - 2 * d₃ * s1) = 0 := by linear_combination E2
  replace F1 := (mul_eq_zero.1 F1).resolve_left hα3
  replace F2 := (mul_eq_zero.1 F2).resolve_left hα3
  have hd3 : d₃ ≠ 0 := fun h =>
    hc1 ⟨by linear_combination F1 / 2 + s0 / 2 * h, by linear_combination F2 / 3 + 2 * s1 / 3 * h⟩
  have hs0n : s0 ≠ 0 := fun h => hc0 ⟨h, by linear_combination F1 / 2 + d₃ / 2 * h⟩
  have ht1d : t1 = d₃ * t0 := by
    rw [ht1, ht0, pow_one, pow_zero, one_mulVec, dotProduct_mulVec, heig3, smul_dotProduct,
      smul_eq_mul]
  have ht0n : t0 ≠ 0 := by
    intro h
    have : α3 * s0 = 0 := by linear_combination -n30.1 + ht1d + d₃ * h
    exact (mul_eq_zero.1 this).elim hα3 hs0n
  -- rescale: `w = u₃ / (u₃ z)`, `w z = 1`, `w D = d₃ w`, `w P(D) z = P(d₃)`
  set w : Fin n → K := t0⁻¹ • u3 with hw
  have hwz : w ⬝ᵥ S.z = 1 := by
    rw [hw, smul_dotProduct, smul_eq_mul]
    have : t0 = u3 ⬝ᵥ S.z := by rw [ht0, pow_zero, one_mulVec]
    rw [← this, inv_mul_cancel₀ ht0n]
  have hweig : w ᵥ* diagonal S.d = d₃ • w := by
    rw [hw, smul_vecMul, heig3, smul_comm]
  have hwF : Annihilates w (S.F 3) := fun x hx => by
    rw [hw, smul_dotProduct, hF3u x hx, smul_zero]
  have hwon : ∀ i : Fin n, 3 + 1 ≤ (i : ℕ) → w i = 0 := fun i hi => by
    rw [hw, Pi.smul_apply, hu3 i hi, smul_zero]
  have hw0 : w ≠ 0 := fun h => by rw [h, zero_dotProduct] at hwz; exact zero_ne_one hwz
  have hweval : ∀ P : K[X], w ⬝ᵥ (aeval (diagonal S.d) P *ᵥ S.z) = P.eval d₃ := fun P => by
    rw [dotProduct_mulVec, tz_vecMul_aeval hweig, smul_dotProduct, hwz, smul_eq_mul, mul_one]
  -- part (f): a row on stages `1, …, 5` annihilating `F₄` is zero
  have hv : ∀ v : Fin n → K, (∀ i : Fin n, 5 ≤ (i : ℕ) → v i = 0) → Annihilates v (S.F 4) →
      v = 0 := by
    intro v hv5 hvF
    obtain ⟨κ, hκ⟩ := S.tz_unique hs0 hδ (j := 3) hn3 hwon hwF hw0
      (tz_vecMul_on S.strictLower hv5) (S.tz_ann_A hvF)
    obtain ⟨ρ, hρ⟩ := S.tz_unique hs0 hδ (j := 3) hn3 hwon hwF hw0
      (tz_diag_on S.d hn4 hv5) (S.tz_ann_D _ hvF)
    have key : ∀ P : K[X], P.natDegree ≤ 4 → X ^ 2 ∣ P →
        w ⬝ᵥ (aeval (diagonal S.d) P *ᵥ S.z) = P.eval d₃ ∧
        v ⬝ᵥ (aeval (diagonal S.d) P *ᵥ S.z) = κ * (derivative P).eval d₃ := by
      intro P hP4 hP2
      refine ⟨hweval P, ?_⟩
      have hc0' : P.coeff 0 = 0 := by
        rw [← X_dvd_iff]
        exact (dvd_pow_self X two_ne_zero).trans hP2
      have h := hvF _ (S.tz_resid4 hP4)
      rw [hc0', zero_smul, sub_zero, dotProduct_sub, sub_eq_zero, dotProduct_mulVec v S.A, hκ,
        smul_dotProduct, hweval, smul_eq_mul] at h
      exact h
    obtain ⟨hκ0, hρ0⟩ := differentiation K n S.d S.z w v d₃ κ (S.d ⟨4, hn4⟩) ρ hweig hd3 key
      (by rw [vecMul_sub, vecMul_smul, vecMul_one]; exact hρ)
    refine S.row_eig v (S.d ⟨4, hn4⟩) (hirr v) (fun y hy => hvF y (S.tz_F_le (by norm_num) hy))
      ?_ ?_
    · rw [hr0, hκ, hκ0, zero_smul]
    · rw [hr0]
      rw [hρ0, zero_smul] at hρ
      exact sub_eq_zero.1 hρ
  have := tz_finrank_of_rows (S.F 4) hn hv
  omega

namespace GTab

variable {n p : ℕ}

/-- **`lem:typezero`** (TeX 1094–1126): for a minimal generalized tableau of order `p ≥ 9` with
`b μ̂₁ ≠ 0` and no nonzero column `x` with `A x = 0`, `C x = x` (`ker A ∩ ker (I - C) = 0`),
`dim F̂₄ ≥ 5`. -/
theorem IsMinimal.typezero [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 9 ≤ p)
    (hb : T.b ᵥ* T.muHat 1 ≠ 0) (hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0) :
    5 ≤ finrank K (T.Fhat 4) := by
  obtain ⟨S, hSp, hs0, -, hd, hz, -, hfin⟩ := hT.exists_sit_noEig hb hker
  rw [← hfin 4]
  refine S.typezero hs0 (by omega) fun i hi => ?_
  have hn : 0 < n := by have := i.isLt; omega
  have hri : i.rev = ⟨n - 1, by omega⟩ := Fin.ext (by rw [Fin.val_rev, hi])
  have hAz : (S.A *ᵥ S.z) i = 0 := by
    simp only [mulVec, dotProduct]
    exact Finset.sum_eq_zero fun j _ => by
      rw [S.strictLower i j (by rw [Fin.le_iff_val_le_val, hi]; omega), zero_mul]
  rw [Pi.sub_apply, hAz, mulVec_diagonal, hd, hz]
  show 0 - (1 - T.c i.rev) * T.b i.rev ≠ 0
  rw [hri, zero_sub, neg_ne_zero]
  refine mul_ne_zero ?_ (hT.b_last_ne hn)
  intro hc
  have hcol : ∀ k : Fin n, T.A k ⟨n - 1, by omega⟩ = 0 := fun k =>
    T.strictLower k _ (by rw [Fin.le_iff_val_le_val]; have := k.isLt; simp only; omega)
  have he := hker (Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K)) (by
      funext k
      simp [mulVec, dotProduct, Pi.single_apply, hcol]) (by
      funext k
      rw [C_mulVec]
      by_cases hk : k = ⟨n - 1, by omega⟩
      · subst hk
        rw [show T.c ⟨n - 1, by omega⟩ = 1 by linear_combination -hc, one_mul]
      · simp [hk])
  have := congrFun he ⟨n - 1, by omega⟩
  simp at this

end GTab

end RKShort

end
