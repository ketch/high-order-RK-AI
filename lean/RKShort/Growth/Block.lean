import RKShort.Growth.Basic
import RKShort.Growth.Poly
import RKShort.TypeZero

/-!
# Growth bounds: blocks (Q4), (Q5) of [S2]; exhaustion; monomials

Blueprint: `lean/notes/growth/blueprint.md`, Section 5. Statements moved from `Thm.lean` unchanged.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

namespace Sit

variable (S : Sit K n)

/-- Duality: if every row supported on the indices with `P i` that annihilates `V` kills `v`, then
`v` agrees on these indices with some column of `V`. -/
theorem grD_dual (V : Submodule K (Fin n → K)) (P : Fin n → Prop) [DecidablePred P] (v : Fin n → K)
    (h : ∀ u : Fin n → K, (∀ i : Fin n, ¬ P i → u i = 0) → Annihilates u V → u ⬝ᵥ v = 0) :
    ∃ y ∈ V, ∀ i : Fin n, P i → y i = v i := by
  let π : (Fin n → K) →ₗ[K] (Fin n → K) :=
    { toFun := fun x i => if P i then x i else 0
      map_add' := fun x x' => by funext i; simp only [Pi.add_apply]; split_ifs <;> simp
      map_smul' := fun a x => by
        funext i; simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; split_ifs <;> simp }
  have hπ : ∀ x i, π x i = if P i then x i else 0 := fun _ _ => rfl
  by_cases hy : π v ∈ V.map π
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
    have hu0 : u ⬝ᵥ v = 0 := by
      refine h u (fun i hi => ?_) (fun x hx => ?_)
      · simp only [u]; exact ite_eq_right hi
      · rw [hu]
        have := Submodule.mem_map_of_mem (f := f) (Submodule.mem_map_of_mem (f := π) hx)
        rwa [hfW, Submodule.mem_bot] at this
    exact hf (by rw [← hu, hu0])

/-- `A` preserves "vanishing at the indices `< e`". -/
theorem grD_A_vanish {A : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A) {x : Fin n → K} {e : ℕ}
    (hx : ∀ i : Fin n, (i : ℕ) < e → x i = 0) (i : Fin n) (hi : (i : ℕ) < e + 1) :
    (A *ᵥ x) i = 0 := by
  simp only [mulVec, dotProduct]
  refine Finset.sum_eq_zero fun l _ => ?_
  by_cases hl : (l : ℕ) < (i : ℕ)
  · rw [hx l (by omega), mul_zero]
  · rw [hA i l (Fin.le_iff_val_le_val.mpr (by omega)), zero_mul]

/-- A column of `F_j` vanishing before an exhausted stage is zero. -/
theorem grD_exh_zero {j s : ℕ} (hexh : S.grExh j s) {x : Fin n → K} (hx : x ∈ S.F j)
    (hv : ∀ i : Fin n, (i : ℕ) < s → x i = 0) : x = 0 := by
  have h : S.F j ⊓ slM n s = ⊥ := Submodule.finrank_eq_zero.1 hexh
  have hm : x ∈ S.F j ⊓ slM n s := ⟨hx, sl_mem_M.2 hv⟩
  rw [h] at hm
  exact (Submodule.mem_bot K).1 hm

theorem grD_rows_mono (j : ℕ) {s s' : ℕ} (h : s ≤ s') : S.grRows j s ≤ S.grRows j s' :=
  fun _ hu => ⟨hu.1, fun i hi => hu.2.1 i (by omega), hu.2.2⟩

/-- [C11] 2.2: once every beta (for `k`) is before `s`, `F_(k+2)` is exhausted at `s`. -/
theorem gr_exh_of_beta {k s : ℕ} (hkp : k + 3 ≤ S.p)
    (hβ : ∀ i : ℕ, i < n → S.grBeta k i → i < s) : S.grExh (k + 2) s := by
  classical
  unfold grExh slDim
  rw [Submodule.finrank_eq_zero]
  by_contra hne
  let P : ℕ → Prop := fun m => ∃ y ∈ S.F (k + 2), y ≠ 0 ∧ ∀ i : Fin n, (i : ℕ) < m → y i = 0
  have hbound : ∀ m, P m → m < n := by
    rintro m ⟨y, -, hy0, hy⟩
    obtain ⟨i, hi⟩ := Function.ne_iff.1 hy0
    by_contra hm
    exact hi (hy i (by have := i.isLt; omega))
  have hPs : P s := by
    obtain ⟨y, hy, hy0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hne
    exact ⟨y, hy.1, hy0, sl_mem_M.1 hy.2⟩
  have hsn : s ≤ n := (hbound s hPs).le
  set e := Nat.findGreatest P n with he
  have hPe : P e := Nat.findGreatest_spec hsn hPs
  have hse : s ≤ e := Nat.le_findGreatest hsn hPs
  have hen : e < n := hbound e hPe
  have hmax : ∀ m, e < m → ¬ P m := fun m hm hPm =>
    Nat.findGreatest_is_greatest hm (hbound m hPm).le hPm
  obtain ⟨y, hyF, hy0, hyv⟩ := hPe
  set ee : Fin n := ⟨e, hen⟩
  have hye : y ee ≠ 0 := by
    intro h
    refine hmax (e + 1) (by omega) ⟨y, hyF, hy0, fun i hi => ?_⟩
    rcases Nat.lt_or_ge (i : ℕ) e with h1 | h1
    · exact hyv i h1
    · have : i = ee := Fin.ext (by simp [ee]; omega)
      rw [this, h]
  have hs0e : S.s0 ≤ e := by
    by_contra h
    exact hye (S.F_irrel _ y hyF ee (by simp [ee]; omega))
  -- a column of `F_(k+2)` vanishing on the indices `≤ e` is zero
  have hzero : ∀ x ∈ S.F (k + 2), (∀ i : Fin n, (i : ℕ) < e + 1 → x i = 0) → x = 0 := by
    intro x hx hv
    by_contra hx0
    exact hmax (e + 1) (by omega) ⟨x, hx, hx0, hv⟩
  -- stage `e` does not jump at `k + 2`
  have hno : ¬ S.grJump (k + 2) e := by
    intro hj
    have hle : S.grRows (k + 2) (e + 1) ≤ S.grRows (k + 2) e := by
      intro u hu
      refine ⟨hu.1, fun i hi => ?_, hu.2.2⟩
      rcases Nat.lt_or_ge e (i : ℕ) with h1 | h1
      · exact hu.2.1 i h1
      · have hie : i = ee := Fin.ext (by simp [ee]; omega)
        have hdot := hu.2.2 y hyF
        rw [dotProduct, Finset.sum_eq_single ee] at hdot
        · rw [hie]; exact (mul_eq_zero.1 hdot).resolve_right hye
        · intro b _ hb
          rcases Nat.lt_or_ge (b : ℕ) e with h2 | h2
          · rw [hyv b h2, mul_zero]
          · have : e < (b : ℕ) := lt_of_le_of_ne h2 (fun h => hb (Fin.ext (by simp [ee]; omega)))
            rw [hu.2.1 b (by omega), zero_mul]
        · intro h; exact absurd (Finset.mem_univ _) h
    have := Submodule.finrank_mono hle
    unfold grJump at hj
    omega
  -- stage `e` jumps at `k + 1`
  have hyes : S.grJump (k + 1) e := by
    have hex : ∃ u ∈ S.grRows (k + 1) (e + 1), u ee ≠ 0 := by
      by_contra hcon
      push Not at hcon
      obtain ⟨x, hxF, hxv⟩ := grD_dual (S.F (k + 1)) (fun i : Fin n => S.s0 ≤ (i : ℕ) ∧ (i : ℕ) ≤ e)
        (Pi.single ee 1) (fun u hu hann => by
          have hmem : u ∈ S.grRows (k + 1) (e + 1) :=
            ⟨fun i hi => hu i (by omega), fun i hi => hu i (by omega), hann⟩
          rw [dotProduct_single, hcon u hmem, zero_mul])
      have hxbefore : ∀ i : Fin n, (i : ℕ) < e → x i = 0 := by
        intro i hi
        rcases Nat.lt_or_ge (i : ℕ) S.s0 with h1 | h1
        · exact S.F_irrel _ x hxF i h1
        · rw [hxv i ⟨h1, by omega⟩, Pi.single_apply, if_neg (fun h => by
            rw [h] at hi; simp [ee] at hi)]
      have hxe : x ee = 1 := by
        rw [hxv ee ⟨hs0e, le_rfl⟩, Pi.single_eq_same]
      have hAx : S.A *ᵥ x = 0 :=
        hzero _ (S.A_mem _ x hxF) (grD_A_vanish S.strictLower hxbefore)
      have hDx : diagonal S.d *ᵥ x - S.d ee • x = 0 := by
        refine hzero _ (sub_mem (S.D_mem _ x hxF) (Submodule.smul_mem _ _ (S.F_mono _ hxF)))
          fun i hi => ?_
        rw [Pi.sub_apply, mulVec_diagonal, Pi.smul_apply, smul_eq_mul]
        rcases Nat.lt_or_ge (i : ℕ) e with h1 | h1
        · rw [hxbefore i h1]; ring
        · have : i = ee := Fin.ext (by simp [ee]; omega)
          rw [this]; ring
      have hx0 := S.col_eig (k + 1) (by omega) x hxF (S.d ee) hAx (sub_eq_zero.1 hDx)
      rw [hx0] at hxe
      exact zero_ne_one hxe
    obtain ⟨u, hu, hue⟩ := hex
    have hnot : u ∉ S.grRows (k + 1) e := fun h => hue (h.2.1 ee (by simp [ee]))
    have hlt : S.grRows (k + 1) e < S.grRows (k + 1) (e + 1) :=
      lt_of_le_of_ne (S.grD_rows_mono _ (by omega)) (fun h => hnot (h ▸ hu))
    have h1 := Submodule.finrank_lt_finrank_of_lt hlt
    have h2 := S.gr_rows_succ (k + 1) e
    unfold grJump
    omega
  have := hβ e hen ⟨hyes, hno⟩
  omega

/-- [G9] Lemma 1 (monomials): if `F_(j+2)` is exhausted at `s`, no monomial `t^a` is in `U_j(s)`. -/
theorem gr_monomial [CharZero K] {j s a : ℕ} (hjp : j + 2 ≤ S.p) (ha : 1 ≤ a)
    (hexh : S.grExh (j + 2) s) : (X : K[X]) ^ a ∉ S.grU j s := by
  classical
  intro hX
  obtain ⟨hV, hkill⟩ := hX
  have haj : a ≤ j := by
    have h := hV.1
    rw [SetLike.mem_coe, Polynomial.mem_degreeLE, degree_X_pow] at h
    exact_mod_cast h
  set Dm : Matrix (Fin n) (Fin n) K := diagonal S.d with hDm
  set v : Fin n → K := Dm ^ a *ᵥ S.z with hv
  obtain ⟨w, hwF, hwv⟩ := grD_dual (S.F j) (fun i : Fin n => S.s0 ≤ (i : ℕ) ∧ (i : ℕ) < s) v
    (fun u hu hann => by
      have hmem : u ∈ S.grRows j s :=
        ⟨fun i hi => hu i (by omega), fun i hi => hu i (by omega), hann⟩
      have := hkill u hmem
      simpa [grAct, grD, aeval_X_pow] using this)
  set y : Fin n → K := v - w with hy
  have hyv : ∀ i : Fin n, (i : ℕ) < s → y i = 0 := by
    intro i hi
    rcases Nat.lt_or_ge (i : ℕ) S.s0 with h1 | h1
    · rw [hy, Pi.sub_apply, hv, S.two_z_irrel h1 ha, S.F_irrel _ w hwF i h1, sub_zero]
    · rw [hy, Pi.sub_apply, hwv i ⟨h1, hi⟩, sub_self]
  set y' : Fin n → K := Dm *ᵥ y with hy'
  have hy'v : ∀ i : Fin n, (i : ℕ) < s → y' i = 0 := by
    intro i hi
    rw [hy', mulVec_diagonal, hyv i hi, mul_zero]
  set c : K := ((a + 1 : ℕ) : K) + 1 with hc
  have hv2 : Dm *ᵥ (Dm *ᵥ v) = Dm ^ (a + 1 + 1) *ᵥ S.z := by
    rw [hv, mulVec_mulVec, mulVec_mulVec, pow_succ', pow_succ', mul_assoc]
  have hAv : S.A *ᵥ (Dm *ᵥ v) = (S.A * Dm ^ (a + 1)) *ᵥ S.z := by
    rw [hv, mulVec_mulVec, mulVec_mulVec, pow_succ', mul_assoc]
  have hres := S.resid (a + 1) (by omega)
  have hq : Dm *ᵥ y' - c • (S.A *ᵥ y') = -(c • ((S.A * Dm ^ (a + 1)) *ᵥ S.z) -
      Dm ^ (a + 1 + 1) *ᵥ S.z) - (Dm *ᵥ (Dm *ᵥ w) - c • (S.A *ᵥ (Dm *ᵥ w))) := by
    rw [hy', hy, mulVec_sub, mulVec_sub, mulVec_sub, hv2, hAv, smul_sub]
    abel
  have hqF : Dm *ᵥ y' - c • (S.A *ᵥ y') ∈ S.F (j + 2) := by
    rw [hq]
    refine sub_mem (neg_mem ?_) (sub_mem ?_ (Submodule.smul_mem _ _ ?_))
    · exact S.two_F_le (by omega) hres
    · exact S.D_mem _ _ (S.D_mem _ w hwF)
    · exact S.A_mem _ _ (S.D_mem _ w hwF)
  have hq0 : Dm *ᵥ y' - c • (S.A *ᵥ y') = 0 := by
    refine S.grD_exh_zero hexh hqF fun i hi => ?_
    rw [Pi.sub_apply, mulVec_diagonal, hy'v i hi, mul_zero, Pi.smul_apply,
      grD_A_vanish S.strictLower hy'v i (by omega), smul_zero, sub_zero]
  have hy'0 : y' = 0 := tz_first_zero S.strictLower (d := S.d) (y := y) rfl (sub_eq_zero.1 hq0)
  have hmem : Dm ^ (a + 1) *ᵥ S.z ∈ S.F (j + 1) := by
    have h1 : Dm *ᵥ v - Dm *ᵥ w = 0 := by rw [← mulVec_sub]; exact hy'0
    have h2 : Dm *ᵥ v = Dm ^ (a + 1) *ᵥ S.z := by rw [hv, mulVec_mulVec, pow_succ']
    rw [← h2, sub_eq_zero.1 h1]
    exact S.D_mem _ w hwF
  exact S.pow_notMem (a + 1) (j + 1) (by omega) (by omega) hmem

/-! ### Helpers for the blocks -/

theorem grD_act_sub (a b : Fin n → K) (g : K[X]) :
    S.grAct (a - b) g = S.grAct a g - S.grAct b g := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, sub_dotProduct]

theorem grD_act_add (a b : Fin n → K) (g : K[X]) :
    S.grAct (a + b) g = S.grAct a g + S.grAct b g := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, add_dotProduct]

theorem grD_act_smul (c : K) (a : Fin n → K) (g : K[X]) : S.grAct (c • a) g = c * S.grAct a g := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, smul_dotProduct, smul_eq_mul]

theorem grD_rows_mono_j (j s : ℕ) : S.grRows (j + 1) s ≤ S.grRows j s :=
  fun _ hu => ⟨hu.1, hu.2.1, fun x hx => hu.2.2 x (S.F_mono j hx)⟩

theorem grD_U_mono_s (j : ℕ) {s s' : ℕ} (h : s ≤ s') : S.grU j s' ≤ S.grU j s :=
  fun _ hf => ⟨hf.1, fun u hu => hf.2 u (S.grD_rows_mono j h hu)⟩

theorem grD_grV_mono (j : ℕ) : grV (K := K) j ≤ grV (j + 1) := by
  intro f hf
  refine ⟨?_, hf.2⟩
  have h := hf.1
  rw [SetLike.mem_coe, Polynomial.mem_degreeLE] at h ⊢
  exact h.trans (by exact_mod_cast Nat.le_succ j)

theorem grD_U_mono_j (j s : ℕ) : S.grU j s ≤ S.grU (j + 1) s :=
  fun _ hf => ⟨grD_grV_mono j hf.1, fun u hu => hf.2 u (S.grD_rows_mono_j j s hu)⟩

/-- Splitting off the row `r` that ends at stage `i`. -/
theorem grD_split {j i : ℕ} {r u : Fin n → K} {ii : Fin n} (hii : (ii : ℕ) = i)
    (hr : r ∈ S.grRows j (i + 1)) (hri : r ii ≠ 0) (hu : u ∈ S.grRows j (i + 1)) :
    u - (u ii / r ii) • r ∈ S.grRows j i := by
  refine ⟨fun l hl => ?_, fun l hl => ?_, fun x hx => ?_⟩
  · simp [hu.1 l hl, hr.1 l hl]
  · rcases Nat.lt_or_ge i (l : ℕ) with h1 | h1
    · simp [hu.2.1 l h1, hr.2.1 l h1]
    · have : l = ii := Fin.ext (by omega)
      subst this
      simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
      field_simp
      ring
  · rw [sub_dotProduct, smul_dotProduct, hu.2.2 x hx, hr.2.2 x hx, smul_zero, sub_zero]

theorem grD_jump_exists {j i : ℕ} (hj : S.grJump j i) :
    ∃ ii : Fin n, (ii : ℕ) = i ∧ ∃ r ∈ S.grRows j (i + 1), r ii ≠ 0 := by
  have hlt : S.grRows j i < S.grRows j (i + 1) := by
    refine lt_of_le_of_ne (S.grD_rows_mono j (by omega)) fun h => ?_
    unfold grJump at hj
    rw [h] at hj
    omega
  obtain ⟨r, hr, hrn⟩ := SetLike.exists_of_lt hlt
  have : ∃ l : Fin n, i ≤ (l : ℕ) ∧ r l ≠ 0 := by
    by_contra hc
    push Not at hc
    exact hrn ⟨hr.1, fun l hl => hc l hl, hr.2.2⟩
  obtain ⟨l, hl, hrl⟩ := this
  have hli : (l : ℕ) = i := by
    by_contra h
    exact hrl (hr.2.1 l (by omega))
  exact ⟨l, hli, r, hr, hrl⟩

theorem grD_not_jump_eq {j i : ℕ} (hj : ¬ S.grJump j i) : S.grRows j (i + 1) = S.grRows j i := by
  have h1 := S.gr_rows_succ j i
  have h2 := Submodule.finrank_mono (S.grD_rows_mono j (show i ≤ i + 1 by omega))
  unfold grJump at hj
  exact (Submodule.eq_of_le_of_finrank_eq (S.grD_rows_mono j (show i ≤ i + 1 by omega))
    (by omega)).symm

/-- A row of `R_j(s₂)` that vanishes on `[s₁, s₂)` lies in `R_j(s₁)`. -/
theorem grD_restr_zero {j s₁ s₂ : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows j s₂)
    (h0 : slRestr n s₁ s₂ u = 0) : u ∈ S.grRows j s₁ := by
  refine ⟨hu.1, fun l hl => ?_, hu.2.2⟩
  rcases Nat.lt_or_ge (l : ℕ) s₂ with h1 | h1
  · have := congrFun h0 l
    rwa [sl_restr_apply, if_pos ⟨hl, h1⟩] at this
  · exact hu.2.1 l h1

theorem grD_restr_of_mem {j s₁ s₂ : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows j s₁) :
    slRestr n s₁ s₂ u = 0 := by
  funext l
  rw [sl_restr_apply]
  split_ifs with h
  · exact hu.2.1 l h.1
  · rfl

theorem grD_act_mulD (u : Fin n → K) (g : K[X]) :
    S.grAct (u ᵥ* S.grD) g = S.grAct u (X * g) := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk]
  rw [← dotProduct_mulVec, mulVec_mulVec, map_mul, aeval_X]

theorem grD_row_D_mem {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) s) :
    u ᵥ* S.grD ∈ S.grRows j s := by
  refine ⟨fun l hl => ?_, fun l hl => ?_, fun x hx => ?_⟩
  · rw [grD, vecMul_diagonal, hu.1 l hl, zero_mul]
  · rw [grD, vecMul_diagonal, hu.2.1 l hl, zero_mul]
  · rw [← dotProduct_mulVec]
    exact hu.2.2 _ (S.D_mem j x hx)

theorem grD_finrank_ker {W : Submodule K K[X]} [FiniteDimensional K W] (φ : K[X] →ₗ[K] K)
    {g : K[X]} (hg : g ∈ W) (hφ : φ g ≠ 0) :
    finrank K ↥(W ⊓ LinearMap.ker φ) + 1 = finrank K W := by
  have hgn : g ∉ W ⊓ LinearMap.ker φ := fun h => hφ h.2
  haveI : FiniteDimensional K ↥(W ⊓ LinearMap.ker φ) :=
    Submodule.finiteDimensional_of_le inf_le_left
  have heq : (W ⊓ LinearMap.ker φ) ⊔ K ∙ g = W := by
    refine le_antisymm (sup_le inf_le_left ((Submodule.span_singleton_le_iff_mem _ _).2 hg))
      fun w hw => ?_
    have hmem : w - (φ w / φ g) • g ∈ W ⊓ LinearMap.ker φ := by
      refine Submodule.mem_inf.2 ⟨sub_mem hw (Submodule.smul_mem _ _ hg), ?_⟩
      rw [LinearMap.mem_ker, map_sub, map_smul, smul_eq_mul]
      field_simp
      ring
    have hs1 : (φ w / φ g) • g ∈ K ∙ g := Submodule.mem_span_singleton.2 ⟨φ w / φ g, rfl⟩
    have := Submodule.add_mem_sup hmem hs1
    rwa [sub_add_cancel] at this
  rw [← grA_finrank_sup_singleton hgn, heq]

/-- No alpha in the block: `R_k(s₂) = R_k(s₁) + R_(k+1)(s₂)`. -/
theorem grD_rows_block {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < s₂ → ¬ S.grAlpha k i ∧ ¬ S.grDown k i) :
    ∀ u ∈ S.grRows k s₂, ∃ u₁ ∈ S.grRows (k + 1) s₂, u - u₁ ∈ S.grRows k s₁ := by
  induction s₂, hs using Nat.le_induction with
  | base => exact fun u hu => ⟨0, zero_mem _, by simpa using hu⟩
  | succ i hi ih =>
    intro u hu
    have ih' := ih (fun l h1 h2 => hblock l h1 (by omega))
    by_cases hjk : S.grJump k i
    · have hj1 : S.grJump (k + 1) i := by
        by_contra h
        exact (hblock i hi (by omega)).1 ⟨hjk, h⟩
      obtain ⟨ii, hii, r, hr, hri⟩ := S.grD_jump_exists hj1
      have hrk : r ∈ S.grRows k (i + 1) := S.grD_rows_mono_j k _ hr
      obtain ⟨u₁, hu₁, hd⟩ := ih' _ (S.grD_split hii hrk hri hu)
      refine ⟨u₁ + (u ii / r ii) • r, add_mem (S.grD_rows_mono (k + 1) (by omega) hu₁)
        (Submodule.smul_mem _ _ hr), ?_⟩
      have : u - (u₁ + (u ii / r ii) • r) = u - (u ii / r ii) • r - u₁ := by abel
      rwa [this]
    · rw [S.grD_not_jump_eq hjk] at hu
      obtain ⟨u₁, hu₁, hd⟩ := ih' u hu
      exact ⟨u₁, S.grD_rows_mono (k + 1) (by omega) hu₁, hd⟩

/-- No down stage in the block: `U_(k+1)(s₁) ⊆ U_k(s₁) + U_(k+1)(s₂)`. -/
theorem grD_U_block {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < s₂ → ¬ S.grAlpha k i ∧ ¬ S.grDown k i) :
    S.grU (k + 1) s₁ ≤ S.grU k s₁ ⊔ S.grU (k + 1) s₂ := by
  induction s₂, hs using Nat.le_induction with
  | base => exact le_sup_right
  | succ i hi ih =>
    have ih' := ih (fun l h1 h2 => hblock l h1 (by omega))
    refine ih'.trans (sup_le le_sup_left ?_)
    -- one stage: `U_(k+1)(i) ⊆ U_k(i) + U_(k+1)(i+1)`, then `U_k(i) ⊆ U_k(s₁)`
    by_cases hj1 : S.grJump (k + 1) i
    · obtain ⟨ii, hii, r, hr, hri⟩ := S.grD_jump_exists hj1
      have hrk : r ∈ S.grRows k (i + 1) := S.grD_rows_mono_j k _ hr
      -- membership in `U_j(i+1)` from `U_j(i)` and `r`
      have hup : ∀ (j : ℕ) (g : K[X]), r ∈ S.grRows j (i + 1) → g ∈ S.grU j i →
          S.grAct r g = 0 → g ∈ S.grU j (i + 1) := by
        intro j g hrj hg hrg
        refine ⟨hg.1, fun u hu => ?_⟩
        have h := hg.2 _ (S.grD_split hii hrj hri hu)
        rw [grD_act_sub, grD_act_smul, hrg, mul_zero, sub_zero] at h
        exact h
      intro g hg
      by_cases hrg : S.grAct r g = 0
      · exact Submodule.mem_sup_right (hup (k + 1) g hr hg hrg)
      · by_cases hex : ∃ f ∈ S.grU k i, S.grAct r f ≠ 0
        · obtain ⟨f, hf, hrf⟩ := hex
          have hf1 : f ∈ S.grU (k + 1) i := S.grD_U_mono_j k i hf
          have hmem : g - (S.grAct r g / S.grAct r f) • f ∈ S.grU (k + 1) (i + 1) := by
            refine hup (k + 1) _ hr (sub_mem hg (Submodule.smul_mem _ _ hf1)) ?_
            rw [map_sub, map_smul, smul_eq_mul]
            field_simp
            ring
          have := Submodule.add_mem_sup
            (S.grD_U_mono_s k (show s₁ ≤ i by omega) (Submodule.smul_mem _
              (S.grAct r g / S.grAct r f) hf)) hmem
          have e : (S.grAct r g / S.grAct r f) • f + (g - (S.grAct r g / S.grAct r f) • f) = g := by
            abel
          rwa [e] at this
        · exfalso
          push Not at hex
          haveI : FiniteDimensional K (S.grU (k + 1) i) := grA_W_fd (fun f hf => hf.1)
          have hUk : S.grU k (i + 1) = S.grU k i :=
            le_antisymm (S.grD_U_mono_s k (Nat.le_succ i)) fun f hf => hup k f hrk hf (hex f hf)
          have hUk1 : S.grU (k + 1) (i + 1) = S.grU (k + 1) i ⊓ LinearMap.ker (S.grAct r) := by
            refine le_antisymm (le_inf (S.grD_U_mono_s _ (Nat.le_succ i)) fun f hf => hf.2 r hr)
              fun f hf => hup (k + 1) f hr hf.1 hf.2
          have hfin := grD_finrank_ker (W := S.grU (k + 1) i) (S.grAct r) hg hrg
          exact (hblock i hi (by omega)).2 ⟨by rw [hUk], by rw [hUk1]; exact hfin⟩
    · have hEq : S.grU (k + 1) (i + 1) = S.grU (k + 1) i :=
        le_antisymm (S.grD_U_mono_s _ (Nat.le_succ i)) fun f hf =>
          ⟨hf.1, fun u hu => hf.2 u (by rwa [S.grD_not_jump_eq hj1] at hu)⟩
      rw [hEq]
      exact le_sup_right
  
theorem grD_XsubC_grV {k : ℕ} (lam : K) {f : K[X]} (hf : f ∈ grV (K := K) k) :
    (X - Polynomial.C lam) * f ∈ grV (K := K) (k + 1) := by
  refine ⟨?_, ?_⟩
  · have h := hf.1
    rw [SetLike.mem_coe, Polynomial.mem_degreeLE] at h ⊢
    refine (degree_mul_le _ _).trans ?_
    have h1 : degree (X - Polynomial.C lam) ≤ 1 := degree_X_sub_C_le lam
    have : ((k + 1 : ℕ) : WithBot ℕ) = 1 + (k : WithBot ℕ) := by
      first | (push_cast; exact add_comm _ _) | simp [add_comm]
    rw [this]
    exact add_le_add h1 h
  · have h0 : f.coeff 0 = 0 := by simpa using hf.2
    simp [LinearMap.mem_ker, mul_coeff_zero, h0]

theorem grD_XsubC_U {k s : ℕ} (lam : K) {f : K[X]} (hf : f ∈ S.grU k s) :
    (X - Polynomial.C lam) * f ∈ S.grU (k + 1) s := by
  refine ⟨grD_XsubC_grV lam hf.1, fun a ha => ?_⟩
  rw [sub_mul, map_sub, ← smul_eq_C_mul, map_smul, smul_eq_mul, ← grD_act_mulD,
    hf.2 _ (S.grD_row_D_mem ha), hf.2 _ (S.grD_rows_mono_j k s ha), mul_zero, sub_zero]

/-- `restrFrom (u A)` for `u ∈ R_(j+1)(s+1)` lies in `R_j(s)`. -/
theorem grD_rowA_mem {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) (s + 1)) :
    restrFrom S.s0 (u ᵥ* S.A) ∈ S.grRows j s := by
  refine ⟨fun l hl => by simp [restrFrom, hl], fun l hl => ?_, S.two_annih_A hu.2.2⟩
  simp only [restrFrom]
  split_ifs
  · rfl
  · simp only [vecMul, dotProduct]
    refine Finset.sum_eq_zero fun m _ => ?_
    by_cases hm : s + 1 ≤ (m : ℕ)
    · rw [hu.2.1 m hm, zero_mul]
    · rw [S.strictLower m l (Fin.le_iff_val_le_val.mpr (by omega)), mul_zero]

theorem grD_Q1_le [CharZero K] (k s : ℕ) : grQ1 (S.grU k s) ≤ S.grU (k + 1) s := by
  refine sup_le (sup_le (S.grD_U_mono_j k s) ?_) ?_ <;> rw [Submodule.map_le_iff_le_comap]
  · intro f hf
    have := S.grD_XsubC_U 0 hf
    simpa using this
  · intro f hf
    refine ⟨⟨?_, ?_⟩, fun u hu => ?_⟩
    · have h := (grA_mem_grV hf.1).1
      rw [SetLike.mem_coe, Polynomial.mem_degreeLE]
      refine degree_le_natDegree.trans ?_
      have h2 := grA_natDegree_polyJ_le f
      exact_mod_cast (show (RK.polyJ f).natDegree ≤ k + 1 by omega)
    · show RK.polyJ f ∈ LinearMap.ker (lcoeff K 0)
      rw [LinearMap.mem_ker, lcoeff_apply, grA_coeff_polyJ_zero]
    · rw [← S.gr_act_A hu hf.1]
      exact hf.2 _ (S.grD_rowA_mem (S.grD_rows_mono (k + 1) (Nat.le_succ s) hu))

/-- Polynomials divisible by `X^c`. -/
def grD_div (c : ℕ) : Submodule K K[X] where
  carrier := {f | (X : K[X]) ^ c ∣ f}
  add_mem' := dvd_add
  zero_mem' := dvd_zero _
  smul_mem' a f hf := by
    show _ ∣ a • f
    rw [smul_eq_C_mul]
    exact dvd_mul_of_dvd_right hf _

theorem grD_dvd_of_mul {a : ℕ} (lam : K) {w : K[X]}
    (h : (X : K[X]) ^ (a + 1) ∣ (X - Polynomial.C lam) * w) : (X : K[X]) ^ a ∣ w := by
  by_cases hl : lam = 0
  · subst hl
    rw [map_zero, sub_zero, pow_succ'] at h
    exact (mul_dvd_mul_iff_left X_ne_zero).1 h
  · have hc : IsCoprime ((X : K[X]) ^ (a + 1)) (X - Polynomial.C lam) := by
      have := Polynomial.isCoprime_X_sub_C_of_isUnit_sub (R := K) (a := 0) (b := lam)
        (by simpa using hl)
      rw [map_zero, sub_zero] at this
      exact this.pow_left
    exact (pow_dvd_pow X (Nat.le_succ a)).trans (hc.dvd_of_dvd_mul_left h)

/-- (Q5), [S2] Section 1, blocks: without alpha and down stages in `[s₁, s₂)`, every `u ∈ U_k(s₁)` is
`v + ∑ u_λ` with `v ∈ U_k(s₂)`, `u_λ ∈ U_k(s₁)`, `(t - λ) u_λ ∈ U_(k+1)(s₂)`, and the `λ` are nodes of
stages in `[s₁, s₂)`. -/
theorem gr_block_decomp {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂) (hs₂ : s₂ ≤ n)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < s₂ → ¬ S.grAlpha k i ∧ ¬ S.grDown k i)
    {u : K[X]} (hu : u ∈ S.grU k s₁) :
    ∃ (N : Finset K) (v : K[X]) (w : K → K[X]), v ∈ S.grU k s₂ ∧
      (∀ lam ∈ N, (∃ i : Fin n, s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₂ ∧ S.d i = lam) ∧ w lam ∈ S.grU k s₁ ∧
        (X - Polynomial.C lam) * w lam ∈ S.grU (k + 1) s₂) ∧
      u = v + ∑ lam ∈ N, w lam := by
  classical
  set ρ := slRestr (K := K) n s₁ s₂ with hρ
  -- the action is linear in the row
  have hact_sub : ∀ (a b : Fin n → K) (g : K[X]), S.grAct (a - b) g = S.grAct a g - S.grAct b g := by
    intro a b g; simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, sub_dotProduct]
  have hact_add : ∀ (a b : Fin n → K) (g : K[X]), S.grAct (a + b) g = S.grAct a g + S.grAct b g := by
    intro a b g; simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, add_dotProduct]
  have hact_smul : ∀ (c : K) (a : Fin n → K) (g : K[X]), S.grAct (c • a) g = c * S.grAct a g := by
    intro c a g; simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, smul_dotProduct, smul_eq_mul]
  -- (W) the value on `U_k(s₁)` depends only on the restriction to the block
  have hW : ∀ a ∈ S.grRows k s₂, ∀ b ∈ S.grRows k s₂, (∀ i, ρ a i = ρ b i) →
      ∀ g ∈ S.grU k s₁, S.grAct a g = S.grAct b g := by
    intro a ha b hb hab g hg
    have hmem : a - b ∈ S.grRows k s₁ := S.grD_restr_zero (sub_mem ha hb)
      (by funext i; rw [map_sub, Pi.sub_apply, hab i, sub_self]; rfl)
    have := hg.2 _ hmem
    rw [hact_sub] at this
    exact sub_eq_zero.1 this
  -- the X-step on rows
  have hXS : ∀ a ∈ S.grRows k s₂, ∃ a₁ ∈ S.grRows (k + 1) s₂, a - a₁ ∈ S.grRows k s₁ ∧
      a₁ ᵥ* S.grD ∈ S.grRows k s₂ ∧ ∀ i, ρ (a₁ ᵥ* S.grD) i = ρ a i * S.d i := by
    intro a ha
    obtain ⟨a₁, ha₁, hd⟩ := S.grD_rows_block hs hblock a ha
    refine ⟨a₁, ha₁, hd, S.grD_row_D_mem ha₁, fun i => ?_⟩
    have h0 := congrFun (S.grD_restr_of_mem (s₂ := s₂) hd) i
    rw [map_sub, Pi.sub_apply, Pi.zero_apply, sub_eq_zero] at h0
    rw [h0, hρ, sl_restr_apply, sl_restr_apply, grD, vecMul_diagonal]
    split_ifs <;> simp
  -- (INV) the block rows are invariant under polynomials in `D`
  have hINV : ∀ a ∈ S.grRows k s₂, ∀ q : K[X], ∃ a' ∈ S.grRows k s₂,
      ∀ i, ρ a' i = ρ a i * q.eval (S.d i) := by
    intro a ha q
    refine Polynomial.induction_on q (fun c => ⟨c • a, Submodule.smul_mem _ c ha, fun i => ?_⟩)
      (fun p q hp hq => ?_) (fun m c hm => ?_)
    · rw [map_smul, Pi.smul_apply, smul_eq_mul, eval_C, mul_comm]
    · obtain ⟨ap, hap, hp'⟩ := hp
      obtain ⟨aq, haq, hq'⟩ := hq
      exact ⟨ap + aq, add_mem hap haq, fun i => by rw [map_add, Pi.add_apply, hp', hq', eval_add]; ring⟩
    · obtain ⟨am, ham, hm'⟩ := hm
      obtain ⟨a₁, -, -, ha₁D, hρ₁⟩ := hXS am ham
      exact ⟨a₁ ᵥ* S.grD, ha₁D, fun i => by
        rw [hρ₁, hm']; simp only [eval_mul, eval_C, eval_pow, eval_X]; ring⟩
  -- (REAL) polynomials in `D` on the block rows are realized on `U_k(s₁)`
  have hREAL : ∀ f ∈ S.grU k s₁, ∀ q : K[X], ∃ g ∈ S.grU k s₁, ∀ a ∈ S.grRows k s₂,
      ∀ a' ∈ S.grRows k s₂, (∀ i, ρ a' i = ρ a i * q.eval (S.d i)) →
        S.grAct a' f = S.grAct a g := by
    intro f hf q
    refine Polynomial.induction_on q (fun c => ⟨c • f, Submodule.smul_mem _ c hf, ?_⟩)
      (fun p q hp hq => ?_) (fun m c hm => ?_)
    · intro a ha a' ha' h
      rw [hW a' ha' (c • a) (Submodule.smul_mem _ c ha) (fun i => by
        rw [h i, map_smul, Pi.smul_apply, smul_eq_mul, eval_C, mul_comm]) f hf, hact_smul, map_smul,
        smul_eq_mul]
    · obtain ⟨gp, hgp, hp'⟩ := hp
      obtain ⟨gq, hgq, hq'⟩ := hq
      refine ⟨gp + gq, add_mem hgp hgq, fun a ha a' ha' h => ?_⟩
      obtain ⟨ap, hap, hap'⟩ := hINV a ha p
      obtain ⟨aq, haq, haq'⟩ := hINV a ha q
      rw [hW a' ha' (ap + aq) (add_mem hap haq) (fun i => by
        rw [h i, map_add, Pi.add_apply, hap' i, haq' i, eval_add]; ring) f hf, hact_add,
        hp' a ha ap hap hap', hq' a ha aq haq haq', map_add]
    · obtain ⟨g, hg, hg'⟩ := hm
      -- `X g ∈ U_(k+1)(s₁)`
      have hXg : X * g ∈ S.grU (k + 1) s₁ := by
        refine ⟨⟨?_, ?_⟩, fun b hb => ?_⟩
        · have h := hg.1.1
          rw [SetLike.mem_coe, Polynomial.mem_degreeLE] at h ⊢
          refine (degree_mul_le _ _).trans ?_
          have h1 : degree (X : K[X]) ≤ 1 := degree_X_le
          have : ((k + 1 : ℕ) : WithBot ℕ) = 1 + (k : WithBot ℕ) := by
            first | (push_cast; exact add_comm _ _) | simp [add_comm]
          rw [this]
          exact add_le_add h1 h
        · simp [LinearMap.mem_ker, coeff_X_mul_zero]
        · rw [← grD_act_mulD]
          exact hg.2 _ (S.grD_row_D_mem hb)
      obtain ⟨g', hg'U, r', hr', hsum⟩ := Submodule.mem_sup.1 (S.grD_U_block hs hblock hXg)
      refine ⟨g', hg'U, fun a ha a' ha' h => ?_⟩
      obtain ⟨a₁, ha₁, hd, ha₁D, hρ₁⟩ := hXS a ha
      have e1 : S.grAct a' f = S.grAct (a₁ ᵥ* S.grD) g := hg' _ ha₁D a' ha' (fun i => by
        rw [h i, hρ₁ i]; simp only [eval_mul, eval_C, eval_pow, eval_X]; ring)
      rw [e1, grD_act_mulD, ← hsum, map_add, hr'.2 a₁ ha₁, add_zero]
      have := hg'U.2 _ hd
      rw [hact_sub] at this
      exact (sub_eq_zero.1 this).symm
  -- the nodes of the block and the Lagrange basis
  set Λ : Finset K := (Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₂)).image S.d
    with hΛ
  have hinj : Set.InjOn (id : K → K) (Λ : Set K) := Set.injOn_id _
  set e : K → K[X] := fun lam => Lagrange.basis Λ id lam with he
  have he_self : ∀ lam ∈ Λ, (e lam).eval lam = 1 := fun lam hl => by
    simpa [he] using Lagrange.eval_basis_self (v := id) hinj hl
  have he_ne : ∀ lam ∈ Λ, ∀ mu ∈ Λ, lam ≠ mu → (e lam).eval mu = 0 := fun lam _ mu hmu hne => by
    simpa [he] using Lagrange.eval_basis_of_ne (s := Λ) (v := id) hne hmu
  have hblockΛ : ∀ i : Fin n, s₁ ≤ (i : ℕ) → (i : ℕ) < s₂ → S.d i ∈ Λ := fun i h1 h2 =>
    Finset.mem_image.2 ⟨i, Finset.mem_filter.2 ⟨Finset.mem_univ _, h1, h2⟩, rfl⟩
  choose g hg hg' using hREAL u hu
  refine ⟨Λ, u - ∑ lam ∈ Λ, g (e lam), fun lam => g (e lam), ⟨?_, fun a ha => ?_⟩,
    fun lam hl => ⟨?_, hg _, ?_⟩, by abel⟩
  · exact sub_mem hu.1 (Submodule.sum_mem _ fun lam _ => (hg _).1)
  · -- `v ∈ U_k(s₂)`
    have hsum : ∀ (T : Finset K), ∃ aT ∈ S.grRows k s₂,
        (∀ i, ρ aT i = ρ a i * ∑ lam ∈ T, (e lam).eval (S.d i)) ∧
        S.grAct aT u = ∑ lam ∈ T, S.grAct a (g (e lam)) := by
      intro T
      induction T using Finset.induction_on with
      | empty => exact ⟨0, zero_mem _, fun i => by simp, by simp [grAct]⟩
      | insert mu T hmu ih =>
        obtain ⟨aT, haT, hρT, hvT⟩ := ih
        obtain ⟨am, ham, hρm⟩ := hINV a ha (e mu)
        refine ⟨am + aT, add_mem ham haT, fun i => ?_, ?_⟩
        · rw [map_add, Pi.add_apply, hρm i, hρT i, Finset.sum_insert hmu]; ring
        · rw [hact_add, hvT, hg' (e mu) a ha am ham hρm, Finset.sum_insert hmu]
    obtain ⟨aT, haT, hρT, hvT⟩ := hsum Λ
    have hρeq : ∀ i, ρ aT i = ρ a i := by
      intro i
      rw [hρT i]
      by_cases hb : s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₂
      · rw [Finset.sum_eq_single (S.d i) (fun mu hmu hne => he_ne mu hmu _ (hblockΛ i hb.1 hb.2)
            hne) (fun h => absurd (hblockΛ i hb.1 hb.2) h), he_self _ (hblockΛ i hb.1 hb.2), mul_one]
      · rw [hρ, sl_restr_apply, if_neg hb, zero_mul]
    have := hW aT haT a ha hρeq u hu
    rw [map_sub, map_sum, ← hvT, this, sub_self]
  · obtain ⟨i, hi, rfl⟩ := Finset.mem_image.1 hl
    exact ⟨i, (Finset.mem_filter.1 hi).2.1, (Finset.mem_filter.1 hi).2.2, rfl⟩
  · -- `(t - λ) w_λ ∈ U_(k+1)(s₂)`
    have hw := (hg (e lam)).1
    refine ⟨⟨?_, ?_⟩, fun a ha => ?_⟩
    · have h := hw.1
      rw [SetLike.mem_coe, Polynomial.mem_degreeLE] at h ⊢
      refine (degree_mul_le _ _).trans ?_
      have h1 : degree (X - Polynomial.C lam) ≤ 1 := degree_X_sub_C_le lam
      have : ((k + 1 : ℕ) : WithBot ℕ) = 1 + (k : WithBot ℕ) := by
        first | (push_cast; exact add_comm _ _) | simp [add_comm]
      rw [this]
      exact add_le_add h1 h
    · have h0 : (g (e lam)).coeff 0 = 0 := by simpa using hw.2
      simp [LinearMap.mem_ker, mul_coeff_zero, h0]
    · -- the row `a (D - λ)` and its block restriction times `e_λ(D)` vanish
      have hb2 : a ᵥ* S.grD - lam • a ∈ S.grRows k s₂ :=
        sub_mem (S.grD_row_D_mem ha) (Submodule.smul_mem _ _ (S.grD_rows_mono_j k s₂ ha))
      have hact : S.grAct a ((X - Polynomial.C lam) * g (e lam)) =
          S.grAct (a ᵥ* S.grD - lam • a) (g (e lam)) := by
        rw [hact_sub, hact_smul, grD_act_mulD, sub_mul, map_sub, ← smul_eq_C_mul,
          map_smul, smul_eq_mul]
      obtain ⟨a', ha', hρ'⟩ := hINV _ hb2 (e lam)
      rw [hact, ← hg' (e lam) _ hb2 a' ha' hρ']
      have hz : a' ∈ S.grRows k s₁ := by
        refine S.grD_restr_zero ha' (funext fun i => ?_)
        rw [hρ' i, map_sub, Pi.sub_apply, map_smul, Pi.smul_apply, smul_eq_mul]
        by_cases hb : s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₂
        · rw [hρ, sl_restr_apply, sl_restr_apply, if_pos hb, if_pos hb, grD, vecMul_diagonal]
          by_cases hd : S.d i = lam
          · rw [hd]; simp only [Pi.zero_apply]; ring
          · rw [he_ne lam hl _ (hblockΛ i hb.1 hb.2) (Ne.symm hd)]; simp
        · rw [hρ, sl_restr_apply, sl_restr_apply, if_neg hb, if_neg hb]; simp
      exact hu.2 _ hz

/-- (Q4), second part ([S2] Lemma 2, block part): in a block without alpha and down stages that
starts with `b = 1`, at most one stage is new. -/
theorem gr_block_one_new [CharZero K] {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂) (hs₂ : s₂ ≤ n)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < s₂ → ¬ S.grAlpha k i ∧ ¬ S.grDown k i)
    (hb : finrank K (S.grU (k + 1) s₁) = finrank K (S.grU k s₁) + 1) :
    finrank K (S.grU k s₁) ≤ finrank K (S.grU k s₂) + 1 := by
  classical
  set W := S.grU k s₁ with hWdef
  set W1 := S.grU (k + 1) s₁ with hW1def
  by_cases hW0 : W = ⊥
  · rw [hW0, finrank_bot]; omega
  haveI hfdU : ∀ j t, FiniteDimensional K (S.grU j t) := fun j t => grA_W_fd (fun f hf => hf.1)
  have hWV : W ≤ grV k := fun f hf => hf.1
  -- `W = t^d P_m`, `W1 = t^d P_(m+1)`
  have hQle : grQ1 W ≤ W1 := S.grD_Q1_le k s₁
  haveI : FiniteDimensional K (grQ1 W) := Submodule.finiteDimensional_of_le hQle
  have hQge := grA_Q1_ge hWV hW0
  have hQfin : finrank K (grQ1 W) = finrank K W + 1 := by
    have := Submodule.finrank_mono hQle
    omega
  obtain ⟨d, m, hd1, hWeq⟩ := gr_monomial_block hWV hW0 hQfin
  have hQM : grQ1 W ≤ (Polynomial.degreeLE K ((m + 1 : ℕ) : WithBot ℕ)).map
      (LinearMap.mulLeft K ((X : K[X]) ^ d)) := by
    rw [hWeq]; exact grA_Q1_mono d m
  have hWfin : finrank K W = m + 1 := by rw [hWeq]; exact grA_mono_finrank d m
  have hW1eq : W1 = (Polynomial.degreeLE K ((m + 1 : ℕ) : WithBot ℕ)).map
      (LinearMap.mulLeft K ((X : K[X]) ^ d)) := by
    have h1 : grQ1 W = W1 := Submodule.eq_of_le_of_finrank_eq hQle (by omega)
    haveI := grA_degreeLE_fd (K := K) (m + 1)
    have h2 := Submodule.eq_of_le_of_finrank_eq hQM (by rw [hQfin, grA_mono_finrank, hWfin])
    rw [← h1, h2]
  -- the invariant along the block
  have hdivW : ∀ f ∈ W, (X : K[X]) ^ d ∣ f := by
    intro f hf
    rw [hWeq] at hf
    obtain ⟨r, -, rfl⟩ := hf
    exact dvd_mul_right _ _
  have hdivW1 : ∀ f ∈ W1, (X : K[X]) ^ d ∣ f := by
    intro f hf
    rw [hW1eq] at hf
    obtain ⟨r, -, rfl⟩ := hf
    exact dvd_mul_right _ _
  have hinv : ∀ t, s₁ ≤ t → t ≤ s₂ → ∃ c, d + (finrank K W - finrank K (S.grU k t)) ≤ c ∧
      S.grU k t = W ⊓ grD_div c ∧ S.grU (k + 1) t = W1 ⊓ grD_div c := by
    intro t ht1 ht2
    induction t, ht1 using Nat.le_induction with
    | base =>
      refine ⟨d, by show d + (finrank K W - finrank K W) ≤ d; simp, ?_, ?_⟩
      · exact (inf_eq_left.2 fun f hf => hdivW f hf).symm
      · exact (inf_eq_left.2 fun f hf => hdivW1 f hf).symm
    | succ t ht ih =>
      obtain ⟨c, hc, hUk, hUk1⟩ := ih (by omega)
      have hUle : S.grU k (t + 1) ≤ S.grU k t := S.grD_U_mono_s k (Nat.le_succ t)
      have hU1le : S.grU (k + 1) (t + 1) ≤ S.grU (k + 1) t := S.grD_U_mono_s (k + 1) (Nat.le_succ t)
      by_cases hj1 : S.grJump (k + 1) t
      · obtain ⟨ii, hii, r, hr, hri⟩ := S.grD_jump_exists hj1
        have hrk : r ∈ S.grRows k (t + 1) := S.grD_rows_mono_j k _ hr
        have hup : ∀ (j : ℕ) (g : K[X]), r ∈ S.grRows j (t + 1) → g ∈ S.grU j t →
            S.grAct r g = 0 → g ∈ S.grU j (t + 1) := by
          intro j g hrj hg hrg
          refine ⟨hg.1, fun u hu => ?_⟩
          have h := hg.2 _ (S.grD_split hii hrj hri hu)
          rw [grD_act_sub, grD_act_smul, hrg, mul_zero, sub_zero] at h
          exact h
        have hUk' : S.grU k (t + 1) = S.grU k t ⊓ LinearMap.ker (S.grAct r) :=
          le_antisymm (le_inf hUle fun f hf => hf.2 r hrk) fun f hf => hup k f hrk hf.1 hf.2
        have hUk1' : S.grU (k + 1) (t + 1) = S.grU (k + 1) t ⊓ LinearMap.ker (S.grAct r) :=
          le_antisymm (le_inf hU1le fun f hf => hf.2 r hr) fun f hf => hup (k + 1) f hr hf.1 hf.2
        -- `ψ (J w) = 0` on `U_k(t)`
        have hJ : ∀ w ∈ S.grU k t, S.grAct r (RK.polyJ w) = 0 := by
          intro w hw
          rw [← S.gr_act_A hr hw.1]
          exact hw.2 _ (S.grD_rowA_mem hr)
        by_cases hcm : c ≤ d + m
        · -- `ψ` kills `X^(c+j)`, `j ≥ 1`
          have hXpow : ∀ i, c < i → i ≤ d + m + 1 → S.grAct r ((X : K[X]) ^ i) = 0 := by
            intro i hci hi
            obtain ⟨i', rfl⟩ : ∃ i', i = i' + 1 := ⟨i - 1, by omega⟩
            have hmem : (X : K[X]) ^ i' ∈ S.grU k t := by
              rw [hUk]
              refine ⟨?_, pow_dvd_pow X (by omega)⟩
              rw [hWeq]
              have := grA_mono_mem (K := K) (d := d) (m := m) (i := i' - d) (by omega) 1
              rwa [one_smul, show d + (i' - d) = i' by omega] at this
            have h := hJ _ hmem
            rw [RK.polyJ_X_pow, ← smul_eq_C_mul, map_smul, smul_eq_mul] at h
            have hne : ((i' : K) + 1)⁻¹ ≠ 0 := inv_ne_zero (by exact_mod_cast Nat.succ_ne_zero i')
            exact (mul_eq_zero.1 h).resolve_left hne
          have hψ : ∀ f ∈ W1 ⊓ grD_div c, S.grAct r f = f.coeff c * S.grAct r ((X : K[X]) ^ c) := by
            intro f hf
            have hfW1 : f ∈ (Polynomial.degreeLE K ((m + 1 : ℕ) : WithBot ℕ)).map
                (LinearMap.mulLeft K ((X : K[X]) ^ d)) := hW1eq ▸ hf.1
            have hlow := (Polynomial.X_pow_dvd_iff).1 hf.2
            conv_lhs => rw [grA_mono_elems hfW1]
            rw [map_sum, Finset.sum_eq_single (c - d)]
            · rw [map_smul, smul_eq_mul, show d + (c - d) = c by omega]
            · intro i _ hi
              rw [map_smul, smul_eq_mul]
              rcases Nat.lt_or_ge (d + i) c with h1 | h1
              · rw [hlow _ h1, zero_mul]
              · simp only [Finset.mem_range] at *
                rw [hXpow (d + i) (by omega) (by omega), mul_zero]
            · intro h; simp only [Finset.mem_range] at h; omega
          by_cases hXc : S.grAct r ((X : K[X]) ^ c) = 0
          · -- nothing changes
            have hk1 : S.grU (k + 1) (t + 1) = S.grU (k + 1) t := by
              rw [hUk1']
              refine inf_eq_left.2 fun f hf => ?_
              rw [hUk1] at hf
              show S.grAct r f = 0
              rw [hψ f hf, hXc, mul_zero]
            have hk0 : S.grU k (t + 1) = S.grU k t := by
              rw [hUk']
              refine inf_eq_left.2 fun f hf => ?_
              have hf1 : f ∈ S.grU (k + 1) t := S.grD_U_mono_j k t hf
              rw [hUk1] at hf1
              show S.grAct r f = 0
              rw [hψ f hf1, hXc, mul_zero]
            exact ⟨c, by rw [hk0]; exact hc, by rw [hk0, hUk], by rw [hk1, hUk1]⟩
          · -- one drop: `c ↦ c + 1`
            have hXcU : (X : K[X]) ^ c ∈ S.grU k t := by
              rw [hUk]
              refine ⟨?_, dvd_rfl⟩
              rw [hWeq]
              have := grA_mono_mem (K := K) (d := d) (m := m) (i := c - d) (by omega) 1
              have hdc : d ≤ c := le_trans (Nat.le_add_right d _) hc
              rwa [one_smul, show d + (c - d) = c by omega] at this
            have hdiv_step : ∀ V : Submodule K K[X], (∀ f ∈ V ⊓ grD_div c,
                S.grAct r f = f.coeff c * S.grAct r ((X : K[X]) ^ c)) →
                V ⊓ grD_div c ⊓ LinearMap.ker (S.grAct r) = V ⊓ grD_div (c + 1) := by
              intro V hV
              ext f
              simp only [Submodule.mem_inf, LinearMap.mem_ker]
              constructor
              · rintro ⟨⟨hfV, hfc⟩, hf0⟩
                refine ⟨hfV, ?_⟩
                rw [hV f ⟨hfV, hfc⟩] at hf0
                have hcoef := (mul_eq_zero.1 hf0).resolve_right hXc
                show (X : K[X]) ^ (c + 1) ∣ f
                rw [Polynomial.X_pow_dvd_iff]
                intro i hi
                rcases Nat.lt_or_ge i c with h1 | h1
                · exact (Polynomial.X_pow_dvd_iff).1 hfc i h1
                · rw [show i = c by omega]; exact hcoef
              · rintro ⟨hfV, hfc⟩
                have hfc' : f ∈ grD_div (K := K) c := (pow_dvd_pow X (Nat.le_succ c)).trans hfc
                refine ⟨⟨hfV, hfc'⟩, ?_⟩
                rw [hV f ⟨hfV, hfc'⟩, (Polynomial.X_pow_dvd_iff).1 hfc c (Nat.lt_succ_self c),
                  zero_mul]
            have hψW : ∀ f ∈ W ⊓ grD_div c, S.grAct r f = f.coeff c * S.grAct r ((X : K[X]) ^ c) :=
              fun f hf => hψ f ⟨S.grD_U_mono_j k s₁ hf.1, hf.2⟩
            have hk0 : S.grU k (t + 1) = W ⊓ grD_div (c + 1) := by
              rw [hUk', hUk, hdiv_step W hψW]
            have hk1 : S.grU (k + 1) (t + 1) = W1 ⊓ grD_div (c + 1) := by
              rw [hUk1', hUk1, hdiv_step W1 hψ]
            have hdrop := grD_finrank_ker (W := S.grU k t) (S.grAct r) hXcU hXc
            rw [← hUk'] at hdrop
            have hle := Submodule.finrank_mono (show S.grU k t ≤ W from S.grD_U_mono_s k ht)
            refine ⟨c + 1, ?_, hk0, hk1⟩
            omega
        · -- `U_k(t) = 0`: no change, since stage `t` is not down
          have hU0 : S.grU k t = ⊥ := by
            rw [hUk, eq_bot_iff]
            rintro f ⟨hfW, hfc⟩
            rw [Submodule.mem_bot]
            by_contra hf0
            have h1 := (grA_mem_grV (hWV hfW)).1
            obtain ⟨g, rfl⟩ := hfc
            have hg0 : g ≠ 0 := by rintro rfl; simp at hf0
            have hdeg : ((X : K[X]) ^ c * g).natDegree = c + g.natDegree :=
              grA_natDegree_X_pow_mul hg0 c
            have hfdeg : ((X : K[X]) ^ c * g).natDegree ≤ d + m := by
              have hm' : (X : K[X]) ^ c * g ∈ (Polynomial.degreeLE K (m : WithBot ℕ)).map
                  (LinearMap.mulLeft K ((X : K[X]) ^ d)) := hWeq ▸ hfW
              obtain ⟨q, hq, hq'⟩ := hm'
              rw [← hq']
              simp only [LinearMap.mulLeft_apply]
              by_cases hq0 : q = 0
              · simp [hq0]
              · rw [grA_natDegree_X_pow_mul hq0]
                have := natDegree_le_iff_degree_le.2 (mem_degreeLE.1 hq)
                omega
            omega
          have hk0 : S.grU k (t + 1) = S.grU k t := le_antisymm hUle (by rw [hU0]; exact bot_le)
          have hk1 : S.grU (k + 1) (t + 1) = S.grU (k + 1) t := by
            by_contra hne
            obtain ⟨g, hg, hrg⟩ : ∃ g ∈ S.grU (k + 1) t, S.grAct r g ≠ 0 := by
              by_contra hcon
              push Not at hcon
              exact hne (le_antisymm hU1le fun f hf => hup (k + 1) f hr hf (hcon f hf))
            have hdrop := grD_finrank_ker (W := S.grU (k + 1) t) (S.grAct r) hg hrg
            rw [← hUk1'] at hdrop
            exact (hblock t ht (by omega)).2 ⟨by rw [hk0], hdrop⟩
          exact ⟨c, by rw [hk0]; exact hc, by rw [hk0, hUk], by rw [hk1, hUk1]⟩
      · have hjk : ¬ S.grJump k t := fun h => (hblock t ht (by omega)).1 ⟨h, hj1⟩
        have hk1 : S.grU (k + 1) (t + 1) = S.grU (k + 1) t :=
          le_antisymm hU1le fun f hf =>
            ⟨hf.1, fun u hu => hf.2 u (by rwa [S.grD_not_jump_eq hj1] at hu)⟩
        have hk0 : S.grU k (t + 1) = S.grU k t :=
          le_antisymm hUle fun f hf =>
            ⟨hf.1, fun u hu => hf.2 u (by rwa [S.grD_not_jump_eq hjk] at hu)⟩
        exact ⟨c, by rw [hk0]; exact hc, by rw [hk0, hUk], by rw [hk1, hUk1]⟩
  obtain ⟨c, hc, hUk, hUk1⟩ := hinv s₂ hs le_rfl
  by_contra hcon
  have hc2 : d + 2 ≤ c := by omega
  -- decompose `X^d`
  have hXd : (X : K[X]) ^ d ∈ W := by
    rw [hWeq]
    have := grA_mono_mem (K := K) (d := d) (m := m) (i := 0) (Nat.zero_le _) 1
    rwa [one_smul, add_zero] at this
  obtain ⟨N, v, w, hv, hw, hsum⟩ := S.gr_block_decomp hs hs₂ hblock hXd
  have hdv : (X : K[X]) ^ (d + 1) ∣ v := by
    rw [hUk] at hv
    exact (pow_dvd_pow X (by omega)).trans hv.2
  have hdw : ∀ lam ∈ N, (X : K[X]) ^ (d + 1) ∣ w lam := by
    intro lam hl
    have h := (hw lam hl).2.2
    rw [hUk1] at h
    exact grD_dvd_of_mul lam ((pow_dvd_pow X (by omega)).trans h.2)
  have htot : (X : K[X]) ^ (d + 1) ∣ (X : K[X]) ^ d := by
    rw [hsum]
    exact dvd_add hdv (Finset.dvd_sum hdw)
  have := Polynomial.natDegree_le_of_dvd htot (pow_ne_zero _ X_ne_zero)
  simp at this

open Classical in
/-- (Q5) (c): in a block without alpha and down stages, the `λ`-part
`{u ∈ U_k(s₁) : (t - λ) u ∈ U_(k+1)(s₂)}` exceeds `U_k(s₂)` by at most the number of new stages
in `[s₁, s₂)` with node `λ`. -/
theorem gr_block_mult {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂) (hs₂ : s₂ ≤ n)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < s₂ → ¬ S.grAlpha k i ∧ ¬ S.grDown k i) (lam : K) :
    finrank K ↥(S.grU k s₁ ⊓
        (S.grU (k + 1) s₂).comap (LinearMap.mulLeft K (X - Polynomial.C lam))) ≤
      finrank K (S.grU k s₂) +
        (Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₂ ∧ S.d i = lam ∧
          finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card := by
  classical
  induction s₂, hs using Nat.le_induction with
  | base =>
    haveI : FiniteDimensional K (S.grU k s₁) := grA_W_fd (fun f hf => hf.1)
    have := Submodule.finrank_mono (inf_le_left :
      S.grU k s₁ ⊓ (S.grU (k + 1) s₁).comap (LinearMap.mulLeft K (X - Polynomial.C lam)) ≤
        S.grU k s₁)
    omega
  | succ s hs1 ih =>
    have ih' := ih (by omega) (fun l h1 h2 => hblock l h1 (by omega))
    set G : ℕ → Submodule K K[X] := fun t => S.grU k s₁ ⊓
      (S.grU (k + 1) t).comap (LinearMap.mulLeft K (X - Polynomial.C lam)) with hG
    set P : ℕ → Fin n → Prop := fun t i => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < t ∧ S.d i = lam ∧
      finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i) with hP
    have hcnt_mono : (Finset.univ.filter (P s)).card ≤ (Finset.univ.filter (P (s + 1))).card :=
      Finset.card_le_card fun i hi => by
        simp only [Finset.mem_filter, Finset.mem_univ, true_and, hP] at hi ⊢
        exact ⟨hi.1, by omega, hi.2.2⟩
    change finrank K (G s) ≤ finrank K (S.grU k s) + (Finset.univ.filter (P s)).card at ih'
    change finrank K (G (s + 1)) ≤ finrank K (S.grU k (s + 1)) + (Finset.univ.filter (P (s + 1))).card
    haveI hGfd : ∀ t, FiniteDimensional K (G t) := fun t => grA_W_fd (fun f hf => hf.1.1)
    haveI : FiniteDimensional K (S.grU k s) := grA_W_fd (fun f hf => hf.1)
    have hGle : G (s + 1) ≤ G s := fun f hf =>
      ⟨hf.1, S.grD_U_mono_s (k + 1) (Nat.le_succ s) hf.2⟩
    have hUle : S.grU k (s + 1) ≤ S.grU k s := S.grD_U_mono_s k (Nat.le_succ s)
    by_cases hj1 : S.grJump (k + 1) s
    · obtain ⟨ii, hii, r, hr, hri⟩ := S.grD_jump_exists hj1
      have hrk : r ∈ S.grRows k (s + 1) := S.grD_rows_mono_j k _ hr
      have hup : ∀ (j : ℕ) (g : K[X]), r ∈ S.grRows j (s + 1) → g ∈ S.grU j s →
          S.grAct r g = 0 → g ∈ S.grU j (s + 1) := by
        intro j g hrj hg hrg
        refine ⟨hg.1, fun u hu => ?_⟩
        have h := hg.2 _ (S.grD_split hii hrj hri hu)
        rw [grD_act_sub, grD_act_smul, hrg, mul_zero, sub_zero] at h
        exact h
      have hUk : S.grU k (s + 1) = S.grU k s ⊓ LinearMap.ker (S.grAct r) :=
        le_antisymm (le_inf hUle fun f hf => hf.2 r hrk) fun f hf => hup k f hrk hf.1 hf.2
      have hGs : G (s + 1) = G s ⊓ LinearMap.ker ((S.grAct r).comp
          (LinearMap.mulLeft K (X - Polynomial.C lam))) := by
        refine le_antisymm (le_inf hGle fun f hf => ?_) fun f hf => ⟨hf.1.1, ?_⟩
        · exact hf.2.2 r hr
        · exact hup (k + 1) _ hr hf.1.2 hf.2
      by_cases hex : ∃ f ∈ S.grU k s, S.grAct r f ≠ 0
      · obtain ⟨f0, hf0, hrf0⟩ := hex
        have hU1 := grD_finrank_ker (W := S.grU k s) (S.grAct r) hf0 hrf0
        rw [← hUk] at hU1
        by_cases hexG : ∃ g ∈ G s, (S.grAct r).comp (LinearMap.mulLeft K (X - Polynomial.C lam)) g ≠ 0
        · obtain ⟨g0, hg0, hrg0⟩ := hexG
          have hG1 := grD_finrank_ker (W := G s) _ hg0 hrg0
          rw [← hGs] at hG1
          omega
        · push Not at hexG
          -- then the node of stage `s` is `λ`, and stage `s` is counted
          have hf0G : f0 ∈ G s := ⟨S.grD_U_mono_s k (by omega) hf0, S.grD_XsubC_U lam hf0⟩
          have h0 := hexG f0 hf0G
          rw [LinearMap.comp_apply, LinearMap.mulLeft_apply, sub_mul, map_sub, ← smul_eq_C_mul,
            map_smul, smul_eq_mul, ← grD_act_mulD] at h0
          have hrD : r ᵥ* S.grD - S.d ii • r ∈ S.grRows k s := by
            refine ⟨fun l hl => ?_, fun l hl => ?_, ?_⟩
            · simp [grD, vecMul_diagonal, hr.1 l hl]
            · rcases Nat.lt_or_ge s (l : ℕ) with h1 | h1
              · simp [grD, vecMul_diagonal, hr.2.1 l h1]
              · have : l = ii := Fin.ext (by omega)
                subst this
                simp [grD, vecMul_diagonal, mul_comm]
            · exact (sub_mem (S.grD_row_D_mem hr) (Submodule.smul_mem _ _ hrk)).2.2
          have h1 := hf0.2 _ hrD
          rw [grD_act_sub, grD_act_smul] at h1
          have hd : S.d ii = lam := by
            have : (S.d ii - lam) * S.grAct r f0 = 0 := by linear_combination h0 - h1
            exact sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right hrf0)
          have hPii : P (s + 1) ii := by
            simp only [hP]
            refine ⟨by omega, by omega, hd, ?_⟩
            rw [hii]; exact hU1
          have hnot : ¬ P s ii := by simp only [hP]; omega
          have hlt : (Finset.univ.filter (P s)).card < (Finset.univ.filter (P (s + 1))).card := by
            refine Finset.card_lt_card ⟨fun i hi => ?_, fun h => ?_⟩
            · simp only [Finset.mem_filter, Finset.mem_univ, true_and, hP] at hi ⊢
              exact ⟨hi.1, by omega, hi.2.2⟩
            · have := h (Finset.mem_filter.2 ⟨Finset.mem_univ _, hPii⟩)
              exact hnot (Finset.mem_filter.1 this).2
          have hGeq : G (s + 1) = G s := by
            rw [hGs]
            exact inf_eq_left.2 fun g hg => hexG g hg
          rw [hGeq]
          omega
      · push Not at hex
        have hUeq : S.grU k (s + 1) = S.grU k s :=
          le_antisymm hUle fun f hf => hup k f hrk hf (hex f hf)
        have := Submodule.finrank_mono hGle
        rw [hUeq]
        omega
    · have hjk : ¬ S.grJump k s := fun h => (hblock s hs1 (by omega)).1 ⟨h, hj1⟩
      have hU1 : S.grU (k + 1) (s + 1) = S.grU (k + 1) s :=
        le_antisymm (S.grD_U_mono_s _ (Nat.le_succ s)) fun f hf =>
          ⟨hf.1, fun u hu => hf.2 u (by rwa [S.grD_not_jump_eq hj1] at hu)⟩
      have hU0 : S.grU k (s + 1) = S.grU k s :=
        le_antisymm hUle fun f hf =>
          ⟨hf.1, fun u hu => hf.2 u (by rwa [S.grD_not_jump_eq hjk] at hu)⟩
      have hGeq : G (s + 1) = G s := by
        simp only [hG, hU1]
      rw [hGeq, hU0]
      omega

end Sit

end RKShort

end
