import RKShort.Growth.Basic
import RKShort.Growth.Poly
import RKShort.End

/-!
# Growth bounds: row facts (Q1), (Q2), (Q6) of [S2]; `U_j(n) = 0`

Blueprint: `lean/notes/growth/blueprint.md`, Section 5. Statements moved from `Thm.lean` unchanged.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

namespace Sit

variable (S : Sit K n)

/-! ## Helpers (prefix `grC_`) -/

theorem grC_act_add (u v : Fin n → K) (f : K[X]) :
    S.grAct (u + v) f = S.grAct u f + S.grAct v f := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, add_dotProduct]

theorem grC_act_sub (u v : Fin n → K) (f : K[X]) :
    S.grAct (u - v) f = S.grAct u f - S.grAct v f := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, sub_dotProduct]

theorem grC_act_smul (a : K) (u : Fin n → K) (f : K[X]) :
    S.grAct (a • u) f = a * S.grAct u f := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, smul_dotProduct, smul_eq_mul]

theorem grC_act_zero (f : K[X]) : S.grAct 0 f = 0 := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, zero_dotProduct]

theorem grC_mem_grV {k : ℕ} {q : K[X]} (h1 : q.natDegree ≤ k) (h2 : q.coeff 0 = 0) :
    q ∈ grV (K := K) k := by
  exact ⟨(mem_degreeLE.2 (natDegree_le_iff_degree_le.1 h1) : q ∈ degreeLE K (k : WithBot ℕ)),
    (LinearMap.mem_ker.2 (by rw [lcoeff_apply]; exact h2) : q ∈ LinearMap.ker (lcoeff K 0))⟩

theorem grC_grV_J {k : ℕ} {h : K[X]} (hh : h ∈ grV (K := K) k) : RK.polyJ h ∈ grV (K := K) (k + 1) :=
  grC_mem_grV ((grA_natDegree_polyJ_le h).trans (by have := (grA_mem_grV hh).1; omega))
    (grA_coeff_polyJ_zero h)

theorem grC_grV_X {k : ℕ} {h : K[X]} (hh : h ∈ grV (K := K) k) : X * h ∈ grV (K := K) (k + 1) := by
  refine grC_mem_grV ((natDegree_mul_le).trans ?_) (by simp)
  have := (grA_mem_grV hh).1
  have hX : (X : K[X]).natDegree ≤ 1 := natDegree_X_le
  omega

theorem grC_grV_succ {k : ℕ} {h : K[X]} (hh : h ∈ grV (K := K) k) : h ∈ grV (K := K) (k + 1) :=
  grC_mem_grV ((grA_mem_grV hh).1.trans (by omega)) (grA_mem_grV hh).2

theorem grC_rows_mono {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) s) :
    u ∈ S.grRows j s :=
  ⟨hu.1, hu.2.1, fun x hx => hu.2.2 x (S.F_mono j hx)⟩

theorem grC_rows_succ_s {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows j s) :
    u ∈ S.grRows j (s + 1) :=
  ⟨hu.1, fun i hi => hu.2.1 i (by omega), hu.2.2⟩

theorem grC_rows_le_s (j s : ℕ) : S.grRows j s ≤ S.grRows j (s + 1) :=
  fun _ hu => S.grC_rows_succ_s hu

/-- `r A` of a row ending at or before `s` ends before `s`. -/
theorem grC_rows_A_succ {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) (s + 1)) :
    restrFrom S.s0 (u ᵥ* S.A) ∈ S.grRows j s := by
  refine ⟨fun i hi => if_pos hi, fun i hi => ?_, S.two_annih_A hu.2.2⟩
  simp only [restrFrom]
  split_ifs
  · rfl
  · simp only [vecMul, dotProduct]
    refine Finset.sum_eq_zero fun l _ => ?_
    by_cases hl : l ≤ i
    · rw [S.strictLower l i hl, mul_zero]
    · have : (i : ℕ) < l := Fin.lt_iff_val_lt_val.1 (lt_of_not_ge hl)
      rw [hu.2.1 l (by omega), zero_mul]

theorem grC_rows_A {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) s) :
    restrFrom S.s0 (u ᵥ* S.A) ∈ S.grRows j s :=
  S.grC_rows_A_succ (S.grC_rows_succ_s hu)

theorem grC_rows_D {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) s) :
    restrFrom S.s0 (u ᵥ* S.grD) ∈ S.grRows j s := by
  refine ⟨fun i hi => if_pos hi, fun i hi => ?_, fun x hx => ?_⟩
  · simp only [restrFrom, grD, vecMul_diagonal]
    split_ifs
    · rfl
    · rw [hu.2.1 i hi, zero_mul]
  · rw [two_restrFrom_dot _ (S.F_irrel j x hx), grD, ← dotProduct_mulVec]
    exact hu.2.2 _ (S.D_mem j x hx)

theorem grC_X_bot {j s : ℕ} (hX : S.grX j s = ⊥) {u : Fin n → K} (hu : u ∈ S.grRows j s)
    (h0 : ∀ f ∈ grV (K := K) j, S.grAct u f = 0) : u = 0 := by
  have : u ∈ S.grX j s := ⟨hu, h0⟩
  rw [hX] at this
  exact (Submodule.mem_bot K).1 this

/-- `P(diag d) = diag(P(d₁), …, P(dₙ))`. -/
theorem grC_aeval_diagonal (d : Fin n → K) (P : K[X]) :
    aeval (diagonal d) P = diagonal (fun i => P.eval (d i)) := by
  induction P using Polynomial.induction_on' with
  | add p q hp hq =>
    rw [map_add, hp, hq, diagonal_add]
    congr 1
    funext i
    simp
  | monomial k a =>
    rw [aeval_monomial, diagonal_pow, algebraMap_eq_diagonal, diagonal_mul_diagonal]
    congr 1
    funext i
    simp [Polynomial.eval_monomial]

/-- `f(D) z` vanishes at the irrelevant stages if `f(0) = 0`. -/
theorem grC_aeval_irrel {f : K[X]} (hf : f.coeff 0 = 0) {i : Fin n} (hi : (i : ℕ) < S.s0) :
    (aeval (diagonal S.d) f *ᵥ S.z) i = 0 := by
  obtain ⟨g, rfl⟩ : X ∣ f := X_dvd_iff.2 hf
  have h1 := S.two_z_irrel hi (j := 1) le_rfl
  rw [pow_one, mulVec_diagonal] at h1
  rw [grC_aeval_diagonal, mulVec_diagonal, eval_mul, eval_X, mul_comm (S.d i), mul_assoc, h1,
    mul_zero]

/-- The action of rows on `V_j` as a linear map to the dual. -/
def grC_actMap (j : ℕ) : (Fin n → K) →ₗ[K] Module.Dual K (grV (K := K) j) where
  toFun u := (S.grAct u).comp (grV (K := K) j).subtype
  map_add' u v := by
    ext f
    simp [grC_act_add]
  map_smul' a u := by
    ext f
    simp [grC_act_smul]

/-- Finite duality: a row that kills every polynomial killed by `R` acts on `V_j` as some row
of `R`. -/
theorem grC_exists_of_ker {j : ℕ} (R : Submodule K (Fin n → K)) (r : Fin n → K)
    (h : ∀ f ∈ grV (K := K) j, (∀ u ∈ R, S.grAct u f = 0) → S.grAct r f = 0) :
    ∃ u ∈ R, ∀ f ∈ grV (K := K) j, S.grAct (r - u) f = 0 := by
  haveI : FiniteDimensional K (grV (K := K) j) := grA_W_fd (k := j) le_rfl
  set Φ : Submodule K (Module.Dual K (grV (K := K) j)) := R.map (S.grC_actMap j) with hΦ
  have hmem : S.grC_actMap j r ∈ Φ.dualCoannihilator.dualAnnihilator := by
    rw [Submodule.mem_dualAnnihilator]
    intro w hw
    rw [Submodule.mem_dualCoannihilator] at hw
    refine h w w.2 fun u hu => ?_
    have := hw (S.grC_actMap j u) ⟨u, hu, rfl⟩
    simpa [grC_actMap] using this
  rw [Subspace.dualCoannihilator_dualAnnihilator_eq] at hmem
  obtain ⟨u, hu, hEq⟩ := hmem
  refine ⟨u, hu, fun f hf => ?_⟩
  have := LinearMap.congr_fun hEq ⟨f, hf⟩
  simp only [grC_actMap, LinearMap.coe_mk, AddHom.coe_mk, LinearMap.coe_comp,
    Function.comp_apply, Submodule.coe_subtype] at this
  rw [grC_act_sub, this, sub_self]

/-- A nonzero functional on `P` cuts one dimension. -/
theorem grC_finrank_ker {P : Submodule K K[X]} [FiniteDimensional K P] (ω : K[X] →ₗ[K] K)
    (h0 : ∃ y ∈ P, ω y ≠ 0) : finrank K ↥(P ⊓ LinearMap.ker ω) + 1 = finrank K P := by
  set ψ : P →ₗ[K] K := ω.comp P.subtype with hψ
  have hrk := LinearMap.finrank_range_add_finrank_ker ψ
  have hr : finrank K (LinearMap.range ψ) = 1 := by
    obtain ⟨y, hy, hωy⟩ := h0
    have hle : finrank K (LinearMap.range ψ) ≤ 1 :=
      (Submodule.finrank_le _).trans (by simp)
    have hne : LinearMap.range ψ ≠ ⊥ := by
      intro hb
      apply hωy
      have : ψ ⟨y, hy⟩ ∈ LinearMap.range ψ := LinearMap.mem_range_self ψ _
      rw [hb] at this
      simpa [hψ] using this
    have : finrank K (LinearMap.range ψ) ≠ 0 := fun h => hne (Submodule.finrank_eq_zero.1 h)
    omega
  have hmap : (LinearMap.ker ψ).map P.subtype = P ⊓ LinearMap.ker ω := by
    ext y
    simp only [Submodule.mem_map, LinearMap.mem_ker, Submodule.mem_inf, hψ, LinearMap.coe_comp,
      Function.comp_apply, Submodule.coe_subtype]
    constructor
    · rintro ⟨x, hx, rfl⟩
      exact ⟨x.2, hx⟩
    · rintro ⟨hy, hωy⟩
      exact ⟨⟨y, hy⟩, hωy, rfl⟩
  rw [← hmap, Submodule.finrank_map_subtype_eq]
  omega


/-- `r (D - d_s)` of a row ending at or before `s` ends before `s`. -/
theorem grC_rows_D_shift {j s : ℕ} (hs : s < n) {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) (s + 1)) :
    restrFrom S.s0 (u ᵥ* S.grD) - S.d ⟨s, hs⟩ • u ∈ S.grRows j s := by
  have hw := sub_mem (S.grC_rows_D hu) (Submodule.smul_mem _ (S.d ⟨s, hs⟩) (S.grC_rows_mono hu))
  refine ⟨hw.1, fun i hi => ?_, hw.2.2⟩
  rcases Nat.lt_or_ge s i with h | h
  · exact hw.2.1 i h
  · have hi' : i = ⟨s, hs⟩ := Fin.ext (show (i : ℕ) = s by omega)
    subst hi'
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, restrFrom, grD, vecMul_diagonal]
    split_ifs with h0
    · rw [hu.1 _ h0, mul_zero, sub_zero]
    · ring


theorem grC_rows_le {j t t' : ℕ} (h : t ≤ t') : S.grRows j t ≤ S.grRows j t' :=
  fun _ hu => ⟨hu.1, fun i hi => hu.2.1 i (by omega), hu.2.2⟩

theorem grC_rows_jle {j j' t : ℕ} (h : j ≤ j') : S.grRows j' t ≤ S.grRows j t :=
  fun _ hu => ⟨hu.1, hu.2.1, fun x hx => hu.2.2 x (S.two_F_le h hx)⟩

theorem grC_rows_zero (j : ℕ) : S.grRows j 0 = ⊥ := by
  rw [eq_bot_iff]
  intro u hu
  rw [Submodule.mem_bot]
  funext i
  exact hu.2.1 i (Nat.zero_le _)

theorem grC_jump_lt {j e : ℕ} (hJ : S.grJump j e) : e < n := by
  by_contra h
  have heq : S.grRows j (e + 1) = S.grRows j e := by
    refine le_antisymm (fun u hu => ⟨hu.1, fun i _ => hu.2.1 i (by have := i.2; omega), hu.2.2⟩)
      (S.grC_rows_le_s j e)
  unfold grJump at hJ
  rw [heq] at hJ
  omega

theorem grC_mem_of_last {j e : ℕ} (he : e < n) {u : Fin n → K} (hu : u ∈ S.grRows j (e + 1))
    (h0 : u ⟨e, he⟩ = 0) : u ∈ S.grRows j e := by
  refine ⟨hu.1, fun i hi => ?_, hu.2.2⟩
  rcases Nat.lt_or_ge e i with h | h
  · exact hu.2.1 i h
  · have : i = ⟨e, he⟩ := Fin.ext (show (i : ℕ) = e by omega)
    rw [this, h0]

theorem grC_D_apply {u : Fin n → K} (hu : ∀ i : Fin n, (i : ℕ) < S.s0 → u i = 0) (i : Fin n) :
    restrFrom S.s0 (u ᵥ* S.grD) i = u i * S.d i := by
  simp only [restrFrom, grD, vecMul_diagonal]
  split_ifs with h
  · rw [hu i h, zero_mul]
  · rfl

theorem grC_A_add (u v : Fin n → K) :
    restrFrom S.s0 ((u + v) ᵥ* S.A) = restrFrom S.s0 (u ᵥ* S.A) + restrFrom S.s0 (v ᵥ* S.A) := by
  funext i
  simp only [restrFrom, add_vecMul, Pi.add_apply]
  split_ifs <;> simp

theorem grC_A_smul (a : K) (u : Fin n → K) :
    restrFrom S.s0 ((a • u) ᵥ* S.A) = a • restrFrom S.s0 (u ᵥ* S.A) := by
  funext i
  simp only [restrFrom, Pi.smul_apply, smul_eq_mul]
  split_ifs
  · simp
  · simp only [vecMul, dotProduct, Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
    exact Finset.sum_congr rfl fun l _ => by ring

theorem grC_A_sub (u v : Fin n → K) :
    restrFrom S.s0 ((u - v) ᵥ* S.A) = restrFrom S.s0 (u ᵥ* S.A) - restrFrom S.s0 (v ᵥ* S.A) := by
  funext i
  simp only [restrFrom, sub_vecMul, Pi.sub_apply]
  split_ifs <;> simp

/-- A natural-number function starting at 0 with steps at most 1 reaches every value `m ≤ g s`. -/
theorem grC_reach (g : ℕ → ℕ) (h0 : g 0 = 0) (hstep : ∀ t, g (t + 1) ≤ g t + 1) {m : ℕ}
    (hm1 : 1 ≤ m) : ∀ s, m ≤ g s → ∃ e, g e + 1 = m ∧ g (e + 1) = m := by
  intro s
  induction s with
  | zero => intro h; omega
  | succ s ih =>
    intro h
    by_cases hs : m ≤ g s
    · exact ih hs
    · exact ⟨s, by have := hstep s; omega, by have := hstep s; omega⟩

/-- Equal row spaces give equal `U`. -/
theorem grC_U_congr {j s s' : ℕ} (h : S.grRows j s = S.grRows j s') : S.grU j s = S.grU j s' := by
  ext f
  simp only [grU, Submodule.mem_mk, AddSubmonoid.mem_mk, AddSubsemigroup.mem_mk, Set.mem_setOf_eq, h]

theorem grC_U_anti {j s : ℕ} : S.grU j (s + 1) ≤ S.grU j s :=
  fun _ hf => ⟨hf.1, fun u hu => hf.2 u (S.grC_rows_succ_s hu)⟩

/-- If a new stage adds the row `r` to `R_j`, then `U_j(s+1) = U_j(s) ∩ ker r`. -/
theorem grC_U_sup {j s : ℕ} {r : Fin n → K}
    (hR : S.grRows j (s + 1) = S.grRows j s ⊔ Submodule.span K {r}) :
    S.grU j (s + 1) = S.grU j s ⊓ LinearMap.ker (S.grAct r) := by
  ext f
  constructor
  · intro hf
    refine ⟨S.grC_U_anti hf, ?_⟩
    refine LinearMap.mem_ker.2 ?_
    exact hf.2 r (by rw [hR]; exact Submodule.mem_sup_right (Submodule.mem_span_singleton_self r))
  · rintro ⟨hf, hfr⟩
    have hfr : S.grAct r f = 0 := LinearMap.mem_ker.1 hfr
    refine ⟨hf.1, fun u hu => ?_⟩
    rw [hR] at hu
    obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hu
    obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.1 hb
    rw [grC_act_add, grC_act_smul, hf.2 a ha, hfr, mul_zero, add_zero]

/-- A stage that is a jump adds one row, ending at that stage. -/
theorem grC_jump_row {j s : ℕ} (hs : s < n) (hJ : S.grJump j s) :
    ∃ r ∈ S.grRows j (s + 1), r ⟨s, hs⟩ ≠ 0 ∧
      S.grRows j (s + 1) = S.grRows j s ⊔ Submodule.span K {r} := by
  have hlt : S.grRows j s < S.grRows j (s + 1) := by
    refine lt_of_le_of_ne (S.grC_rows_le_s j s) fun h => ?_
    unfold grJump at hJ
    rw [h] at hJ
    omega
  obtain ⟨r, hr, hrn⟩ := SetLike.exists_of_lt hlt
  have hrs : r ⟨s, hs⟩ ≠ 0 := by
    intro h0
    apply hrn
    refine ⟨hr.1, fun i hi => ?_, hr.2.2⟩
    rcases Nat.lt_or_ge s i with h | h
    · exact hr.2.1 i h
    · have : i = ⟨s, hs⟩ := Fin.ext (show (i : ℕ) = s by omega)
      rw [this, h0]
  refine ⟨r, hr, hrs, ?_⟩
  refine (Submodule.eq_of_le_of_finrank_eq (sup_le (S.grC_rows_le_s j s)
    ((Submodule.span_singleton_le_iff_mem _ _).2 hr)) ?_).symm
  rw [cnt_finrank_sup_span hrn]
  exact hJ.symm

/-- A stage that is not a jump changes nothing. -/
theorem grC_nojump {j s : ℕ} (hJ : ¬ S.grJump j s) : S.grRows j (s + 1) = S.grRows j s := by
  have h1 := S.gr_rows_succ j s
  have h2 := Submodule.finrank_mono (S.grC_rows_le_s j s)
  unfold grJump at hJ
  exact (Submodule.eq_of_le_of_finrank_eq (S.grC_rows_le_s j s) (by omega)).symm


/-- `gr_first_X` under `[CharZero K]` (needed for `gr_act_A`). -/
theorem grC_first_X_char0 [CharZero K] {k s : ℕ} (hk : 1 ≤ k) (hs : s < n) (hX : S.grX k s = ⊥) (hX' : S.grX k (s + 1) ≠ ⊥) :
    (S.grAlpha k s ∧ finrank K (S.grU k (s + 1)) = finrank K (S.grU k s) ∧
      finrank K (S.grU (k + 1) (s + 1)) = finrank K (S.grU (k + 1) s)) ∨
    ((S.grBeta k s ∨ S.grRho k s) ∧ S.grDown k s) := by
  obtain ⟨r, hr, hr0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hX'
  have hrn : r ∉ S.grRows k s := fun h => hr0 (S.grC_X_bot hX h hr.2)
  have hJk : S.grJump k s := by
    have hlt : S.grRows k s < S.grRows k (s + 1) :=
      lt_of_le_of_ne (S.grC_rows_le_s k s) fun h => hrn (h ▸ hr.1)
    have h1 := Submodule.finrank_lt_finrank_of_lt hlt
    have h2 := S.gr_rows_succ k s
    unfold grJump
    omega
  have hRk : S.grRows k (s + 1) = S.grRows k s ⊔ Submodule.span K {r} := by
    refine (Submodule.eq_of_le_of_finrank_eq (sup_le (S.grC_rows_le_s k s)
      ((Submodule.span_singleton_le_iff_mem _ _).2 hr.1)) ?_).symm
    rw [cnt_finrank_sup_span hrn]
    exact hJk.symm
  have hUk : S.grU k (s + 1) = S.grU k s := by
    rw [S.grC_U_sup hRk]
    exact inf_eq_left.2 fun f hf => LinearMap.mem_ker.2 (hr.2 f hf.1)
  have hUkf : finrank K (S.grU k (s + 1)) = finrank K (S.grU k s) := by rw [hUk]
  by_cases hJ1 : S.grJump (k + 1) s
  · right
    refine ⟨?_, hUkf, ?_⟩
    · by_cases hJ2 : S.grJump (k + 2) s
      · exact Or.inr hJ2
      · exact Or.inl ⟨hJ1, hJ2⟩
    · obtain ⟨r', hr', hr's, hR'⟩ := S.grC_jump_row hs hJ1
      rw [S.grC_U_sup hR']
      haveI : FiniteDimensional K (S.grU (k + 1) s) := grA_W_fd (k := k + 1) fun f hf => hf.1
      refine grC_finrank_ker (S.grAct r') ?_
      by_contra hcon
      push_neg at hcon
      obtain ⟨u, hu, hu0⟩ := S.grC_exists_of_ker (j := k + 1) (S.grRows (k + 1) s) r'
        fun f hf hfu => hcon f ⟨hf, hfu⟩
      have hmem : r' - u ∈ S.grRows (k + 1) (s + 1) := sub_mem hr' (S.grC_rows_succ_s hu)
      have hrs : (r' - u) ⟨s, hs⟩ ≠ 0 := by
        rw [Pi.sub_apply, hu.2.1 ⟨s, hs⟩ le_rfl, sub_zero]
        exact hr's
      have hA : restrFrom S.s0 ((r' - u) ᵥ* S.A) = 0 := by
        refine S.grC_X_bot hX (S.grC_rows_A_succ hmem) fun h hh => ?_
        rw [S.gr_act_A hmem hh]
        exact hu0 _ (grC_grV_J hh)
      have hD : restrFrom S.s0 ((r' - u) ᵥ* S.grD) = S.d ⟨s, hs⟩ • (r' - u) := by
        rw [← sub_eq_zero]
        refine S.grC_X_bot hX (S.grC_rows_D_shift hs hmem) fun h hh => ?_
        rw [grC_act_sub, grC_act_smul, S.gr_act_D hmem hh, hu0 _ (grC_grV_X hh),
          hu0 _ (grC_grV_succ hh), mul_zero, sub_zero]
      exact hrs (congrFun (S.row_eig (r' - u) (S.d ⟨s, hs⟩) hmem.1
        (fun x hx => hmem.2.2 x (S.two_F_le (by omega) hx)) hA hD) ⟨s, hs⟩)
  · left
    exact ⟨⟨hJk, hJ1⟩, hUkf, by rw [S.grC_U_congr (S.grC_nojump hJ1)]⟩

/-- (Q1), [S2] 3(c): the first stage with `X ≠ 0` is an old alpha or a down stage. -/
theorem gr_first_X [CharZero K] {k s : ℕ} (hk : 1 ≤ k) (hs : s < n) (hX : S.grX k s = ⊥) (hX' : S.grX k (s + 1) ≠ ⊥) :
    (S.grAlpha k s ∧ finrank K (S.grU k (s + 1)) = finrank K (S.grU k s) ∧
      finrank K (S.grU (k + 1) (s + 1)) = finrank K (S.grU (k + 1) s)) ∨
    ((S.grBeta k s ∨ S.grRho k s) ∧ S.grDown k s) := by
  exact S.grC_first_X_char0 hk hs hX hX'

/-- (Q6), [S2] 3(d), first part: if `X(s) = 0`, then `A` is injective on `R_(k+1)(s)`. -/
theorem gr_inj_A [CharZero K] {k s : ℕ} (hk : 2 ≤ k) (hX : S.grX k s = ⊥) {u : Fin n → K}
    (hu : u ∈ S.grRows (k + 1) s) (hA : restrFrom S.s0 (u ᵥ* S.A) = 0) : u = 0 := by
  have hD : restrFrom S.s0 (u ᵥ* S.grD) = 0 := by
    refine S.grC_X_bot hX (S.grC_rows_D hu) fun h hh => ?_
    obtain ⟨hdeg, hc0⟩ := grA_mem_grV hh
    have hg : derivative (X * h) ∈ grV (K := K) k := by
      refine grC_mem_grV ((natDegree_derivative_le _).trans ?_) ?_
      · have := (grA_mem_grV (grC_grV_X hh)).1
        omega
      · rw [coeff_derivative, coeff_X_mul, hc0, zero_mul]
    have hJ : RK.polyJ (derivative (X * h)) = X * h := grA_polyJ_derivative (by simp)
    rw [S.gr_act_D hu hh, ← hJ, ← S.gr_act_A hu hg, hA, grC_act_zero]
  refine S.row_eig u 0 hu.1 (fun x hx => hu.2.2 x (S.two_F_le (by omega) hx)) hA ?_
  rw [zero_smul]
  exact hD

/-- (Q6), [S2] (3): if `X(s) = 0`, then `f D A = f A D + f A²` (on the relevant stages) for
`f ∈ R_(k+2)(s)`. -/
theorem gr_Q6 [CharZero K] {k s : ℕ} (hX : S.grX k s = ⊥) {f : Fin n → K}
    (hf : f ∈ S.grRows (k + 2) s) :
    restrFrom S.s0 (restrFrom S.s0 (f ᵥ* S.grD) ᵥ* S.A) =
      restrFrom S.s0 (restrFrom S.s0 (f ᵥ* S.A) ᵥ* S.grD) +
        restrFrom S.s0 (restrFrom S.s0 (f ᵥ* S.A) ᵥ* S.A) := by
  have hfD : restrFrom S.s0 (f ᵥ* S.grD) ∈ S.grRows (k + 1) s := S.grC_rows_D hf
  have hfA : restrFrom S.s0 (f ᵥ* S.A) ∈ S.grRows (k + 1) s := S.grC_rows_A hf
  rw [← sub_eq_zero]
  refine S.grC_X_bot hX (sub_mem (S.grC_rows_A hfD) (add_mem (S.grC_rows_D hfA)
    (S.grC_rows_A hfA))) fun h hh => ?_
  rw [grC_act_sub, grC_act_add, S.gr_act_A hfD hh, S.gr_act_D hfA hh, S.gr_act_A hfA hh,
    S.gr_act_D (j := k + 1) hf (grC_grV_J hh), S.gr_act_A (j := k + 1) hf (grC_grV_X hh),
    S.gr_act_A (j := k + 1) hf (grC_grV_J hh), RK.polyJ_X_mul, map_sub]
  ring

/-- (Q2), [S2] Lemma 3 (sharpened in `checks/step_two/CHECK.md`): `X(s) = 0` and exactly one beta
before `s` give `dim R_(k+1)(s) ≤ 2`. -/
theorem gr_one_beta [CharZero K] {k s : ℕ} (hk : 2 ≤ k) (hkp : k + 3 ≤ S.p) (hX : S.grX k s = ⊥)
    (hβ : ∃! i : ℕ, i < s ∧ i < n ∧ S.grBeta k i) : finrank K (S.grRows (k + 1) s) ≤ 2 := by
  by_contra hcon
  push_neg at hcon
  set g : ℕ → ℕ := fun t => finrank K (S.grRows (k + 1) t) with hg
  have hgs : 3 ≤ g s := hcon
  have hg0 : g 0 = 0 := by
    show finrank K (S.grRows (k + 1) 0) = 0
    rw [S.grC_rows_zero]
    exact finrank_bot K _
  have hgmono : ∀ t t', t ≤ t' → g t ≤ g t' := fun t t' h => Submodule.finrank_mono (S.grC_rows_le h)
  have hgstep : ∀ t, g (t + 1) ≤ g t + 1 := fun t => S.gr_rows_succ (k + 1) t
  obtain ⟨e1, h1a, h1b⟩ := grC_reach g hg0 hgstep (m := 1) le_rfl s (by omega)
  obtain ⟨e2, h2a, h2b⟩ := grC_reach g hg0 hgstep (m := 2) (by norm_num) s (by omega)
  obtain ⟨e3, h3a, h3b⟩ := grC_reach g hg0 hgstep (m := 3) (by norm_num) s (by omega)
  have h12 : e1 + 1 ≤ e2 := by
    by_contra h; have := hgmono (e2 + 1) (e1 + 1) (by omega); omega
  have h23 : e2 + 1 ≤ e3 := by
    by_contra h; have := hgmono (e3 + 1) (e2 + 1) (by omega); omega
  have h3s : e3 + 1 ≤ s := by
    by_contra h; have := hgmono s e3 (by omega); omega
  have hJ1 : S.grJump (k + 1) e1 := by show g (e1 + 1) = g e1 + 1; omega
  have hJ2 : S.grJump (k + 1) e2 := by show g (e2 + 1) = g e2 + 1; omega
  have hJ3 : S.grJump (k + 1) e3 := by show g (e3 + 1) = g e3 + 1; omega
  have he1n := S.grC_jump_lt hJ1
  have he2n := S.grC_jump_lt hJ2
  have he3n := S.grC_jump_lt hJ3
  set E1 : Fin n := ⟨e1, he1n⟩ with hE1
  set E2 : Fin n := ⟨e2, he2n⟩ with hE2
  set E3 : Fin n := ⟨e3, he3n⟩ with hE3
  have hR0 : S.grRows (k + 1) e1 = ⊥ := Submodule.finrank_eq_zero.1 (by show g e1 = 0; omega)
  -- the first stage of `R_(k+1)` is a beta ([S2] 3(b))
  have hb1 : ¬ S.grJump (k + 2) e1 := by
    intro hJ
    obtain ⟨w, hw, hwe, -⟩ := S.grC_jump_row he1n hJ
    have hA : restrFrom S.s0 (w ᵥ* S.A) = 0 := by
      have := S.grC_rows_A_succ (j := k + 1) hw
      rw [hR0] at this
      exact (Submodule.mem_bot K).1 this
    have hD : restrFrom S.s0 (w ᵥ* S.grD) = S.d E1 • w := by
      have := S.grC_rows_D_shift (j := k + 1) he1n hw
      rw [hR0, Submodule.mem_bot, sub_eq_zero] at this
      exact this
    exact hwe (congrFun (S.row_eig w (S.d E1) hw.1
      (fun x hx => hw.2.2 x (S.two_F_le (by omega) hx)) hA hD) E1)
  obtain ⟨i0, -, huniq⟩ := hβ
  have he1 : e1 = i0 := huniq e1 ⟨by omega, he1n, hJ1, hb1⟩
  have hJ2' : S.grJump (k + 2) e2 := by
    by_contra h
    have := huniq e2 ⟨by omega, he2n, hJ2, h⟩
    omega
  have hJ3' : S.grJump (k + 2) e3 := by
    by_contra h
    have := huniq e3 ⟨by omega, he3n, hJ3, h⟩
    omega
  -- injectivity of `A` on `R_(k+1)(s)`
  have inj : ∀ u ∈ S.grRows (k + 1) s, restrFrom S.s0 (u ᵥ* S.A) = 0 → u = 0 :=
    fun u hu h => S.gr_inj_A hk hX hu h
  obtain ⟨s2, hs2, hs2e, -⟩ := S.grC_jump_row he2n hJ2'
  obtain ⟨t3, ht3, ht3e, -⟩ := S.grC_jump_row he3n hJ3'
  have hs2s : s2 ∈ S.grRows (k + 1) s :=
    S.grC_rows_jle (by omega) (S.grC_rows_le (by omega) hs2)
  have hs2e3 : s2 ∈ S.grRows (k + 2) (e3 + 1) := S.grC_rows_le (by omega) hs2
  obtain ⟨s1, hs1def⟩ : ∃ s1, restrFrom S.s0 (s2 ᵥ* S.A) = s1 := ⟨_, rfl⟩
  have hs1 : s1 ∈ S.grRows (k + 1) e2 := hs1def ▸ S.grC_rows_A_succ (j := k + 1) hs2
  have hs1ne : s1 ≠ 0 := fun h => hs2e (by rw [inj s2 hs2s (hs1def.trans h)]; rfl)
  have hRe2 : S.grRows (k + 1) e2 = Submodule.span K {s1} :=
    (Submodule.eq_of_le_of_finrank_eq ((Submodule.span_singleton_le_iff_mem _ _).2 hs1)
      (by rw [finrank_span_singleton hs1ne]; show 1 = g e2; omega)).symm
  have hRe1 : S.grRows (k + 1) (e1 + 1) = S.grRows (k + 1) e2 :=
    Submodule.eq_of_le_of_finrank_eq (S.grC_rows_le h12) (by show g (e1 + 1) = g e2; omega)
  have hs1' : s1 ∈ S.grRows (k + 1) (e1 + 1) := hRe1 ▸ hs1
  have hs1E1 : s1 E1 ≠ 0 := by
    intro h
    have := S.grC_mem_of_last he1n hs1' h
    rw [hR0] at this
    exact hs1ne ((Submodule.mem_bot K).1 this)
  obtain ⟨ρ, hρdef⟩ : ∃ ρ, restrFrom S.s0 (s1 ᵥ* S.A) = ρ := ⟨_, rfl⟩
  have hρ : ρ ∈ S.grRows k e1 := hρdef ▸ S.grC_rows_A_succ hs1'
  have hρE1 : ρ E1 = 0 := hρ.2.1 E1 le_rfl
  have hρE2 : ρ E2 = 0 := hρ.2.1 E2 (by show e1 ≤ e2; omega)
  have hs1E2 : s1 E2 = 0 := hs1.2.1 E2 le_rfl
  have hs2E3 : s2 E3 = 0 := hs2.2.1 E3 (by show e2 + 1 ≤ e3; omega)
  -- `s2 (D - ξ) = θ s1`
  obtain ⟨θ, hθ⟩ : ∃ θ : K, restrFrom S.s0 (s2 ᵥ* S.grD) = S.d E2 • s2 + θ • s1 := by
    have := S.grC_rows_D_shift (j := k + 1) he2n hs2
    rw [hRe2, Submodule.mem_span_singleton] at this
    obtain ⟨θ, hθ⟩ := this
    exact ⟨θ, by rw [hθ]; abel⟩
  -- `R_(k+1)(e3) = <s1, s2>`
  have hs2n : s2 ∉ Submodule.span K {s1} := by
    intro h
    obtain ⟨a, ha⟩ := Submodule.mem_span_singleton.1 h
    apply hs2e
    rw [← ha, Pi.smul_apply, hs1E2, smul_zero]
  have hRe3 : S.grRows (k + 1) e3 = Submodule.span K {s1} ⊔ Submodule.span K {s2} :=
    (Submodule.eq_of_le_of_finrank_eq
      (sup_le ((Submodule.span_singleton_le_iff_mem _ _).2 (S.grC_rows_le (by omega) hs1))
        ((Submodule.span_singleton_le_iff_mem _ _).2
          (S.grC_rows_jle (by omega) (S.grC_rows_le (by omega) hs2))))
      (by rw [cnt_finrank_sup_span hs2n, finrank_span_singleton hs1ne]; show 2 = g e3; omega)).symm
  have hdec : ∀ v ∈ S.grRows (k + 1) e3, ∃ a b : K, v = a • s1 + b • s2 := by
    intro v hv
    rw [hRe3] at hv
    obtain ⟨y, hy, z, hz, rfl⟩ := Submodule.mem_sup.1 hv
    obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hy
    obtain ⟨b, rfl⟩ := Submodule.mem_span_singleton.1 hz
    exact ⟨a, b, rfl⟩
  -- normalize the row of stage `e3`: `s3 A = s2`
  obtain ⟨β, α, hαβ⟩ := hdec _ (S.grC_rows_A_succ (j := k + 1) ht3)
  have hα : α ≠ 0 := by
    intro hα0
    have hmem : t3 - β • s2 ∈ S.grRows (k + 1) s :=
      sub_mem (S.grC_rows_jle (by omega) (S.grC_rows_le (by omega) ht3))
        (Submodule.smul_mem _ β hs2s)
    have h0 : restrFrom S.s0 ((t3 - β • s2) ᵥ* S.A) = 0 := by
      rw [grC_A_sub, grC_A_smul, hαβ, hα0, zero_smul, add_zero, hs1def, sub_self]
    have := congrFun (inj _ hmem h0) E3
    rw [Pi.sub_apply, Pi.smul_apply, hs2E3, smul_zero, sub_zero] at this
    exact ht3e this
  obtain ⟨s3, hs3def⟩ : ∃ s3, s3 = α⁻¹ • (t3 - β • s2) := ⟨_, rfl⟩
  have hs3 : s3 ∈ S.grRows (k + 2) (e3 + 1) :=
    hs3def ▸ Submodule.smul_mem _ _ (sub_mem ht3 (Submodule.smul_mem _ β hs2e3))
  have hs3s : s3 ∈ S.grRows (k + 2) s := S.grC_rows_le h3s hs3
  have hs3A : restrFrom S.s0 (s3 ᵥ* S.A) = s2 := by
    rw [hs3def, grC_A_smul, grC_A_sub, grC_A_smul, hαβ, hs1def, add_sub_cancel_left, smul_smul,
      inv_mul_cancel₀ hα, one_smul]
  obtain ⟨x, y, hxy⟩ := hdec _ (S.grC_rows_D_shift (j := k + 1) he3n hs3)
  have hD3 : restrFrom S.s0 (s3 ᵥ* S.grD) = S.d E3 • s3 + x • s1 + y • s2 := by
    rw [add_assoc, ← hxy]; abel
  -- (Q6) for `s2` and `s3`
  have hQ2 := S.gr_Q6 hX (S.grC_rows_le (by omega) hs2)
  have hQ3 := S.gr_Q6 hX hs3s
  rw [hθ, grC_A_add, grC_A_smul, grC_A_smul, hs1def, hρdef] at hQ2
  rw [hs3A, hs1def] at hQ3
  rw [hD3, grC_A_add, grC_A_add, grC_A_smul, grC_A_smul, grC_A_smul, hs3A, hs1def, hρdef] at hQ3
  -- entries
  have q2E1 := congrFun hQ2 E1
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, S.grC_D_apply hs1.1, hρE1] at q2E1
  have hd1 : S.d E1 = S.d E2 := by
    have : (S.d E1 - S.d E2) * s1 E1 = 0 := by linear_combination -q2E1
    exact (sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right hs1E1))
  have hθE1 := congrFun hθ E1
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, S.grC_D_apply hs2.1] at hθE1
  have hθ0 : θ = 0 := by
    have : θ * s1 E1 = 0 := by rw [hd1] at hθE1; linear_combination -hθE1
    exact (mul_eq_zero.1 this).resolve_right hs1E1
  have q3E2 := congrFun hQ3 E2
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, S.grC_D_apply hs2.1, hρE2, hs1E2] at q3E2
  have hc : S.d E3 = S.d E2 := by
    have : (S.d E3 - S.d E2) * s2 E2 = 0 := by linear_combination q3E2
    exact sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right hs2e)
  have q3E1 := congrFun hQ3 E1
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, S.grC_D_apply hs2.1, hρE1] at q3E1
  have hy1 : y = 1 := by
    have : (y - 1) * s1 E1 = 0 := by
      rw [hc, ← hd1] at q3E1; linear_combination q3E1
    exact sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right hs1E1)
  have hD3E2 := congrFun hD3 E2
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, S.grC_D_apply hs3.1, hs1E2] at hD3E2
  have : y * s2 E2 = 0 := by rw [hc] at hD3E2; linear_combination -hD3E2
  rw [hy1, one_mul] at this
  exact hs2e this

end Sit

/-- `U_j(n) = 0` for `2j + 1 ≤ p` ([S2], "N ≥ min(k, p-k)"). -/
theorem GSit.gr_U_end (S : GSit K n) {j : ℕ} (hj : 2 * j + 1 ≤ S.p) : S.toSit.grU j n = ⊥ := by
  rw [eq_bot_iff]
  intro f hf
  obtain ⟨hfV, hfR⟩ := hf
  obtain ⟨hdeg, hc0⟩ := grA_mem_grV hfV
  rw [Submodule.mem_bot]
  refine S.sep j hj f hdeg hc0 ?_
  set v := aeval (diagonal S.d) f *ᵥ S.z with hv
  have hirr : ∀ i : Fin n, (i : ℕ) < S.s0 → v i = 0 := fun i hi =>
    S.toSit.grC_aeval_irrel hc0 hi
  by_contra hvF
  let M : Submodule K (Fin n → K) :=
    { carrier := {x | ∀ i : Fin n, S.s0 ≤ (i : ℕ) → x i = 0}
      add_mem' := fun {x y} hx hy i hi => by simp [hx i hi, hy i hi]
      zero_mem' := fun _ _ => rfl
      smul_mem' := fun a x hx i hi => by simp [hx i hi] }
  have hvW : v ∉ S.F j ⊔ M := by
    intro hvW
    obtain ⟨y, hy, m, hm, hym⟩ := Submodule.mem_sup.1 hvW
    have hm0 : m = 0 := by
      funext i
      by_cases hi : (i : ℕ) < S.s0
      · have h1 := congrFun hym i
        rw [Pi.add_apply, S.F_irrel j y hy i hi, zero_add, hirr i hi] at h1
        exact h1
      · exact hm i (by omega)
    rw [hm0, add_zero] at hym
    exact hvF (hym ▸ hy)
  obtain ⟨φ, hφv, hφW⟩ := Submodule.exists_dual_map_eq_bot_of_notMem hvW inferInstance
  have hφ0 : ∀ x ∈ S.F j ⊔ M, φ x = 0 := fun x hx => by
    have : φ x ∈ (S.F j ⊔ M).map φ := ⟨x, hx, rfl⟩
    rw [hφW] at this
    exact (Submodule.mem_bot K).1 this
  set u : Fin n → K := fun i => φ (fun l => if i = l then 1 else 0) with hu
  have hφu : ∀ x, φ x = u ⬝ᵥ x := by
    intro x
    conv_lhs => rw [pi_eq_sum_univ x]
    simp only [map_sum, map_smul, smul_eq_mul, dotProduct, hu]
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  have hurow : u ∈ S.toSit.grRows j n := by
    refine ⟨fun i hi => hφ0 _ (Submodule.mem_sup_right fun l hl => ?_), fun i hi => absurd i.2 (by omega),
      fun x hx => (hφu x).symm.trans (hφ0 x (Submodule.mem_sup_left hx))⟩
    have : i ≠ l := fun h => by rw [h] at hi; omega
    simp [this]
  apply hφv
  rw [hφu]
  exact hfR u hurow

end RKShort

end
