import RKShort.Growth.Rows
import RKShort.Superlinear.Nilp

/-!
# Growth bounds: one alpha (Q3) and seven rows ([G10] Lemma 6, [C10] Lemma 6')

Blueprint: `lean/notes/growth/blueprint.md`, Section 5. Statements moved from `Thm.lean` unchanged.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

namespace Sit

variable (S : Sit K n)

/-! ## Helpers (prefix `grE_`) -/

theorem grE_mem_grV {j : ℕ} {f : K[X]} (hf : f ∈ grV (K := K) j) :
    f.natDegree ≤ j ∧ f.coeff 0 = 0 := by
  rw [grV, Submodule.mem_inf, Polynomial.mem_degreeLE, LinearMap.mem_ker,
    Polynomial.lcoeff_apply] at hf
  exact ⟨natDegree_le_iff_degree_le.2 hf.1, hf.2⟩

theorem grE_mem_grV_of {j : ℕ} {f : K[X]} (hd : f.natDegree ≤ j) (h0 : f.coeff 0 = 0) :
    f ∈ grV (K := K) j := by
  rw [grV, Submodule.mem_inf, Polynomial.mem_degreeLE, LinearMap.mem_ker, Polynomial.lcoeff_apply]
  exact ⟨natDegree_le_iff_degree_le.1 hd, h0⟩

theorem grE_X_pow_mem {i j : ℕ} (h1 : 1 ≤ i) (h2 : i ≤ j) : (X : K[X]) ^ i ∈ grV (K := K) j :=
  grE_mem_grV_of (by rw [natDegree_X_pow]; exact h2) (by rw [coeff_X_pow, if_neg (by omega)])

theorem grE_rows_mono {j j' t t' : ℕ} (hj : j ≤ j') (ht : t ≤ t') {u : Fin n → K}
    (hu : u ∈ S.grRows j' t) : u ∈ S.grRows j t' :=
  ⟨hu.1, fun i hi => hu.2.1 i (le_trans ht hi), fun x hx => hu.2.2 x (S.two_F_le hj hx)⟩

theorem grE_X_zero {k s : ℕ} (hX : S.grX k s = ⊥) {u : Fin n → K} (hu : u ∈ S.grRows k s)
    (h0 : ∀ f ∈ grV (K := K) k, S.grAct u f = 0) : u = 0 := by
  have h : u ∈ S.grX k s := ⟨hu, h0⟩
  rw [hX] at h
  exact (Submodule.mem_bot K).1 h

theorem grE_act_smul (c : K) (u : Fin n → K) (f : K[X]) :
    S.grAct (c • u) f = c * S.grAct u f := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, smul_dotProduct, smul_eq_mul]

open Classical in
theorem grE_rows_le_count (j t : ℕ) :
    finrank K (S.grRows j t) ≤ ((Finset.range t).filter (fun i => S.grJump j i)).card := by
  induction t with
  | zero =>
    have h0 : S.grRows j 0 = ⊥ := by
      rw [eq_bot_iff]
      intro u hu
      rw [Submodule.mem_bot]
      funext i
      exact hu.2.1 i (Nat.zero_le _)
    simp [h0]
  | succ t ih =>
    rw [Finset.range_add_one, Finset.filter_insert]
    have h1 := S.gr_rows_succ j t
    by_cases hj : S.grJump j t
    · rw [if_pos hj]
      have := Finset.card_insert_of_notMem (s := (Finset.range t).filter (fun i => S.grJump j i))
        (a := t) (by simp)
      unfold grJump at hj
      omega
    · rw [if_neg hj]
      unfold grJump at hj
      omega

/-- `r A` of a row `r ∈ R_(j+1)(t+1)` lies in `R_j(t)`. -/
theorem grE_rowsA {j t : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) (t + 1)) :
    restrFrom S.s0 (u ᵥ* S.A) ∈ S.grRows j t := by
  refine ⟨fun i hi => by simp [restrFrom, hi], fun i hi => ?_, S.two_annih_A hu.2.2⟩
  simp only [restrFrom]
  split_ifs
  · rfl
  · exact S.two_vecMul_A (t := t + 1) (fun l hl => hu.2.1 l hl) i (by omega)

/-- `r (D - d_t)` of a row `r ∈ R_(j+1)(t+1)` lies in `R_j(t)`. -/
theorem grE_rowsD {j t : ℕ} (ht : t < n) {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) (t + 1)) :
    restrFrom S.s0 (u ᵥ* S.grD) - S.d ⟨t, ht⟩ • u ∈ S.grRows j t := by
  refine ⟨fun i hi => ?_, fun i hi => ?_, fun x hx => ?_⟩
  · simp [restrFrom, hi, hu.1 i hi]
  · simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, restrFrom, grD, vecMul_diagonal]
    by_cases h0 : (i : ℕ) < S.s0
    · rw [if_pos h0, hu.1 i h0]
      ring
    · rw [if_neg h0]
      rcases Nat.lt_or_ge t i with hlt | hle
      · rw [hu.2.1 i (by omega)]
        ring
      · have hdi : S.d i = S.d ⟨t, ht⟩ := by
          congr 1
          exact Fin.ext (show (i : ℕ) = t by omega)
        rw [hdi]
        ring
  · rw [sub_dotProduct, smul_dotProduct, two_restrFrom_dot _ (S.F_irrel _ x hx),
      ← dotProduct_mulVec]
    simp only [grD]
    rw [hu.2.2 _ (S.D_mem _ x hx), hu.2.2 x (S.F_mono _ hx), smul_zero, sub_zero]

/-- Facts (a), (b) of [S2], Section 3: if `R_j(t) = 0` (`j ≥ 1`), then stage `t` adds no row to
`R_(j+1)` (a row ending there would have `r A = 0`, `r D = d_t r`; fact (b), `row_eig`). -/
theorem grE_no_jump {j t : ℕ} (hj : 1 ≤ j) (ht : t < n) (h0 : S.grRows j t = ⊥) :
    S.grRows (j + 1) (t + 1) = ⊥ := by
  rw [eq_bot_iff]
  intro u hu
  rw [Submodule.mem_bot]
  have hA : restrFrom S.s0 (u ᵥ* S.A) = 0 := by
    have := S.grE_rowsA hu
    rw [h0] at this
    exact (Submodule.mem_bot K).1 this
  have hD : restrFrom S.s0 (u ᵥ* S.grD) - S.d ⟨t, ht⟩ • u = 0 := by
    have := S.grE_rowsD ht hu
    rw [h0] at this
    exact (Submodule.mem_bot K).1 this
  exact S.row_eig u (S.d ⟨t, ht⟩) hu.1 (fun x hx => hu.2.2 x (S.two_F_le (by omega) hx)) hA
    (sub_eq_zero.1 hD)

/-- The rho row after one beta ([S2] Lemma 4, case (a); `gr_one_alpha_eval`): a nonzero row
`ρ ∈ R_(k+2)(i+1)` with `dim R_(k+1)(i) ≤ 1` and `X(s) = 0` satisfies `ρ D = ξ ρ` with `ξ = d_i ≠ 0`,
`ρ(t) ≠ 0`, and `ρ(t^m) = ξ^(m-1) ρ(t)` for `1 ≤ m ≤ k + 2`. -/
theorem grE_rho_form [CharZero K] {k s i0 : ℕ} (hk : 2 ≤ k) (hX : S.grX k s = ⊥) (hi3s : i0 < s)
    (hin : i0 < n) {ρ : Fin n → K} (hρmem : ρ ∈ S.grRows (k + 2) (i0 + 1)) (hρ0 : ρ ≠ 0)
    (hcnt : finrank K (S.grRows (k + 1) i0) ≤ 1) :
    restrFrom S.s0 (ρ ᵥ* S.grD) = S.d ⟨i0, hin⟩ • ρ ∧ S.d ⟨i0, hin⟩ ≠ 0 ∧
      (∀ m : ℕ, 1 ≤ m → m ≤ k + 2 → S.grAct ρ (X ^ m) = S.d ⟨i0, hin⟩ ^ (m - 1) * S.grAct ρ X) ∧
      S.grAct ρ X ≠ 0 := by
  classical
  have hρs : ρ ∈ S.grRows (k + 2) s := S.grE_rows_mono le_rfl (by omega) hρmem
  have hρs1 : ρ ∈ S.grRows (k + 1) s := S.grE_rows_mono (by omega) le_rfl hρs
  have hρk : ρ ∈ S.grRows k s := S.grE_rows_mono (by omega) le_rfl hρs
  obtain ⟨c, hc⟩ : ∃ c : K, c = S.d ⟨i0, hin⟩ := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g : Fin n → K, g = restrFrom S.s0 (ρ ᵥ* S.A) := ⟨_, rfl⟩
  have hgmem : g ∈ S.grRows (k + 1) i0 := by
    refine ⟨fun i hi => by rw [hg]; simp [restrFrom, hi], fun i hi => ?_, ?_⟩
    · rw [hg]
      simp only [restrFrom]
      split_ifs
      · rfl
      · exact S.two_vecMul_A (t := i0 + 1) (fun l hl => hρmem.2.1 l hl) i (by omega)
    · rw [hg]
      exact S.two_annih_A (k := k + 1) hρmem.2.2
  have hhmem : restrFrom S.s0 (ρ ᵥ* S.grD) - c • ρ ∈ S.grRows (k + 1) i0 := by
    refine ⟨fun i hi => ?_, fun i hi => ?_, fun x hx => ?_⟩
    · simp [restrFrom, hi, hρmem.1 i hi]
    · simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, restrFrom, grD, vecMul_diagonal]
      by_cases h0 : (i : ℕ) < S.s0
      · rw [if_pos h0, hρmem.1 i h0]
        ring
      · rw [if_neg h0]
        rcases Nat.lt_or_ge i0 i with hlt | hle
        · rw [hρmem.2.1 i (by omega)]
          ring
        · have hdi : S.d i = c := by
            rw [hc]
            congr 1
            exact Fin.ext (show (i : ℕ) = i0 by omega)
          rw [hdi]
          ring
    · rw [sub_dotProduct, smul_dotProduct, two_restrFrom_dot _ (S.F_irrel _ x hx),
        ← dotProduct_mulVec]
      simp only [grD]
      rw [hρmem.2.2 _ (S.D_mem _ x hx), hρmem.2.2 x (S.F_mono _ hx), smul_zero, sub_zero]
  have hg0 : g ≠ 0 := fun h0 => hρ0 (S.gr_inj_A (by omega) hX hρs1 (by rw [← hg, h0]))
  obtain ⟨θ, hθ⟩ : ∃ θ : K, restrFrom S.s0 (ρ ᵥ* S.grD) - c • ρ = θ • g := by
    have hspan : Submodule.span K {g} = S.grRows (k + 1) i0 := by
      apply Submodule.eq_of_le_of_finrank_le
      · rw [Submodule.span_le, Set.singleton_subset_iff]
        exact hgmem
      · rw [finrank_span_singleton hg0]
        exact hcnt
    have hm : restrFrom S.s0 (ρ ᵥ* S.grD) - c • ρ ∈ Submodule.span K {g} := hspan ▸ hhmem
    obtain ⟨a, ha⟩ := Submodule.mem_span_singleton.1 hm
    exact ⟨a, ha.symm⟩
  have hD : restrFrom S.s0 (ρ ᵥ* S.grD) = c • ρ + θ • g := by
    rw [← hθ]
    abel
  -- the last stage `e` of `g`
  obtain ⟨e, hge, hlast⟩ : ∃ e : Fin n, g e ≠ 0 ∧ ∀ i : Fin n, e < i → g i = 0 := by
    have hne : (Finset.univ.filter (fun i => g i ≠ 0)).Nonempty := by
      obtain ⟨i, hi⟩ := Function.ne_iff.mp hg0
      exact ⟨i, by simpa using hi⟩
    refine ⟨_, (Finset.mem_filter.1 (Finset.max'_mem _ hne)).2, fun i hi => ?_⟩
    by_contra hne'
    have := Finset.le_max' (Finset.univ.filter (fun i => g i ≠ 0)) i (by simpa using hne')
    exact absurd hi (not_lt.2 this)
  have he0 : ¬ (e : ℕ) < S.s0 := fun h => hge (by rw [hg]; simp [restrFrom, h])
  have hgA : (g ᵥ* S.A) e = 0 := S.two_vecMul_A (t := (e : ℕ) + 1)
    (fun i hi => hlast i (Fin.lt_def.2 (by omega))) e le_rfl
  have hρA : (ρ ᵥ* S.A) e = g e := by
    rw [hg]
    simp [restrFrom, he0]
  -- (Q6) at the stage `e` gives `c = d_e`
  have hQe := congrFun (S.gr_Q6 hX hρs) e
  rw [hD, ← hg] at hQe
  simp only [restrFrom, if_neg he0, Pi.add_apply, add_vecMul, smul_vecMul, Pi.smul_apply,
    smul_eq_mul, hρA, hgA, grD, vecMul_diagonal] at hQe
  have hce : c = S.d e := by
    have h1 : c * g e = g e * S.d e := by linear_combination hQe
    exact mul_right_cancel₀ hge (by rw [h1, mul_comm])
  -- the entry of `ρ D` at `e` gives `θ = 0`
  have hθ0 : θ = 0 := by
    have h1 := congrFun hD e
    simp only [restrFrom, if_neg he0, grD, vecMul_diagonal, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul] at h1
    rw [← hce] at h1
    have h2 : θ * g e = 0 := by linear_combination -h1
    exact (mul_eq_zero.1 h2).resolve_right hge
  rw [hθ0, zero_smul, add_zero] at hD
  -- moments
  have hmom : ∀ f ∈ grV (K := K) (k + 1), c * S.grAct ρ f = S.grAct ρ (X * f) := by
    intro f hf
    have := S.gr_act_D (j := k + 1) hρs hf
    rw [hD, S.grE_act_smul] at this
    exact this
  have hpow : ∀ i : ℕ, i + 1 ≤ k + 2 → S.grAct ρ (X ^ (i + 1)) = c ^ i * S.grAct ρ X := by
    intro i
    induction i with
    | zero => intro _; simp
    | succ i ih =>
      intro hi
      rw [pow_succ' (X : K[X]) (i + 1), ← hmom _ (grE_X_pow_mem (by omega) (by omega)),
        ih (by omega)]
      ring
  have hc0 : c ≠ 0 := by
    intro hc0
    have keyJ : ∀ P : K[X], P.natDegree ≤ k →
        S.grAct ρ (RK.polyJ P) = P.coeff 0 * S.grAct ρ (RK.polyJ 1) := by
      intro P hP
      refine GTab.pair_poly_induction (m := k)
        (fun P => S.grAct ρ (RK.polyJ P) = P.coeff 0 * S.grAct ρ (RK.polyJ 1)) ?_ ?_ ?_ ?_ hP
      · simp
      · intro P Q hP hQ
        rw [map_add, map_add, hP, hQ, coeff_add]
        ring
      · intro a P hP
        rw [map_smul, map_smul, hP, Polynomial.coeff_smul, smul_eq_mul, smul_eq_mul]
        ring
      · intro i hi
        rcases Nat.eq_zero_or_pos i with rfl | hi1
        · simp
        · rw [RK.polyJ_X_pow, ← smul_eq_C_mul, map_smul, hpow i (by omega), hc0,
            zero_pow (by omega), coeff_X_pow, if_neg (by omega)]
          simp
    refine hg0 (S.grE_X_zero hX (S.grE_rows_mono (by omega) (by omega) hgmem) fun f hf => ?_)
    obtain ⟨hd, h0⟩ := grE_mem_grV hf
    have hf1 : f ∈ grV (K := K) (k + 1) := grE_mem_grV_of (by omega) h0
    rw [hg, S.gr_act_A (j := k + 1) hρs hf1, keyJ f hd, h0, zero_mul]
  have hμ : S.grAct ρ X ≠ 0 := by
    intro hμ
    have key0 : ∀ P : K[X], P.natDegree ≤ k → S.grAct ρ P = P.coeff 0 * S.grAct ρ 1 := by
      intro P hP
      refine GTab.pair_poly_induction (m := k)
        (fun P => S.grAct ρ P = P.coeff 0 * S.grAct ρ 1) ?_ ?_ ?_ ?_ hP
      · simp
      · intro P Q hP hQ
        rw [map_add, hP, hQ, coeff_add]
        ring
      · intro a P hP
        rw [map_smul, hP, Polynomial.coeff_smul, smul_eq_mul, smul_eq_mul]
        ring
      · intro i hi
        rcases Nat.eq_zero_or_pos i with rfl | hi1
        · simp
        · obtain ⟨i', rfl⟩ : ∃ i', i = i' + 1 := ⟨i - 1, by omega⟩
          rw [hpow i' (by omega), hμ, mul_zero, coeff_X_pow, if_neg (by omega), zero_mul]
    refine hρ0 (S.grE_X_zero hX hρk fun f hf => ?_)
    obtain ⟨hd, h0⟩ := grE_mem_grV hf
    rw [key0 f hd, h0, zero_mul]
  refine ⟨by rw [hD, hc], by rw [← hc]; exact hc0, fun m hm1 hm2 => ?_, hμ⟩
  obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨m - 1, by omega⟩
  rw [hpow m' hm2, ← hc]
  simp

/-- `L_u(J t^m) = L_u(t^(m+1)) / (m+1)`. -/
theorem grE_act_J_pow (u : Fin n → K) (m : ℕ) :
    S.grAct u (RK.polyJ (X ^ m)) = ((m : K) + 1)⁻¹ * S.grAct u (X ^ (m + 1)) := by
  rw [RK.polyJ_X_pow, ← smul_eq_C_mul, map_smul, smul_eq_mul]

theorem grE_act_zero (f : K[X]) : S.grAct 0 f = 0 := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, zero_dotProduct]

theorem grE_act_add (u v : Fin n → K) (f : K[X]) :
    S.grAct (u + v) f = S.grAct u f + S.grAct v f := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, add_dotProduct]

theorem grE_act_sub (u v : Fin n → K) (f : K[X]) :
    S.grAct (u - v) f = S.grAct u f - S.grAct v f := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, sub_dotProduct]

theorem grE_restr_lin (M : Matrix (Fin n) (Fin n) K) (u v w : Fin n → K) (a b : K) :
    restrFrom S.s0 ((u - a • v - b • w) ᵥ* M) =
      restrFrom S.s0 (u ᵥ* M) - a • restrFrom S.s0 (v ᵥ* M) - b • restrFrom S.s0 (w ᵥ* M) := by
  funext i
  simp only [restrFrom, Pi.sub_apply, Pi.smul_apply, smul_eq_mul, sub_vecMul, smul_vecMul]
  split_ifs <;> ring

/-- [S2] Lemma 4, case (a): after the alpha, one beta and a rho `ρ` (ending at `i`), no further row
of `R_(k+1)` can end at a stage `j` while `dim R_k(j) ≤ 3`. -/
theorem grE_case_a [CharZero K] {k s i j : ℕ} (hk : 5 ≤ k) (hX : S.grX k s = ⊥) (hij : i < j)
    (hjs : j < s) (hjn : j < n) {ρ : Fin n → K} (hρmem : ρ ∈ S.grRows (k + 2) (i + 1))
    (hρi : ρ ⟨i, by omega⟩ ≠ 0) (hcnt1 : finrank K (S.grRows (k + 1) i) ≤ 1)
    (hcnt3 : finrank K (S.grRows k j) ≤ 3) {w : Fin n → K} (hw : w ∈ S.grRows (k + 1) (j + 1))
    (hwj : w ⟨j, hjn⟩ ≠ 0) : False := by
  classical
  have hin : i < n := by omega
  have hρ0 : ρ ≠ 0 := fun h => hρi (by rw [h]; rfl)
  obtain ⟨hD, hξ, hpow, hμ⟩ := S.grE_rho_form (k := k) (s := s) (by omega) hX (by omega) hin hρmem
    hρ0 hcnt1
  set ξ : K := S.d ⟨i, hin⟩ with hξdef
  set μ : K := S.grAct ρ X with hμdef
  have hρs : ρ ∈ S.grRows (k + 2) s := S.grE_rows_mono le_rfl (by omega) hρmem
  obtain ⟨s1, hs1def⟩ : ∃ v : Fin n → K, v = restrFrom S.s0 (ρ ᵥ* S.A) := ⟨_, rfl⟩
  have hs1 : s1 ∈ S.grRows (k + 1) i := by rw [hs1def]; exact S.grE_rowsA hρmem
  obtain ⟨r1, hr1def⟩ : ∃ v : Fin n → K, v = restrFrom S.s0 (s1 ᵥ* S.A) := ⟨_, rfl⟩
  have hr1 : r1 ∈ S.grRows k j := by
    rw [hr1def]
    refine ⟨fun l hl => by simp [restrFrom, hl], fun l hl => ?_, S.two_annih_A hs1.2.2⟩
    simp only [restrFrom]
    split_ifs
    · rfl
    · exact S.two_vecMul_A (t := i) (fun l' hl' => hs1.2.1 l' hl') l (by omega)
  have hs1s : s1 ∈ S.grRows (k + 1) s := S.grE_rows_mono le_rfl (by omega) hs1
  -- moments of ρ, s1, r1
  have mρ : ∀ m, 1 ≤ m → m ≤ k + 2 → S.grAct ρ (X ^ m) = ξ ^ (m - 1) * μ := hpow
  have ms1 : ∀ m, 1 ≤ m → m ≤ k + 1 → S.grAct s1 (X ^ m) = ((m : K) + 1)⁻¹ * (ξ ^ m * μ) := by
    intro m h1 h2
    rw [hs1def, S.gr_act_A (j := k + 1) hρs (grE_X_pow_mem h1 h2), S.grE_act_J_pow,
      mρ (m + 1) (by omega) (by omega), Nat.add_sub_cancel]
  have mr1 : ∀ m, 1 ≤ m → m ≤ k → S.grAct r1 (X ^ m) =
      ((m : K) + 1)⁻¹ * (((m : K) + 2)⁻¹ * (ξ ^ (m + 1) * μ)) := by
    intro m h1 h2
    rw [hr1def, S.gr_act_A (j := k) hs1s (grE_X_pow_mem h1 h2), S.grE_act_J_pow,
      ms1 (m + 1) (by omega) (by omega)]
    push_cast
    ring
  -- `ρ, s1, r1` span `R_k(j)`
  have hρj : ρ ∈ S.grRows k j := S.grE_rows_mono (by omega) (by omega) hρmem
  have hs1j : s1 ∈ S.grRows k j := S.grE_rows_mono (by omega) (by omega) hs1
  have hli : LinearIndependent K ![ρ, s1, r1] := by
    rw [Fintype.linearIndependent_iff]
    intro g hg
    rw [Fin.sum_univ_three] at hg
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons] at hg
    have e : ∀ m, 1 ≤ m → m ≤ k →
        g 0 * S.grAct ρ (X ^ m) + g 1 * S.grAct s1 (X ^ m) + g 2 * S.grAct r1 (X ^ m) = 0 := by
      intro m _ _
      have := congrArg (fun v => S.grAct v (X ^ m)) hg
      simpa [S.grE_act_add, S.grE_act_smul, S.grE_act_zero] using this
    have e1 := e 1 le_rfl (by omega)
    have e2 := e 2 (by omega) (by omega)
    have e3 := e 3 (by omega) (by omega)
    rw [mρ 1 le_rfl (by omega), ms1 1 le_rfl (by omega), mr1 1 le_rfl (by omega)] at e1
    rw [mρ 2 (by omega) (by omega), ms1 2 (by omega) (by omega), mr1 2 (by omega) (by omega)] at e2
    rw [mρ 3 (by omega) (by omega), ms1 3 (by omega) (by omega), mr1 3 (by omega) (by omega)] at e3
    norm_num at e1 e2 e3
    have h1 : μ * ξ ^ 3 * g 1 = 0 := by linear_combination (-24 * ξ ^ 2) * e1 + 84 * ξ * e2 - 60 * e3
    have h2 : μ * ξ ^ 4 * g 2 = 0 := by linear_combination (60 * ξ ^ 2) * e1 - 180 * ξ * e2 + 120 * e3
    have h0 : μ * ξ ^ 2 * g 0 = 0 := by linear_combination (3 * ξ ^ 2) * e1 - 12 * ξ * e2 + 10 * e3
    have hμξ : ∀ a : ℕ, μ * ξ ^ a ≠ 0 := fun a => mul_ne_zero hμ (pow_ne_zero _ hξ)
    intro t
    fin_cases t
    · exact (mul_eq_zero.1 h0).resolve_left (hμξ 2)
    · exact (mul_eq_zero.1 h1).resolve_left (hμξ 3)
    · exact (mul_eq_zero.1 h2).resolve_left (hμξ 4)
  have hspan : Submodule.span K (Set.range ![ρ, s1, r1]) = S.grRows k j := by
    apply Submodule.eq_of_le_of_finrank_le
    · rw [Submodule.span_le, Set.range_subset_iff]
      intro t
      fin_cases t
      · exact hρj
      · exact hs1j
      · exact hr1
    · rw [finrank_span_eq_card hli]
      simpa using hcnt3
  have hcomb : ∀ u ∈ S.grRows k j, ∃ a b c : K, u = a • ρ + b • s1 + c • r1 := by
    intro u hu
    rw [← hspan, Submodule.mem_span_range_iff_exists_fun] at hu
    obtain ⟨g, hg⟩ := hu
    rw [Fin.sum_univ_three] at hg
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons] at hg
    exact ⟨g 0, g 1, g 2, hg.symm⟩
  -- the row `w' = w - a1 ρ - a2 s1`
  obtain ⟨a0, a1, a2, hwA⟩ := hcomb _ (S.grE_rowsA (j := k) (t := j) hw)
  set w' : Fin n → K := w - a1 • ρ - a2 • s1 with hw'def
  have hρj1 : ρ ∈ S.grRows (k + 1) (j + 1) := S.grE_rows_mono (by omega) (by omega) hρmem
  have hs1j1 : s1 ∈ S.grRows (k + 1) (j + 1) := S.grE_rows_mono le_rfl (by omega) hs1
  have hw' : w' ∈ S.grRows (k + 1) (j + 1) :=
    sub_mem (sub_mem hw (Submodule.smul_mem _ _ hρj1)) (Submodule.smul_mem _ _ hs1j1)
  have hw's : w' ∈ S.grRows (k + 1) s := S.grE_rows_mono le_rfl (by omega) hw'
  have hw'A : restrFrom S.s0 (w' ᵥ* S.A) = a0 • ρ := by
    rw [hw'def, S.grE_restr_lin, hwA, ← hs1def, ← hr1def]
    abel
  have hw'j : w' ⟨j, hjn⟩ ≠ 0 := by
    have h1 : ρ ⟨j, hjn⟩ = 0 := hρmem.2.1 _ (by simp; omega)
    have h2 : s1 ⟨j, hjn⟩ = 0 := hs1.2.1 _ (by simp; omega)
    simpa [hw'def, h1, h2] using hwj
  have ha0 : a0 ≠ 0 := by
    intro h
    rw [h, zero_smul] at hw'A
    have := S.gr_inj_A (by omega) hX hw's hw'A
    exact hw'j (by rw [this]; rfl)
  obtain ⟨x, y, z, hw'D⟩ := hcomb _ (S.grE_rowsD (j := k) hjn hw')
  set c : K := S.d ⟨j, hjn⟩ with hcdef
  -- moments of w'
  have mA : ∀ m, 1 ≤ m → m ≤ k →
      S.grAct w' (X ^ (m + 1)) = ((m : K) + 1) * (a0 * (ξ ^ (m - 1) * μ)) := by
    intro m h1 h2
    have := S.gr_act_A (j := k) hw's (grE_X_pow_mem h1 h2)
    rw [hw'A, S.grE_act_smul, S.grE_act_J_pow, mρ m h1 (by omega)] at this
    have hm : ((m : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero m
    field_simp at this
    linear_combination -this
  have mD : ∀ m, 1 ≤ m → m ≤ k →
      S.grAct w' (X ^ (m + 1)) - c * S.grAct w' (X ^ m) =
        x * S.grAct ρ (X ^ m) + y * S.grAct s1 (X ^ m) + z * S.grAct r1 (X ^ m) := by
    intro m h1 h2
    have h := congrArg (fun v => S.grAct v (X ^ m)) hw'D
    simp only [S.grE_act_sub, S.grE_act_add, S.grE_act_smul] at h
    rw [S.gr_act_D (j := k) hw's (grE_X_pow_mem h1 h2), ← pow_succ'] at h
    exact h
  have E : ∀ m : ℕ, 2 ≤ m → m ≤ 5 →
      ((m : K) + 1) * (a0 * (ξ ^ (m - 1) * μ)) - c * ((m : K) * (a0 * (ξ ^ (m - 2) * μ))) =
        x * (ξ ^ (m - 1) * μ) + y * (((m : K) + 1)⁻¹ * (ξ ^ m * μ)) +
          z * (((m : K) + 1)⁻¹ * (((m : K) + 2)⁻¹ * (ξ ^ (m + 1) * μ))) := by
    intro m h1 h2
    have h := mD m (by omega) (by omega)
    obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨m - 1, by omega⟩
    rw [mA (m' + 1) (by omega) (by omega), mA m' (by omega) (by omega),
      mρ (m' + 1) (by omega) (by omega), ms1 (m' + 1) (by omega) (by omega),
      mr1 (m' + 1) (by omega) (by omega)] at h
    rw [show m' + 1 - 2 = m' - 1 by omega]
    push_cast at h ⊢
    linear_combination h
  have E2 := E 2 le_rfl (by norm_num)
  have E3 := E 3 (by norm_num) (by norm_num)
  have E4 := E 4 (by norm_num) (by norm_num)
  have E5 := E 5 (by norm_num) (by norm_num)
  norm_num at E2 E3 E4 E5
  have hμξ : ∀ a : ℕ, μ * ξ ^ a ≠ 0 := fun a => mul_ne_zero hμ (pow_ne_zero _ hξ)
  have hc : c = ξ := by
    have h : μ * ξ ^ 3 * (a0 * (ξ - c)) = 0 := by
      linear_combination (1/6 : K) * (42 * E5 - 90 * ξ * E4 + 60 * ξ ^ 2 * E3 - 12 * ξ ^ 3 * E2)
    have := (mul_eq_zero.1 h).resolve_left (hμξ 3)
    have := (mul_eq_zero.1 this).resolve_left ha0
    linear_combination -this
  -- the entry at `i` gives `x = 0`
  have hx : x = 0 := by
    have h := congrFun hw'D ⟨i, hin⟩
    have hi0 : ¬ i < S.s0 := fun h' => hρi (hρmem.1 _ h')
    have hs1i : s1 ⟨i, hin⟩ = 0 := hs1.2.1 _ le_rfl
    have hr1i : r1 ⟨i, hin⟩ = 0 := by
      rw [hr1def]
      simp only [restrFrom]
      split_ifs <;>
        first
        | rfl
        | exact S.two_vecMul_A (t := i) (fun l' hl' => hs1.2.1 l' hl') _ (by simp)
    simp only [restrFrom, grD, vecMul_diagonal, Pi.sub_apply, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul, hs1i, hr1i] at h
    rw [if_neg (by simpa using hi0)] at h
    rw [← hξdef, hc] at h
    have h' : x * ρ ⟨i, hin⟩ = 0 := by linear_combination -h
    exact (mul_eq_zero.1 h').resolve_right hρi
  rw [hc, hx] at E2 E3 E4
  have h : μ * ξ ^ 2 * (a0 * ξ) = 0 := by
    linear_combination (1/2 : K) * (30 * E4 - 40 * ξ * E3 + 12 * ξ ^ 2 * E2)
  have := (mul_eq_zero.1 h).resolve_left (hμξ 2)
  exact ha0 ((mul_eq_zero.1 this).resolve_right hξ)

/-- A row of `R_j(t+1)` that vanishes at `t` lies in `R_j(t)`. -/
theorem grE_mem_prev {j t : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows j (t + 1))
    (ht : ∀ h : t < n, u ⟨t, h⟩ = 0) : u ∈ S.grRows j t := by
  refine ⟨hu.1, fun l hl => ?_, hu.2.2⟩
  rcases Nat.lt_or_ge t (l : ℕ) with hlt | hle
  · exact hu.2.1 l (by omega)
  · have : (l : ℕ) = t := by omega
    have hl' : l = ⟨t, by omega⟩ := Fin.ext this
    rw [hl']
    exact ht _

/-- A jump happens only at a stage `< n`, and gives a row of `R_j(i+1)` that is nonzero at `i`. -/
theorem grE_exists_end {j i : ℕ} (hj : S.grJump j i) :
    ∃ h : i < n, ∃ u ∈ S.grRows j (i + 1), u ⟨i, h⟩ ≠ 0 := by
  by_contra hne
  push_neg at hne
  have hle : S.grRows j (i + 1) ≤ S.grRows j i := fun u hu =>
    S.grE_mem_prev hu fun h => hne h u hu
  have := Submodule.finrank_mono hle
  unfold grJump at hj
  omega

theorem grE_jump_lt {j i : ℕ} (hj : S.grJump j i) : i < n := (S.grE_exists_end hj).1

/-- A jump of `R_(j+1)` is a jump of `R_j`. -/
theorem grE_jump_mono {j i : ℕ} (hj : S.grJump (j + 1) i) : S.grJump j i := by
  obtain ⟨hin, u, hu, hui⟩ := S.grE_exists_end hj
  have hu' : u ∈ S.grRows j (i + 1) := S.grE_rows_mono (by omega) le_rfl hu
  have hlt : S.grRows j i < S.grRows j (i + 1) := by
    refine lt_of_le_of_ne (fun v hv => S.grE_rows_mono le_rfl (by omega) hv) fun heq => ?_
    rw [← heq] at hu'
    exact hui (hu'.2.1 _ le_rfl)
  have h1 := Submodule.finrank_lt_finrank_of_lt hlt
  have h2 := S.gr_rows_succ j i
  unfold grJump
  omega

/-- The count with a given finite set of possible jumps. -/
theorem grE_rows_le_card {j t : ℕ} (T : Finset ℕ) (hT : ∀ i, i < t → S.grJump j i → i ∈ T) :
    finrank K (S.grRows j t) ≤ T.card := by
  classical
  refine (S.grE_rows_le_count j t).trans (Finset.card_le_card fun i hi => ?_)
  rw [Finset.mem_filter, Finset.mem_range] at hi
  exact hT i hi.1 hi.2

/-- A row of `R_k(s)` with zero moments `t^1, …, t^k` is zero (if `X(s) = 0`). -/
theorem grE_zero_of_moments {k s : ℕ} (hX : S.grX k s = ⊥) {u : Fin n → K}
    (hu : u ∈ S.grRows k s) (h : ∀ m, 1 ≤ m → m ≤ k → S.grAct u (X ^ m) = 0) : u = 0 := by
  refine S.grE_X_zero hX hu fun f hf => ?_
  obtain ⟨hd, h0⟩ := grE_mem_grV hf
  have key : ∀ P : K[X], P.natDegree ≤ k → S.grAct u P = P.coeff 0 * S.grAct u 1 := by
    intro P hP
    refine GTab.pair_poly_induction (m := k)
      (fun P => S.grAct u P = P.coeff 0 * S.grAct u 1) ?_ ?_ ?_ ?_ hP
    · simp
    · intro P Q hP hQ
      rw [map_add, hP, hQ, coeff_add]
      ring
    · intro a P hP
      rw [map_smul, hP, Polynomial.coeff_smul, smul_eq_mul, smul_eq_mul]
      ring
    · intro i hi
      rcases Nat.eq_zero_or_pos i with rfl | hi1
      · simp
      · rw [h i hi1 hi, coeff_X_pow, if_neg (by omega), zero_mul]
  rw [key f hd, h0, zero_mul]

theorem grE_span1 {R : Submodule K (Fin n → K)} (hR : finrank K R ≤ 1) {p : Fin n → K}
    (hp : p ∈ R) (hp0 : p ≠ 0) : ∀ u ∈ R, ∃ a : K, u = a • p := by
  have hspan : Submodule.span K {p} = R := by
    apply Submodule.eq_of_le_of_finrank_le
    · rw [Submodule.span_le, Set.singleton_subset_iff]
      exact hp
    · rw [finrank_span_singleton hp0]
      exact hR
  intro u hu
  rw [← hspan, Submodule.mem_span_singleton] at hu
  obtain ⟨a, ha⟩ := hu
  exact ⟨a, ha.symm⟩

theorem grE_span2 {R : Submodule K (Fin n → K)} (hR : finrank K R ≤ 2) {p q : Fin n → K}
    (hp : p ∈ R) (hq : q ∈ R) (hp0 : p ≠ 0) (e : Fin n) (hqe : q e ≠ 0) (hpe : p e = 0) :
    ∀ u ∈ R, ∃ a b : K, u = a • p + b • q := by
  have hli : LinearIndependent K ![p, q] := by
    rw [LinearIndependent.pair_iff]
    intro a b hab
    have hb : b = 0 := by
      have := congrFun hab e
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, hpe, mul_zero, zero_add,
        Pi.zero_apply] at this
      exact (mul_eq_zero.1 this).resolve_right hqe
    rw [hb, zero_smul, add_zero, smul_eq_zero] at hab
    exact ⟨hab.resolve_right hp0, hb⟩
  have hspan : Submodule.span K (Set.range ![p, q]) = R := by
    apply Submodule.eq_of_le_of_finrank_le
    · rw [Submodule.span_le, Set.range_subset_iff]
      intro t
      fin_cases t
      · exact hp
      · exact hq
    · rw [finrank_span_eq_card hli]
      simpa using hR
  intro u hu
  rw [← hspan, Submodule.mem_span_range_iff_exists_fun] at hu
  obtain ⟨g, hg⟩ := hu
  rw [Fin.sum_univ_two] at hg
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.head_cons] at hg
  exact ⟨g 0, g 1, hg.symm⟩

/-- [S2] Lemma 4, case (b): alpha, two betas `b₁ < b₂`, then a rho at `i`, with `X(s) = 0`, is
impossible. -/
theorem grE_case_b [CharZero K] {k s b1 b2 i : ℕ} (hk : 5 ≤ k) (hX : S.grX k s = ⊥)
    (h12 : b1 < b2) (h2i : b2 < i) (his : i < s)
    (hj1 : S.grJump (k + 1) b1) (hj2 : S.grJump (k + 1) b2) (hji : S.grJump (k + 2) i)
    (hRk1 : finrank K (S.grRows k b1) ≤ 1) (hRk2 : finrank K (S.grRows k b2) ≤ 2)
    (hR1b1 : S.grRows (k + 1) b1 = ⊥) (hR1b2 : finrank K (S.grRows (k + 1) b2) ≤ 1)
    (hR1i : finrank K (S.grRows (k + 1) i) ≤ 2) (hR2i : S.grRows (k + 2) i = ⊥) : False := by
  classical
  obtain ⟨hb1n, s1, hs1, hs1b1⟩ := S.grE_exists_end hj1
  obtain ⟨hb2n, -, -, -⟩ := S.grE_exists_end hj2
  obtain ⟨hin, w, hw, hwi⟩ := S.grE_exists_end hji
  have hs1s : s1 ∈ S.grRows (k + 1) s := S.grE_rows_mono le_rfl (by omega) hs1
  have hws : w ∈ S.grRows (k + 2) s := S.grE_rows_mono le_rfl (by omega) hw
  have hws1 : w ∈ S.grRows (k + 1) s := S.grE_rows_mono (by omega) le_rfl hws
  have hs10 : s1 ≠ 0 := fun h => hs1b1 (by rw [h]; rfl)
  -- `R_(k+1)(i) = R_(k+1)(b2+1)`, of dimension 2
  have hs1b2 : s1 ∈ S.grRows (k + 1) b2 := S.grE_rows_mono le_rfl (by omega) hs1
  have hdimb2 : 1 ≤ finrank K (S.grRows (k + 1) b2) := by
    have := Submodule.finrank_mono ((Submodule.span_singleton_le_iff_mem _ _).2 hs1b2)
    rwa [finrank_span_singleton hs10] at this
  have hR1eq : S.grRows (k + 1) (b2 + 1) = S.grRows (k + 1) i := by
    apply Submodule.eq_of_le_of_finrank_le (fun v hv => S.grE_rows_mono le_rfl (by omega) hv)
    have := hj2
    unfold grJump at this
    omega
  have hR1dim : 2 ≤ finrank K (S.grRows (k + 1) (b2 + 1)) := by
    have := hj2
    unfold grJump at this
    omega
  -- the map `u ↦ u A` on rows
  let LA : (Fin n → K) →ₗ[K] (Fin n → K) :=
    { toFun := fun u => restrFrom S.s0 (u ᵥ* S.A)
      map_add' := fun u v => by funext l; simp only [restrFrom, add_vecMul, Pi.add_apply]; split_ifs <;> simp
      map_smul' := fun a u => by
        funext l; simp only [restrFrom, smul_vecMul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]
        split_ifs <;> simp }
  have hLA : ∀ u, LA u = restrFrom S.s0 (u ᵥ* S.A) := fun _ => rfl
  have hinjA : ∀ u ∈ S.grRows (k + 1) s, LA u = 0 → u = 0 := fun u hu h =>
    S.gr_inj_A (by omega) hX hu h
  -- `s1 = v A` for some `v ∈ R_(k+1)(b2+1)`
  obtain ⟨v, hv, hvA⟩ : ∃ v ∈ S.grRows (k + 1) (b2 + 1), LA v = s1 := by
    let φ := LA.domRestrict (S.grRows (k + 1) (b2 + 1))
    have hker : LinearMap.ker φ = ⊥ := by
      rw [eq_bot_iff]
      intro u hu
      rw [LinearMap.mem_ker] at hu
      rw [Submodule.mem_bot]
      exact Subtype.ext (hinjA _ (S.grE_rows_mono le_rfl (by omega) u.2) hu)
    have hrange : LinearMap.range φ ≤ S.grRows k b2 := by
      rintro _ ⟨u, rfl⟩
      exact S.grE_rowsA (j := k) u.2
    have hfr := LinearMap.finrank_range_add_finrank_ker φ
    rw [hker, finrank_bot, add_zero] at hfr
    have heq : LinearMap.range φ = S.grRows k b2 :=
      Submodule.eq_of_le_of_finrank_le hrange (by omega)
    have : s1 ∈ LinearMap.range φ := by
      rw [heq]
      exact S.grE_rows_mono (by omega) (by omega) hs1
    obtain ⟨u, hu⟩ := this
    exact ⟨u, u.2, hu⟩
  -- `τ = w A`
  obtain ⟨τ, hτdef⟩ : ∃ τ : Fin n → K, τ = restrFrom S.s0 (w ᵥ* S.A) := ⟨_, rfl⟩
  have hτ : τ ∈ S.grRows (k + 1) (b2 + 1) := by rw [hR1eq, hτdef]; exact S.grE_rowsA hw
  have hτs : τ ∈ S.grRows (k + 1) s := S.grE_rows_mono le_rfl (by omega) hτ
  have hspan1b2 := grE_span1 hR1b2 hs1b2 hs10
  have hτb2 : τ ⟨b2, hb2n⟩ ≠ 0 := by
    intro h0
    obtain ⟨l, hl⟩ := hspan1b2 τ (S.grE_mem_prev hτ fun _ => h0)
    have h1 : LA (w - l • v) = 0 := by
      rw [map_sub, map_smul, hvA, hLA w, ← hτdef, hl, sub_self]
    have hwv : w - l • v ∈ S.grRows (k + 1) s :=
      sub_mem hws1 (Submodule.smul_mem _ _ (S.grE_rows_mono le_rfl (by omega) hv))
    have := congrFun (hinjA _ hwv h1) ⟨i, hin⟩
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply,
      hv.2.1 ⟨i, hin⟩ (by simp; omega), mul_zero, sub_zero] at this
    exact hwi this
  have hs1b2' : s1 ⟨b2, hb2n⟩ = 0 := hs1.2.1 _ (by simp; omega)
  have hspan2 := grE_span2 (R := S.grRows (k + 1) (b2 + 1)) (by rw [hR1eq]; exact hR1i)
    (S.grE_rows_mono le_rfl (by omega) hs1) hτ hs10 ⟨b2, hb2n⟩ hτb2 hs1b2'
  -- `w (D - c) = e τ + f s1`
  set c : K := S.d ⟨i, hin⟩ with hcdef
  obtain ⟨f, e, hwD⟩ := hspan2 _ (by rw [hR1eq]; exact S.grE_rowsD (j := k + 1) hin hw)
  -- `r1 = s1 A`, `σ = τ A`
  obtain ⟨r1, hr1def⟩ : ∃ r1 : Fin n → K, r1 = restrFrom S.s0 (s1 ᵥ* S.A) := ⟨_, rfl⟩
  have hr1 : r1 ∈ S.grRows k b1 := by rw [hr1def]; exact S.grE_rowsA hs1
  have hr10 : r1 ≠ 0 := fun h => hs10 (hinjA _ hs1s (by rw [hLA, ← hr1def, h]))
  obtain ⟨σ, hσdef⟩ : ∃ σ : Fin n → K, σ = restrFrom S.s0 (τ ᵥ* S.A) := ⟨_, rfl⟩
  have hσ : σ ∈ S.grRows k b2 := by rw [hσdef]; exact S.grE_rowsA hτ
  have hτzero : ∀ l : Fin n, b2 < (l : ℕ) → τ l = 0 := fun l hl => hτ.2.1 l (by omega)
  have hσb2 : σ ⟨b2, hb2n⟩ = 0 := hσ.2.1 _ le_rfl
  have hr1b2 : r1 ⟨b2, hb2n⟩ = 0 := hr1.2.1 _ (by simp; omega)
  have hr1b1 : r1 ⟨b1, hb1n⟩ = 0 := hr1.2.1 _ le_rfl
  have hb20 : ¬ b2 < S.s0 := fun h => hτb2 (hτ.1 _ h)
  have hb10 : ¬ b1 < S.s0 := fun h => hs1b1 (hs1.1 _ h)
  -- (Q6) for `w`: `τ D = c τ + (e - 1) σ + f r1`
  have hwD' : restrFrom S.s0 (w ᵥ* S.grD) = c • w + (f • s1 + e • τ) := by
    rw [← hwD]
    abel
  have hQ := S.gr_Q6 hX hws
  have hτD : restrFrom S.s0 (τ ᵥ* S.grD) = c • τ + (e - 1) • σ + f • r1 := by
    have h1 : restrFrom S.s0 ((c • w + (f • s1 + e • τ)) ᵥ* S.A) =
        c • τ + f • r1 + e • σ := by
      rw [hτdef, hr1def, hσdef]
      funext l
      simp only [restrFrom, add_vecMul, smul_vecMul, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      split_ifs <;> (try rw [← hτdef]) <;> ring
    rw [hwD', h1, ← hτdef] at hQ
    rw [← hσdef] at hQ
    funext l
    have := congrFun hQ l
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at this ⊢
    linear_combination -this
  -- the entry at `b2`: `d_b2 = c`, then `e = 0`
  have hdb2 : S.d ⟨b2, hb2n⟩ = c := by
    have := congrFun hτD ⟨b2, hb2n⟩
    simp only [restrFrom, if_neg hb20, grD, vecMul_diagonal, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul, hσb2, hr1b2] at this
    have h1 : τ ⟨b2, hb2n⟩ * (S.d ⟨b2, hb2n⟩ - c) = 0 := by linear_combination this
    exact sub_eq_zero.1 ((mul_eq_zero.1 h1).resolve_left hτb2)
  have he : e = 0 := by
    have := congrFun hwD ⟨b2, hb2n⟩
    simp only [restrFrom, if_neg hb20, grD, vecMul_diagonal, Pi.sub_apply, Pi.add_apply,
      Pi.smul_apply, smul_eq_mul, hs1b2', hdb2] at this
    have h1 : e * τ ⟨b2, hb2n⟩ = 0 := by linear_combination -this
    exact (mul_eq_zero.1 h1).resolve_right hτb2
  rw [he] at hτD hwD
  -- `σ = a s1 + μ' r1`, `a ≠ 0`
  have hspank2 := grE_span2 (R := S.grRows k b2) hRk2 (S.grE_rows_mono le_rfl (by omega) hr1)
    (S.grE_rows_mono (by omega) (by omega) hs1) hr10 ⟨b1, hb1n⟩ hs1b1 hr1b1
  obtain ⟨μ', a, hσeq⟩ := hspank2 σ hσ
  have ha : a ≠ 0 := by
    intro ha0
    rw [ha0, zero_smul, add_zero] at hσeq
    have h1 : LA (τ - μ' • s1) = 0 := by
      rw [map_sub, map_smul, hLA, ← hσdef, hσeq, hLA, ← hr1def, sub_self]
    have := congrFun (hinjA _ (sub_mem hτs (Submodule.smul_mem _ _ hs1s)) h1) ⟨b2, hb2n⟩
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply, hs1b2', mul_zero,
      sub_zero] at this
    exact hτb2 this
  -- `s1 D = ξ s1 + θ r1`
  set ξ : K := S.d ⟨b1, hb1n⟩ with hξdef
  obtain ⟨θ, hs1D⟩ := grE_span1 hRk1 hr1 hr10 _ (S.grE_rowsD (j := k) hb1n hs1)
  -- `c ≠ ξ` (entry of `τ D` at `b1`)
  have hcξ : c ≠ ξ := by
    intro hc
    have := congrFun hτD ⟨b1, hb1n⟩
    simp only [restrFrom, if_neg hb10, grD, vecMul_diagonal, Pi.add_apply, Pi.smul_apply,
      smul_eq_mul, hr1b1] at this
    rw [hσeq] at this
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, hr1b1] at this
    rw [← hξdef, ← hc] at this
    have h1 : a * s1 ⟨b1, hb1n⟩ = 0 := by linear_combination this
    exact ha ((mul_eq_zero.1 h1).resolve_right hs1b1)
  -- moments
  set B : ℕ → K := fun m => S.grAct s1 (X ^ m) with hBdef
  set T : ℕ → K := fun m => S.grAct τ (X ^ m) with hTdef
  have mr1 : ∀ m, 1 ≤ m → m ≤ k → S.grAct r1 (X ^ m) = ((m : K) + 1)⁻¹ * B (m + 1) := by
    intro m h1 h2
    rw [hr1def, S.gr_act_A (j := k) hs1s (grE_X_pow_mem h1 h2), S.grE_act_J_pow]
  have hm1 : ∀ m : ℕ, ((m : K) + 1) ≠ 0 := fun m => by exact_mod_cast Nat.succ_ne_zero m
  have R4 : ∀ m, 1 ≤ m → m ≤ k → B (m + 1) = ξ * B m + θ * (((m : K) + 1)⁻¹ * B (m + 1)) := by
    intro m h1 h2
    have h := congrArg (fun u => S.grAct u (X ^ m)) hs1D
    simp only [S.grE_act_sub, S.grE_act_smul] at h
    rw [S.gr_act_D (j := k) hs1s (grE_X_pow_mem h1 h2), ← pow_succ', mr1 m h1 h2] at h
    simp only [hBdef]
    linear_combination h
  have Rσ : ∀ m, 1 ≤ m → m ≤ k → ((m : K) + 1)⁻¹ * T (m + 1) =
      μ' * (((m : K) + 1)⁻¹ * B (m + 1)) + a * B m := by
    intro m h1 h2
    have h := congrArg (fun u => S.grAct u (X ^ m)) hσeq
    simp only [S.grE_act_add, S.grE_act_smul] at h
    rw [hσdef, S.gr_act_A (j := k) hτs (grE_X_pow_mem h1 h2), S.grE_act_J_pow, mr1 m h1 h2] at h
    exact h
  have RT : ∀ m, 1 ≤ m → m ≤ k → T (m + 1) =
      c * T m + (e - 1) * (μ' * (((m : K) + 1)⁻¹ * B (m + 1)) + a * B m) +
        f * (((m : K) + 1)⁻¹ * B (m + 1)) := by
    intro m h1 h2
    have h := congrArg (fun u => S.grAct u (X ^ m)) hτD
    simp only [S.grE_act_add, S.grE_act_smul] at h
    rw [S.gr_act_D (j := k) hτs (grE_X_pow_mem h1 h2), ← pow_succ', mr1 m h1 h2] at h
    rw [hσeq] at h
    simp only [S.grE_act_add, S.grE_act_smul, mr1 m h1 h2] at h
    rw [he]
    linear_combination h
  -- `T (m+1) = (m+1) a B m + μ' B (m+1)`
  have TT : ∀ m, 1 ≤ m → m ≤ k → T (m + 1) = ((m : K) + 1) * (a * B m) + μ' * B (m + 1) := by
    intro m h1 h2
    have h := Rσ m h1 h2
    field_simp at h
    linear_combination h
  -- the end: `T 1 = 0` forces `τ = μ' s1`
  have hend : T 1 = 0 → (∀ m, 2 ≤ m → m ≤ k → B (m - 1) = 0) → False := by
    intro hT1 hB
    have hz : τ - μ' • s1 = 0 := by
      refine S.grE_zero_of_moments hX (S.grE_rows_mono (by omega) le_rfl
        (sub_mem hτs (Submodule.smul_mem _ _ hs1s))) fun m h1 h2 => ?_
      simp only [S.grE_act_sub, S.grE_act_smul]
      rcases Nat.lt_or_ge m 2 with hm | hm
      · have : m = 1 := by omega
        subst this
        have hB1 := hB 2 le_rfl (by omega)
        simp only [hTdef, hBdef] at hT1 hB1
        rw [pow_one] at hT1 hB1 ⊢
        rw [hT1, hB1, mul_zero, sub_zero]
      · obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨m - 1, by omega⟩
        have h := TT m' (by omega) (by omega)
        have hB' := hB (m' + 1) hm h2
        rw [Nat.add_sub_cancel] at hB'
        simp only [hTdef, hBdef] at h hB'
        rw [h, hB']
        ring
    have := congrFun hz ⟨b2, hb2n⟩
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply, hs1b2', mul_zero,
      sub_zero] at this
    exact hτb2 this
  -- the equation (5) of [S2]
  have E : ∀ m, 2 ≤ m → m ≤ k →
      ((m : K) + 1) * (a * B m) + μ' * B (m + 1) - c * ((m : K) * (a * B (m - 1)) + μ' * B m) =
        (e - 1) * (μ' * (((m : K) + 1)⁻¹ * B (m + 1)) + a * B m) +
          f * (((m : K) + 1)⁻¹ * B (m + 1)) := by
    intro m h1 h2
    obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨m - 1, by omega⟩
    have h := RT (m' + 1) (by omega) h2
    rw [TT (m' + 1) (by omega) h2, TT m' (by omega) (by omega)] at h
    rw [Nat.add_sub_cancel]
    push_cast at h ⊢
    linear_combination h
  rw [he] at E
  -- nondegeneracy: `s1` and `r1` do not act as `0` on `V_k`
  have hs1nz : ∃ m, 1 ≤ m ∧ m ≤ k ∧ B m ≠ 0 := by
    by_contra hcon
    push_neg at hcon
    exact hs10 (S.grE_zero_of_moments hX (S.grE_rows_mono (by omega) le_rfl hs1s) hcon)
  have hr1nz : ∃ m, 2 ≤ m ∧ m ≤ k + 1 ∧ B m ≠ 0 := by
    by_contra hcon
    push_neg at hcon
    refine hr10 (S.grE_zero_of_moments hX (S.grE_rows_mono le_rfl (by omega) hr1) fun m h1 h2 => ?_)
    rw [mr1 m h1 h2, hcon (m + 1) (by omega) (by omega), mul_zero]
  -- inverse-free forms
  have R4' : ∀ m, 1 ≤ m → m ≤ k → ((m : K) + 1 - θ) * B (m + 1) = ((m : K) + 1) * ξ * B m := by
    intro m h1 h2
    have h := R4 m h1 h2
    have hinv : ((m : K) + 1) * ((m : K) + 1)⁻¹ = 1 := mul_inv_cancel₀ (hm1 m)
    linear_combination ((m : K) + 1) * h + θ * B (m + 1) * hinv
  have E' : ∀ m, 2 ≤ m → m ≤ k →
      ((m : K) + 1) * (((m : K) + 1) * (a * B m) + μ' * B (m + 1) -
        c * ((m : K) * (a * B (m - 1)) + μ' * B m)) =
        -(μ' * B (m + 1) + ((m : K) + 1) * (a * B m)) + f * B (m + 1) := by
    intro m h1 h2
    have h := E m h1 h2
    have hinv : ((m : K) + 1) * ((m : K) + 1)⁻¹ = 1 := mul_inv_cancel₀ (hm1 m)
    linear_combination ((m : K) + 1) * h - (μ' - f) * B (m + 1) * hinv
  -- `T 1`: from `c T 1 = 0` or from the row `w` when `c = 0`
  have hT1 : B 1 = 0 → B 2 = 0 → T 1 = 0 := by
    intro hB1 hB2
    have h1 := RT 1 le_rfl (by omega)
    have h2 := TT 1 le_rfl (by omega)
    rw [hB1, hB2] at h1 h2
    have hcT : c * T 1 = 0 := by
      simp only [Nat.cast_one] at h1 h2
      linear_combination -h1 + h2
    by_cases hc0 : c = 0
    · -- `2 T 1 = c w(t) + f B 1`
      have hw1 := congrArg (fun u => S.grAct u X) hwD
      simp only [S.grE_act_sub, S.grE_act_add, S.grE_act_smul] at hw1
      have hX1 : (X : K[X]) ∈ grV (K := K) (k + 1) := by
        simpa using (grE_X_pow_mem (K := K) (i := 1) (j := k + 1) le_rfl (by omega))
      rw [S.gr_act_D (j := k + 1) hws hX1] at hw1
      have hτ1 : T 1 = (2 : K)⁻¹ * S.grAct w (X * X) := by
        simp only [hTdef, pow_one]
        rw [hτdef, S.gr_act_A (j := k + 1) hws hX1]
        have := S.grE_act_J_pow w 1
        simp only [pow_one, Nat.cast_one] at this
        rw [this, pow_two]
        norm_num
      have hB1' : S.grAct s1 X = 0 := by simpa [hBdef] using hB1
      rw [← hcdef, hc0, hB1'] at hw1
      rw [hτ1]
      linear_combination (2 : K)⁻¹ * hw1
    · exact (mul_eq_zero.1 hcT).resolve_left hc0
  by_cases hξ0 : ξ ≠ 0
  · -- propagation: `B (m+1) = 0 → B m = 0`
    have hprop : ∀ m, 1 ≤ m → m ≤ k → B (m + 1) = 0 → B m = 0 := by
      intro m h1 h2 h0
      have h := R4' m h1 h2
      rw [h0, mul_zero] at h
      exact (mul_eq_zero.1 h.symm).resolve_left (mul_ne_zero (hm1 m) hξ0)
    by_cases hBk1 : B (k - 1) = 0
    · -- `B m = 0` for `m ≤ k - 1`
      have hall : ∀ t, t ≤ k - 2 → B (k - 1 - t) = 0 := by
        intro t
        induction t with
        | zero => intro _; simpa using hBk1
        | succ t ih =>
          intro ht
          have := hprop (k - 1 - (t + 1)) (by omega) (by omega)
            (by rw [show k - 1 - (t + 1) + 1 = k - 1 - t by omega]; exact ih (by omega))
          exact this
      have hB : ∀ m, 1 ≤ m → m ≤ k - 1 → B m = 0 := fun m h1 h2 => by
        have := hall (k - 1 - m) (by omega)
        rwa [show k - 1 - (k - 1 - m) = m by omega] at this
      exact hend (hT1 (hB 1 le_rfl (by omega)) (hB 2 (by omega) (by omega)))
        fun m h1 h2 => hB (m - 1) (by omega) (by omega)
    · -- `B (k-1), B k, B (k+1) ≠ 0`: the quadratic `Q(j)` vanishes at three points
      have hBk : B k ≠ 0 := fun h => hBk1 (hprop (k - 1) (by omega) (by omega)
        (by rw [show k - 1 + 1 = k by omega]; exact h))
      have hBk2 : B (k + 1) ≠ 0 := fun h => hBk (hprop k (by omega) le_rfl h)
      have hQ : ∀ j, 2 ≤ j → j ≤ k → B (j + 1) ≠ 0 →
          ξ * (((j : K) + 2) * a - c * μ') * ((j : K) + 1 - θ) -
            c * a * ((j : K) - θ) * ((j : K) + 1 - θ) + ξ ^ 2 * (((j : K) + 2) * μ' - f) = 0 := by
        intro j h1 h2 hB0
        obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
        have e1 := E' (j' + 1) h1 h2
        have r1' := R4' (j' + 1) (by omega) h2
        have r0 := R4' j' (by omega) (by omega)
        rw [Nat.add_sub_cancel] at e1
        push_cast at e1 r1' r0
        refine (mul_eq_zero.1 (?_ : _ * B (j' + 1 + 1) = 0)).resolve_right hB0
        push_cast
        linear_combination ξ ^ 2 * e1 +
          (ξ * (((j' : K) + 1 + 2) * a - c * μ') - c * a * ((j' : K) + 1 - θ)) * r1' -
          c * a * ((j' : K) + 1 + 1) * ξ * r0
      obtain ⟨k', rfl⟩ : ∃ k', k = k' + 2 := ⟨k - 2, by omega⟩
      have q0 := hQ k' (by omega) (by omega) (by rw [show k' + 1 = k' + 2 - 1 by omega]; exact hBk1)
      have q1 := hQ (k' + 1) (by omega) (by omega) (by rw [show k' + 1 + 1 = k' + 2 by omega]; exact hBk)
      have q2 := hQ (k' + 2) (by omega) le_rfl hBk2
      push_cast at q0 q1 q2
      have h2 : 2 * a * (ξ - c) = 0 := by linear_combination q2 - 2 * q1 + q0
      have := (mul_eq_zero.1 h2).resolve_left (mul_ne_zero two_ne_zero ha)
      exact hcξ (sub_eq_zero.1 this).symm
  · -- `ξ = 0`
    push_neg at hξ0
    have hc0 : c ≠ 0 := by rw [← hξ0]; exact hcξ
    obtain ⟨l, hl2, hlk, hBl⟩ := hr1nz
    have hθ : θ = l := by
      have h := R4' (l - 1) (by omega) (by omega)
      rw [show l - 1 + 1 = l by omega, hξ0, mul_zero, zero_mul] at h
      have h' := (mul_eq_zero.1 h).resolve_right hBl
      push_cast [show 1 ≤ l by omega] at h'
      linear_combination -h'
    have hBo : ∀ m, 2 ≤ m → m ≤ k + 1 → m ≠ l → B m = 0 := by
      intro m h1 h2 hml
      have h := R4' (m - 1) (by omega) (by omega)
      rw [show m - 1 + 1 = m by omega, hξ0, mul_zero, zero_mul, hθ] at h
      refine (mul_eq_zero.1 h).resolve_left ?_
      push_cast [show 1 ≤ m by omega]
      rw [sub_add_cancel]
      intro h0
      exact hml (by exact_mod_cast sub_eq_zero.1 h0)
    rcases Nat.lt_or_ge l (k - 1 + 1) with hl | hl
    · -- `l ≤ k - 1`: (5) at `l + 1`
      have h := E' (l + 1) (by omega) (by omega)
      rw [hBo (l + 1) (by omega) (by omega) (by omega), hBo (l + 1 + 1) (by omega) (by omega)
        (by omega), Nat.add_sub_cancel] at h
      have h' : c * a * (((l : K) + 1 + 1) * ((l : K) + 1) * B l) = 0 := by
        push_cast at h
        linear_combination -h
      have hl1 : ((l : K) + 1 + 1) * ((l : K) + 1) ≠ 0 :=
        mul_ne_zero (by exact_mod_cast Nat.succ_ne_zero (l + 1)) (hm1 l)
      exact hBl ((mul_eq_zero.1 ((mul_eq_zero.1 h').resolve_left (mul_ne_zero hc0 ha))).resolve_left
        hl1)
    · -- `l = k` or `l = k + 1`: (5) at `2` gives `B 1 = 0`
      have hB2 : B 2 = 0 := hBo 2 le_rfl (by omega) (by omega)
      have hB3 : B 3 = 0 := hBo 3 (by omega) (by omega) (by omega)
      have h := E' 2 le_rfl (by omega)
      rw [hB2, hB3] at h
      have hB1 : B 1 = 0 := by
        have h' : c * a * B 1 = 0 := by
          norm_num at h
          rcases h with h | h | h <;> simp [h]
        exact (mul_eq_zero.1 h').resolve_left (mul_ne_zero hc0 ha)
      rcases Nat.lt_or_ge l (k + 1) with hlk' | hlk'
      · -- `l = k`
        refine hend (hT1 hB1 hB2) fun m h1 h2 => ?_
        rcases Nat.lt_or_ge (m - 1) 2 with hm | hm
        · rw [show m - 1 = 1 by omega]; exact hB1
        · exact hBo (m - 1) hm (by omega) (by omega)
      · -- `l = k + 1`: then `s1` acts as `0` on `V_k`
        obtain ⟨m, h1, h2, hBm⟩ := hs1nz
        rcases Nat.lt_or_ge m 2 with hm | hm
        · exact hBm (by rw [show m = 1 by omega]; exact hB1)
        · exact hBm (hBo m hm (by omega) (by omega))

/-- (Q3), [S2] Lemma 4: `X(s) = 0`, exactly one alpha and at most two beta before `s` give
`dim R_k(s) ≤ 3`. -/
theorem gr_one_alpha [CharZero K] {k s : ℕ} (hk : 5 ≤ k) (hkp : k + 3 ≤ S.p) (hX : S.grX k s = ⊥)
    (hα : ∃! i : ℕ, i < s ∧ i < n ∧ S.grAlpha k i)
    (hβ : ∀ i j l : ℕ, i < j → j < l → l < s → l < n → S.grBeta k i → S.grBeta k j → ¬ S.grBeta k l) :
    finrank K (S.grRows k s) ≤ 3 := by
  classical
  by_contra hlt
  push_neg at hlt
  obtain ⟨α, ⟨hαs, hαn, hαa⟩, hαu⟩ := hα
  set Q : Finset ℕ := (Finset.range s).filter (fun i => S.grJump (k + 1) i) with hQ
  have hQmem : ∀ i, i ∈ Q ↔ i < s ∧ S.grJump (k + 1) i := by
    intro i
    simp [hQ]
  have hcardQ : 3 ≤ Q.card := by
    have h := S.grE_rows_le_card (j := k) (t := s) (insert α Q) fun i hi hj => by
      by_cases h1 : S.grJump (k + 1) i
      · exact Finset.mem_insert_of_mem ((hQmem i).2 ⟨hi, h1⟩)
      · rw [hαu i ⟨hi, S.grE_jump_lt hj, hj, h1⟩]
        exact Finset.mem_insert_self _ _
    have := Finset.card_insert_le α Q
    omega
  -- the three smallest elements of `Q`
  have hne1 : Q.Nonempty := Finset.card_pos.1 (by omega)
  set q1 := Q.min' hne1 with hq1
  have hq1Q : q1 ∈ Q := Finset.min'_mem _ _
  have hne2 : (Q.erase q1).Nonempty := by
    rw [← Finset.card_pos, Finset.card_erase_of_mem hq1Q]
    omega
  set q2 := (Q.erase q1).min' hne2 with hq2
  have hq2Q : q2 ∈ Q.erase q1 := Finset.min'_mem _ _
  have hne3 : ((Q.erase q1).erase q2).Nonempty := by
    rw [← Finset.card_pos, Finset.card_erase_of_mem hq2Q, Finset.card_erase_of_mem hq1Q]
    omega
  set q3 := ((Q.erase q1).erase q2).min' hne3 with hq3
  have hq3Q : q3 ∈ (Q.erase q1).erase q2 := Finset.min'_mem _ _
  have hq12 : q1 < q2 := by
    have h1 := Finset.min'_le Q q2 (Finset.mem_of_mem_erase hq2Q)
    have h2 := Finset.ne_of_mem_erase hq2Q
    omega
  have hq23 : q2 < q3 := by
    have h1 := Finset.min'_le (Q.erase q1) q3 (Finset.mem_of_mem_erase hq3Q)
    have h2 := Finset.ne_of_mem_erase hq3Q
    omega
  have hbelow1 : ∀ i, i < q1 → i ∉ Q := fun i hi hiQ => by
    have := Finset.min'_le Q i hiQ
    omega
  have hbelow2 : ∀ i, i < q2 → i ∈ Q → i = q1 := fun i hi hiQ => by
    by_contra hne
    have := Finset.min'_le (Q.erase q1) i (Finset.mem_erase.2 ⟨hne, hiQ⟩)
    omega
  have hbelow3 : ∀ i, i < q3 → i ∈ Q → i = q1 ∨ i = q2 := fun i hi hiQ => by
    by_contra hne
    push_neg at hne
    have := Finset.min'_le ((Q.erase q1).erase q2) i
      (Finset.mem_erase.2 ⟨hne.2, Finset.mem_erase.2 ⟨hne.1, hiQ⟩⟩)
    omega
  have hq1' := (hQmem q1).1 hq1Q
  have hq2' := (hQmem q2).1 (Finset.mem_of_mem_erase hq2Q)
  have hq3' := (hQmem q3).1 (Finset.mem_of_mem_erase (Finset.mem_of_mem_erase hq3Q))
  -- `R_(k+1)(q1) = 0`, so `q1` is a beta
  have hR1q1 : S.grRows (k + 1) q1 = ⊥ := by
    have := S.grE_rows_le_card (j := k + 1) (t := q1) ∅ fun i hi hj =>
      absurd ((hQmem i).2 ⟨by omega, hj⟩) (hbelow1 i hi)
    simpa using this
  have hq1n : q1 < n := S.grE_jump_lt hq1'.2
  have hq1b : ¬ S.grJump (k + 2) q1 := by
    intro hj
    have h0 := S.grE_no_jump (j := k + 1) (by omega) hq1n hR1q1
    unfold grJump at hj
    rw [h0] at hj
    simp at hj
  have hjk_sub : ∀ t, t ≤ s → ∀ T : Finset ℕ, (∀ i, i < t → S.grJump (k + 1) i → i ∈ T) →
      ∀ i, i < t → S.grJump k i → i ∈ insert α T := by
    intro t ht T hT i hi hj
    by_cases h1 : S.grJump (k + 1) i
    · exact Finset.mem_insert_of_mem (hT i hi h1)
    · rw [hαu i ⟨by omega, S.grE_jump_lt hj, hj, h1⟩]
      · exact Finset.mem_insert_self _ _
  by_cases hq2r : S.grJump (k + 2) q2
  · -- case (a)
    have hq3n : q3 < n := S.grE_jump_lt hq3'.2
    obtain ⟨_h2, ρ, hρ, hρq2⟩ := S.grE_exists_end hq2r
    obtain ⟨_h3, w, hw, hwq3⟩ := S.grE_exists_end hq3'.2
    refine S.grE_case_a (k := k) (s := s) hk hX hq23 hq3'.1 hq3n hρ hρq2 ?_ ?_ hw hwq3
    · refine (S.grE_rows_le_card {q1} fun i hi hj => ?_).trans (by simp)
      rw [Finset.mem_singleton]
      exact hbelow2 i hi ((hQmem i).2 ⟨by omega, hj⟩)
    · refine (S.grE_rows_le_card (insert α {q1, q2}) (hjk_sub q3 hq3'.1.le {q1, q2} fun i hi hj => ?_)).trans
        ((Finset.card_insert_le _ _).trans ?_)
      · rcases hbelow3 i hi ((hQmem i).2 ⟨by omega, hj⟩) with h | h <;> simp [h]
      · have := Finset.card_le_two (a := q1) (b := q2)
        omega
  · -- `q2` is a beta, so `q3` is a rho (at most two betas): case (b)
    have hq3r : S.grJump (k + 2) q3 := by
      by_contra hq3b
      exact hβ q1 q2 q3 hq12 hq23 hq3'.1 (S.grE_jump_lt hq3'.2) ⟨hq1'.2, hq1b⟩ ⟨hq2'.2, hq2r⟩
        ⟨hq3'.2, hq3b⟩
    refine S.grE_case_b (k := k) (s := s) hk hX hq12 hq23 hq3'.1 hq1'.2 hq2'.2 hq3r ?_ ?_ hR1q1 ?_ ?_ ?_
    · refine (S.grE_rows_le_card {α} (hjk_sub q1 (by omega) ∅ fun i hi hj => ?_) |>.trans ?_)
      · exact absurd ((hQmem i).2 ⟨by omega, hj⟩) (hbelow1 i hi)
      · simp
    · refine (S.grE_rows_le_card (insert α {q1}) (hjk_sub q2 (by omega) {q1} fun i hi hj => ?_)).trans
        ((Finset.card_insert_le _ _).trans (by simp))
      rw [Finset.mem_singleton]
      exact hbelow2 i hi ((hQmem i).2 ⟨by omega, hj⟩)
    · refine (S.grE_rows_le_card {q1} fun i hi hj => ?_).trans (by simp)
      rw [Finset.mem_singleton]
      exact hbelow2 i hi ((hQmem i).2 ⟨by omega, hj⟩)
    · refine (S.grE_rows_le_card {q1, q2} fun i hi hj => ?_).trans Finset.card_le_two
      rcases hbelow3 i hi ((hQmem i).2 ⟨by omega, hj⟩) with h | h <;> simp [h]
    · have := S.grE_rows_le_card (j := k + 2) (t := q3) ∅ fun i hi hj => by
        rcases hbelow3 i hi ((hQmem i).2 ⟨by omega, S.grE_jump_mono hj⟩) with h | h
        · exact absurd (h ▸ hj) hq1b
        · exact absurd (h ▸ hj) hq2r
      simpa using this

/-- (Q3), second part ([S2] Lemma 4, case (a)): if the rows before `s` are exactly one alpha, one
beta and one rho, and `X(s) = 0`, then the rho row acts on `V_k` as a nonzero multiple of `f ↦ f(ξ)`,
`ξ ≠ 0`. -/
theorem gr_one_alpha_eval [CharZero K] {k s : ℕ} (hk : 5 ≤ k) (hkp : k + 3 ≤ S.p)
    (hX : S.grX k s = ⊥)
    (hα : ∃! i : ℕ, i < s ∧ i < n ∧ S.grAlpha k i) (hβ : ∃! i : ℕ, i < s ∧ i < n ∧ S.grBeta k i)
    (hρ : ∃! i : ℕ, i < s ∧ i < n ∧ S.grRho k i) :
    ∃ (ξ κ : K) (r : Fin n → K), ξ ≠ 0 ∧ κ ≠ 0 ∧ r ∈ S.grRows (k + 2) s ∧
      ∀ f ∈ grV (K := K) k, S.grAct r f = κ * f.eval ξ := by
  classical
  obtain ⟨i3, ⟨hi3s, hi3n, hi3ρ⟩, hρu⟩ := hρ
  obtain ⟨i2, ⟨-, -, -⟩, hβu⟩ := hβ
  have hdim : 1 ≤ finrank K (S.grRows (k + 2) (i3 + 1)) := by
    have := hi3ρ
    unfold grRho grJump at this
    omega
  obtain ⟨ρ, hρmem, hρ0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot (p := S.grRows (k + 2) (i3 + 1))
    (by intro hb; rw [hb, finrank_bot] at hdim; omega)
  have hρs : ρ ∈ S.grRows (k + 2) s := S.grE_rows_mono le_rfl (by omega) hρmem
  have hρk : ρ ∈ S.grRows k s := S.grE_rows_mono (by omega) le_rfl hρs
  have hcnt : finrank K (S.grRows (k + 1) i3) ≤ 1 := by
    refine (S.grE_rows_le_count (k + 1) i3).trans ?_
    refine (Finset.card_le_card (t := {i2}) ?_).trans (by simp)
    intro i hi
    rw [Finset.mem_filter, Finset.mem_range] at hi
    rw [Finset.mem_singleton]
    by_cases hr : S.grJump (k + 2) i
    · exact absurd (hρu i ⟨by omega, by omega, hr⟩) (by omega)
    · exact hβu i ⟨by omega, by omega, hi.2, hr⟩
  obtain ⟨-, hc0, hpow, -⟩ := S.grE_rho_form (by omega) hX hi3s hi3n hρmem hρ0 hcnt
  set c : K := S.d ⟨i3, hi3n⟩ with hc
  set κ : K := S.grAct ρ X / c with hκ
  have key : ∀ P : K[X], P.natDegree ≤ k →
      S.grAct ρ P = κ * (P.eval c - P.coeff 0) + P.coeff 0 * S.grAct ρ 1 := by
    intro P hP
    refine GTab.pair_poly_induction (m := k)
      (fun P => S.grAct ρ P = κ * (P.eval c - P.coeff 0) + P.coeff 0 * S.grAct ρ 1)
      ?_ ?_ ?_ ?_ hP
    · simp
    · intro P Q hP hQ
      rw [map_add, hP, hQ, eval_add, coeff_add]
      ring
    · intro a P hP
      rw [map_smul, hP, eval_smul, Polynomial.coeff_smul, smul_eq_mul, smul_eq_mul, smul_eq_mul]
      ring
    · intro i hi
      rcases Nat.eq_zero_or_pos i with rfl | hi1
      · simp
      · rw [hpow i hi1 (by omega), eval_pow, eval_X, coeff_X_pow, if_neg (by omega), hκ]
        obtain ⟨i', rfl⟩ : ∃ i', i = i' + 1 := ⟨i - 1, by omega⟩
        rw [Nat.add_sub_cancel]
        field_simp
        ring
  have hact : ∀ f ∈ grV (K := K) k, S.grAct ρ f = κ * f.eval c := by
    intro f hf
    obtain ⟨hd, h0⟩ := grE_mem_grV hf
    rw [key f hd, h0]
    ring
  refine ⟨c, κ, ρ, hc0, fun hκ0 => hρ0 (S.grE_X_zero hX hρk fun f hf => ?_), hρs, hact⟩
  rw [hact f hf, hκ0, zero_mul]

/-! ## `A² = 0` on the quotient `Q = R_(k+1)(s) / R_(k+1)(M+1)` -/

/-- `u ↦ (u M')` restricted to the stages `≥ m`. -/
def grE_rvm (m : ℕ) (M' : Matrix (Fin n) (Fin n) K) : (Fin n → K) →ₗ[K] (Fin n → K) where
  toFun u := slRestr n m n (u ᵥ* M')
  map_add' u v := by rw [add_vecMul, map_add]
  map_smul' a u := by rw [smul_vecMul, map_smul, RingHom.id_apply]

theorem grE_rst_A (m : ℕ) (u : Fin n → K) :
    slRestr n m n (u ᵥ* S.A) = slRestr n m n (slRestr n m n u ᵥ* S.A) := by
  funext i
  simp only [sl_restr_apply]
  split_ifs with h
  · simp only [vecMul, dotProduct]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [sl_restr_apply]
    split_ifs with hj
    · rfl
    · have : (j : ℕ) ≤ i := by have := j.isLt; omega
      rw [S.strictLower j i (Fin.le_def.2 this), mul_zero, mul_zero]
  · rfl

theorem grE_rst_restrFrom {m : ℕ} (hm : 1 ≤ m) (v : Fin n → K) :
    slRestr n m n (restrFrom S.s0 v) = slRestr n m n v := by
  have := S.s0_le
  funext i
  simp only [sl_restr_apply, restrFrom]
  split_ifs <;> first | rfl | omega

theorem grE_rst_D (m : ℕ) (u : Fin n → K) :
    slRestr n m n (u ᵥ* S.grD) = slRestr n m n u ᵥ* S.grD := by
  funext i
  simp only [sl_restr_apply, grD, vecMul_diagonal]
  split_ifs <;> simp

theorem grE_rst_zero {j M : ℕ} {g : Fin n → K} (hg : g ∈ S.grRows j (M + 1)) :
    slRestr n (M + 1) n g = 0 := by
  funext i
  simp only [sl_restr_apply, Pi.zero_apply]
  split_ifs with h
  · exact hg.2.1 i h.1
  · rfl

/-- `(R v) A ≡ v A` on the stages `≥ m`. -/
theorem grE_rstA2 (m : ℕ) (hm : 1 ≤ m) (v : Fin n → K) :
    slRestr n m n (slRestr n m n v ᵥ* S.A) = slRestr n m n (restrFrom S.s0 (v ᵥ* S.A)) := by
  rw [S.grE_rst_restrFrom hm, ← S.grE_rst_A]

/-- `(R v) D ≡ v D` on the stages `≥ m`. -/
theorem grE_rstD2 (m : ℕ) (hm : 1 ≤ m) (v : Fin n → K) :
    slRestr n m n (slRestr n m n v ᵥ* S.grD) = slRestr n m n (restrFrom S.s0 (v ᵥ* S.grD)) := by
  rw [S.grE_rst_restrFrom hm]
  funext i
  simp only [sl_restr_apply, grD, vecMul_diagonal]
  split_ifs <;> simp_all

/-- **`A² = 0` on `Q`** ([S2], exact blocks; [G10] Lemma 6). Let `X(s) = 0` and suppose that every
row of `R_(k+1)(s)` is a row of `R_(k+2)(s)` modulo `G = R_(k+1)(M+1)` (no alpha and no beta in
`[M+1, s)`). If `f, h ∈ R_(k+2)(s)` and `f A ≡ h (mod G)`, then `h A ∈ G`. -/
theorem grE_A_sq_zero [CharZero K] {k s M : ℕ} (hX : S.grX k s = ⊥)
    (hsp : ∀ u ∈ S.grRows (k + 1) s, ∃ h ∈ S.grRows (k + 2) s, u - h ∈ S.grRows (k + 1) (M + 1))
    {f h : Fin n → K} (hf : f ∈ S.grRows (k + 2) s) (hh : h ∈ S.grRows (k + 2) s)
    (hfh : restrFrom S.s0 (f ᵥ* S.A) - h ∈ S.grRows (k + 1) (M + 1)) :
    restrFrom S.s0 (h ᵥ* S.A) ∈ S.grRows (k + 1) (M + 1) := by
  classical
  have hm1 : 1 ≤ M + 1 := by omega
  set P : Submodule K (Fin n → K) := (S.grRows (k + 2) s).map (slRestr n (M + 1) n) with hP
  have hPmem : ∀ u ∈ S.grRows (k + 1) s, slRestr n (M + 1) n u ∈ P := by
    intro u hu
    obtain ⟨h', hh', hg⟩ := hsp u hu
    refine ⟨h', hh', ?_⟩
    have h0 := S.grE_rst_zero hg
    rw [map_sub, sub_eq_zero] at h0
    exact h0.symm
  have hinvA : ∀ x ∈ P, grE_rvm (M + 1) S.A x ∈ P := by
    rintro _ ⟨u, hu, rfl⟩
    show slRestr n (M + 1) n (slRestr n (M + 1) n u ᵥ* S.A) ∈ P
    rw [S.grE_rstA2 _ hm1]
    exact hPmem _ (S.grC_rows_A (j := k + 1) hu)
  have hinvD : ∀ x ∈ P, grE_rvm (M + 1) S.grD x ∈ P := by
    rintro _ ⟨u, hu, rfl⟩
    show slRestr n (M + 1) n (slRestr n (M + 1) n u ᵥ* S.grD) ∈ P
    rw [S.grE_rstD2 _ hm1]
    exact hPmem _ (S.grC_rows_D (j := k + 1) hu)
  set a : Module.End K P := (grE_rvm (M + 1) S.A).restrict hinvA with ha
  set δ : Module.End K P := (grE_rvm (M + 1) S.grD).restrict hinvD with hδ
  have ha_apply : ∀ x : P,
      ((a x : P) : Fin n → K) = slRestr n (M + 1) n ((x : Fin n → K) ᵥ* S.A) := fun _ => rfl
  have hδ_apply : ∀ x : P,
      ((δ x : P) : Fin n → K) = slRestr n (M + 1) n ((x : Fin n → K) ᵥ* S.grD) := fun _ => rfl
  have hPrep : ∀ x : P, ∃ u ∈ S.grRows (k + 2) s, slRestr n (M + 1) n u = (x : Fin n → K) :=
    fun x => x.2
  -- the relation `(-δ) a - a (-δ) = a²` from (Q6)
  have hrel : (-δ) * a - a * (-δ) = a * a := by
    refine LinearMap.ext fun x => Subtype.ext ?_
    obtain ⟨u, hu, hxu⟩ := hPrep x
    simp only [LinearMap.sub_apply, Module.End.mul_apply, LinearMap.neg_apply, map_neg,
      Submodule.coe_sub, Submodule.coe_neg, ha_apply, hδ_apply]
    rw [← hxu]
    simp only [S.grE_rstA2 _ hm1, S.grE_rstD2 _ hm1]
    have hQ := congrArg (slRestr n (M + 1) n) (S.gr_Q6 hX hu)
    rw [map_add] at hQ
    rw [hQ]
    abel
  -- `a` is nilpotent
  have hnil : IsNilpotent a := by
    refine ⟨n, ?_⟩
    have key : ∀ m (x : P) (i : Fin n), n ≤ (i : ℕ) + m → ((a ^ m) x : Fin n → K) i = 0 := by
      intro m
      induction m with
      | zero => intro x i hi; omega
      | succ m ih =>
        intro x i hi
        rw [pow_succ', Module.End.mul_apply, ha_apply, sl_restr_apply]
        split_ifs
        · exact S.two_vecMul_A (t := n - m) (fun l hl => ih x l (by omega)) i (by omega)
        · rfl
    refine LinearMap.ext fun x => Subtype.ext (funext fun i => ?_)
    rw [key n x i (by omega)]
    simp
  -- `δ` is diagonal
  have hδc : ∀ (x : P) (i : Fin n), ((δ x : P) : Fin n → K) i = S.d i * (x : Fin n → K) i := by
    intro x i
    obtain ⟨u, hu, hxu⟩ := hPrep x
    rw [hδ_apply, sl_restr_apply, ← hxu]
    simp only [sl_restr_apply, grD, vecMul_diagonal]
    split_ifs <;> simp_all <;> ring
  have haev : ∀ (q : K[X]) (x : P) (i : Fin n),
      ((Polynomial.aeval (-δ) q x : P) : Fin n → K) i = q.eval (-S.d i) * (x : Fin n → K) i := by
    intro q
    induction q using Polynomial.induction_on with
    | C c =>
      intro x i
      simp [Polynomial.aeval_C, Module.algebraMap_end_apply]
    | add p q hp hq =>
      intro x i
      rw [map_add, LinearMap.add_apply, Submodule.coe_add, Pi.add_apply, hp, hq,
        Polynomial.eval_add]
      ring
    | monomial m c ih =>
      intro x i
      rw [pow_succ, ← mul_assoc, map_mul, Module.End.mul_apply, ih, Polynomial.aeval_X,
        LinearMap.neg_apply, Submodule.coe_neg, Pi.neg_apply, hδc]
      simp only [Polynomial.eval_mul, Polynomial.eval_pow, Polynomial.eval_X, Polynomial.eval_C]
      ring
  set Sset : Finset K := Finset.univ.image (fun i : Fin n => -S.d i) with hSset
  have hS : Polynomial.aeval (-δ) (∏ μ ∈ Sset, (Polynomial.X - Polynomial.C μ)) = 0 := by
    refine LinearMap.ext fun x => Subtype.ext (funext fun i => ?_)
    have hmem : -S.d i ∈ Sset := by
      rw [hSset]
      exact Finset.mem_image_of_mem (fun i : Fin n => -S.d i) (Finset.mem_univ i)
    rw [haev, Polynomial.eval_prod,
      Finset.prod_eq_zero (s := Sset) (i := -S.d i) hmem (by simp)]
    simp
  have haa := sl_sq_eq_zero (-δ) a Sset hS hnil hrel
  -- apply to `f`
  set x0 : P := ⟨slRestr n (M + 1) n f, f, hf, rfl⟩ with hx0
  have hax0 : ((a x0 : P) : Fin n → K) = slRestr n (M + 1) n h := by
    rw [ha_apply, hx0]
    show slRestr n (M + 1) n (slRestr n (M + 1) n f ᵥ* S.A) = _
    rw [S.grE_rstA2 _ hm1]
    have h0 := S.grE_rst_zero hfh
    rw [map_sub, sub_eq_zero] at h0
    exact h0
  have h2 := congrArg (fun φ : Module.End K P => ((φ x0 : P) : Fin n → K)) haa
  simp only [Module.End.mul_apply, LinearMap.zero_apply, Submodule.coe_zero] at h2
  rw [ha_apply, hax0, S.grE_rstA2 _ hm1] at h2
  refine ⟨fun i hi => by simp [restrFrom, hi], fun i hi => ?_, S.two_annih_A hh.2.2⟩
  have := congrFun h2 i
  rw [sl_restr_apply, if_pos ⟨hi, i.isLt⟩] at this
  exact this

/-- The map `u ↦ u A` on rows (on the relevant stages). -/
def grE_LA : (Fin n → K) →ₗ[K] (Fin n → K) where
  toFun u := restrFrom S.s0 (u ᵥ* S.A)
  map_add' u v := by
    funext l; simp only [restrFrom, add_vecMul, Pi.add_apply]; split_ifs <;> simp
  map_smul' a u := by
    funext l; simp only [restrFrom, smul_vecMul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]
    split_ifs <;> simp

/-- **The kernel of `A` on `Q`** ([G10] Lemma 6): with `Y = R_(k+2)(s) ∩ G` and
`K₁ = {f ∈ R_(k+2)(s) : f A ∈ G}`, `A² = 0` on `Q ≅ R_(k+2)(s)/Y` gives
`dim R_(k+2)(s) + dim Y ≤ 2 dim K₁`, i.e. `dim Q ≤ 2 dim (K₁/Y)`. -/
theorem grE_quot_dim [CharZero K] {k s M : ℕ} (hX : S.grX k s = ⊥)
    (hsp : ∀ u ∈ S.grRows (k + 1) s, ∃ h ∈ S.grRows (k + 2) s, u - h ∈ S.grRows (k + 1) (M + 1)) :
    finrank K (S.grRows (k + 2) s) + finrank K ↥(S.grRows (k + 2) s ⊓ S.grRows (k + 1) (M + 1)) ≤
      2 * finrank K ↥(S.grRows (k + 2) s ⊓ (S.grRows (k + 1) (M + 1)).comap S.grE_LA) := by
  classical
  set R := S.grRows (k + 2) s with hR
  set G := S.grRows (k + 1) (M + 1) with hG
  set K1 := R ⊓ G.comap S.grE_LA with hK1
  have hLA : ∀ u, S.grE_LA u = restrFrom S.s0 (u ᵥ* S.A) := fun _ => rfl
  have f1 : ∀ v ∈ S.grRows (k + 1) s, slRestr n (M + 1) n v = 0 → v ∈ G := by
    intro v hv h0
    refine ⟨hv.1, fun i hi => ?_, hv.2.2⟩
    have := congrFun h0 i
    rwa [sl_restr_apply, if_pos ⟨hi, i.isLt⟩] at this
  have hRG : ∀ y ∈ R, y ∈ G → y ∈ K1 := by
    intro y hyR hyG
    refine ⟨hyR, ?_⟩
    show S.grE_LA y ∈ G
    rw [hLA]
    exact S.grC_rows_A (j := k + 1) ⟨hyR.1, hyG.2.1, hyR.2.2⟩
  let φ := (slRestr n (M + 1) n ∘ₗ S.grE_LA).domRestrict R
  let ψ := (slRestr (K := K) n (M + 1) n).domRestrict K1
  have hkerφ : (LinearMap.ker φ).map R.subtype = K1 := by
    ext v
    constructor
    · rintro ⟨x, hx, rfl⟩
      refine ⟨x.2, ?_⟩
      show S.grE_LA x ∈ G
      exact f1 _ (S.grC_rows_A (j := k + 1) x.2) hx
    · intro hv
      exact ⟨⟨v, hv.1⟩, S.grE_rst_zero hv.2, rfl⟩
  have hkerψ : (LinearMap.ker ψ).map K1.subtype = R ⊓ G := by
    ext v
    constructor
    · rintro ⟨x, hx, rfl⟩
      exact ⟨x.2.1, f1 _ (S.grE_rows_mono (by omega) le_rfl x.2.1) hx⟩
    · intro hv
      exact ⟨⟨v, hRG v hv.1 hv.2⟩, S.grE_rst_zero hv.2, rfl⟩
  have hrange : LinearMap.range φ ≤ LinearMap.range ψ := by
    rintro _ ⟨x, rfl⟩
    obtain ⟨h, hh, hg⟩ := hsp _ (S.grC_rows_A (j := k + 1) x.2)
    have hhK : h ∈ K1 := ⟨hh, S.grE_A_sq_zero hX hsp x.2 hh hg⟩
    refine ⟨⟨h, hhK⟩, ?_⟩
    have h0 := S.grE_rst_zero hg
    rw [map_sub, sub_eq_zero] at h0
    exact h0.symm
  have h1 := LinearMap.finrank_range_add_finrank_ker φ
  have h2 := LinearMap.finrank_range_add_finrank_ker ψ
  have h3 := Submodule.finrank_mono hrange
  have h4 := Submodule.finrank_map_subtype_eq R (LinearMap.ker φ)
  have h5 := Submodule.finrank_map_subtype_eq K1 (LinearMap.ker ψ)
  rw [hkerφ] at h4
  rw [hkerψ] at h5
  omega

/-! ## Seven rows ([G10] Lemma 6, [C10] Lemma 6') -/

open Classical in
/-- Exact count: `dim R_j(t)` is the number of jumps below `t`. -/
theorem grE_rows_count (j t : ℕ) :
    finrank K (S.grRows j t) = ((Finset.range t).filter (fun i => S.grJump j i)).card := by
  induction t with
  | zero =>
    have h0 : S.grRows j 0 = ⊥ := by
      rw [eq_bot_iff]
      intro u hu
      rw [Submodule.mem_bot]
      funext i
      exact hu.2.1 i (Nat.zero_le _)
    simp [h0]
  | succ t ih =>
    rw [Finset.range_add_one, Finset.filter_insert]
    have h1 := S.gr_rows_succ j t
    have h2 := Submodule.finrank_mono (S.grC_rows_le (j := j) (show t ≤ t + 1 by omega))
    by_cases hj : S.grJump j t
    · rw [if_pos hj, Finset.card_insert_of_notMem (by simp)]
      unfold grJump at hj
      omega
    · rw [if_neg hj]
      unfold grJump at hj
      omega

/-- `dim R_j(t) ≤ dim R_(j+1)(t) + (d_(j+1) - d_j)`. -/
theorem grE_rows_diff (j t : ℕ) :
    finrank K (S.grRows j t) ≤
      finrank K (S.grRows (j + 1) t) + (finrank K (S.F (j + 1)) - finrank K (S.F j)) := by
  classical
  let φ : S.grRows j t →ₗ[K] Module.Dual K (S.F (j + 1)) :=
    { toFun := fun u =>
        { toFun := fun x => (u : Fin n → K) ⬝ᵥ (x : Fin n → K)
          map_add' := fun x y => by simp [dotProduct_add]
          map_smul' := fun a x => by simp [dotProduct_smul] }
      map_add' := fun u v => by ext x; simp [add_dotProduct]
      map_smul' := fun a u => by ext x; simp [smul_dotProduct] }
  set Fj : Submodule K (S.F (j + 1)) := (S.F j).comap (S.F (j + 1)).subtype with hFj
  have hrange : LinearMap.range φ ≤ Fj.dualAnnihilator := by
    rintro _ ⟨u, rfl⟩
    rw [Submodule.mem_dualAnnihilator]
    intro x hx
    exact u.2.2.2 x hx
  have hker : (LinearMap.ker φ).map (S.grRows j t).subtype ≤ S.grRows (j + 1) t := by
    rintro _ ⟨u, hu, rfl⟩
    refine ⟨u.2.1, u.2.2.1, fun x hx => ?_⟩
    have := LinearMap.congr_fun hu ⟨x, hx⟩
    simpa [φ] using this
  have hFj : finrank K Fj = finrank K (S.F j) := by
    rw [← Submodule.finrank_map_subtype_eq (S.F (j + 1)) Fj, hFj, Submodule.map_comap_subtype,
      inf_eq_right.2 (S.F_mono j)]
  have h1 := LinearMap.finrank_range_add_finrank_ker φ
  have h2 := Submodule.finrank_mono hrange
  have h3 := Subspace.finrank_add_finrank_dualAnnihilator_eq Fj
  have h4 := Submodule.finrank_mono hker
  rw [Submodule.finrank_map_subtype_eq] at h4
  omega

/-- After the last beta: if no beta lies in `(M, s)`, every row of `R_(k+1)(s)` is a row of
`R_(k+2)(s)` modulo `G = R_(k+1)(M+1)` (the hypothesis `hsp` of `grE_A_sq_zero`). -/
theorem grE_hsp {k s M : ℕ} (hMs : M < s) (hnb : ∀ i, M < i → i < s → ¬ S.grBeta k i) :
    ∀ u ∈ S.grRows (k + 1) s, ∃ h ∈ S.grRows (k + 2) s, u - h ∈ S.grRows (k + 1) (M + 1) := by
  have key : ∀ t, M + 1 ≤ t → t ≤ s →
      ∀ u ∈ S.grRows (k + 1) t, ∃ h ∈ S.grRows (k + 2) t, u - h ∈ S.grRows (k + 1) (M + 1) := by
    intro t ht
    induction t, ht using Nat.le_induction with
    | base => intro _ u hu; exact ⟨0, zero_mem _, by simpa using hu⟩
    | succ t ht ih =>
      intro hts u hu
      by_cases hj : S.grJump (k + 1) t
      · have hr : S.grJump (k + 2) t := by
          by_contra hr
          exact hnb t (by omega) (by omega) ⟨hj, hr⟩
        obtain ⟨htn, w, hw, hwt⟩ := S.grE_exists_end hr
        set c : K := u ⟨t, htn⟩ / w ⟨t, htn⟩ with hc
        have hu' : u - c • w ∈ S.grRows (k + 1) t := by
          refine S.grE_mem_prev (sub_mem hu (Submodule.smul_mem _ _
            (S.grE_rows_mono (by omega) le_rfl hw))) fun h => ?_
          simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, hc]
          field_simp
          ring
        obtain ⟨h', hh', hg⟩ := ih (by omega) _ hu'
        refine ⟨h' + c • w, add_mem (S.grE_rows_mono le_rfl (by omega) hh')
          (Submodule.smul_mem _ _ hw), ?_⟩
        have : u - (h' + c • w) = u - c • w - h' := by abel
        rw [this]
        exact hg
      · rw [S.grC_nojump hj] at hu
        obtain ⟨h', hh', hg⟩ := ih (by omega) u hu
        exact ⟨h', S.grE_rows_mono le_rfl (by omega) hh', hg⟩
  exact key s (by omega) le_rfl

open Classical in
/-- `e0 ≤ 1` ([G10] Lemma 6, via (Q2)): with `X(M) = 0` and exactly one beta before `M`, at most one
rho lies before `M`. -/
theorem grE_e0_beta [CharZero K] {k M : ℕ} (hk : 2 ≤ k) (hkp : k + 3 ≤ S.p) (hX : S.grX k M = ⊥)
    (hβ : ∃! i : ℕ, i < M ∧ i < n ∧ S.grBeta k i) :
    ((Finset.range M).filter (fun i => S.grRho k i)).card ≤ 1 := by
  have h1 := S.gr_one_beta hk hkp hX hβ
  rw [S.grE_rows_count] at h1
  obtain ⟨b, ⟨hbM, hbn, hbβ⟩, -⟩ := hβ
  have hsub : insert b ((Finset.range M).filter (fun i => S.grRho k i)) ⊆
      (Finset.range M).filter (fun i => S.grJump (k + 1) i) := by
    intro i hi
    rw [Finset.mem_insert] at hi
    rcases hi with rfl | hi
    · simp only [Finset.mem_filter, Finset.mem_range]
      exact ⟨hbM, hbβ.1⟩
    · simp only [Finset.mem_filter] at hi ⊢
      exact ⟨hi.1, S.grE_jump_mono hi.2⟩
  have hnot : b ∉ (Finset.range M).filter (fun i => S.grRho k i) := by
    simp only [Finset.mem_filter, not_and]
    intro _ hr
    exact hbβ.2 hr
  have := Finset.card_le_card hsub
  rw [Finset.card_insert_of_notMem hnot] at this
  omega

open Classical in
/-- `e0 = 0` ([G10] Lemma 6, via (Q3)): with `X(M) = 0`, exactly one alpha and two betas before
`M`, no rho lies before `M`. -/
theorem grE_e0_alpha [CharZero K] {k M b1 b2 : ℕ} (hk : 5 ≤ k) (hkp : k + 3 ≤ S.p)
    (hX : S.grX k M = ⊥) (hα : ∃! i : ℕ, i < M ∧ i < n ∧ S.grAlpha k i)
    (h12 : b1 < b2) (h2M : b2 < M) (hb1 : S.grBeta k b1) (hb2 : S.grBeta k b2)
    (hβ3 : ∀ i j l : ℕ, i < j → j < l → l < M → l < n → S.grBeta k i → S.grBeta k j →
      ¬ S.grBeta k l) :
    ((Finset.range M).filter (fun i => S.grRho k i)).card = 0 := by
  have h1 := S.gr_one_alpha hk hkp hX hα hβ3
  rw [S.grE_rows_count] at h1
  obtain ⟨a, ⟨haM, han, haα⟩, -⟩ := hα
  have hsub : insert a (insert b1 (insert b2 ((Finset.range M).filter (fun i => S.grRho k i)))) ⊆
      (Finset.range M).filter (fun i => S.grJump k i) := by
    intro i hi
    simp only [Finset.mem_insert, Finset.mem_filter, Finset.mem_range] at hi ⊢
    rcases hi with rfl | rfl | rfl | hi
    · exact ⟨haM, haα.1⟩
    · exact ⟨by omega, S.grE_jump_mono hb1.1⟩
    · exact ⟨h2M, S.grE_jump_mono hb2.1⟩
    · exact ⟨hi.1, S.grE_jump_mono (S.grE_jump_mono hi.2)⟩
  have hn2 : b2 ∉ (Finset.range M).filter (fun i => S.grRho k i) := by
    simp only [Finset.mem_filter, not_and]; intro _ hr; exact hb2.2 hr
  have hn1 : b1 ∉ insert b2 ((Finset.range M).filter (fun i => S.grRho k i)) := by
    simp only [Finset.mem_insert, Finset.mem_filter, not_or, not_and]
    exact ⟨by omega, fun _ hr => hb1.2 hr⟩
  have hna : a ∉ insert b1 (insert b2 ((Finset.range M).filter (fun i => S.grRho k i))) := by
    simp only [Finset.mem_insert, Finset.mem_filter, not_or, not_and]
    refine ⟨fun h => ?_, fun h => ?_, fun _ hr => haα.2 (S.grE_jump_mono hr)⟩
    · subst h; exact haα.2 hb1.1
    · subst h; exact haα.2 hb2.1
  have := Finset.card_le_card hsub
  rw [Finset.card_insert_of_notMem hna, Finset.card_insert_of_notMem hn1,
    Finset.card_insert_of_notMem hn2] at this
  omega

/-- `A² ≡ 0` and **`A D ≡ D A` on `Q`** (rows modulo `R_k(M+1)`): for `f ∈ R_(k+2)(s)`,
`f A A ∈ R_k(M+1)` and `f D A - f A D ∈ R_k(M+1)` (from `grE_A_sq_zero` and (Q6)). -/
theorem grE_AD_comm [CharZero K] {k s M : ℕ} (hX : S.grX k s = ⊥)
    (hsp : ∀ u ∈ S.grRows (k + 1) s, ∃ h ∈ S.grRows (k + 2) s, u - h ∈ S.grRows (k + 1) (M + 1))
    {f : Fin n → K} (hf : f ∈ S.grRows (k + 2) s) :
    restrFrom S.s0 (restrFrom S.s0 (f ᵥ* S.A) ᵥ* S.A) ∈ S.grRows k (M + 1) ∧
      restrFrom S.s0 (restrFrom S.s0 (f ᵥ* S.grD) ᵥ* S.A) -
        restrFrom S.s0 (restrFrom S.s0 (f ᵥ* S.A) ᵥ* S.grD) ∈ S.grRows k (M + 1) := by
  have hLA : ∀ u, S.grE_LA u = restrFrom S.s0 (u ᵥ* S.A) := fun _ => rfl
  obtain ⟨h, hh, hg⟩ := hsp _ (S.grC_rows_A (j := k + 1) hf)
  have h1 := S.grE_A_sq_zero hX hsp hf hh hg
  have h2 : restrFrom S.s0 ((restrFrom S.s0 (f ᵥ* S.A) - h) ᵥ* S.A) ∈ S.grRows k (M + 1) :=
    S.grC_rows_A (j := k) hg
  have hAA : restrFrom S.s0 (restrFrom S.s0 (f ᵥ* S.A) ᵥ* S.A) ∈ S.grRows k (M + 1) := by
    have h3 := add_mem h2 (S.grE_rows_mono (by omega) le_rfl h1)
    rw [← hLA, ← hLA, ← hLA, ← map_add, sub_add_cancel] at h3
    exact h3
  refine ⟨hAA, ?_⟩
  have hQ := S.gr_Q6 hX hf
  rw [hQ, add_sub_cancel_left]
  exact hAA

/-- Equality in `grE_rows_diff` at `t = n`: `dim R_j(n) = dim R_(j+1)(n) + (d_(j+1) - d_j)`. -/
theorem grE_rows_diff_n (j : ℕ) :
    finrank K (S.grRows (j + 1) n) + (finrank K (S.F (j + 1)) - finrank K (S.F j)) ≤
      finrank K (S.grRows j n) := by
  classical
  let φ : S.grRows j n →ₗ[K] Module.Dual K (S.F (j + 1)) :=
    { toFun := fun u =>
        { toFun := fun x => (u : Fin n → K) ⬝ᵥ (x : Fin n → K)
          map_add' := fun x y => by simp [dotProduct_add]
          map_smul' := fun a x => by simp [dotProduct_smul] }
      map_add' := fun u v => by ext x; simp [add_dotProduct]
      map_smul' := fun a u => by ext x; simp [smul_dotProduct] }
  set Fj : Submodule K (S.F (j + 1)) := (S.F j).comap (S.F (j + 1)).subtype with hFj
  have hrange : Fj.dualAnnihilator ≤ LinearMap.range φ := by
    intro ℓ hℓ
    rw [Submodule.mem_dualAnnihilator] at hℓ
    obtain ⟨ℓ', hℓ'⟩ := LinearMap.exists_extend (K := K) (p := S.F (j + 1)) ℓ
    let u : Fin n → K := fun i => if (i : ℕ) < S.s0 then 0 else ℓ' (Pi.single i 1)
    have hux : ∀ (x : Fin n → K) (hx : x ∈ S.F (j + 1)), u ⬝ᵥ x = ℓ ⟨x, hx⟩ := by
      intro x hx
      have hx0 := S.F_irrel _ x hx
      have hdecomp : x = ∑ i, x i • (Pi.single i (1 : K) : Fin n → K) := by
        funext l
        simp [Finset.sum_apply, Pi.single_apply]
      have : ℓ ⟨x, hx⟩ = ℓ' x := by
        rw [← hℓ']
        rfl
      rw [this]
      conv_rhs => rw [hdecomp]
      rw [map_sum]
      simp only [dotProduct, u, map_smul, smul_eq_mul]
      refine Finset.sum_congr rfl fun i _ => ?_
      split_ifs with h
      · rw [hx0 i h]; ring
      · ring
    refine ⟨⟨u, fun i hi => by simp [u, hi], fun i hi => absurd i.isLt (by omega),
      fun x hx => ?_⟩, ?_⟩
    · rw [hux x (S.F_mono j hx)]
      exact hℓ ⟨x, S.F_mono j hx⟩ hx
    · ext x
      exact hux x.1 x.2
  have hker : S.grRows (j + 1) n ≤ (LinearMap.ker φ).map (S.grRows j n).subtype := by
    intro u hu
    refine ⟨⟨u, S.grE_rows_mono (by omega) le_rfl hu⟩, ?_, rfl⟩
    simp only [SetLike.mem_coe, LinearMap.mem_ker]
    ext x
    exact hu.2.2 x.1 x.2
  have hFj' : finrank K Fj = finrank K (S.F j) := by
    rw [← Submodule.finrank_map_subtype_eq (S.F (j + 1)) Fj, hFj, Submodule.map_comap_subtype,
      inf_eq_right.2 (S.F_mono j)]
  have h1 := LinearMap.finrank_range_add_finrank_ker φ
  have h2 := Submodule.finrank_mono hrange
  have h3 := Subspace.finrank_add_finrank_dualAnnihilator_eq Fj
  have h4 := Submodule.finrank_mono hker
  rw [Submodule.finrank_map_subtype_eq] at h4
  omega

/-- **`e0 = 1`** ([G10] Lemma 6): if a rho `ρ0` ends at `i0 < M` with `dim R_(k+1)(i0) ≤ 1` and
`dim G ≤ 3` (`G = R_(k+1)(M+1)`), then `K₁ = {f ∈ R_(k+2)(s) : f A ∈ G}` has dimension `≤ 2`
(no `f` has `f A = ρ0`). -/
theorem grE_e0_one [CharZero K] {k s M i0 : ℕ} (hk : 5 ≤ k) (hX : S.grX k s = ⊥) (hMs : M < s)
    (hi0 : i0 < M) (hin : i0 < n) {ρ0 : Fin n → K} (hρ : ρ0 ∈ S.grRows (k + 2) (i0 + 1))
    (hρi : ρ0 ⟨i0, hin⟩ ≠ 0) (hcnt : finrank K (S.grRows (k + 1) i0) ≤ 1)
    (hG : finrank K (S.grRows (k + 1) (M + 1)) ≤ 3) :
    finrank K ↥(S.grRows (k + 2) s ⊓ (S.grRows (k + 1) (M + 1)).comap S.grE_LA) ≤ 2 := by
  classical
  by_contra hcon
  push_neg at hcon
  set G := S.grRows (k + 1) (M + 1) with hGdef
  set K1 := S.grRows (k + 2) s ⊓ G.comap S.grE_LA with hK1
  have hρ0 : ρ0 ≠ 0 := fun h => hρi (by rw [h]; rfl)
  obtain ⟨hD, -, -, -⟩ := S.grE_rho_form (k := k) (s := s) (by omega) hX (by omega) hin hρ hρ0 hcnt
  set ξ := S.d ⟨i0, hin⟩ with hξ
  let φ := S.grE_LA.domRestrict K1
  have hker : LinearMap.ker φ = ⊥ := by
    rw [eq_bot_iff]
    intro u hu
    rw [LinearMap.mem_ker] at hu
    rw [Submodule.mem_bot]
    exact Subtype.ext (S.gr_inj_A (by omega) hX (S.grE_rows_mono (by omega) le_rfl u.2.1) hu)
  have hrange : LinearMap.range φ ≤ G := by
    rintro _ ⟨u, rfl⟩
    exact u.2.2
  have hfr := LinearMap.finrank_range_add_finrank_ker φ
  rw [hker, finrank_bot, add_zero] at hfr
  have heq : LinearMap.range φ = G := Submodule.eq_of_le_of_finrank_le hrange (by omega)
  have hρG : ρ0 ∈ G := S.grE_rows_mono (by omega) (by omega) hρ
  rw [← heq] at hρG
  obtain ⟨f, hf⟩ := hρG
  have hfA : restrFrom S.s0 ((f : Fin n → K) ᵥ* S.A) = ρ0 := hf
  have hfs : (f : Fin n → K) ∈ S.grRows (k + 2) s := f.2.1
  -- (Q6) for `f`: `(f D - ξ f - ρ0) A = 0`
  have hQ := S.gr_Q6 hX hfs
  rw [hfA, hD] at hQ
  set v : Fin n → K := restrFrom S.s0 ((f : Fin n → K) ᵥ* S.grD) - ξ • (f : Fin n → K) - ρ0
    with hv
  have hvA : restrFrom S.s0 (v ᵥ* S.A) = 0 := by
    have hlin := S.grE_restr_lin S.A (restrFrom S.s0 ((f : Fin n → K) ᵥ* S.grD)) f ρ0 ξ 1
    rw [one_smul] at hlin
    rw [hv, hlin, hQ, hfA]
    funext l
    simp only [restrFrom, Pi.sub_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul,
      smul_vecMul, Pi.zero_apply]
    split_ifs <;> ring
  have hvs : v ∈ S.grRows (k + 1) s :=
    sub_mem (sub_mem (S.grC_rows_D (j := k + 1) hfs) (Submodule.smul_mem _ _
      (S.grE_rows_mono (by omega) le_rfl hfs))) (S.grE_rows_mono (by omega) (by omega) hρ)
  have hv0 := S.gr_inj_A (by omega) hX hvs hvA
  have he := congrFun hv0 ⟨i0, hin⟩
  have hi0s : ¬ i0 < S.s0 := fun h => hρi (hρ.1 _ h)
  simp only [hv, Pi.sub_apply, Pi.smul_apply, smul_eq_mul, restrFrom, if_neg hi0s, grD,
    vecMul_diagonal, Pi.zero_apply] at he
  rw [← hξ] at he
  exact hρi (by linear_combination -he)

/-- **`e0 = 0`** ([G10] Lemma 6, (4.1)–(4.3); to be proved): no rho before `M`, `dim G ≤ 2`,
`dim R_k(M+1) ≤ 4`, no alpha or beta in `(M, s)` and `X(s) = 0` give `dim R_(k+2)(s) ≤ 3`.
Plan: `grE_quot_dim` gives `dim K₁ = 2`, `K₁ A = G` if `dim R_(k+2)(s) ≥ 3`; then `G ∩ G A = 0`,
`R_k(M+1) = G ⊕ G A`, and (4.1), (4.2) with the entries at `e`, `e'` exclude a fourth row. -/
theorem grE_e0_zero [CharZero K] {k s M : ℕ} (hk : 5 ≤ k) (hX : S.grX k s = ⊥) (hMs : M < s)
    (hnab : ∀ i, M < i → i < s → ¬ S.grAlpha k i ∧ ¬ S.grBeta k i)
    (hY : S.grRows (k + 2) (M + 1) = ⊥) (hG : finrank K (S.grRows (k + 1) (M + 1)) ≤ 2)
    (hRk : finrank K (S.grRows k (M + 1)) ≤ 4) : finrank K (S.grRows (k + 2) s) ≤ 3 := by
  sorry

open Classical in
/-- **The core of [G10] Lemma 6** (to be proved): under the hypotheses of `gr_L6`, at most three
rho stages lie before `s`. Plan: `M` = last alpha/beta; `X(M) = 0`; `e0 = #rho < M ≤ 1`
(`grE_e0_beta`, `grE_e0_alpha`; needs exactly two alpha and two beta, i.e. equality in
`grE_rows_diff` at `t = n`); `e0 = 1`: `grE_e0_one` + `grE_quot_dim` + `grE_hsp`; `e0 = 0`:
`grE_e0_zero`; finally `grE_rows_count (k+2) s`. -/
theorem grE_rho_three [CharZero K] {k s : ℕ} (hk : 5 ≤ k) (hkp : k + 6 ≤ S.p)
    (h1 : finrank K (S.F (k + 1)) = finrank K (S.F k) + 2)
    (h2 : finrank K (S.F (k + 2)) = finrank K (S.F (k + 1)) + 2)
    (hα : ∀ i : ℕ, i < n → S.grAlpha k i → i < s) (hβ : ∀ i : ℕ, i < n → S.grBeta k i → i < s)
    (hX : S.grX k s = ⊥) : ((Finset.range s).filter (fun i => S.grRho k i)).card ≤ 3 := by
  classical
  -- exact counts of alpha and beta stages
  have hAn : ((Finset.range n).filter (fun i => S.grAlpha k i)).card = 2 := by
    have e1 := S.grE_rows_count k n
    have e2 := S.grE_rows_count (k + 1) n
    have d1 := S.grE_rows_diff k n
    have d2 := S.grE_rows_diff_n k
    have hsub2 : (Finset.range n).filter (fun i => S.grJump (k + 1) i) ⊆
        (Finset.range n).filter (fun i => S.grJump k i) := by
      intro i hi
      simp only [Finset.mem_filter] at hi ⊢
      exact ⟨hi.1, S.grE_jump_mono hi.2⟩
    have heq : (Finset.range n).filter (fun i => S.grAlpha k i) =
        ((Finset.range n).filter (fun i => S.grJump k i)) \
          ((Finset.range n).filter (fun i => S.grJump (k + 1) i)) := by
      ext i
      simp only [Finset.mem_filter, Finset.mem_sdiff, Finset.mem_range]
      constructor
      · rintro ⟨h1, h2, h3⟩
        exact ⟨⟨h1, h2⟩, fun h => h3 h.2⟩
      · rintro ⟨⟨h1, h2⟩, h3⟩
        exact ⟨h1, h2, fun h => h3 ⟨h1, h⟩⟩
    rw [heq, Finset.card_sdiff_of_subset hsub2]
    omega
  have hBn : ((Finset.range n).filter (fun i => S.grBeta k i)).card = 2 := by
    have e1 := S.grE_rows_count (k + 1) n
    have e2 := S.grE_rows_count (k + 2) n
    have d1 : finrank K (S.grRows (k + 1) n) ≤ finrank K (S.grRows (k + 2) n) +
        (finrank K (S.F (k + 2)) - finrank K (S.F (k + 1))) := S.grE_rows_diff (k + 1) n
    have d2 : finrank K (S.grRows (k + 2) n) + (finrank K (S.F (k + 2)) - finrank K (S.F (k + 1))) ≤
        finrank K (S.grRows (k + 1) n) := S.grE_rows_diff_n (k + 1)
    have hsub2 : (Finset.range n).filter (fun i => S.grJump (k + 2) i) ⊆
        (Finset.range n).filter (fun i => S.grJump (k + 1) i) := by
      intro i hi
      simp only [Finset.mem_filter] at hi ⊢
      exact ⟨hi.1, S.grE_jump_mono hi.2⟩
    have heq : (Finset.range n).filter (fun i => S.grBeta k i) =
        ((Finset.range n).filter (fun i => S.grJump (k + 1) i)) \
          ((Finset.range n).filter (fun i => S.grJump (k + 2) i)) := by
      ext i
      simp only [Finset.mem_filter, Finset.mem_sdiff, Finset.mem_range]
      constructor
      · rintro ⟨h1, h2, h3⟩
        exact ⟨⟨h1, h2⟩, fun h => h3 h.2⟩
      · rintro ⟨⟨h1, h2⟩, h3⟩
        exact ⟨h1, h2, fun h => h3 ⟨h1, h⟩⟩
    rw [heq, Finset.card_sdiff_of_subset hsub2]
    omega
  set Aset := (Finset.range n).filter (fun i => S.grAlpha k i) with hAset
  set Bset := (Finset.range n).filter (fun i => S.grBeta k i) with hBset
  have hAs : ∀ i ∈ Aset, i < s ∧ i < n ∧ S.grAlpha k i := by
    intro i hi
    simp only [hAset, Finset.mem_filter, Finset.mem_range] at hi
    exact ⟨hα i hi.1 hi.2, hi.1, hi.2⟩
  have hBs : ∀ i ∈ Bset, i < s ∧ i < n ∧ S.grBeta k i := by
    intro i hi
    simp only [hBset, Finset.mem_filter, Finset.mem_range] at hi
    exact ⟨hβ i hi.1 hi.2, hi.1, hi.2⟩
  have hAmem : ∀ i, i < n → S.grAlpha k i → i ∈ Aset := fun i h1 h2 => by
    simp [hAset, h1, h2]
  have hBmem : ∀ i, i < n → S.grBeta k i → i ∈ Bset := fun i h1 h2 => by
    simp [hBset, h1, h2]
  have hSne : (Aset ∪ Bset).Nonempty := by
    rw [← Finset.card_pos]
    have := Finset.card_le_card (Finset.subset_union_left (s₁ := Aset) (s₂ := Bset))
    omega
  set M := (Aset ∪ Bset).max' hSne with hM
  have hMmem : M ∈ Aset ∪ Bset := Finset.max'_mem _ _
  have hMle : ∀ i ∈ Aset ∪ Bset, i ≤ M := fun i hi => Finset.le_max' _ i hi
  have hMs : M < s := by
    rcases Finset.mem_union.1 hMmem with h | h
    · exact (hAs M h).1
    · exact (hBs M h).1
  have hXM : S.grX k M = ⊥ := by
    rw [eq_bot_iff]
    intro u hu
    have hu' : u ∈ S.grX k s := ⟨S.grE_rows_mono le_rfl hMs.le hu.1, hu.2⟩
    rw [hX] at hu'
    exact hu'
  have hnab : ∀ i, M < i → i < s → ¬ S.grAlpha k i ∧ ¬ S.grBeta k i := by
    intro i hMi his
    refine ⟨fun ha => ?_, fun hb => ?_⟩
    · have := hMle i (Finset.mem_union_left _ (hAmem i (S.grE_jump_lt ha.1) ha))
      omega
    · have := hMle i (Finset.mem_union_right _ (hBmem i (S.grE_jump_lt hb.1) hb))
      omega
  have hMnr : ¬ S.grRho k M := by
    intro hr
    rcases Finset.mem_union.1 hMmem with h | h
    · exact (hAs M h).2.2.2 (S.grE_jump_mono hr)
    · exact (hBs M h).2.2.2 hr
  -- the final count
  have hfin : ((Finset.range s).filter (fun i => S.grRho k i)).card =
      finrank K (S.grRows (k + 2) s) := by
    rw [S.grE_rows_count]
    rfl
  rw [hfin]
  -- jumps below `M + 1`
  have hjk1 : ∀ i, i < M + 1 → S.grJump (k + 1) i →
      i ∈ Bset ∪ (Finset.range M).filter (fun i => S.grRho k i) := by
    intro i hi hj
    by_cases hr : S.grJump (k + 2) i
    · refine Finset.mem_union_right _ ?_
      simp only [Finset.mem_filter, Finset.mem_range]
      refine ⟨?_, hr⟩
      rcases Nat.lt_or_ge i M with h | h
      · exact h
      · exact absurd (show i = M by omega ▸ hr) hMnr
    · exact Finset.mem_union_left _ (hBmem i (S.grE_jump_lt hj) ⟨hj, hr⟩)
  -- the case `e0 = 0`
  have finish0 : ((Finset.range M).filter (fun i => S.grRho k i)).card = 0 →
      finrank K (S.grRows (k + 2) s) ≤ 3 := by
    intro he0
    have hE : (Finset.range M).filter (fun i => S.grRho k i) = ∅ := Finset.card_eq_zero.1 he0
    refine S.grE_e0_zero hk hX hMs hnab ?_ ?_ ?_
    · have := S.grE_rows_le_card (j := k + 2) (t := M + 1) ∅ fun i hi hj => by
        rcases Nat.lt_or_ge i M with h | h
        · have : i ∈ (Finset.range M).filter (fun i => S.grRho k i) := by
            simp only [Finset.mem_filter, Finset.mem_range]; exact ⟨h, hj⟩
          rw [hE] at this
          exact this
        · exact absurd (show i = M by omega ▸ hj) hMnr
      simpa using this
    · have := S.grE_rows_le_card (j := k + 1) (t := M + 1) _ hjk1
      rw [hE, Finset.union_empty] at this
      omega
    · have := S.grE_rows_le_card (j := k) (t := M + 1) (Aset ∪ (Bset ∪ ∅)) fun i hi hj => by
        by_cases h1' : S.grJump (k + 1) i
        · have := hjk1 i hi h1'
          rw [hE] at this
          exact Finset.mem_union_right _ this
        · exact Finset.mem_union_left _ (hAmem i (S.grE_jump_lt hj) ⟨hj, h1'⟩)
      have := this.trans (Finset.card_union_le _ _)
      simp only [Finset.union_empty] at this
      omega
  have hAB : ∀ i, S.grAlpha k i → ¬ S.grBeta k i := fun i ha hb => ha.2 hb.1
  rcases Finset.mem_union.1 hMmem with hMA | hMB
  · -- `M` is an alpha: `e0 = 0`
    obtain ⟨hMs', hMn, hMα⟩ := hAs M hMA
    apply finish0
    obtain ⟨a, ha⟩ := Finset.card_eq_one.1 (show (Aset.erase M).card = 1 by
      rw [Finset.card_erase_of_mem hMA, hAn])
    have haA : a ∈ Aset.erase M := by rw [ha]; exact Finset.mem_singleton_self a
    have haM : a < M := by
      have h1 := hMle a (Finset.mem_union_left _ (Finset.mem_of_mem_erase haA))
      have h2 := Finset.ne_of_mem_erase haA
      omega
    have hA1 : ∃! i : ℕ, i < M ∧ i < n ∧ S.grAlpha k i := by
      obtain ⟨-, han, haα⟩ := hAs a (Finset.mem_of_mem_erase haA)
      refine ⟨a, ⟨haM, han, haα⟩, fun i hi => ?_⟩
      have : i ∈ Aset.erase M := Finset.mem_erase.2 ⟨by omega, hAmem i hi.2.1 hi.2.2⟩
      rw [ha] at this
      exact Finset.mem_singleton.1 this
    obtain ⟨x, y, hxy, hBxy⟩ := Finset.card_eq_two.1 hBn
    have hxB : x ∈ Bset := by rw [hBxy]; simp
    have hyB : y ∈ Bset := by rw [hBxy]; simp
    have hxM : x < M := by
      have h1 := hMle x (Finset.mem_union_right _ hxB)
      have h2 : x ≠ M := fun h => hAB M hMα (h ▸ (hBs x hxB).2.2)
      omega
    have hyM : y < M := by
      have h1 := hMle y (Finset.mem_union_right _ hyB)
      have h2 : y ≠ M := fun h => hAB M hMα (h ▸ (hBs y hyB).2.2)
      omega
    have hβ3 : ∀ i j l : ℕ, i < j → j < l → l < M → l < n → S.grBeta k i → S.grBeta k j →
        ¬ S.grBeta k l := by
      intro i j l hij hjl hlM hln hbi hbj hbl
      have hsub : ({i, j, l} : Finset ℕ) ⊆ Bset := by
        intro t ht
        simp only [Finset.mem_insert, Finset.mem_singleton] at ht
        rcases ht with rfl | rfl | rfl
        · exact hBmem _ (by omega) hbi
        · exact hBmem _ (by omega) hbj
        · exact hBmem _ hln hbl
      have := Finset.card_le_card hsub
      rw [Finset.card_insert_of_notMem (by simp; omega), Finset.card_insert_of_notMem (by simp; omega),
        Finset.card_singleton] at this
      omega
    rcases lt_or_gt_of_ne hxy with h | h
    · exact S.grE_e0_alpha hk (by omega) hXM hA1 h hyM (hBs x hxB).2.2 (hBs y hyB).2.2 hβ3
    · exact S.grE_e0_alpha hk (by omega) hXM hA1 h hxM (hBs y hyB).2.2 (hBs x hxB).2.2 hβ3
  · -- `M` is a beta
    obtain ⟨hMs', hMn, hMβ⟩ := hBs M hMB
    obtain ⟨b, hb⟩ := Finset.card_eq_one.1 (show (Bset.erase M).card = 1 by
      rw [Finset.card_erase_of_mem hMB, hBn])
    have hbB : b ∈ Bset.erase M := by rw [hb]; exact Finset.mem_singleton_self b
    have hbM : b < M := by
      have h1 := hMle b (Finset.mem_union_right _ (Finset.mem_of_mem_erase hbB))
      have h2 := Finset.ne_of_mem_erase hbB
      omega
    have hB1 : ∃! i : ℕ, i < M ∧ i < n ∧ S.grBeta k i := by
      obtain ⟨-, hbn, hbβ⟩ := hBs b (Finset.mem_of_mem_erase hbB)
      refine ⟨b, ⟨hbM, hbn, hbβ⟩, fun i hi => ?_⟩
      have : i ∈ Bset.erase M := Finset.mem_erase.2 ⟨by omega, hBmem i hi.2.1 hi.2.2⟩
      rw [hb] at this
      exact Finset.mem_singleton.1 this
    have he0 := S.grE_e0_beta (by omega) (by omega) hXM hB1
    rcases Nat.lt_or_ge ((Finset.range M).filter (fun i => S.grRho k i)).card 1 with h0 | h0
    · exact finish0 (by omega)
    · obtain ⟨i0, hi0⟩ := Finset.card_eq_one.1 (show
        ((Finset.range M).filter (fun i => S.grRho k i)).card = 1 by omega)
      have hi0mem : i0 ∈ (Finset.range M).filter (fun i => S.grRho k i) := by
        rw [hi0]; exact Finset.mem_singleton_self i0
      simp only [Finset.mem_filter, Finset.mem_range] at hi0mem
      obtain ⟨hi0M, hi0ρ⟩ := hi0mem
      obtain ⟨hi0n, ρ0, hρ0, hρ0i⟩ := S.grE_exists_end hi0ρ
      have hcnt : finrank K (S.grRows (k + 1) i0) ≤ 1 := by
        refine (S.grE_rows_le_card {b} fun i hi hj => ?_).trans (by simp)
        have := hjk1 i (by omega) hj
        rw [hi0] at this
        rcases Finset.mem_union.1 this with h | h
        · have : i ∈ Bset.erase M := Finset.mem_erase.2 ⟨by omega, h⟩
          rwa [hb] at this
        · rw [Finset.mem_singleton] at h
          omega
      have hG : finrank K (S.grRows (k + 1) (M + 1)) ≤ 3 := by
        have := S.grE_rows_le_card (j := k + 1) (t := M + 1) _ hjk1
        rw [hi0] at this
        have h2 := Finset.card_union_le Bset {i0}
        rw [Finset.card_singleton] at h2
        omega
      have hK1 := S.grE_e0_one hk hX hMs hi0M hi0n hρ0 hρ0i hcnt hG
      have hsp := S.grE_hsp hMs (fun i h1 h2 => (hnab i h1 h2).2)
      have hq := S.grE_quot_dim hX hsp
      have hY : 1 ≤ finrank K ↥(S.grRows (k + 2) s ⊓ S.grRows (k + 1) (M + 1)) := by
        have hρ00 : ρ0 ≠ 0 := fun h => hρ0i (by rw [h]; rfl)
        have hmem : ρ0 ∈ S.grRows (k + 2) s ⊓ S.grRows (k + 1) (M + 1) :=
          ⟨S.grE_rows_mono le_rfl (by omega) hρ0, S.grE_rows_mono (by omega) (by omega) hρ0⟩
        have := Submodule.finrank_mono ((Submodule.span_singleton_le_iff_mem _ _).2 hmem)
        rwa [finrank_span_singleton hρ00] at this
      omega

/-- [G10] Lemma 6: with two alpha and two beta, all before `s`, and `X(s) = 0`, at most seven rows. -/
theorem gr_L6 [CharZero K] {k s : ℕ} (hk : 5 ≤ k) (hkp : k + 6 ≤ S.p)
    (h1 : finrank K (S.F (k + 1)) = finrank K (S.F k) + 2)
    (h2 : finrank K (S.F (k + 2)) = finrank K (S.F (k + 1)) + 2)
    (hα : ∀ i : ℕ, i < n → S.grAlpha k i → i < s) (hβ : ∀ i : ℕ, i < n → S.grBeta k i → i < s)
    (hX : S.grX k s = ⊥) : finrank K (S.grRows k s) ≤ 7 := by
  classical
  -- alpha and beta counts
  have hcA : ((Finset.range s).filter (fun i => S.grAlpha k i)).card ≤ 2 := by
    have e1 := S.grE_rows_count k s
    have e2 := S.grE_rows_count (k + 1) s
    have d1 := S.grE_rows_diff k s
    have hsub : (Finset.range s).filter (fun i => S.grAlpha k i) ⊆
        ((Finset.range s).filter (fun i => S.grJump k i)) \
          ((Finset.range s).filter (fun i => S.grJump (k + 1) i)) := by
      intro i hi
      simp only [Finset.mem_filter, Finset.mem_sdiff, Finset.mem_range] at hi ⊢
      exact ⟨⟨hi.1, hi.2.1⟩, fun h => hi.2.2 h.2⟩
    have hsub2 : (Finset.range s).filter (fun i => S.grJump (k + 1) i) ⊆
        (Finset.range s).filter (fun i => S.grJump k i) := by
      intro i hi
      simp only [Finset.mem_filter] at hi ⊢
      exact ⟨hi.1, S.grE_jump_mono hi.2⟩
    have := Finset.card_le_card hsub
    rw [Finset.card_sdiff_of_subset hsub2] at this
    omega
  have hcB : ((Finset.range s).filter (fun i => S.grBeta k i)).card ≤ 2 := by
    have e1 := S.grE_rows_count (k + 1) s
    have e2 := S.grE_rows_count (k + 2) s
    have d1 : finrank K (S.grRows (k + 1) s) ≤ finrank K (S.grRows (k + 2) s) +
        (finrank K (S.F (k + 2)) - finrank K (S.F (k + 1))) := S.grE_rows_diff (k + 1) s
    have hsub : (Finset.range s).filter (fun i => S.grBeta k i) ⊆
        ((Finset.range s).filter (fun i => S.grJump (k + 1) i)) \
          ((Finset.range s).filter (fun i => S.grJump (k + 2) i)) := by
      intro i hi
      simp only [Finset.mem_filter, Finset.mem_sdiff, Finset.mem_range] at hi ⊢
      exact ⟨⟨hi.1, hi.2.1⟩, fun h => hi.2.2 h.2⟩
    have hsub2 : (Finset.range s).filter (fun i => S.grJump (k + 2) i) ⊆
        (Finset.range s).filter (fun i => S.grJump (k + 1) i) := by
      intro i hi
      simp only [Finset.mem_filter] at hi ⊢
      exact ⟨hi.1, S.grE_jump_mono hi.2⟩
    have := Finset.card_le_card hsub
    rw [Finset.card_sdiff_of_subset hsub2] at this
    omega
  have hcR := S.grE_rho_three hk hkp h1 h2 hα hβ hX
  rw [S.grE_rows_count k s]
  have hsub : (Finset.range s).filter (fun i => S.grJump k i) ⊆
      ((Finset.range s).filter (fun i => S.grAlpha k i) ∪
        (Finset.range s).filter (fun i => S.grBeta k i)) ∪
        (Finset.range s).filter (fun i => S.grRho k i) := by
    intro i hi
    simp only [Finset.mem_filter, Finset.mem_union] at hi ⊢
    by_cases h1' : S.grJump (k + 1) i
    · by_cases h2' : S.grJump (k + 2) i
      · exact Or.inr ⟨hi.1, h2'⟩
      · exact Or.inl (Or.inr ⟨hi.1, h1', h2'⟩)
    · exact Or.inl (Or.inl ⟨hi.1, hi.2, h1'⟩)
  have := (Finset.card_le_card hsub).trans ((Finset.card_union_le _ _).trans
    (Nat.add_le_add_right (Finset.card_union_le _ _) _))
  omega

/-- [G10] Lemma 6, normal form: with seven rows, either some rows act as nonzero multiples of
`f ↦ f(ξ)` and `f ↦ (J f)(ξ)`, `ξ ≠ 0` (case `e0 = 1`), or there are rows `f₁, f₂, f₃ ∈ R_(k+2)(s)`,
`l, l' ∈ R_(k+1)(s)` with (4.3) of [G10] (case `e0 = 0`, `q = 3`), as rows on the relevant stages. -/
theorem gr_L6_form [CharZero K] {k s : ℕ} (hk : 5 ≤ k) (hkp : k + 6 ≤ S.p)
    (h1 : finrank K (S.F (k + 1)) = finrank K (S.F k) + 2)
    (h2 : finrank K (S.F (k + 2)) = finrank K (S.F (k + 1)) + 2)
    (hα : ∀ i : ℕ, i < n → S.grAlpha k i → i < s) (hβ : ∀ i : ℕ, i < n → S.grBeta k i → i < s)
    (hX : S.grX k s = ⊥) (h7 : finrank K (S.grRows k s) = 7) :
    (∃ (ξ κ κ' : K) (r g : Fin n → K), ξ ≠ 0 ∧ κ ≠ 0 ∧ κ' ≠ 0 ∧
        r ∈ S.grRows k s ∧ g ∈ S.grRows k s ∧
        ∀ f ∈ grV (K := K) k, S.grAct r f = κ * f.eval ξ ∧
          S.grAct g f = κ' * (RK.polyJ f).eval ξ) ∨
    (∃ (f₁ f₂ f₃ l l' : Fin n → K) (x x' b v : K), x ≠ x' ∧ b ≠ 0 ∧
        f₁ ∈ S.grRows (k + 2) s ∧ f₂ ∈ S.grRows (k + 2) s ∧ f₃ ∈ S.grRows (k + 2) s ∧
        l ∈ S.grRows (k + 1) s ∧ l' ∈ S.grRows (k + 1) s ∧
        restrFrom S.s0 (f₁ ᵥ* S.A) = l ∧ restrFrom S.s0 (f₂ ᵥ* S.A) = l' ∧
        restrFrom S.s0 (f₃ ᵥ* S.A) = f₁ + b • l' ∧
        restrFrom S.s0 (f₁ ᵥ* S.grD) = x • f₁ - l - (b * (x' - x)) • l' ∧
        restrFrom S.s0 (f₂ ᵥ* S.grD) = x' • f₂ + v • l ∧
        restrFrom S.s0 (f₃ ᵥ* S.grD) = x • f₃ + (b * v) • l) := by
  sorry

/-- [C10] Lemma 6': the same bound one stage later when stage `s` is a rho (`X(s+1)` may be `≠ 0`). -/
theorem gr_L6' [CharZero K] {k s : ℕ} (hk : 5 ≤ k) (hkp : k + 6 ≤ S.p)
    (h1 : finrank K (S.F (k + 1)) = finrank K (S.F k) + 2)
    (h2 : finrank K (S.F (k + 2)) = finrank K (S.F (k + 1)) + 2)
    (hα : ∀ i : ℕ, i < n → S.grAlpha k i → i < s) (hβ : ∀ i : ℕ, i < n → S.grBeta k i → i < s)
    (hρ : S.grRho k s) (hX : S.grX k s = ⊥) : finrank K (S.grRows k (s + 1)) ≤ 7 := by
  sorry

end Sit

end RKShort

end
