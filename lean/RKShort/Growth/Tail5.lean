import RKShort.Growth.Block
import RKShort.Growth.Rows

/-!
# Growth bounds: [G10] Lemma 5

Blueprint: `lean/notes/growth/blueprint.md`, Section 5. Statements moved from `Thm.lean` unchanged.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

namespace Sit

variable (S : Sit K n)

/-- Abstract core of [G10] Lemma 5 (the claim "all `f_i` lie in `⟨f_0, f_X, ψ⟩`", [C10] 1.2 and the
ChatGPT check): `L w` is the lifted column of `w` (its entries are the functionals `f_i`), `c` the
nodes, `A` the stage matrix. (P1) `f_i(t w) = c_i f_i(w)`, (P2) `f_i(J w) = ∑_j a_ij f_j(w)`,
(P3) row `i` of `Z y = 0`, (P4) the `f_i` separate `W₁ = Q₁(W)`. -/
theorem grF_core [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (hreg : finrank K (grQ1 W) = finrank K W + 2)
    (hmono : ∀ a : ℕ, 1 ≤ a → (X : K[X]) ^ a ∉ W)
    (L : K[X] →ₗ[K] (Fin n → K)) (c : Fin n → K) {A : Matrix (Fin n) (Fin n) K}
    (hA : RK.StrictLower A)
    (hP1 : ∀ w ∈ W, L (X * w) = diagonal c *ᵥ L w)
    (hP2 : ∀ w ∈ W, L (RK.polyJ w) = A *ᵥ L w)
    (hP3 : ∀ w ∈ W, A *ᵥ L (RK.polyJ w) + A *ᵥ L (X * w) = diagonal c *ᵥ (A *ᵥ L w))
    (hP4 : ∀ w ∈ grQ1 W, L w = 0 → w = 0) : finrank K W ≤ 2 := by
  sorry

/-- (1) of [S2] for columns: `A f(D) z ≡ (J f)(D) z` modulo `F_(j+1)` for `f ∈ V_j`. -/
theorem grF_resid [CharZero K] {j : ℕ} {f : K[X]} (hf : f ∈ grV (K := K) j) :
    S.A *ᵥ (aeval (diagonal S.d) f *ᵥ S.z) - aeval (diagonal S.d) (RK.polyJ f) *ᵥ S.z ∈
      S.F (j + 1) := by
  obtain ⟨hdeg, hc0⟩ := hf
  rw [SetLike.mem_coe, Polynomial.mem_degreeLE] at hdeg
  have hc0' : f.coeff 0 = 0 := by simpa using hc0
  have hnat : f.natDegree < j + 1 := by
    rcases eq_or_ne f 0 with h0 | h0
    · simp [h0]
    · rw [degree_eq_natDegree h0] at hdeg
      exact Nat.lt_succ_of_le (by exact_mod_cast hdeg)
  let Φ : K[X] →ₗ[K] (Fin n → K) :=
    { toFun := fun g => S.A *ᵥ (aeval (diagonal S.d) g *ᵥ S.z) -
        aeval (diagonal S.d) (RK.polyJ g) *ᵥ S.z
      map_add' := fun g h => by
        simp only [map_add, add_mulVec, mulVec_add]; abel
      map_smul' := fun a g => by
        simp only [map_smul, smul_mulVec, mulVec_smul, RingHom.id_apply, smul_sub] }
  show Φ f ∈ S.F (j + 1)
  rw [f.as_sum_range' (j + 1) hnat, map_sum]
  refine Submodule.sum_mem _ fun i hi => ?_
  rw [← C_mul_X_pow_eq_monomial, ← smul_eq_C_mul, map_smul]
  rcases Nat.eq_zero_or_pos i with rfl | hi1
  · rw [hc0', zero_smul]; exact zero_mem _
  · refine Submodule.smul_mem _ _ ?_
    simp only [Finset.mem_range] at hi
    have hr := S.resid i hi1
    have hne : ((i : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero i
    have e : Φ (X ^ i) = ((i : K) + 1)⁻¹ • (((i : K) + 1) • ((S.A * diagonal S.d ^ i) *ᵥ S.z) -
        diagonal S.d ^ (i + 1) *ᵥ S.z) := by
      show S.A *ᵥ (aeval (diagonal S.d) (X ^ i) *ᵥ S.z) -
        aeval (diagonal S.d) (RK.polyJ (X ^ i)) *ᵥ S.z = _
      rw [RK.polyJ_X_pow, aeval_X_pow, map_mul, aeval_C, aeval_X_pow, ← Algebra.smul_def,
        Matrix.smul_mulVec, smul_sub, smul_smul, inv_mul_cancel₀ hne, one_smul, mulVec_mulVec]
    rw [e]
    exact Submodule.smul_mem _ _ (S.two_F_le (by omega) hr)

/-- `Z` maps a column with polynomial `f ∈ V_k` (modulo `F_k`) into `F_(k+2)`. -/
theorem grF_Z [CharZero K] {k : ℕ} {f : K[X]} (hf : f ∈ grV (K := K) k) {y : Fin n → K}
    (hy0 : y - aeval (diagonal S.d) f *ᵥ S.z ∈ S.F k) :
    S.A *ᵥ (S.A *ᵥ y) - diagonal S.d *ᵥ (S.A *ᵥ y) + S.A *ᵥ (diagonal S.d *ᵥ y) ∈ S.F (k + 2) := by
  set Dm := diagonal S.d with hDm
  set v := aeval Dm f *ᵥ S.z with hv
  set e := y - v with he
  have hy : y = e + v := by rw [he]; abel
  have hr1 := S.grF_resid hf
  have hr2 := S.grF_resid (grC_grV_J hf)
  have hr3 := S.grF_resid (grC_grV_X hf)
  have e1 : Dm *ᵥ (aeval Dm (RK.polyJ f) *ᵥ S.z) = aeval Dm (X * RK.polyJ f) *ᵥ S.z := by
    rw [map_mul, aeval_X, mulVec_mulVec]
  have e2 : Dm *ᵥ v = aeval Dm (X * f) *ᵥ S.z := by rw [hv, map_mul, aeval_X, mulVec_mulVec]
  have e3 : aeval Dm (RK.polyJ (X * f)) *ᵥ S.z =
      aeval Dm (X * RK.polyJ f) *ᵥ S.z - aeval Dm (RK.polyJ (RK.polyJ f)) *ᵥ S.z := by
    rw [RK.polyJ_X_mul, map_sub, sub_mulVec]
  have key : S.A *ᵥ (S.A *ᵥ y) - Dm *ᵥ (S.A *ᵥ y) + S.A *ᵥ (Dm *ᵥ y) =
      (S.A *ᵥ (S.A *ᵥ e) - Dm *ᵥ (S.A *ᵥ e) + S.A *ᵥ (Dm *ᵥ e)) +
      (S.A *ᵥ (S.A *ᵥ v - aeval Dm (RK.polyJ f) *ᵥ S.z) +
        (S.A *ᵥ (aeval Dm (RK.polyJ f) *ᵥ S.z) - aeval Dm (RK.polyJ (RK.polyJ f)) *ᵥ S.z) -
        Dm *ᵥ (S.A *ᵥ v - aeval Dm (RK.polyJ f) *ᵥ S.z) +
        (S.A *ᵥ (aeval Dm (X * f) *ᵥ S.z) - aeval Dm (RK.polyJ (X * f)) *ᵥ S.z)) := by
    rw [hy, e3, ← e2]
    simp only [mulVec_add, mulVec_sub, e1]
    abel
  rw [key]
  refine add_mem (add_mem (sub_mem ?_ ?_) ?_) (add_mem (sub_mem (add_mem ?_ hr2) ?_) ?_)
  · exact S.A_mem _ _ (S.A_mem _ _ hy0)
  · exact S.D_mem _ _ (S.A_mem _ _ hy0)
  · exact S.A_mem _ _ (S.D_mem _ _ hy0)
  · exact S.A_mem _ _ hr1
  · exact S.D_mem _ _ hr1
  · exact hr3

/-- The lifts: a linear map `L` sending `w ∈ U_(k+1)(s)` to a column that vanishes before `s` and
has the polynomial `w` (modulo `F_(k+1)`, and modulo `F_k` when `w ∈ U_k(s)`). -/
theorem grF_lift [CharZero K] {k s : ℕ} (hexh : S.grExh (k + 2) s) :
    ∃ L : K[X] →ₗ[K] (Fin n → K),
      (∀ w ∈ S.grU (k + 1) s, (∀ i : Fin n, (i : ℕ) < s → L w i = 0) ∧
        L w - aeval (diagonal S.d) w *ᵥ S.z ∈ S.F (k + 1)) ∧
      (∀ w ∈ S.grU k s, L w - aeval (diagonal S.d) w *ᵥ S.z ∈ S.F k) := by
  classical
  -- existence of lifts in degree `j`
  have hex : ∀ j, ∀ w ∈ S.grU j s, ∃ y : Fin n → K, (∀ i : Fin n, (i : ℕ) < s → y i = 0) ∧
      y - aeval (diagonal S.d) w *ᵥ S.z ∈ S.F j := by
    intro j w hw
    obtain ⟨y', hy'F, hy'v⟩ := grD_dual (S.F j) (fun i : Fin n => S.s0 ≤ (i : ℕ) ∧ (i : ℕ) < s)
      (aeval (diagonal S.d) w *ᵥ S.z) (fun u hu hann => by
        have hmem : u ∈ S.grRows j s :=
          ⟨fun i hi => hu i (by omega), fun i hi => hu i (by omega), hann⟩
        exact hw.2 u hmem)
    refine ⟨aeval (diagonal S.d) w *ᵥ S.z - y', fun i hi => ?_, ?_⟩
    · rcases Nat.lt_or_ge (i : ℕ) S.s0 with h1 | h1
      · rw [Pi.sub_apply, S.grC_aeval_irrel (grA_mem_grV hw.1).2 h1, S.F_irrel _ y' hy'F i h1,
          sub_zero]
      · rw [Pi.sub_apply, hy'v i ⟨h1, hi⟩, sub_self]
    · rw [sub_sub_cancel_left]; exact neg_mem hy'F
  have hexh1 : S.grExh (k + 1) s := by
    unfold grExh at hexh ⊢
    have h2 : slDim (S.F (k + 1)) s ≤ slDim (S.F (k + 2)) s := sl_dim_mono (S.F_mono (k + 1)) s
    omega
  have huniq : ∀ y y' : Fin n → K, (∀ i : Fin n, (i : ℕ) < s → y i = 0) →
      (∀ i : Fin n, (i : ℕ) < s → y' i = 0) → y - y' ∈ S.F (k + 1) → y = y' := by
    intro y y' hy hy' hd
    exact sub_eq_zero.1 (S.grD_exh_zero hexh1 hd fun i hi => by
      rw [Pi.sub_apply, hy i hi, hy' i hi, sub_zero])
  choose ℓ hℓv hℓF using fun w : S.grU (k + 1) s => hex (k + 1) w w.2
  have hlin_add : ∀ a b : S.grU (k + 1) s, ℓ (a + b) = ℓ a + ℓ b := by
    intro a b
    refine huniq _ _ (hℓv _) (fun i hi => by rw [Pi.add_apply, hℓv a i hi, hℓv b i hi, add_zero]) ?_
    have := add_mem (hℓF a) (hℓF b)
    have h := sub_mem (hℓF (a + b)) this
    convert h using 1
    simp only [Submodule.coe_add, map_add, add_mulVec]
    abel
  have hlin_smul : ∀ (c : K) (a : S.grU (k + 1) s), ℓ (c • a) = c • ℓ a := by
    intro c a
    refine huniq _ _ (hℓv _) (fun i hi => by rw [Pi.smul_apply, hℓv a i hi, smul_zero]) ?_
    have h := sub_mem (hℓF (c • a)) (Submodule.smul_mem _ c (hℓF a))
    convert h using 1
    simp only [Submodule.coe_smul, map_smul, smul_mulVec, smul_sub]
    abel
  let ℓL : S.grU (k + 1) s →ₗ[K] (Fin n → K) :=
    { toFun := ℓ, map_add' := hlin_add, map_smul' := hlin_smul }
  obtain ⟨L, hL⟩ := LinearMap.exists_extend ℓL
  have hLw : ∀ w (hw : w ∈ S.grU (k + 1) s), L w = ℓ ⟨w, hw⟩ := by
    intro w hw
    have := congrArg (fun g => g ⟨w, hw⟩) hL
    simpa [ℓL] using this
  refine ⟨L, fun w hw => ⟨fun i hi => by rw [hLw w hw]; exact hℓv _ i hi, by
    rw [hLw w hw]; exact hℓF _⟩, fun w hw => ?_⟩
  obtain ⟨y, hyv, hyF⟩ := hex k w hw
  have hw1 : w ∈ S.grU (k + 1) s := S.grD_U_mono_j k s hw
  have : L w = y := by
    rw [hLw w hw1]
    refine huniq _ _ (hℓv _) hyv ?_
    have h := sub_mem (hℓF ⟨w, hw1⟩) (S.F_mono k hyF)
    convert h using 1
    abel
  rw [this]; exact hyF

/-- [G10] Lemma 5: if `b(s) = 2` and `F_(k+2)` is exhausted at `s`, then `x(s) ≤ 2`. Needs `U_(k+1)(n) = 0` (checker's B1). -/
theorem gr_L5 [CharZero K] {k s : ℕ} (hk : 5 ≤ k) (hkp : k + 3 ≤ S.p)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hexh : S.grExh (k + 2) s) (hend : S.grU (k + 1) n = ⊥) : finrank K (S.grU k s) ≤ 2 := by
  classical
  by_contra hcon
  push Not at hcon
  set W := S.grU k s with hWdef
  have hWV : W ≤ grV k := fun f hf => hf.1
  have hW0 : W ≠ ⊥ := by
    intro h; rw [h, finrank_bot] at hcon; omega
  haveI hfdU : ∀ j t, FiniteDimensional K (S.grU j t) := fun j t => grA_W_fd (fun f hf => hf.1)
  have hmono : ∀ a : ℕ, 1 ≤ a → (X : K[X]) ^ a ∉ W := fun a ha =>
    S.gr_monomial (by omega) ha hexh
  -- regularity: `Q₁(W) = U_(k+1)(s)`
  have hQle : grQ1 W ≤ S.grU (k + 1) s := S.grD_Q1_le k s
  haveI : FiniteDimensional K (grQ1 W) := Submodule.finiteDimensional_of_le hQle
  have hQge := grA_Q1_ge hWV hW0
  have hQle' := Submodule.finrank_mono hQle
  have hreg : finrank K (grQ1 W) = finrank K W + 2 := by
    by_contra hne
    have h1 : finrank K (grQ1 W) = finrank K W + 1 := by omega
    obtain ⟨d, m, hd1, hWeq⟩ := gr_monomial_block hWV hW0 h1
    apply hmono d hd1
    rw [hWeq]
    have := grA_mono_mem (K := K) (d := d) (m := m) (i := 0) (Nat.zero_le _) 1
    rwa [one_smul, add_zero] at this
  have hQeq : grQ1 W = S.grU (k + 1) s := Submodule.eq_of_le_of_finrank_eq hQle (by omega)
  -- exhaustion of `F_(k+1)`
  have hexh1 : S.grExh (k + 1) s := by
    unfold grExh at hexh ⊢
    have h2 : slDim (S.F (k + 1)) s ≤ slDim (S.F (k + 2)) s := sl_dim_mono (S.F_mono (k + 1)) s
    omega
  have huniq : ∀ y y' : Fin n → K, (∀ i : Fin n, (i : ℕ) < s → y i = 0) →
      (∀ i : Fin n, (i : ℕ) < s → y' i = 0) → y - y' ∈ S.F (k + 1) → y = y' := by
    intro y y' hy hy' hd
    exact sub_eq_zero.1 (S.grD_exh_zero hexh1 hd fun i hi => by
      rw [Pi.sub_apply, hy i hi, hy' i hi, sub_zero])
  obtain ⟨L, hL1, hL0⟩ := S.grF_lift hexh
  set Dm := diagonal S.d with hDm
  have hWW1 : ∀ w ∈ W, w ∈ S.grU (k + 1) s := fun w hw => S.grD_U_mono_j k s hw
  have hXW : ∀ w ∈ W, X * w ∈ S.grU (k + 1) s := fun w hw => hQle (grA_Q1_X hw)
  have hJW : ∀ w ∈ W, RK.polyJ w ∈ S.grU (k + 1) s := fun w hw => hQle (grA_Q1_J hw)
  have hP1 : ∀ w ∈ W, L (X * w) = Dm *ᵥ L w := by
    intro w hw
    refine huniq _ _ (hL1 _ (hXW w hw)).1 (fun i hi => ?_) ?_
    · rw [hDm, mulVec_diagonal, (hL1 w (hWW1 w hw)).1 i hi, mul_zero]
    · have h := S.D_mem k _ (hL0 w hw)
      have hx : aeval Dm (X * w) = Dm * aeval Dm w := by rw [map_mul, aeval_X]
      have e : L (X * w) - Dm *ᵥ L w = (L (X * w) - aeval Dm (X * w) *ᵥ S.z) -
          Dm *ᵥ (L w - aeval Dm w *ᵥ S.z) := by
        rw [mulVec_sub, hx, ← mulVec_mulVec]; abel
      rw [e]
      exact sub_mem (hL1 _ (hXW w hw)).2 h
  have hP2 : ∀ w ∈ W, L (RK.polyJ w) = S.A *ᵥ L w := by
    intro w hw
    refine (huniq _ _ (hL1 _ (hJW w hw)).1 (fun i hi => ?_) ?_)
    · exact grD_A_vanish (e := s) S.strictLower (hL1 w (hWW1 w hw)).1 i (by omega)
    · have h1 := S.A_mem k _ (hL0 w hw)
      have h2 := S.grF_resid hw.1
      have e : L (RK.polyJ w) - S.A *ᵥ L w = (L (RK.polyJ w) - aeval Dm (RK.polyJ w) *ᵥ S.z) -
          S.A *ᵥ (L w - aeval Dm w *ᵥ S.z) -
          (S.A *ᵥ (aeval Dm w *ᵥ S.z) - aeval Dm (RK.polyJ w) *ᵥ S.z) := by
        rw [mulVec_sub]; abel
      rw [e]
      exact sub_mem (sub_mem (hL1 _ (hJW w hw)).2 h1) h2
  have hP3 : ∀ w ∈ W, S.A *ᵥ L (RK.polyJ w) + S.A *ᵥ L (X * w) = Dm *ᵥ (S.A *ᵥ L w) := by
    intro w hw
    have hZ := S.grF_Z hw.1 (hL0 w hw)
    have hz0 := S.grD_exh_zero hexh hZ fun i hi => by
      have hv := (hL1 w (hWW1 w hw)).1
      rw [Pi.add_apply, Pi.sub_apply, grD_A_vanish S.strictLower
        (grD_A_vanish (e := s) S.strictLower hv) i (by omega), mulVec_diagonal,
        grD_A_vanish (e := s) S.strictLower hv i (by omega), mul_zero,
        grD_A_vanish (e := s) S.strictLower (fun l hl => by rw [mulVec_diagonal, hv l hl, mul_zero])
          i (by omega)]
      simp
    rw [← hP2 w hw, ← hDm, ← hP1 w hw] at hz0
    rw [← sub_eq_zero, ← hz0, ← hP2 w hw]
    abel
  have hP4 : ∀ w ∈ grQ1 W, L w = 0 → w = 0 := by
    intro w hw hLw
    rw [hQeq] at hw
    have h := (hL1 w hw).2
    rw [hLw, zero_sub] at h
    have hF : aeval Dm w *ᵥ S.z ∈ S.F (k + 1) := by simpa using neg_mem h
    have hmem : w ∈ S.grU (k + 1) n :=
      ⟨hw.1, fun u hu => by
        show u ⬝ᵥ (aeval (S.grD) w *ᵥ S.z) = 0
        exact hu.2.2 _ hF⟩
    rw [hend] at hmem
    exact (Submodule.mem_bot K).1 hmem
  have := grF_core hWV hreg hmono L S.d S.strictLower hP1 hP2 hP3 hP4
  omega

end Sit

end RKShort

end
