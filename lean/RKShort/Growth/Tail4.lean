import RKShort.Growth.Block
import RKShort.Growth.Rows

/-!
# Growth bounds: [G10] Lemma 4 (ii)

Blueprint: `lean/notes/growth/blueprint.md`, Section 5. Statements moved from `Thm.lean` unchanged.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

namespace Sit

variable (S : Sit K n)

/-- Bridge ([G10] (2.1), [S2] Section 1): a stage `s` that adds a row `r` to `R_(k+1)` (a beta or rho)
gives the functional `f ↦ r(f)` in `Φ_(c_s)(U_k(s))`, and both `U_k`, `U_(k+1)` are cut by its kernel. -/
theorem grG_bridge [CharZero K] {k s : ℕ} (hs : s < n) (hJ : S.grJump (k + 1) s) :
    ∃ r ∈ S.grRows (k + 1) (s + 1), S.grAct r ∈ grPhi (S.grU k s) (S.d ⟨s, hs⟩) ∧
      S.grU k (s + 1) = S.grU k s ⊓ LinearMap.ker (S.grAct r) ∧
      S.grU (k + 1) (s + 1) = S.grU (k + 1) s ⊓ LinearMap.ker (S.grAct r) := by
  obtain ⟨r, hr, hrs, hR⟩ := S.grC_jump_row hs hJ
  refine ⟨r, hr, fun w hw => ⟨?_, ?_⟩, ?_, S.grC_U_sup hR⟩
  · -- `r (J w) = (r A)(w) = 0`
    rw [← S.gr_act_A hr hw.1]
    exact hw.2 _ (S.grC_rows_A_succ hr)
  · -- `r ((t - c) w) = (r (D - c))(w) = 0`
    have h1 := S.gr_act_D hr hw.1
    have h2 := hw.2 _ (S.grC_rows_D_shift hs hr)
    rw [grC_act_sub, grC_act_smul, h1] at h2
    rw [sub_mul, map_sub, ← smul_eq_C_mul, map_smul, smul_eq_mul]
    exact h2
  · -- `R_k(s+1) = R_k(s) + ⟨r⟩`
    have hrk : r ∈ S.grRows k (s + 1) := S.grC_rows_jle (Nat.le_succ k) hr
    have hrn : r ∉ S.grRows k s := fun h => hrs (h.2.1 ⟨s, hs⟩ le_rfl)
    have hle : S.grRows k s ⊔ Submodule.span K {r} ≤ S.grRows k (s + 1) :=
      sup_le (S.grC_rows_le_s k s) ((Submodule.span_singleton_le_iff_mem _ _).2 hrk)
    have hRk : S.grRows k (s + 1) = S.grRows k s ⊔ Submodule.span K {r} := by
      refine (Submodule.eq_of_le_of_finrank_eq hle ?_).symm
      have h1 := S.gr_rows_succ k s
      have h2 := Submodule.finrank_mono hle
      rw [cnt_finrank_sup_span hrn] at h2 ⊢
      omega
    exact S.grC_U_sup hRk

/-- Every stage that is not an alpha either changes nothing, or (a beta or rho) cuts `U_k` and
`U_(k+1)` by the kernel of a functional in `Φ_c(U_k)` (the abstract "run" step). -/
theorem grG_stage_cases [CharZero K] {k i : ℕ} (hα : ¬ S.grAlpha k i) :
    (S.grU k (i + 1) = S.grU k i ∧ S.grU (k + 1) (i + 1) = S.grU (k + 1) i) ∨
    ∃ (c : K) (φ : K[X] →ₗ[K] K), φ ∈ grPhi (S.grU k i) c ∧
      S.grU k (i + 1) = S.grU k i ⊓ LinearMap.ker φ ∧
      S.grU (k + 1) (i + 1) = S.grU (k + 1) i ⊓ LinearMap.ker φ := by
  by_cases hJ : S.grJump (k + 1) i
  · right
    obtain ⟨r, -, hφ, h1, h2⟩ := S.grG_bridge (S.grC_jump_lt hJ) hJ
    exact ⟨_, _, hφ, h1, h2⟩
  · left
    have hJk : ¬ S.grJump k i := fun h => hα ⟨h, hJ⟩
    exact ⟨S.grC_U_congr (S.grC_nojump hJk), S.grC_U_congr (S.grC_nojump hJ)⟩


/-- Polynomials in `D`, restricted to a block without alpha and down stages, map `R_(k+1)(t)` into
itself (`[S2]`, Section 1: the restriction of `R_k(t)` to the block is `D`-invariant). -/
theorem grG_poly_inv {k s₁ t : ℕ} (hs : s₁ ≤ t)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < t → ¬ S.grAlpha k i ∧ ¬ S.grDown k i) (h : K[X]) :
    ∀ w ∈ S.grRows (k + 1) t, ∃ w' ∈ S.grRows (k + 1) t,
      slRestr n s₁ t (fun i => w i * h.eval (S.d i)) = slRestr n s₁ t w' := by
  induction h using Polynomial.induction_on with
  | C a =>
    intro w hw
    refine ⟨a • w, Submodule.smul_mem _ a hw, ?_⟩
    congr 1; funext i; simp [mul_comm]
  | add p q hp hq =>
    intro w hw
    obtain ⟨w1, hw1, e1⟩ := hp w hw
    obtain ⟨w2, hw2, e2⟩ := hq w hw
    refine ⟨w1 + w2, add_mem hw1 hw2, ?_⟩
    have : (fun i => w i * (p + q).eval (S.d i)) =
        (fun i => w i * p.eval (S.d i)) + (fun i => w i * q.eval (S.d i)) := by
      funext i; simp [mul_add]
    rw [this, map_add, map_add, e1, e2]
  | monomial m a ih =>
    intro w hw
    obtain ⟨w1, hw1, e1⟩ := ih w hw
    -- `w1 D ∈ R_k(t) = R_k(s₁) + R_(k+1)(t)`
    have hD : w1 ᵥ* S.grD ∈ S.grRows k t := S.grD_row_D_mem hw1
    obtain ⟨w2, hw2, hd⟩ := S.grD_rows_block hs hblock _ hD
    refine ⟨w2, hw2, ?_⟩
    have h0 := S.grD_restr_of_mem (s₂ := t) hd
    rw [map_sub, sub_eq_zero] at h0
    rw [← h0]
    funext i
    have e1i := congrFun e1 i
    rw [sl_restr_apply, sl_restr_apply] at e1i
    rw [sl_restr_apply, sl_restr_apply]
    split_ifs with hi
    · rw [if_pos hi, if_pos hi] at e1i
      rw [grD, vecMul_diagonal, ← e1i]
      simp only [eval_mul, eval_C, eval_pow, eval_X, pow_succ]
      ring
    · rfl

/-- The key step of the refined block lemma: a row `v ∈ R_k(t)` that vanishes at all stages with
node `c` kills every `u ∈ U_k(s₁)` with `(t - c) u ∈ U_(k+1)(t)`. -/
theorem grG_key {k s₁ t : ℕ} (hs : s₁ ≤ t)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < t → ¬ S.grAlpha k i ∧ ¬ S.grDown k i) {c : K}
    {v : Fin n → K} (hv : v ∈ S.grRows k t) (hvc : ∀ i : Fin n, S.d i = c → v i = 0)
    {u : K[X]} (hu : u ∈ S.grU k s₁) (huc : (X - Polynomial.C c) * u ∈ S.grU (k + 1) t) :
    S.grAct v u = 0 := by
  classical
  set q : K[X] := ∏ μ ∈ (Finset.univ.image S.d).erase c, (X - Polynomial.C μ) with hq
  have hqc : q.eval c ≠ 0 := by
    rw [hq, eval_prod, Finset.prod_ne_zero_iff]
    intro μ hμ
    rw [eval_sub, eval_X, eval_C, sub_ne_zero]
    exact fun h => (Finset.mem_erase.1 hμ).1 h.symm
  have hqd : ∀ i : Fin n, S.d i ≠ c → q.eval (S.d i) = 0 := by
    intro i hi
    rw [hq, eval_prod]
    refine Finset.prod_eq_zero (i := S.d i) (Finset.mem_erase.2 ⟨hi, Finset.mem_image_of_mem _
      (Finset.mem_univ i)⟩) ?_
    simp
  obtain ⟨h, hh⟩ := X_sub_C_dvd_sub_C_eval (p := q) (a := c)
  have hqe : ∀ x : K, q.eval x = q.eval c + (x - c) * h.eval x := by
    intro x
    have := congrArg (eval x) hh
    simp only [eval_sub, eval_C, eval_mul, eval_X] at this
    linear_combination this
  -- `v = w + a`, `w ∈ R_(k+1)(t)`, `a ∈ R_k(s₁)`
  obtain ⟨w, hw, hwa⟩ := S.grD_rows_block hs hblock v hv
  obtain ⟨w', hw', e'⟩ := S.grG_poly_inv hs hblock h w hw
  have hρa := S.grD_restr_of_mem (s₂ := t) hwa
  set w'' : Fin n → K := (-(q.eval c)⁻¹) • w' with hw''
  have hw''m : w'' ∈ S.grRows (k + 1) t := Submodule.smul_mem _ _ hw'
  set z : Fin n → K := v - (w'' ᵥ* S.grD - c • w'') with hz
  have hzR : z ∈ S.grRows k t :=
    sub_mem hv (sub_mem (S.grD_row_D_mem hw''m)
      (Submodule.smul_mem _ c (S.grD_rows_mono_j k t hw''m)))
  have hzρ : slRestr n s₁ t z = 0 := by
    funext i
    rw [sl_restr_apply]
    split_ifs with hi
    · have ei := congrFun e' i
      have ai := congrFun hρa i
      rw [sl_restr_apply, sl_restr_apply, if_pos hi, if_pos hi] at ei
      rw [map_sub, Pi.sub_apply, sl_restr_apply, sl_restr_apply, if_pos hi, if_pos hi] at ai
      -- `v i = w i` on the block, and `v i q(d_i) = 0`
      have hvq : v i * q.eval (S.d i) = 0 := by
        by_cases hdi : S.d i = c
        · rw [hvc i hdi, zero_mul]
        · rw [hqd i hdi, mul_zero]
      rw [hqe] at hvq
      simp only [hz, hw'', Pi.sub_apply, Pi.smul_apply, smul_eq_mul, grD, vecMul_diagonal,
        Pi.zero_apply]
      rw [Pi.zero_apply] at ai
      have hwv : w i = v i := by linear_combination -ai
      rw [← ei, hwv]
      field_simp
      linear_combination hvq
    · rfl
  have hz1 : S.grAct z u = 0 := hu.2 _ (S.grD_restr_zero hzR hzρ)
  have hz2 : S.grAct (w'' ᵥ* S.grD - c • w'') u = 0 := by
    rw [grD_act_sub, grD_act_smul, grD_act_mulD]
    have := huc.2 _ hw''m
    rw [sub_mul, map_sub, ← smul_eq_C_mul, map_smul, smul_eq_mul] at this
    exact this
  have : S.grAct v u = S.grAct z u + S.grAct (w'' ᵥ* S.grD - c • w'') u := by
    rw [hz, grD_act_sub]; ring
  rw [this, hz1, hz2, add_zero]

set_option maxHeartbeats 400000 in
open Classical in
/-- Refined block lemma ((Q5) of [S2], multiplicities; the direction opposite to `gr_block_mult`):
in a block without alpha and down stages, the number of new stages with node `λ` plus `dim U_k(s₂)` is
at most the dimension of `{u ∈ U_k(s₁) : (t - λ) u ∈ U_(k+1)(s₂)}`. Not yet proved. -/
theorem grG_block_count [CharZero K] {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂) (hs₂ : s₂ ≤ n)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < s₂ → ¬ S.grAlpha k i ∧ ¬ S.grDown k i) (lam : K) :
    (Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₂ ∧ S.d i = lam ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card +
      finrank K (S.grU k s₂) ≤
    finrank K ↥(S.grU k s₁ ⊓
        (S.grU (k + 1) s₂).comap (LinearMap.mulLeft K (X - Polynomial.C lam))) := by
  induction s₂, hs using Nat.le_induction with
  | base =>
    have hcard : (Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₁ ∧ S.d i = lam ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card = 0 := by
      rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
      intro i _ h; omega
    rw [hcard, zero_add]
    have heq : S.grU k s₁ ⊓
        (S.grU (k + 1) s₁).comap (LinearMap.mulLeft K (X - Polynomial.C lam)) = S.grU k s₁ :=
      inf_eq_left.2 fun f hf => S.grD_XsubC_U lam hf
    rw [heq]
  | succ s hs1 ih =>
    have ih' := ih (by omega) (fun l h1 h2 => hblock l h1 (by omega))
    have hsn : s < n := by omega
    set ii : Fin n := ⟨s, hsn⟩ with hii
    set G : ℕ → Submodule K K[X] := fun t => S.grU k s₁ ⊓
      (S.grU (k + 1) t).comap (LinearMap.mulLeft K (X - Polynomial.C lam)) with hG
    set P : ℕ → Fin n → Prop := fun t i => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < t ∧ S.d i = lam ∧
      finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i) with hP
    change (Finset.univ.filter (P s)).card + finrank K (S.grU k s) ≤ finrank K (G s) at ih'
    change (Finset.univ.filter (P (s + 1))).card + finrank K (S.grU k (s + 1)) ≤ finrank K (G (s + 1))
    haveI hGfd0 : FiniteDimensional K (G s) := grA_W_fd (fun f hf => hf.1.1)
    haveI hGfd1 : FiniteDimensional K (G (s + 1)) := grA_W_fd (fun f hf => hf.1.1)
    haveI hUfd0 : FiniteDimensional K (S.grU k s) := grA_W_fd (fun f hf => hf.1)
    haveI hUfd1 : FiniteDimensional K (S.grU (k + 1) s) := grA_W_fd (fun f hf => hf.1)
    have hcnt1 : (Finset.univ.filter (P (s + 1))).card ≤ (Finset.univ.filter (P s)).card + 1 := by
      refine le_trans (Finset.card_le_card (fun i hi => ?_ :
        Finset.univ.filter (P (s + 1)) ⊆ insert ii (Finset.univ.filter (P s))))
        (Finset.card_insert_le _ _)
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, hP] at hi
      rw [Finset.mem_insert, Finset.mem_filter]
      by_cases his : (i : ℕ) = s
      · exact Or.inl (Fin.ext his)
      · exact Or.inr ⟨Finset.mem_univ _, hi.1, by omega, hi.2.2⟩
    have hcnt0 : ¬ (S.d ii = lam ∧ finrank K (S.grU k (s + 1)) + 1 = finrank K (S.grU k s)) →
        (Finset.univ.filter (P (s + 1))).card ≤ (Finset.univ.filter (P s)).card := by
      intro hno
      refine Finset.card_le_card fun i hi => ?_
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, hP] at hi ⊢
      refine ⟨hi.1, ?_, hi.2.2⟩
      by_contra hs'
      have his : i = ii := Fin.ext (by simp [hii]; omega)
      subst his
      exact hno hi.2.2
    have hGle : G (s + 1) ≤ G s := fun f hf =>
      ⟨hf.1, S.grD_U_mono_s (k + 1) (Nat.le_succ s) hf.2⟩
    have hUle : S.grU k (s + 1) ≤ S.grU k s := S.grD_U_mono_s k (Nat.le_succ s)
    have hU1le : S.grU (k + 1) (s + 1) ≤ S.grU (k + 1) s := S.grD_U_mono_s (k + 1) (Nat.le_succ s)
    by_cases hj1 : S.grJump (k + 1) s
    · obtain ⟨r, hr, hφ, hUk, hUk1⟩ := S.grG_bridge hsn hj1
      have hGs : G (s + 1) = G s ⊓ LinearMap.ker ((S.grAct r).comp
          (LinearMap.mulLeft K (X - Polynomial.C lam))) := by
        apply le_antisymm
        · refine le_inf hGle fun f hf => ?_
          have h2 : (X - Polynomial.C lam) * f ∈ S.grU (k + 1) (s + 1) := hf.2
          rw [hUk1] at h2
          exact h2.2
        · rintro f ⟨hf, hfk⟩
          refine ⟨hf.1, ?_⟩
          show (X - Polynomial.C lam) * f ∈ S.grU (k + 1) (s + 1)
          rw [hUk1]
          exact ⟨hf.2, hfk⟩
      -- `G` drops by at most one
      have hGdrop : finrank K (G s) ≤ finrank K (G (s + 1)) + 1 := by
        by_cases hexG : ∃ g ∈ G s, (S.grAct r).comp (LinearMap.mulLeft K (X - Polynomial.C lam)) g ≠ 0
        · obtain ⟨g0, hg0, hrg0⟩ := hexG
          have hG1 := grD_finrank_ker (W := G s) _ hg0 hrg0
          rw [← hGs] at hG1
          omega
        · push Not at hexG
          have : G (s + 1) = G s := by rw [hGs]; exact inf_eq_left.2 fun g hg => hexG g hg
          rw [this]; omega
      by_cases hex : ∃ f ∈ S.grU k s, S.grAct r f ≠ 0
      · obtain ⟨f0, hf0, hrf0⟩ := hex
        have hU1 := grD_finrank_ker (W := S.grU k s) (S.grAct r) hf0 hrf0
        rw [← hUk] at hU1
        by_cases hd : S.d ii = lam
        · -- the eigenspace does not drop (`grG_key`)
          have hGeq : G (s + 1) = G s := by
            rw [hGs]
            refine inf_eq_left.2 fun g hg => ?_
            rw [LinearMap.mem_ker, LinearMap.comp_apply, LinearMap.mulLeft_apply]
            have hv := S.grC_rows_D_shift hsn hr
            have hvc : ∀ i : Fin n, S.d i = S.d ii →
                (restrFrom S.s0 (r ᵥ* S.grD) - S.d ⟨s, hsn⟩ • r) i = 0 := by
              intro i hdi
              simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, restrFrom, grD, vecMul_diagonal]
              split_ifs with h0
              · rw [hr.1 i h0, mul_zero, sub_zero]
              · rw [hdi]; ring
            have hkey := S.grG_key hs1 (fun l h1 h2 => hblock l h1 (by omega)) hv hvc hg.1
              (by rw [hd]; exact hg.2)
            rw [grC_act_sub, grC_act_smul, S.gr_act_D hr (hg.1.1)] at hkey
            rw [sub_mul, map_sub, ← smul_eq_C_mul, map_smul, smul_eq_mul, ← hd]
            exact hkey
          rw [hGeq]
          omega
        · have := hcnt0 (fun h => hd h.1)
          omega
      · push Not at hex
        have hUeq : S.grU k (s + 1) = S.grU k s := by
          rw [hUk]; exact inf_eq_left.2 fun f hf => hex f hf
        -- not a down stage, so `U_(k+1)` does not change either
        have hU1eq : S.grU (k + 1) (s + 1) = S.grU (k + 1) s := by
          by_cases hex1 : ∃ f ∈ S.grU (k + 1) s, S.grAct r f ≠ 0
          · exfalso
            obtain ⟨f1, hf1, hrf1⟩ := hex1
            have h1 := grD_finrank_ker (W := S.grU (k + 1) s) (S.grAct r) hf1 hrf1
            rw [← hUk1] at h1
            exact (hblock s hs1 (by omega)).2 ⟨by rw [hUeq], h1⟩
          · push Not at hex1
            rw [hUk1]; exact inf_eq_left.2 fun f hf => hex1 f hf
        have hGeq : G (s + 1) = G s := by simp only [hG, hU1eq]
        have := hcnt0 (fun h => by rw [hUeq] at h; omega)
        rw [hGeq, hUeq]
        omega
    · have hjk : ¬ S.grJump k s := fun h => (hblock s hs1 (by omega)).1 ⟨h, hj1⟩
      have hU1 : S.grU (k + 1) (s + 1) = S.grU (k + 1) s := S.grC_U_congr (S.grC_nojump hj1)
      have hU0 : S.grU k (s + 1) = S.grU k s := S.grC_U_congr (S.grC_nojump hjk)
      have hGeq : G (s + 1) = G s := by simp only [hG, hU1]
      have := hcnt0 (fun h => by rw [hU0] at h; omega)
      rw [hGeq, hU0]
      omega


open Classical in
/-- Multiplicities are at most `b(s₂)`: in a block without alpha and down stages, the number of new
stages with node `λ` is at most `dim U_(k+1)(s₂) - dim U_k(s₂)`. -/
theorem grG_count_le [CharZero K] {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂) (hs₂ : s₂ ≤ n)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < s₂ → ¬ S.grAlpha k i ∧ ¬ S.grDown k i) (lam : K) :
    (Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₂ ∧ S.d i = lam ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card +
      finrank K (S.grU k s₂) ≤ finrank K (S.grU (k + 1) s₂) := by
  refine (S.grG_block_count hs hs₂ hblock lam).trans ?_
  set E := S.grU k s₁ ⊓ (S.grU (k + 1) s₂).comap (LinearMap.mulLeft K (X - Polynomial.C lam))
  haveI : FiniteDimensional K (S.grU (k + 1) s₂) := grA_W_fd (fun f hf => hf.1)
  have hinj : Function.Injective (LinearMap.mulLeft K (X - Polynomial.C lam)) :=
    grA_mulLeft_injective (X_sub_C_ne_zero lam)
  rw [(Submodule.equivMapOfInjective _ hinj E).finrank_eq]
  exact Submodule.finrank_mono (Submodule.map_le_iff_le_comap.2 fun f hf => hf.2)

/-- `b = dim U_(k+1) - dim U_k` is constant on a block without alpha and down stages. -/
theorem grG_b_block [CharZero K] {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂)
    (hblock : ∀ i : ℕ, s₁ ≤ i → i < s₂ → ¬ S.grAlpha k i ∧ ¬ S.grDown k i) :
    finrank K (S.grU (k + 1) s₂) + finrank K (S.grU k s₁) =
      finrank K (S.grU (k + 1) s₁) + finrank K (S.grU k s₂) := by
  induction s₂, hs using Nat.le_induction with
  | base => ring
  | succ s hs1 ih =>
    have ih' := ih (fun l h1 h2 => hblock l h1 (by omega))
    haveI hU0 : FiniteDimensional K (S.grU k s) := grA_W_fd (fun f hf => hf.1)
    haveI hU1 : FiniteDimensional K (S.grU (k + 1) s) := grA_W_fd (fun f hf => hf.1)
    by_cases hj1 : S.grJump (k + 1) s
    · obtain ⟨r, hr, hφ, hUk, hUk1⟩ := S.grG_bridge (S.grC_jump_lt hj1) hj1
      by_cases hex : ∃ f ∈ S.grU k s, S.grAct r f ≠ 0
      · obtain ⟨f0, hf0, hrf0⟩ := hex
        have h0 := grD_finrank_ker (W := S.grU k s) (S.grAct r) hf0 hrf0
        have h1 := grD_finrank_ker (W := S.grU (k + 1) s) (S.grAct r) (S.grD_U_mono_j k s hf0) hrf0
        rw [← hUk] at h0
        rw [← hUk1] at h1
        omega
      · push Not at hex
        have hUeq : S.grU k (s + 1) = S.grU k s := by
          rw [hUk]; exact inf_eq_left.2 fun f hf => hex f hf
        have hU1eq : S.grU (k + 1) (s + 1) = S.grU (k + 1) s := by
          by_cases hex1 : ∃ f ∈ S.grU (k + 1) s, S.grAct r f ≠ 0
          · exfalso
            obtain ⟨f1, hf1, hrf1⟩ := hex1
            have h1 := grD_finrank_ker (W := S.grU (k + 1) s) (S.grAct r) hf1 hrf1
            rw [← hUk1] at h1
            exact (hblock s hs1 (by omega)).2 ⟨by rw [hUeq], h1⟩
          · push Not at hex1
            rw [hUk1]; exact inf_eq_left.2 fun f hf => hex1 f hf
        rw [hUeq, hU1eq]; exact ih'
    · have hjk : ¬ S.grJump k s := fun h => (hblock s hs1 (by omega)).1 ⟨h, hj1⟩
      rw [S.grC_U_congr (S.grC_nojump hj1), S.grC_U_congr (S.grC_nojump hjk)]
      exact ih'

/-- `b ≥ 1` while `U_k ≠ 0` (`t U_k ⊄ U_k`). -/
theorem grG_b_pos [CharZero K] {k i : ℕ} (hne : S.grU k i ≠ ⊥) :
    finrank K (S.grU k i) + 1 ≤ finrank K (S.grU (k + 1) i) := by
  haveI : FiniteDimensional K (S.grU (k + 1) i) :=
    grA_W_fd (W := S.grU (k + 1) i) (k := k + 1) (fun f hf => hf.1)
  exact (grA_Q1_ge (Y := S.grU k i) (k := k) (fun f hf => hf.1) hne).trans
    (Submodule.finrank_mono (S.grD_Q1_le k i))

/-- After the first down stage `t` (with `U_k(t) ≠ 0`), `b = 1`, and with `U_k(n) = 0` at most one
more stage is new ([S2] Lemma 2 = `gr_block_one_new`): `dim U_k(t) ≤ 1`. -/
theorem grG_down_tail [CharZero K] {k s t : ℕ}
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hα : ∀ i : ℕ, s ≤ i → i < n → ¬ S.grAlpha k i) (hend : S.grU k n = ⊥)
    (hst : s ≤ t) (ht : t < n) (hdown : S.grDown k t)
    (hfirst : ∀ i : ℕ, s ≤ i → i < t → ¬ S.grDown k i) :
    finrank K (S.grU k t) ≤ 1 := by
  classical
  have hbt := S.grG_b_block hst (fun i h1 h2 => ⟨hα i h1 (by omega), hfirst i h1 h2⟩)
  obtain ⟨hd1, hd2⟩ := hdown
  -- `b(t+1) = 1`
  have hb1 : finrank K (S.grU (k + 1) (t + 1)) = finrank K (S.grU k (t + 1)) + 1 := by omega
  have hex : ∃ i, t + 1 ≤ i ∧ i ≤ n ∧ S.grU k i = ⊥ := ⟨n, by omega, le_rfl, hend⟩
  obtain ⟨t1, ⟨ht1a, ht1b, ht1c⟩, hmin⟩ : ∃ t1, (t + 1 ≤ t1 ∧ t1 ≤ n ∧ S.grU k t1 = ⊥) ∧
      ∀ i, t + 1 ≤ i → i < t1 → S.grU k i ≠ ⊥ :=
    ⟨Nat.find hex, Nat.find_spec hex, fun i h1 h2 h3 =>
      Nat.find_min hex h2 ⟨h1, by have := (Nat.find_spec hex).2.1; omega, h3⟩⟩
  -- no down stage in `[t+1, t1)`
  have hnodown : ∀ i, t + 1 ≤ i → i < t1 → ¬ S.grDown k i := by
    intro i0 hi01 hi02 hdi0
    have hexd : ∃ i, t + 1 ≤ i ∧ i < t1 ∧ S.grDown k i := ⟨i0, hi01, hi02, hdi0⟩
    obtain ⟨i, ⟨hi1, hi2, hdi⟩, hmind⟩ : ∃ i, (t + 1 ≤ i ∧ i < t1 ∧ S.grDown k i) ∧
        ∀ j, t + 1 ≤ j → j < i → ¬ S.grDown k j :=
      ⟨Nat.find hexd, Nat.find_spec hexd, fun j h1 h2 h3 =>
        Nat.find_min hexd h2 ⟨h1, by have := (Nat.find_spec hexd).2.1; omega, h3⟩⟩
    have hbi := S.grG_b_block hi1 (fun j h1 h2 => ⟨hα j (by omega) (by omega), hmind j h1 h2⟩)
    obtain ⟨he1, he2⟩ := hdi
    have hne : S.grU k (i + 1) ≠ ⊥ := by
      intro h0
      apply hmin i hi1 hi2
      rw [eq_bot_iff]
      haveI : FiniteDimensional K (S.grU k i) := grA_W_fd (fun f hf => hf.1)
      have : finrank K (S.grU k i) = 0 := by rw [← he1, h0, finrank_bot]
      rw [Submodule.finrank_eq_zero.1 this]
    have := S.grG_b_pos hne
    omega
  have hone := S.gr_block_one_new ht1a ht1b
    (fun i h1 h2 => ⟨hα i (by omega) (by omega), hnodown i h1 h2⟩) hb1
  rw [ht1c, finrank_bot] at hone
  omega

/-- A stage lowers `dim U_k` by at most one. -/
theorem grG_drop_le {k i : ℕ} : finrank K (S.grU k i) ≤ finrank K (S.grU k (i + 1)) + 1 := by
  haveI : FiniteDimensional K (S.grU k i) := grA_W_fd (W := S.grU k i) (k := k) (fun f hf => hf.1)
  by_cases hJ : S.grJump k i
  · obtain ⟨r, -, -, hR⟩ := S.grC_jump_row (S.grC_jump_lt hJ) hJ
    rw [S.grC_U_sup hR]
    by_cases hex : ∃ f ∈ S.grU k i, S.grAct r f ≠ 0
    · obtain ⟨f0, hf0, hrf0⟩ := hex
      have := grD_finrank_ker (W := S.grU k i) (S.grAct r) hf0 hrf0
      omega
    · push Not at hex
      rw [inf_eq_left.2 fun f hf => hex f hf]
      omega
  · rw [S.grC_U_congr (S.grC_nojump hJ)]
    omega

open Classical in
/-- `dim U_k(s₁) ≤ dim U_k(s₂) + #(new stages in [s₁, s₂))`. -/
theorem grG_new_count {k s₁ s₂ : ℕ} (hs : s₁ ≤ s₂) :
    finrank K (S.grU k s₁) ≤ finrank K (S.grU k s₂) +
      (Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s₂ ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card := by
  induction s₂, hs using Nat.le_induction with
  | base => omega
  | succ s hs1 ih =>
    have hdrop := S.grG_drop_le (k := k) (i := s)
    haveI : FiniteDimensional K (S.grU k s) := grA_W_fd (W := S.grU k s) (k := k) (fun f hf => hf.1)
    have hmono := Submodule.finrank_mono (S.grD_U_mono_s k (Nat.le_succ s))
    have hsub : Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i)) ⊆
        Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧ (i : ℕ) < s + 1 ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i)) := by
      intro i hi
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hi ⊢
      exact ⟨hi.1, by omega, hi.2.2⟩
    by_cases hnew : finrank K (S.grU k (s + 1)) + 1 = finrank K (S.grU k s)
    · by_cases hsn : s < n
      · have hlt := Finset.card_lt_card (Finset.ssubset_iff_subset_ne.2 ⟨hsub, fun heq => by
          have hmem : (⟨s, hsn⟩ : Fin n) ∈ Finset.univ.filter (fun i : Fin n => s₁ ≤ (i : ℕ) ∧
              (i : ℕ) < s + 1 ∧ finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i)) := by
            simp only [Finset.mem_filter, Finset.mem_univ, true_and]
            exact ⟨hs1, by omega, hnew⟩
          rw [← heq] at hmem
          simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hmem
          omega⟩)
        omega
      · -- past the last stage nothing changes
        have : S.grU k (s + 1) = S.grU k s := by
          apply S.grC_U_congr
          refine le_antisymm (fun u hu => ⟨hu.1, fun i _ => hu.2.1 i (by have := i.2; omega),
            hu.2.2⟩) (S.grD_rows_mono k (Nat.le_succ s))
        rw [this] at hnew; omega
    · have := Finset.card_le_card hsub
      omega

/-- A new stage that is not an alpha is a beta or rho, with the bridge functional nonzero on `U_k`. -/
theorem grG_new_bridge [CharZero K] {k i : ℕ} (hα : ¬ S.grAlpha k i)
    (hnew : finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i)) :
    ∃ (hi : i < n) (r : Fin n → K), S.grAct r ∈ grPhi (S.grU k i) (S.d ⟨i, hi⟩) ∧
      (∃ f ∈ S.grU k i, S.grAct r f ≠ 0) ∧
      S.grU k (i + 1) = S.grU k i ⊓ LinearMap.ker (S.grAct r) := by
  by_cases hJ : S.grJump (k + 1) i
  · have hi := S.grC_jump_lt hJ
    obtain ⟨r, -, hφ, hUk, -⟩ := S.grG_bridge hi hJ
    refine ⟨hi, r, hφ, ?_, hUk⟩
    by_contra hno
    push Not at hno
    have : S.grU k (i + 1) = S.grU k i := by rw [hUk]; exact inf_eq_left.2 fun f hf => hno f hf
    rw [this] at hnew; omega
  · have hJk : ¬ S.grJump k i := fun h => hα ⟨h, hJ⟩
    rw [S.grC_U_congr (S.grC_nojump hJk)] at hnew; omega

/-- Stages that are not new do not change `U_k`. -/
theorem grG_U_const {k i j : ℕ} (hij : i ≤ j)
    (hnone : ∀ l, i ≤ l → l < j → ¬ finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l)) :
    S.grU k j = S.grU k i := by
  induction j, hij using Nat.le_induction with
  | base => rfl
  | succ j hj ih =>
    rw [← ih (fun l h1 h2 => hnone l h1 (by omega))]
    haveI : FiniteDimensional K (S.grU k j) := grA_W_fd (W := S.grU k j) (k := k) (fun f hf => hf.1)
    have h1 := S.grG_drop_le (k := k) (i := j)
    have h2 := hnone j hj (show j < j + 1 by omega)
    have h3 := Submodule.finrank_mono (S.grD_U_mono_s k (show j ≤ j + 1 by omega))
    exact Submodule.eq_of_le_of_finrank_eq (S.grD_U_mono_s k (show j ≤ j + 1 by omega)) (by omega)

/-- One step of [G10] Lemma 3 ([G10] Lemma 2 along the run): after a new stage with node `c ≠ 0`
at a regular state with `x ≥ 3`, the next new stage has node `0` or `c`. -/
theorem grG_next_node [CharZero K] {k i j : ℕ} (hαi : ¬ S.grAlpha k i) (hαj : ¬ S.grAlpha k j)
    (hij : i < j)
    (hnewi : finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i))
    (hnewj : finrank K (S.grU k (j + 1)) + 1 = finrank K (S.grU k j))
    (hnone : ∀ l, i + 1 ≤ l → l < j → ¬ finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l))
    (hx : 3 ≤ finrank K (S.grU k i))
    (hreg : finrank K (grQ1 (S.grU k i)) = finrank K (S.grU k i) + 2)
    (hi : i < n) (hj : j < n) (hc : S.d ⟨i, hi⟩ ≠ 0) :
    S.d ⟨j, hj⟩ = 0 ∨ S.d ⟨j, hj⟩ = S.d ⟨i, hi⟩ := by
  obtain ⟨hi', r, hφ, hφne, hUi⟩ := S.grG_new_bridge hαi hnewi
  obtain ⟨hj', r', hψ, hψne, -⟩ := S.grG_new_bridge hαj hnewj
  have hsig := gr_L2 (W := S.grU k i) (k := k) (fun f hf => hf.1) hx hreg hc hφ hφne
  have hUj : S.grU k j = S.grU k i ⊓ LinearMap.ker (S.grAct r) := by
    rw [← hUi]; exact S.grG_U_const (by omega) hnone
  have hmem : S.d ⟨j, hj'⟩ ∈ grSigma (S.grU k i ⊓ LinearMap.ker (S.grAct r)) := by
    rw [← hUj]; exact ⟨_, hψ, hψne⟩
  have := hsig hmem
  simpa using this

/-- A new stage with node `≠ 0` (inside a block with `b = 2`) sits at a regular state: otherwise
`U_k = t^d P_m` ([S2] Lemma 2) and `Φ_c(U_k)` vanishes on `U_k` for `c ≠ 0`. -/
theorem grG_nonzero_regular [CharZero K] {k s t i : ℕ} (hst : s ≤ t)
    (hblock : ∀ l : ℕ, s ≤ l → l < t → ¬ S.grAlpha k l ∧ ¬ S.grDown k l)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hsi : s ≤ i) (hit : i < t) (hi : i < n)
    (hnew : finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i)) (hc : S.d ⟨i, hi⟩ ≠ 0) :
    finrank K (grQ1 (S.grU k i)) = finrank K (S.grU k i) + 2 := by
  obtain ⟨hi', r, hφ, ⟨f0, hf0, hrf0⟩, -⟩ := S.grG_new_bridge (hblock i hsi hit).1 hnew
  have hbi := S.grG_b_block hsi (fun l h1 h2 => hblock l h1 (by omega))
  haveI : FiniteDimensional K (S.grU (k + 1) i) :=
    grA_W_fd (W := S.grU (k + 1) i) (k := k + 1) (fun f hf => hf.1)
  have hne : S.grU k i ≠ ⊥ := by
    intro h0; rw [h0] at hf0; exact hrf0 (by rw [(Submodule.mem_bot K).1 hf0, map_zero])
  have hge := grA_Q1_ge (Y := S.grU k i) (k := k) (fun f hf => hf.1) hne
  have hle := Submodule.finrank_mono (S.grD_Q1_le k i)
  by_contra hreg
  have h1 : finrank K (grQ1 (S.grU k i)) = finrank K (S.grU k i) + 1 := by omega
  obtain ⟨d, m, -, hform⟩ := gr_monomial_block (W := S.grU k i) (k := k) (fun f hf => hf.1) hne h1
  rw [hform] at hφ hf0
  exact hrf0 (grA_sigma_mono hc hφ f0 hf0)

/-- [G10] Lemma 3, two or more new stages (all of node `0`) between `i` and `j`: via [G10]
Lemma 4 (i) (node `0` is used only once unless a state is spanned by monomials) and the repair
[C10] 2.1. Not yet proved. -/
theorem grG_L3_gap_two [CharZero K] {k s t i j : ℕ} (hk : 5 ≤ k) (hst : s ≤ t) (ht : t ≤ n)
    (hblock : ∀ l : ℕ, s ≤ l → l < t → ¬ S.grAlpha k l ∧ ¬ S.grDown k l)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hsi : s ≤ i) (hij : i < j) (hjt : j < t) (hi : i < n) (hj : j < n)
    (hnewi : finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i))
    (hnewj : finrank K (S.grU k (j + 1)) + 1 = finrank K (S.grU k j))
    (hxj : 2 ≤ finrank K (S.grU k j)) (hci : S.d ⟨i, hi⟩ ≠ 0) (hcj : S.d ⟨j, hj⟩ ≠ 0)
    (hzero : ∀ l (hl : l < n), i < l → l < j →
      finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l) → S.d ⟨l, hl⟩ = 0)
    (htwo : ∃ l₁ l₂, i < l₁ ∧ l₁ < l₂ ∧ l₂ < j ∧
      finrank K (S.grU k (l₁ + 1)) + 1 = finrank K (S.grU k l₁) ∧
      finrank K (S.grU k (l₂ + 1)) + 1 = finrank K (S.grU k l₂)) :
    S.d ⟨j, hj⟩ = S.d ⟨i, hi⟩ := by
  sorry

/-- [G10] Lemma 3, one new stage (node `0`) between `i` and `j`, in the case `Σ(W) = {0}` for the
state `W = U_k(i+1)` (the case "Σ(W) = {0}" of the proof of [G10] Lemma 3). Not yet proved. -/
theorem grG_L3_gap_sigma0 [CharZero K] {k s t i j : ℕ} (hk : 5 ≤ k) (hst : s ≤ t) (ht : t ≤ n)
    (hblock : ∀ l : ℕ, s ≤ l → l < t → ¬ S.grAlpha k l ∧ ¬ S.grDown k l)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hsi : s ≤ i) (hij : i < j) (hjt : j < t) (hi : i < n) (hj : j < n)
    (hnewi : finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i))
    (hnewj : finrank K (S.grU k (j + 1)) + 1 = finrank K (S.grU k j))
    (hxj : 2 ≤ finrank K (S.grU k j)) (hci : S.d ⟨i, hi⟩ ≠ 0) (hcj : S.d ⟨j, hj⟩ ≠ 0)
    (hzero : ∀ l (hl : l < n), i < l → l < j →
      finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l) → S.d ⟨l, hl⟩ = 0)
    (hX : S.d ⟨i, hi⟩ ∉ grSigma (S.grU k (i + 1)))
    {l₁ : ℕ} (hl₁ : i < l₁ ∧ l₁ < j ∧ finrank K (S.grU k (l₁ + 1)) + 1 = finrank K (S.grU k l₁))
    (honly : ∀ l, i < l → l < j → finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l) → l = l₁) :
    S.d ⟨j, hj⟩ = S.d ⟨i, hi⟩ := by
  sorry

/-- [G10] Lemma 3, the case with new stages of node `0` between two new stages `i < j` with
nonzero nodes. The subcase "one node-`0` stage and `X ∈ Σ(W)`" is proved here; the others are
`grG_L3_gap_two`, `grG_L3_gap_sigma0`. -/
theorem grG_L3_gap [CharZero K] {k s t i j : ℕ} (hk : 5 ≤ k) (hst : s ≤ t) (ht : t ≤ n)
    (hblock : ∀ l : ℕ, s ≤ l → l < t → ¬ S.grAlpha k l ∧ ¬ S.grDown k l)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hsi : s ≤ i) (hij : i < j) (hjt : j < t) (hi : i < n) (hj : j < n)
    (hnewi : finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i))
    (hnewj : finrank K (S.grU k (j + 1)) + 1 = finrank K (S.grU k j))
    (hxj : 2 ≤ finrank K (S.grU k j)) (hci : S.d ⟨i, hi⟩ ≠ 0) (hcj : S.d ⟨j, hj⟩ ≠ 0)
    (hzero : ∀ l (hl : l < n), i < l → l < j →
      finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l) → S.d ⟨l, hl⟩ = 0)
    (hsome : ∃ l, i < l ∧ l < j ∧ finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l)) :
    S.d ⟨j, hj⟩ = S.d ⟨i, hi⟩ := by
  classical
  obtain ⟨l₁, ⟨hil, hlj, hnewl⟩, hminl⟩ : ∃ l₁, (i < l₁ ∧ l₁ < j ∧
      finrank K (S.grU k (l₁ + 1)) + 1 = finrank K (S.grU k l₁)) ∧
      ∀ l, l < l₁ → ¬ (i < l ∧ l < j ∧ finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l)) :=
    ⟨Nat.find hsome, Nat.find_spec hsome, fun l hl => Nat.find_min hsome hl⟩
  by_cases htwo : ∃ l₂, l₁ < l₂ ∧ l₂ < j ∧ finrank K (S.grU k (l₂ + 1)) + 1 = finrank K (S.grU k l₂)
  · obtain ⟨l₂, h1, h2, h3⟩ := htwo
    exact S.grG_L3_gap_two hk hst ht hblock hb hsi hij hjt hi hj hnewi hnewj hxj hci hcj hzero
      ⟨l₁, l₂, hil, h1, h2, hnewl, h3⟩
  push Not at htwo
  have honly : ∀ l, i < l → l < j → finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l) →
      l = l₁ := by
    intro l h1 h2 h3
    rcases Nat.lt_trichotomy l l₁ with h | h | h
    · exact absurd ⟨h1, h2, h3⟩ (hminl l h)
    · exact h
    · exact absurd h3 (htwo l h h2)
  by_cases hX : S.d ⟨i, hi⟩ ∈ grSigma (S.grU k (i + 1))
  swap
  · exact S.grG_L3_gap_sigma0 hk hst ht hblock hb hsi hij hjt hi hj hnewi hnewj hxj hci hcj hzero
      hX ⟨hil, hlj, hnewl⟩ honly
  have hmono : ∀ a b, a ≤ b → finrank K (S.grU k b) ≤ finrank K (S.grU k a) := by
    intro a b hab
    haveI : FiniteDimensional K (S.grU k a) := grA_W_fd (W := S.grU k a) (k := k) (fun f hf => hf.1)
    exact Submodule.finrank_mono (S.grD_U_mono_s k hab)
  have hln : l₁ < n := by omega
  have hdl : S.d ⟨l₁, hln⟩ = 0 := hzero l₁ hln hil hlj hnewl
  -- the states
  have hW : S.grU k l₁ = S.grU k (i + 1) :=
    S.grG_U_const (by omega) fun l h1 h2 h3 => by have := honly l (by omega) (by omega) h3; omega
  have hW' : S.grU k j = S.grU k (l₁ + 1) :=
    S.grG_U_const (by omega) fun l h1 h2 h3 => by have := honly l (by omega) h2 h3; omega
  have hxl := hmono (l₁ + 1) j (by omega)
  have hxi1 := hmono (i + 1) l₁ (by omega)
  -- bridge functionals at `i`, `l₁`, `j`
  obtain ⟨hin', φ, hφ, hφne, hUi⟩ := S.grG_new_bridge (hblock i hsi (by omega)).1 hnewi
  obtain ⟨hln', φ₀, hφ₀, hφ₀ne, hUl⟩ := S.grG_new_bridge (hblock l₁ (by omega) (by omega)).1 hnewl
  obtain ⟨hjn', ψ, hψ, hψne, -⟩ := S.grG_new_bridge (hblock j (by omega) hjt).1 hnewj
  set W := S.grU k (i + 1) with hWdef
  have hWV : W ≤ grV k := fun f hf => hf.1
  -- `W` is regular (otherwise `Σ(W) = {0}`)
  obtain ⟨fX, hfX, w₁, hw₁, hfw₁⟩ := hX
  have hbi := S.grG_b_block (show s ≤ i + 1 by omega) (fun l h1 h2 => hblock l h1 (by omega))
  haveI : FiniteDimensional K (S.grU (k + 1) (i + 1)) :=
    grA_W_fd (W := S.grU (k + 1) (i + 1)) (k := k + 1) (fun f hf => hf.1)
  have hWne : W ≠ ⊥ := by
    intro h0; rw [h0] at hw₁; exact hfw₁ (by rw [(Submodule.mem_bot K).1 hw₁, map_zero])
  have hregW : finrank K (grQ1 W) = finrank K W + 2 := by
    have hge := grA_Q1_ge (Y := W) (k := k) hWV hWne
    have hle := Submodule.finrank_mono (S.grD_Q1_le k (i + 1))
    rw [← hWdef] at hle hbi
    by_contra hreg
    have h1 : finrank K (grQ1 W) = finrank K W + 1 := by omega
    obtain ⟨d, m, -, hform⟩ := gr_monomial_block (W := W) (k := k) hWV hWne h1
    rw [hform] at hfX hw₁
    exact hfw₁ (grA_sigma_mono hci hfX w₁ hw₁)
  -- `f_X` stays nonzero on `W' = W ∩ ker φ₀`
  rw [hW] at hφ₀ hφ₀ne hUl
  rw [hdl] at hφ₀
  have hfX' : ∃ w ∈ W ⊓ LinearMap.ker (S.grAct φ₀), fX w ≠ 0 := by
    by_contra hno
    push Not at hno
    obtain ⟨κ, hκ⟩ := grA_mult W fX (S.grAct φ₀) hφ₀ne fun y hy h0 => hno y ⟨hy, LinearMap.mem_ker.2 h0⟩
    have := grA_L1i (k := k) hWV (by omega) hregW hci hfX hφ₀ hκ w₁ hw₁
    exact hfw₁ this
  -- nodes at `W' = U_k(j)`
  have hW'eq : S.grU k j = W ⊓ LinearMap.ker (S.grAct φ₀) := by rw [hW', hUl]
  have hXS : S.d ⟨i, hi⟩ ∈ grSigma (S.grU k j) := by
    rw [hW'eq]
    obtain ⟨w, hw, hfw⟩ := hfX'
    exact ⟨fX, fun v hv => hfX v hv.1, w, hw, hfw⟩
  have hjS : S.d ⟨j, hj⟩ ∈ grSigma (S.grU k j) := ⟨S.grAct ψ, hψ, hψne⟩
  have hjne : S.grU k j ≠ ⊥ := by
    intro h0; rw [h0, finrank_bot] at hxj; omega
  have h0S := gr_L1_zero (W := S.grU k j) (k := k) (fun f hf => hf.1) hjne
  have hregj := S.grG_nonzero_regular hst hblock hb (by omega) hjt hj hnewj hcj
  rcases gr_L1_two (W := S.grU k j) (k := k) (fun f hf => hf.1) hxj hregj hjS hXS h0S with
    h | h | h
  · exact h
  · exact absurd h hcj
  · exact absurd h hci

/-- One step of [G10] Lemma 3: consecutive new stages with nonzero nodes (at states `x ≥ 2`) have the
same node. -/
theorem grG_L3_step [CharZero K] {k s t i j : ℕ} (hk : 5 ≤ k) (hst : s ≤ t) (ht : t ≤ n)
    (hblock : ∀ l : ℕ, s ≤ l → l < t → ¬ S.grAlpha k l ∧ ¬ S.grDown k l)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hi : ∃ hi : i < n, s ≤ i ∧ i < t ∧
      finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i) ∧ 2 ≤ finrank K (S.grU k i) ∧
      S.d ⟨i, hi⟩ ≠ 0)
    (hj : ∃ hj : j < n, s ≤ j ∧ j < t ∧
      finrank K (S.grU k (j + 1)) + 1 = finrank K (S.grU k j) ∧ 2 ≤ finrank K (S.grU k j) ∧
      S.d ⟨j, hj⟩ ≠ 0)
    (hij : i < j)
    (hbetween : ∀ l, i < l → l < j → ¬ ∃ hl : l < n, s ≤ l ∧ l < t ∧
      finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l) ∧ 2 ≤ finrank K (S.grU k l) ∧
      S.d ⟨l, hl⟩ ≠ 0) :
    S.d ⟨j, hj.1⟩ = S.d ⟨i, hi.1⟩ := by
  obtain ⟨hin, hsi, hit, hnewi, hxi, hci⟩ := hi
  obtain ⟨hjn, hsj, hjt, hnewj, hxj, hcj⟩ := hj
  -- monotonicity of `x`
  have hmono : ∀ a b, a ≤ b → finrank K (S.grU k b) ≤ finrank K (S.grU k a) := by
    intro a b hab
    haveI : FiniteDimensional K (S.grU k a) := grA_W_fd (W := S.grU k a) (k := k) (fun f hf => hf.1)
    exact Submodule.finrank_mono (S.grD_U_mono_s k hab)
  have hzero : ∀ l (hl : l < n), i < l → l < j →
      finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l) → S.d ⟨l, hl⟩ = 0 := by
    intro l hl h1 h2 hnew
    by_contra hd
    have := hmono (l + 1) j (by omega)
    exact hbetween l h1 h2 ⟨hl, by omega, by omega, hnew, by omega, hd⟩
  by_cases hsome : ∃ l, i < l ∧ l < j ∧ finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l)
  · exact S.grG_L3_gap hk hst ht hblock hb hsi hij hjt hin hjn hnewi hnewj hxj hci hcj hzero hsome
  · push Not at hsome
    have hx3 : 3 ≤ finrank K (S.grU k i) := by
      have := hmono (i + 1) j (by omega); omega
    have hreg := S.grG_nonzero_regular hst hblock hb hsi hit hin hnewi hci
    rcases S.grG_next_node (hblock i hsi hit).1 (hblock j hsj hjt).1 hij hnewi hnewj
      (fun l h1 h2 => hsome l (by omega) h2) hx3 hreg hin hjn hci with h | h
    · exact absurd h hcj
    · exact h

/-- [G10] Lemma 3 with [C10] 2.1 (via [G10] Lemmas 1, 2 = `gr_L1_two`, `gr_L2` along the run of
`grG_stage_cases`, and [G10] Lemma 4 (i)): in a block without alpha and down stages that starts with
`b = 2`, the nodes of the new stages at states with `x ≥ 2` take at most one value other than `0`.
Not yet proved. -/
theorem grG_L3 [CharZero K] {k s t : ℕ} (hk : 5 ≤ k) (hst : s ≤ t) (ht : t ≤ n)
    (hblock : ∀ i : ℕ, s ≤ i → i < t → ¬ S.grAlpha k i ∧ ¬ S.grDown k i)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2) :
    ∃ X₀ : K, ∀ i : Fin n, s ≤ (i : ℕ) → (i : ℕ) < t →
      finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i) →
      2 ≤ finrank K (S.grU k i) → S.d i = 0 ∨ S.d i = X₀ := by
  classical
  -- the new stages at states `x ≥ 2` with a nonzero node
  set N : ℕ → Prop := fun j => ∃ hj : j < n, s ≤ j ∧ j < t ∧
    finrank K (S.grU k (j + 1)) + 1 = finrank K (S.grU k j) ∧ 2 ≤ finrank K (S.grU k j) ∧
    S.d ⟨j, hj⟩ ≠ 0 with hN
  by_cases hex : ∃ j, N j
  · obtain ⟨i0, hi0, hmin0⟩ : ∃ i0, N i0 ∧ ∀ j, j < i0 → ¬ N j :=
      ⟨Nat.find hex, Nat.find_spec hex, fun j hj => Nat.find_min hex hj⟩
    have hi0n : i0 < n := hi0.1
    refine ⟨S.d ⟨i0, hi0n⟩, ?_⟩
    have key : ∀ j, ∀ hj : N j, S.d ⟨j, hj.1⟩ = S.d ⟨i0, hi0n⟩ := by
      intro j
      induction j using Nat.strong_induction_on with
      | _ j ih =>
        intro hj
        by_cases hji : j = i0
        · subst hji; rfl
        have hlt : i0 < j := by
          rcases Nat.lt_or_gt_of_ne hji with h | h
          · exact absurd hj (hmin0 j h)
          · exact h
        -- the last element of `N` before `j`
        have hexb : ∃ l, l < j ∧ N l := ⟨i0, hlt, hi0⟩
        obtain ⟨i, ⟨hij, hi⟩, hmax⟩ : ∃ i, (i < j ∧ N i) ∧ ∀ l, i < l → l < j → ¬ N l := by
          set L := (Finset.range j).filter N with hL
          have hLne : L.Nonempty := ⟨i0, by simp [hL, hlt, hi0]⟩
          have hmem := Finset.max'_mem L hLne
          simp only [hL, Finset.mem_filter, Finset.mem_range] at hmem
          refine ⟨L.max' hLne, hmem, fun l h1 h2 h3 => ?_⟩
          have : l ≤ L.max' hLne := Finset.le_max' L l (by simp [hL, h2, h3])
          omega
        rw [← ih i hij hi]
        exact S.grG_L3_step hk hst ht hblock hb hi hj hij fun l h1 h2 hl => hmax l h1 h2 hl
    intro i hi1 hi2 hnew hge
    by_cases hd : S.d i = 0
    · exact Or.inl hd
    · right
      exact key i ⟨i.2, hi1, hi2, hnew, hge, hd⟩
  · push Not at hex
    refine ⟨0, fun i hi1 hi2 hnew hge => Or.inl ?_⟩
    by_contra hd
    exact hex i ⟨i.2, hi1, hi2, hnew, hge, hd⟩

open Classical in
/-- [G10] Lemma 4 (i) with [C10] 2.1, as used in the case without down stage: given the nodes
`0, X₀` of `grG_L3`, either all new stages of the block have node `0` or `X₀`, or the nodes `0` and
`X₀` are used at most three times in all. Not yet proved. -/
theorem grG_L4i_nodown [CharZero K] {k s t : ℕ} (hk : 5 ≤ k) (hst : s ≤ t) (ht : t ≤ n)
    (hblock : ∀ i : ℕ, s ≤ i → i < t → ¬ S.grAlpha k i ∧ ¬ S.grDown k i)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2) (hend : S.grU k t = ⊥)
    (X₀ : K) (hX : ∀ i : Fin n, s ≤ (i : ℕ) → (i : ℕ) < t →
      finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i) →
      2 ≤ finrank K (S.grU k i) → S.d i = 0 ∨ S.d i = X₀) :
    (Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t ∧ S.d i = 0 ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card +
      (Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t ∧ S.d i = X₀ ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card ≤ 3 ∨
    ∀ i : Fin n, s ≤ (i : ℕ) → (i : ℕ) < t →
      finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i) → S.d i = 0 ∨ S.d i = X₀ := by
  sorry

/-- [G10] Lemma 4 (ii), first case ([G10] proof, "a down stage comes while `W ≠ 0`"): `t` is the
first down stage at or after `s`, and `U_k(t) ≠ 0`. Not yet proved. -/
theorem grG_L4_down [CharZero K] {k s t : ℕ} (hk : 5 ≤ k)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hα : ∀ i : ℕ, s ≤ i → i < n → ¬ S.grAlpha k i) (hend : S.grU k n = ⊥)
    (hst : s ≤ t) (ht : t < n) (hdown : S.grDown k t) (hne : S.grU k t ≠ ⊥)
    (hfirst : ∀ i : ℕ, s ≤ i → i < t → ¬ S.grDown k i) :
    finrank K (S.grU k s) ≤ 4 := by
  classical
  have hblk : ∀ i : ℕ, s ≤ i → i < t → ¬ S.grAlpha k i ∧ ¬ S.grDown k i :=
    fun i h1 h2 => ⟨hα i h1 (by omega), hfirst i h1 h2⟩
  have htail := S.grG_down_tail hb hα hend hst ht hdown hfirst
  haveI hWfd : FiniteDimensional K (S.grU k t) := grA_W_fd (W := S.grU k t) (k := k) (fun f hf => hf.1)
  haveI hEfd : FiniteDimensional K (S.grU (k + 1) t) :=
    grA_W_fd (W := S.grU (k + 1) t) (k := k + 1) (fun f hf => hf.1)
  have hx1 : 1 ≤ finrank K (S.grU k t) := by
    rcases Nat.eq_zero_or_pos (finrank K (S.grU k t)) with h | h
    · exact absurd (Submodule.finrank_eq_zero.1 h) hne
    · exact h
  have hbt := S.grG_b_block hst hblk
  have hEdim : finrank K (S.grU (k + 1) t) = finrank K (S.grU k t) + 2 := by omega
  obtain ⟨hd1, hd2⟩ := hdown
  -- `U_k(t) = t^d P_0`
  have hWeq : S.grU k (t + 1) = S.grU k t :=
    Submodule.eq_of_le_of_finrank_eq (S.grD_U_mono_s k (Nat.le_succ t)) hd1
  have hneW : S.grU k (t + 1) ≠ ⊥ := by rw [hWeq]; exact hne
  haveI hQfd : FiniteDimensional K (S.grU (k + 1) (t + 1)) :=
    grA_W_fd (W := S.grU (k + 1) (t + 1)) (k := k + 1) (fun f hf => hf.1)
  have hQ1 := grA_Q1_ge (Y := S.grU k (t + 1)) (k := k) (fun f hf => hf.1) hneW
  have hQ2 := Submodule.finrank_mono (S.grD_Q1_le k (t + 1))
  have hQeq : finrank K (grQ1 (S.grU k (t + 1))) = finrank K (S.grU k (t + 1)) + 1 := by omega
  obtain ⟨d, m, hd, hform⟩ :=
    gr_monomial_block (W := S.grU k (t + 1)) (k := k) (fun f hf => hf.1) hneW hQeq
  have hm : m = 0 := by
    have := grA_mono_finrank (K := K) d m
    rw [← hform, hWeq] at this
    omega
  subst hm
  have hXd : (X : K[X]) ^ d ∈ S.grU (k + 1) t := by
    have := grA_mono_mem (K := K) (d := d) (m := 0) (le_refl 0) 1
    rw [one_smul, add_zero, ← hform, hWeq] at this
    exact S.grD_U_mono_j k t this
  -- the nodes: by Lemma 3, `0` and one more value `X₀`
  obtain ⟨X₀, hnodes⟩ := S.grG_L3 hk hst ht.le hblk hb
  set C : K → ℕ := fun lam => (Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t ∧
      S.d i = lam ∧ finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card with hC
  have hC2 : ∀ lam, C lam ≤ 2 := by
    intro lam
    have := S.grG_count_le hst ht.le hblk lam
    simp only [hC]
    omega
  have hC1 : X₀ ≠ 0 → C X₀ ≤ 1 := by
    intro hX0
    have h1 := S.grG_block_count hst ht.le hblk X₀
    set Eig := S.grU k s ⊓ (S.grU (k + 1) t).comap (LinearMap.mulLeft K (X - Polynomial.C X₀))
    have hinj : Function.Injective (LinearMap.mulLeft K (X - Polynomial.C X₀)) :=
      grA_mulLeft_injective (X_sub_C_ne_zero X₀)
    have h2 : finrank K Eig ≤ finrank K ↥(S.grU (k + 1) t ⊓ LinearMap.ker (Polynomial.leval X₀)) := by
      haveI : FiniteDimensional K ↥(S.grU (k + 1) t ⊓ LinearMap.ker (Polynomial.leval X₀)) :=
        Submodule.finiteDimensional_of_le inf_le_left
      rw [(Submodule.equivMapOfInjective _ hinj Eig).finrank_eq]
      refine Submodule.finrank_mono (Submodule.map_le_iff_le_comap.2 fun f hf => ⟨hf.2, ?_⟩)
      show Polynomial.leval X₀ ((LinearMap.mulLeft K (X - Polynomial.C X₀)) f) = 0
      simp
    have h3 := grD_finrank_ker (W := S.grU (k + 1) t) (Polynomial.leval X₀) hXd
      (by simp [hX0])
    simp only [hC]
    omega
  -- count the new stages
  have hcount := S.grG_new_count (k := k) hst
  have hsplit : (Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t ∧
      finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card ≤ C 0 + C X₀ := by
    simp only [hC]
    refine le_trans (Finset.card_le_card ?_) (Finset.card_union_le _ _)
    intro i hi
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_union] at hi ⊢
    have hge : 2 ≤ finrank K (S.grU k i) := by
      haveI : FiniteDimensional K (S.grU k ((i : ℕ) + 1)) :=
        grA_W_fd (W := S.grU k ((i : ℕ) + 1)) (k := k) (fun f hf => hf.1)
      have := Submodule.finrank_mono (S.grD_U_mono_s k (show (i : ℕ) + 1 ≤ t by omega))
      omega
    rcases hnodes i hi.1 hi.2.1 hi.2.2 hge with h | h
    · exact Or.inl ⟨hi.1, hi.2.1, h, hi.2.2⟩
    · exact Or.inr ⟨hi.1, hi.2.1, h, hi.2.2⟩
  by_cases hX0 : X₀ = 0
  · have hsplit' : (Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card ≤ C 0 := by
      simp only [hC]
      refine Finset.card_le_card fun i hi => ?_
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hi ⊢
      have hge : 2 ≤ finrank K (S.grU k i) := by
        haveI : FiniteDimensional K (S.grU k ((i : ℕ) + 1)) :=
          grA_W_fd (W := S.grU k ((i : ℕ) + 1)) (k := k) (fun f hf => hf.1)
        have := Submodule.finrank_mono (S.grD_U_mono_s k (show (i : ℕ) + 1 ≤ t by omega))
        omega
      rcases hnodes i hi.1 hi.2.1 hi.2.2 hge with h | h
      · exact ⟨hi.1, hi.2.1, h, hi.2.2⟩
      · exact ⟨hi.1, hi.2.1, by rw [h, hX0], hi.2.2⟩
    have := hC2 0
    omega
  · have := hC2 0
    have := hC1 hX0
    omega

/-- [G10] Lemma 4 (ii), second case (no down stage while `W ≠ 0`), with the repair [C10] 2.1
(monomial spaces) and Lemmas 1-3, 4 (i) of [G10] along the run. Not yet proved. -/
theorem grG_L4_nodown [CharZero K] {k s : ℕ} (hk : 5 ≤ k)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hα : ∀ i : ℕ, s ≤ i → i < n → ¬ S.grAlpha k i) (hend : S.grU k n = ⊥)
    (hno : ∀ t : ℕ, s ≤ t → t < n → S.grDown k t → S.grU k t = ⊥) :
    finrank K (S.grU k s) ≤ 4 := by
  classical
  haveI hUs : FiniteDimensional K (S.grU k s) := grA_W_fd (W := S.grU k s) (k := k) (fun f hf => hf.1)
  by_cases hsn : n ≤ s
  · have h := S.grD_U_mono_s k hsn
    rw [hend] at h
    rw [le_bot_iff.1 h, finrank_bot]; omega
  push Not at hsn
  have hex : ∃ t, s ≤ t ∧ t ≤ n ∧ S.grU k t = ⊥ := ⟨n, hsn.le, le_rfl, hend⟩
  obtain ⟨t0, ⟨ht0a, ht0b, ht0c⟩, hmin⟩ : ∃ t0, (s ≤ t0 ∧ t0 ≤ n ∧ S.grU k t0 = ⊥) ∧
      ∀ i, s ≤ i → i < t0 → S.grU k i ≠ ⊥ :=
    ⟨Nat.find hex, Nat.find_spec hex, fun i h1 h2 h3 =>
      Nat.find_min hex h2 ⟨h1, by have := (Nat.find_spec hex).2.1; omega, h3⟩⟩
  have hblk : ∀ i : ℕ, s ≤ i → i < t0 → ¬ S.grAlpha k i ∧ ¬ S.grDown k i :=
    fun i h1 h2 => ⟨hα i h1 (by omega), fun hd => hmin i h1 h2 (hno i h1 (by omega) hd)⟩
  have hx0 : finrank K (S.grU k t0) = 0 := by rw [ht0c, finrank_bot]
  have hcount := S.grG_new_count (k := k) ht0a
  set C : K → ℕ := fun lam => (Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t0 ∧
      S.d i = lam ∧ finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card with hC
  have hbt := S.grG_b_block ht0a hblk
  have hC2 : ∀ lam, C lam ≤ 2 := by
    intro lam
    have := S.grG_count_le ht0a ht0b hblk lam
    simp only [hC]
    omega
  obtain ⟨X₀, hnodes⟩ := S.grG_L3 hk ht0a ht0b hblk hb
  have h20 := hC2 0
  have h2X := hC2 X₀
  rcases S.grG_L4i_nodown hk ht0a ht0b hblk hb ht0c X₀ hnodes with h3 | hall
  · -- the new stages: nodes `0`, `X₀`, and at most one stage at `x = 1`
    set F1 := Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t0 ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i) ∧
        finrank K (S.grU k i) = 1) with hF1
    have hF1card : F1.card ≤ 1 := by
      refine Finset.card_le_one.2 fun a ha b hb' => ?_
      simp only [hF1, Finset.mem_filter, Finset.mem_univ, true_and] at ha hb'
      by_contra hab
      have hlt : (a : ℕ) < b ∨ (b : ℕ) < a := by
        rcases Nat.lt_or_gt_of_ne (fun h => hab (Fin.ext h)) with h | h
        · exact Or.inl h
        · exact Or.inr h
      rcases hlt with h | h
      · haveI : FiniteDimensional K (S.grU k ((a : ℕ) + 1)) :=
          grA_W_fd (W := S.grU k ((a : ℕ) + 1)) (k := k) (fun f hf => hf.1)
        have := Submodule.finrank_mono (S.grD_U_mono_s k (show (a : ℕ) + 1 ≤ b by omega))
        omega
      · haveI : FiniteDimensional K (S.grU k ((b : ℕ) + 1)) :=
          grA_W_fd (W := S.grU k ((b : ℕ) + 1)) (k := k) (fun f hf => hf.1)
        have := Submodule.finrank_mono (S.grD_U_mono_s k (show (b : ℕ) + 1 ≤ a by omega))
        omega
    have hsplit : (Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t0 ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card ≤ C 0 + C X₀ + F1.card := by
      simp only [hC]
      refine le_trans (Finset.card_le_card ?_)
        ((Finset.card_union_le _ _).trans (Nat.add_le_add_right (Finset.card_union_le _ _) _))
      intro i hi
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_union, hF1] at hi ⊢
      by_cases hge : 2 ≤ finrank K (S.grU k i)
      · rcases hnodes i hi.1 hi.2.1 hi.2.2 hge with h | h
        · exact Or.inl (Or.inl ⟨hi.1, hi.2.1, h, hi.2.2⟩)
        · exact Or.inl (Or.inr ⟨hi.1, hi.2.1, h, hi.2.2⟩)
      · exact Or.inr ⟨hi.1, hi.2.1, hi.2.2, by omega⟩
    have h3' : C 0 + C X₀ ≤ 3 := h3
    omega
  · have hsplit : (Finset.univ.filter (fun i : Fin n => s ≤ (i : ℕ) ∧ (i : ℕ) < t0 ∧
        finrank K (S.grU k ((i : ℕ) + 1)) + 1 = finrank K (S.grU k i))).card ≤ C 0 + C X₀ := by
      simp only [hC]
      refine le_trans (Finset.card_le_card ?_) (Finset.card_union_le _ _)
      intro i hi
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_union] at hi ⊢
      rcases hall i hi.1 hi.2.1 hi.2.2 with h | h
      · exact Or.inl ⟨hi.1, hi.2.1, h, hi.2.2⟩
      · exact Or.inr ⟨hi.1, hi.2.1, h, hi.2.2⟩
    omega

/-- [G10] Lemma 4 (ii) from the two cases. -/
theorem grG_L4_rest [CharZero K] {k s : ℕ} (hk : 5 ≤ k)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hα : ∀ i : ℕ, s ≤ i → i < n → ¬ S.grAlpha k i) (hend : S.grU k n = ⊥) :
    finrank K (S.grU k s) ≤ 4 := by
  classical
  by_cases hd : ∃ t, s ≤ t ∧ t < n ∧ S.grDown k t ∧ S.grU k t ≠ ⊥
  · let t := Nat.find hd
    obtain ⟨hst, ht, hdown, hne⟩ := Nat.find_spec hd
    refine S.grG_L4_down hk hb hα hend hst ht hdown hne fun i hsi hit hdi => ?_
    have hU : S.grU k i ≠ ⊥ := by
      intro h0
      apply hne
      rw [eq_bot_iff]
      refine le_trans (S.grD_U_mono_s k (le_of_lt hit)) ?_
      rw [h0]
    exact Nat.find_min hd hit ⟨hsi, by omega, hdi, hU⟩
  · push Not at hd
    exact S.grG_L4_nodown hk hb hα hend fun t h1 h2 h3 => hd t h1 h2 h3

/-- [G10] Lemma 4 (ii), with [C10] 2.1: if `b(s) = 2` and no alpha comes at or after `s`,
then `x(s) ≤ 4`. Needs `U_k(n) = 0` (checker's B1). -/
theorem gr_L4 [CharZero K] {k s : ℕ} (hk : 5 ≤ k)
    (hb : finrank K (S.grU (k + 1) s) = finrank K (S.grU k s) + 2)
    (hα : ∀ i : ℕ, s ≤ i → i < n → ¬ S.grAlpha k i) (hend : S.grU k n = ⊥) :
    finrank K (S.grU k s) ≤ 4 :=
  S.grG_L4_rest hk hb hα hend

end Sit

end RKShort

end
