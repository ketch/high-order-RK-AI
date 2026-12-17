import RKShort.Attain.Spec
import RKShort.Attain.CertErk5
import RKShort.Attain.CertButcher6
import RKShort.Attain.CertRk79F4
import RKShort.Attain.CertCooperVerner8
import RKShort.Attain.Sound
import RKShort.Count
import RKShort.Eight

/-!
# Attainment of the stage bounds of orders 5–8 (part att)

For each tableau of `Spec.lean`: the real matrix equals the evaluation of the certificate's tableau
(`att_mat_*`, `att_wts_*`), so `check_sound` and the kernel checks `cert_*_check`, `cert_*_lower` give the order
statements; with the lower bounds `classical_stages_567` and `classical_eight` they give `IsLeast`.
-/

namespace RKShort.Attain

/-! ## The evaluation map for `ℚ(√21)` -/

theorem att_sqrt21_sq :
    Real.sqrt 21 ^ 2 = (ratEval ℝ).ψ (qp 21 1) + (ratEval ℝ).ψ (qp 0 1) * Real.sqrt 21 := by
  simp [ratEval, qp, Rat.mkRat_eq_div]

/-- Evaluation of `arith_cooperVerner8` at `√21`. -/
noncomputable def att_evalCV8 : arith_cooperVerner8.Eval ℝ :=
  quadEval (ratEval ℝ) (qp 21 1) (qp 0 1) (Real.sqrt 21) att_sqrt21_sq

/-! ## Bridges: the real tableaux are the evaluated certificate tableaux -/

set_option maxHeartbeats 4000000 in
theorem att_mat_erk5 : erk5A = cert_erk5.mat (ratEval ℝ) := by
  ext i j
  show erk5A i j = ((((cert_erk5.A.getD i []).getD j 0 : ℚ)) : ℝ)
  fin_cases i <;> fin_cases j <;>
    simp [erk5A, cert_erk5, qp, qm, Rat.mkRat_eq_div]

set_option maxHeartbeats 1000000 in
theorem att_wts_erk5 : erk5b = cert_erk5.wts (ratEval ℝ) := by
  ext i
  show erk5b i = (((cert_erk5.b.getD i 0 : ℚ)) : ℝ)
  fin_cases i <;> simp [erk5b, cert_erk5, qp, qm, Rat.mkRat_eq_div]

set_option maxHeartbeats 4000000 in
theorem att_mat_butcher6 : butcher6A = cert_butcher6.mat (ratEval ℝ) := by
  ext i j
  show butcher6A i j = ((((cert_butcher6.A.getD i []).getD j 0 : ℚ)) : ℝ)
  fin_cases i <;> fin_cases j <;>
    simp [butcher6A, cert_butcher6, qp, qm, Rat.mkRat_eq_div]

set_option maxHeartbeats 1000000 in
theorem att_wts_butcher6 : butcher6b = cert_butcher6.wts (ratEval ℝ) := by
  ext i
  show butcher6b i = (((cert_butcher6.b.getD i 0 : ℚ)) : ℝ)
  fin_cases i <;> simp [butcher6b, cert_butcher6, qp, qm, Rat.mkRat_eq_div]

set_option maxHeartbeats 4000000 in
theorem att_mat_rk79F4 : rk79F4A = cert_rk79F4.mat (ratEval ℝ) := by
  ext i j
  show rk79F4A i j = ((((cert_rk79F4.A.getD i []).getD j 0 : ℚ)) : ℝ)
  fin_cases i <;> fin_cases j <;>
    simp [rk79F4A, cert_rk79F4, qp, qm, Rat.mkRat_eq_div]

set_option maxHeartbeats 1000000 in
theorem att_wts_rk79F4 : rk79F4b = cert_rk79F4.wts (ratEval ℝ) := by
  ext i
  show rk79F4b i = (((cert_rk79F4.b.getD i 0 : ℚ)) : ℝ)
  fin_cases i <;> simp [rk79F4b, cert_rk79F4, qp, qm, Rat.mkRat_eq_div]

set_option maxHeartbeats 4000000 in
theorem att_mat_cooperVerner8 : cooperVerner8A = cert_cooperVerner8.mat att_evalCV8 := by
  ext i j
  show cooperVerner8A i j = att_evalCV8.ψ ((cert_cooperVerner8.A.getD i []).getD j (0, 0))
  fin_cases i <;> fin_cases j <;>
    simp [cooperVerner8A, cert_cooperVerner8, att_evalCV8, quadEval, ratEval, qp, qm, Rat.mkRat_eq_div] <;> ring

set_option maxHeartbeats 1000000 in
theorem att_wts_cooperVerner8 : cooperVerner8b = cert_cooperVerner8.wts att_evalCV8 := by
  ext i
  show cooperVerner8b i = att_evalCV8.ψ (cert_cooperVerner8.b.getD i (0, 0))
  fin_cases i <;> simp [cooperVerner8b, cert_cooperVerner8, att_evalCV8, quadEval, ratEval, qp, qm, Rat.mkRat_eq_div]

/-! ## Order statements -/

theorem erk5_order : erk5Statement := by
  refine ⟨?_, ?_⟩
  · rw [att_mat_erk5]; exact checkLower_sound _ _ cert_erk5_lower
  · rw [att_mat_erk5, att_wts_erk5]; exact check_sound _ _ cert_erk5_check

theorem butcher6_order : butcher6Statement := by
  refine ⟨?_, ?_⟩
  · rw [att_mat_butcher6]; exact checkLower_sound _ _ cert_butcher6_lower
  · rw [att_mat_butcher6, att_wts_butcher6]; exact check_sound _ _ cert_butcher6_check

theorem rk79F4_order : rk79F4Statement := by
  refine ⟨?_, ?_⟩
  · rw [att_mat_rk79F4]; exact checkLower_sound _ _ cert_rk79F4_lower
  · rw [att_mat_rk79F4, att_wts_rk79F4]; exact check_sound _ _ cert_rk79F4_check

theorem cooperVerner8_order : cooperVerner8Statement := by
  refine ⟨?_, ?_⟩
  · rw [att_mat_cooperVerner8]; exact checkLower_sound _ _ cert_cooperVerner8_lower
  · rw [att_mat_cooperVerner8, att_wts_cooperVerner8]; exact check_sound _ _ cert_cooperVerner8_check

/-! ## Fewest stages -/

theorem least5 : Least5Statement :=
  ⟨⟨erk5A, erk5b, erk5_order⟩, fun _ ⟨_, _, hM, h⟩ =>
    (classical_stages_567 hM).1 h.mCaterpillarOrder⟩

theorem least6 : Least6Statement :=
  ⟨⟨butcher6A, butcher6b, butcher6_order⟩, fun _ ⟨_, _, hM, h⟩ =>
    (classical_stages_567 hM).2.1 h.mCaterpillarOrder⟩

theorem least7 : Least7Statement :=
  ⟨⟨rk79F4A, rk79F4b, rk79F4_order⟩, fun _ ⟨_, _, hM, h⟩ =>
    (classical_stages_567 hM).2.2 h.mCaterpillarOrder⟩

theorem least8 : Least8Statement :=
  ⟨⟨cooperVerner8A, cooperVerner8b, cooperVerner8_order⟩, fun _ ⟨_, _, hM, h⟩ =>
    classical_eight hM h.mCaterpillarOrder⟩

end RKShort.Attain
