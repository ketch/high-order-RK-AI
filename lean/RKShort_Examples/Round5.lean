import RKShort.SitMin
import RKShort.SitNoEig
import RKShort.SitEig
import RKShort.Count

/-!
# Round 5 non-vacuity examples (independent checker; not imported by the library root)

* `eul`: the explicit Euler method, a minimal generalized tableau of order 1 with `b μ̂₁ ≠ 0` and
  `ker A ∩ ker (I - C) = 0`. Situations (i) and (iii) (`exists_sit`, `exists_sit_noEig`) apply.
* `rkf`: Fehlberg's 6-stage fifth-order formula (the fifth-order solution of RKF45; rational
  coefficients, `c = (0, 1/4, 3/8, 12/13, 1, 1/2)`). `HasOrder 5` is proved by direct computation
  of the 31 word columns of length `≤ 4`; it is minimal (`n = 6` is the order-5 bound of
  `thm:count`). It does not satisfy `D(1)` (`b μ̂₁ ≠ 0`) and `ker A ∩ ker (I - C) = 0` (the only
  stage with node `1` is stage 5, and `a₆₅ ≠ 0`): these are the hypotheses of `lem:typezero` and of
  situation (iii), here with `p = 5`. Situations (i) and (iii) give `Sit`s with `p = 5`; for the
  `Sit` of situation (iii), `s0 = 0` and `δ₁ ≠ 0`, i.e. all hypotheses of `Sit.typezero` except
  `p ≥ 9`.
* `ex3`: a non-minimal 3-stage method of order 2 (`c = (0, 1/2, 1)`) with `b μ̂₁ ≠ 0` and the
  eigenvector `x = e₃` (`A x = 0`, `C x = x`): the hypotheses of situation (ii)
  (`exists_sit_eig`) other than minimality hold together.
* `heun`: Heun's method, a minimal tableau of order 2 with `c₂ = 1`: the hypotheses of
  `exists_moved` (with `x = e₂`) and `exists_sit_last` hold (it satisfies `D(1)`, so it is not in
  situation (ii)).
-/

open Matrix Polynomial Module RK

noncomputable section

namespace RKShort.Round5Ex

/-! ## Explicit Euler -/

theorem Z1_strictLower : RK.StrictLower (0 : Matrix (Fin 1) (Fin 1) ℚ) := by
  intro i j _; rfl

/-- Explicit Euler. -/
def eul : GTab ℚ 1 := classicalTab 0 Z1_strictLower (fun _ => 1)

theorem eul_hasOrder : eul.HasOrder 1 := by
  intro w hw
  have : w = [] := List.eq_nil_of_length_eq_zero (by omega)
  subst this
  simp [eul, classicalTab, GTab.word, dotProduct, tau, RTree.gamma, RTree.gammaL, RTree.order,
    RTree.orderL, RK.leaf]

theorem eul_isMinimal : eul.IsMinimal 1 := by
  refine ⟨eul_hasOrder, fun m T' hT' => ?_⟩
  rcases Nat.eq_zero_or_pos m with rfl | h
  · have := hT' [] (by simp)
    simp [GTab.word, dotProduct, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL,
      RK.leaf] at this
  · exact h

theorem eul_hb : eul.b ᵥ* eul.muHat 1 ≠ 0 := by
  intro h
  have := congrFun h 0
  simp [GTab.muHat, eul, classicalTab, GTab.C, vecMul, dotProduct] at this

theorem eul_hker : ∀ x : Fin 1 → ℚ, eul.A *ᵥ x = 0 → eul.C *ᵥ x = x → x = 0 := by
  intro x _ hC
  funext i
  have := congrFun hC i
  rw [GTab.C_mulVec] at this
  simp [eul, classicalTab] at this
  simpa using this.symm

theorem eul_sit_i : ∃ S : Sit ℚ 1, S.p = 1 ∧ S.s0 = 1 := by
  obtain ⟨S, hp, hs, -⟩ := eul_isMinimal.exists_sit
  exact ⟨S, hp, hs⟩

theorem eul_sit_iii : ∃ S : Sit ℚ 1, S.p = 1 ∧ S.s0 = 0 := by
  obtain ⟨S, hp, hs, -⟩ := eul_isMinimal.exists_sit_noEig eul_hb eul_hker
  exact ⟨S, hp, hs⟩

/-! ## Fehlberg's fifth-order formula -/

/-- The stage matrix of Fehlberg's 6-stage fifth-order formula (RKF45). -/
def MF : Matrix (Fin 6) (Fin 6) ℚ :=
  !![0, 0, 0, 0, 0, 0;
     1/4, 0, 0, 0, 0, 0;
     3/32, 9/32, 0, 0, 0, 0;
     1932/2197, -7200/2197, 7296/2197, 0, 0, 0;
     439/216, -8, 3680/513, -845/4104, 0, 0;
     -8/27, 2, -3544/2565, 1859/4104, -11/40, 0]

theorem MF_strictLower : RK.StrictLower MF := by
  intro i j h
  fin_cases i <;> fin_cases j <;> simp_all [MF]

/-- The fifth-order weights. -/
def bF : Fin 6 → ℚ := ![16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55]

/-- Fehlberg's fifth-order formula as a generalized tableau. -/
def rkf : GTab ℚ 6 := classicalTab MF MF_strictLower bF

theorem hcF : rkf.c = ![0, 1/4, 3/8, 12/13, 1, 1/2] := by
  ext i; fin_cases i <;> simp [rkf, classicalTab, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem f_col_cons (Z : Letter) (w : Word) :
    rkf.word (Z :: w) *ᵥ rkf.η = rkf.letter Z *ᵥ (rkf.word w *ᵥ rkf.η) := by
  rw [GTab.word_cons, ← mulVec_mulVec]

theorem fv_nil : rkf.word [] *ᵥ rkf.η = ![(1), (1), (1), (1), (1), (1)] := by
  ext i; fin_cases i <;> simp [rkf, classicalTab]

theorem fv_A : rkf.word [Letter.A] *ᵥ rkf.η = ![(0), (1/4), (3/8), (12/13), (1), (1/2)] := by
  rw [f_col_cons, fv_nil]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_C : rkf.word [Letter.C] *ᵥ rkf.η = ![(0), (1/4), (3/8), (12/13), (1), (1/2)] := by
  rw [f_col_cons, fv_nil]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_AA : rkf.word [Letter.A, Letter.A] *ᵥ rkf.η = ![(0), (0), (9/128), (72/169), (1/2), (1/8)] := by
  rw [f_col_cons, fv_A]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_AC : rkf.word [Letter.A, Letter.C] *ᵥ rkf.η = ![(0), (0), (9/128), (72/169), (1/2), (1/8)] := by
  rw [f_col_cons, fv_C]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_CA : rkf.word [Letter.C, Letter.A] *ᵥ rkf.η = ![(0), (1/16), (9/64), (144/169), (1), (1/4)] := by
  rw [f_col_cons, fv_A]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CC : rkf.word [Letter.C, Letter.C] *ᵥ rkf.η = ![(0), (1/16), (9/64), (144/169), (1), (1/4)] := by
  rw [f_col_cons, fv_C]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_AAA : rkf.word [Letter.A, Letter.A, Letter.A] *ᵥ rkf.η = ![(0), (0), (0), (513/2197), (5/12), (-1/24)] := by
  rw [f_col_cons, fv_AA]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_AAC : rkf.word [Letter.A, Letter.A, Letter.C] *ᵥ rkf.η = ![(0), (0), (0), (513/2197), (5/12), (-1/24)] := by
  rw [f_col_cons, fv_AC]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_ACA : rkf.word [Letter.A, Letter.C, Letter.A] *ᵥ rkf.η = ![(0), (0), (9/512), (576/2197), (1/3), (1/24)] := by
  rw [f_col_cons, fv_CA]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_ACC : rkf.word [Letter.A, Letter.C, Letter.C] *ᵥ rkf.η = ![(0), (0), (9/512), (576/2197), (1/3), (1/24)] := by
  rw [f_col_cons, fv_CC]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_CAA : rkf.word [Letter.C, Letter.A, Letter.A] *ᵥ rkf.η = ![(0), (0), (27/1024), (864/2197), (1/2), (1/16)] := by
  rw [f_col_cons, fv_AA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CAC : rkf.word [Letter.C, Letter.A, Letter.C] *ᵥ rkf.η = ![(0), (0), (27/1024), (864/2197), (1/2), (1/16)] := by
  rw [f_col_cons, fv_AC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CCA : rkf.word [Letter.C, Letter.C, Letter.A] *ᵥ rkf.η = ![(0), (1/64), (27/512), (1728/2197), (1), (1/8)] := by
  rw [f_col_cons, fv_CA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CCC : rkf.word [Letter.C, Letter.C, Letter.C] *ᵥ rkf.η = ![(0), (1/64), (27/512), (1728/2197), (1), (1/8)] := by
  rw [f_col_cons, fv_CC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_AAAA : rkf.word [Letter.A, Letter.A, Letter.A, Letter.A] *ᵥ rkf.η = ![(0), (0), (0), (0), (-5/104), (-11/1248)] := by
  rw [f_col_cons, fv_AAA]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_AAAC : rkf.word [Letter.A, Letter.A, Letter.A, Letter.C] *ᵥ rkf.η = ![(0), (0), (0), (0), (-5/104), (-11/1248)] := by
  rw [f_col_cons, fv_AAC]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_AACA : rkf.word [Letter.A, Letter.A, Letter.C, Letter.A] *ᵥ rkf.η = ![(0), (0), (0), (513/8788), (15/208), (7/2496)] := by
  rw [f_col_cons, fv_ACA]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_AACC : rkf.word [Letter.A, Letter.A, Letter.C, Letter.C] *ᵥ rkf.η = ![(0), (0), (0), (513/8788), (15/208), (7/2496)] := by
  rw [f_col_cons, fv_ACC]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_ACAA : rkf.word [Letter.A, Letter.C, Letter.A, Letter.A] *ᵥ rkf.η = ![(0), (0), (0), (1539/17576), (45/416), (7/1664)] := by
  rw [f_col_cons, fv_CAA]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_ACAC : rkf.word [Letter.A, Letter.C, Letter.A, Letter.C] *ᵥ rkf.η = ![(0), (0), (0), (1539/17576), (45/416), (7/1664)] := by
  rw [f_col_cons, fv_CAC]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_ACCA : rkf.word [Letter.A, Letter.C, Letter.C, Letter.A] *ᵥ rkf.η = ![(0), (0), (9/2048), (1089/8788), (19/208), (33/832)] := by
  rw [f_col_cons, fv_CCA]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_ACCC : rkf.word [Letter.A, Letter.C, Letter.C, Letter.C] *ᵥ rkf.η = ![(0), (0), (9/2048), (1089/8788), (19/208), (33/832)] := by
  rw [f_col_cons, fv_CCC]
  ext i; fin_cases i <;> simp [rkf, classicalTab, GTab.letter, MF, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem fv_CAAA : rkf.word [Letter.C, Letter.A, Letter.A, Letter.A] *ᵥ rkf.η = ![(0), (0), (0), (6156/28561), (5/12), (-1/48)] := by
  rw [f_col_cons, fv_AAA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CAAC : rkf.word [Letter.C, Letter.A, Letter.A, Letter.C] *ᵥ rkf.η = ![(0), (0), (0), (6156/28561), (5/12), (-1/48)] := by
  rw [f_col_cons, fv_AAC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CACA : rkf.word [Letter.C, Letter.A, Letter.C, Letter.A] *ᵥ rkf.η = ![(0), (0), (27/4096), (6912/28561), (1/3), (1/48)] := by
  rw [f_col_cons, fv_ACA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CACC : rkf.word [Letter.C, Letter.A, Letter.C, Letter.C] *ᵥ rkf.η = ![(0), (0), (27/4096), (6912/28561), (1/3), (1/48)] := by
  rw [f_col_cons, fv_ACC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CCAA : rkf.word [Letter.C, Letter.C, Letter.A, Letter.A] *ᵥ rkf.η = ![(0), (0), (81/8192), (10368/28561), (1/2), (1/32)] := by
  rw [f_col_cons, fv_CAA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CCAC : rkf.word [Letter.C, Letter.C, Letter.A, Letter.C] *ᵥ rkf.η = ![(0), (0), (81/8192), (10368/28561), (1/2), (1/32)] := by
  rw [f_col_cons, fv_CAC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CCCA : rkf.word [Letter.C, Letter.C, Letter.C, Letter.A] *ᵥ rkf.η = ![(0), (1/256), (81/4096), (20736/28561), (1), (1/16)] := by
  rw [f_col_cons, fv_CCA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fv_CCCC : rkf.word [Letter.C, Letter.C, Letter.C, Letter.C] *ᵥ rkf.η = ![(0), (1/256), (81/4096), (20736/28561), (1), (1/16)] := by
  rw [f_col_cons, fv_CCC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hcF] <;> norm_num

theorem fo_nil : rkf.b ⬝ᵥ (rkf.word [] *ᵥ rkf.η) = 1 / ((tau []).gamma : ℚ) := by
  rw [fv_nil]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_A : rkf.b ⬝ᵥ (rkf.word [Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.A]).gamma : ℚ) := by
  rw [fv_A]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_C : rkf.b ⬝ᵥ (rkf.word [Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.C]).gamma : ℚ) := by
  rw [fv_C]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_AA : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.A]).gamma : ℚ) := by
  rw [fv_AA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_AC : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.C]).gamma : ℚ) := by
  rw [fv_AC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CA : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.A]).gamma : ℚ) := by
  rw [fv_CA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CC : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.C]).gamma : ℚ) := by
  rw [fv_CC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_AAA : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.A, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [fv_AAA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_AAC : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.A, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [fv_AAC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_ACA : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.C, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [fv_ACA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_ACC : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.C, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [fv_ACC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CAA : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.A, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [fv_CAA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CAC : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.A, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [fv_CAC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CCA : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.C, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [fv_CCA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CCC : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.C, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [fv_CCC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_AAAA : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.A, Letter.A, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.A, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [fv_AAAA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_AAAC : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.A, Letter.A, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.A, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [fv_AAAC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_AACA : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.A, Letter.C, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.A, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [fv_AACA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_AACC : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.A, Letter.C, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.A, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [fv_AACC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_ACAA : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.C, Letter.A, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.C, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [fv_ACAA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_ACAC : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.C, Letter.A, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.C, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [fv_ACAC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_ACCA : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.C, Letter.C, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.C, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [fv_ACCA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_ACCC : rkf.b ⬝ᵥ (rkf.word [Letter.A, Letter.C, Letter.C, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.A, Letter.C, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [fv_ACCC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CAAA : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.A, Letter.A, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.A, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [fv_CAAA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CAAC : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.A, Letter.A, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.A, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [fv_CAAC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CACA : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.A, Letter.C, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.A, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [fv_CACA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CACC : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.A, Letter.C, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.A, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [fv_CACC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CCAA : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.C, Letter.A, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.C, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [fv_CCAA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CCAC : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.C, Letter.A, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.C, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [fv_CCAC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CCCA : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.C, Letter.C, Letter.A] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.C, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [fv_CCCA]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem fo_CCCC : rkf.b ⬝ᵥ (rkf.word [Letter.C, Letter.C, Letter.C, Letter.C] *ᵥ rkf.η) = 1 / ((tau [Letter.C, Letter.C, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [fv_CCCC]
  simp [rkf, classicalTab, bF, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem rkf_hasOrder : rkf.HasOrder 5 := by
  intro w hw
  rcases w with _ | ⟨Z1, _ | ⟨Z2, _ | ⟨Z3, _ | ⟨Z4, _ | ⟨Z5, w⟩⟩⟩⟩⟩
  rotate_right
  · simp at hw; omega
  all_goals
    (try cases Z1) <;> (try cases Z2) <;> (try cases Z3) <;> (try cases Z4) <;>
    simp only [fo_nil, fo_A, fo_C, fo_AA, fo_AC, fo_CA, fo_CC, fo_AAA, fo_AAC, fo_ACA, fo_ACC, fo_CAA, fo_CAC, fo_CCA, fo_CCC, fo_AAAA, fo_AAAC, fo_AACA, fo_AACC, fo_ACAA, fo_ACAC, fo_ACCA, fo_ACCC, fo_CAAA, fo_CAAC, fo_CACA, fo_CACC, fo_CCAA, fo_CCAC, fo_CCCA, fo_CCCC]

theorem rkf_isMinimal : rkf.IsMinimal 5 :=
  ⟨rkf_hasOrder, fun _ T' hT' => (GTab.HasOrder.stages_567 (T := T')).1 hT'⟩

/-- `b μ̂₁ ≠ 0`: its last entry is `-b₆ (1 - c₆) = -1/55`. -/
theorem rkf_hb : rkf.b ᵥ* rkf.muHat 1 ≠ 0 := by
  intro h
  have := congrFun h 5
  simp [GTab.muHat, rkf, classicalTab, GTab.C, MF, bF, vecMul, dotProduct, Fin.sum_univ_six,
    Matrix.sub_apply, Matrix.one_apply, Matrix.diagonal_apply, mulVec] at this
  norm_num at this

/-- `ker A ∩ ker (I - C) = 0`. -/
theorem rkf_hker : ∀ x : Fin 6 → ℚ, rkf.A *ᵥ x = 0 → rkf.C *ᵥ x = x → x = 0 := by
  intro x hA hC
  have hc : ∀ i, rkf.c i * x i = x i := fun i => by
    have := congrFun hC i
    rwa [GTab.C_mulVec] at this
  have h0 : x 0 = 0 := by have := hc 0; rw [hcF] at this; simp at this; linarith
  have h1 : x 1 = 0 := by have := hc 1; rw [hcF] at this; simp at this; linarith
  have h2 : x 2 = 0 := by have := hc 2; rw [hcF] at this; simp at this; linarith
  have h3 : x 3 = 0 := by have := hc 3; rw [hcF] at this; simp at this; linarith
  have h5 : x 5 = 0 := by have := hc 5; rw [hcF] at this; simp at this; linarith
  have h4 : x 4 = 0 := by
    have := congrFun hA 5
    simp [rkf, classicalTab, MF, mulVec, dotProduct, Fin.sum_univ_six, h0, h1, h2, h3, h5] at this
    linarith
  funext i
  fin_cases i <;> simpa

/-- Situation (i) for `rkf`: a `Sit` with `p = 5`. -/
theorem rkf_sit_i : ∃ S : Sit ℚ 6, S.p = 5 ∧ S.s0 = 1 ∧ S.F 2 ≠ S.F 3 := by
  obtain ⟨S, hp, hs, -⟩ := rkf_isMinimal.exists_sit
  exact ⟨S, hp, hs, S.growth 2 (by norm_num) (by omega)⟩

/-- `δ₁ = (A' z)₁ - d₁ z₁ = -(1 - c₆) b₆ = -1/55 ≠ 0` in the transposed and reversed coordinates. -/
theorem rkf_delta : ∀ i : Fin 6, (i : ℕ) = 0 →
    (rkf.trA *ᵥ rkf.trZ - diagonal rkf.trD *ᵥ rkf.trZ) i ≠ 0 := by
  intro i hi
  have : i = 0 := Fin.ext hi
  subst this
  have hA0 : (rkf.trA *ᵥ rkf.trZ) 0 = 0 := by
    simp only [mulVec, dotProduct]
    exact Finset.sum_eq_zero fun j _ => by
      rw [GTab.strictLower_trA rkf 0 j (Fin.zero_le j), zero_mul]
  rw [Pi.sub_apply, hA0, mulVec_diagonal]
  simp only [GTab.trD, GTab.trZ, hcF]
  simp [rkf, classicalTab, bF, Fin.rev]
  norm_num

/-- Situation (iii) for `rkf`: a `Sit` with `p = 5`, all stages relevant, and `δ₁ ≠ 0`; these are
all the hypotheses of `Sit.typezero` except `p ≥ 9`. -/
theorem rkf_sit_iii : ∃ S : Sit ℚ 6, S.p = 5 ∧ S.s0 = 0 ∧
    (∀ i : Fin 6, (i : ℕ) = 0 → (S.A *ᵥ S.z - diagonal S.d *ᵥ S.z) i ≠ 0) ∧
    ∀ k, finrank ℚ (S.F k) = finrank ℚ (rkf.Fhat k) := by
  obtain ⟨S, hp, hs, hA, hd, hz, -, hdim⟩ := rkf_isMinimal.exists_sit_noEig rkf_hb rkf_hker
  refine ⟨S, hp, hs, ?_, hdim⟩
  rw [hA, hd, hz]
  exact rkf_delta

/-! ## Situation (ii): hypotheses other than minimality -/

def M3 : Matrix (Fin 3) (Fin 3) ℚ := !![0, 0, 0; 1/2, 0, 0; 0, 1, 0]

theorem M3_strictLower : RK.StrictLower M3 := by
  intro i j h
  fin_cases i <;> fin_cases j <;> simp_all [M3]

/-- A 3-stage method of order 2 (not minimal: order 2 needs only 2 stages). -/
def ex3 : GTab ℚ 3 := classicalTab M3 M3_strictLower ![1/6, 2/3, 1/6]

theorem ex3_c : ex3.c = ![0, 1/2, 1] := by
  ext i; fin_cases i <;> simp [ex3, classicalTab, M3, mulVec, dotProduct, Fin.sum_univ_three]

theorem ex3_hasOrder : ex3.HasOrder 2 := by
  intro w hw
  rcases w with _ | ⟨Z, _ | ⟨Z', w⟩⟩
  · simp [ex3, classicalTab, GTab.word, dotProduct, Fin.sum_univ_three, tau, RTree.gamma,
      RTree.gammaL, RTree.order, RTree.orderL, RK.leaf]
    norm_num
  · cases Z <;>
      simp [ex3, classicalTab, GTab.word, GTab.letter, GTab.C, M3, mulVec, dotProduct,
        Fin.sum_univ_three, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf,
        RK.addLeaf, diagonal] <;> norm_num
  · simp at hw

theorem ex3_hb : ex3.b ᵥ* ex3.muHat 1 ≠ 0 := by
  intro h
  have := congrFun h 0
  simp [GTab.muHat, ex3, classicalTab, GTab.C, M3, vecMul, dotProduct, Fin.sum_univ_three,
    Matrix.sub_apply, Matrix.one_apply, Matrix.diagonal_apply, mulVec] at this
  norm_num at this

theorem ex3_eig : (Pi.single (2 : Fin 3) (1 : ℚ) : Fin 3 → ℚ) ≠ 0 ∧
    ex3.A *ᵥ Pi.single (2 : Fin 3) (1 : ℚ) = 0 ∧
    ex3.C *ᵥ Pi.single (2 : Fin 3) (1 : ℚ) = Pi.single (2 : Fin 3) (1 : ℚ) := by
  refine ⟨fun h => by simpa using congrFun h 2, ?_, ?_⟩
  · ext i; fin_cases i <;> simp [ex3, classicalTab, M3, mulVec, dotProduct, Fin.sum_univ_three]
  · ext i; rw [GTab.C_mulVec, ex3_c]; fin_cases i <;> simp

/-! ## Heun's method: a minimal tableau with `c_n = 1` (hypotheses of `exists_moved`, `exists_sit_last`) -/

def M2 : Matrix (Fin 2) (Fin 2) ℚ := !![0, 0; 1, 0]

theorem M2_strictLower : RK.StrictLower M2 := by
  intro i j h
  fin_cases i <;> fin_cases j <;> simp_all [M2]

/-- Heun's method (explicit trapezoidal rule), order 2 with 2 stages, `c = (0, 1)`. -/
def heun : GTab ℚ 2 := classicalTab M2 M2_strictLower ![1/2, 1/2]

theorem heun_c : heun.c = ![0, 1] := by
  ext i; fin_cases i <;> simp [heun, classicalTab, M2, mulVec, dotProduct, Fin.sum_univ_two]

theorem heun_hasOrder : heun.HasOrder 2 := by
  intro w hw
  rcases w with _ | ⟨Z, _ | ⟨Z', w⟩⟩
  · simp [heun, classicalTab, GTab.word, dotProduct, Fin.sum_univ_two, tau, RTree.gamma,
      RTree.gammaL, RTree.order, RTree.orderL, RK.leaf]
    norm_num
  · cases Z <;>
      simp [heun, classicalTab, GTab.word, GTab.letter, GTab.C, M2, mulVec, dotProduct,
        Fin.sum_univ_two, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf,
        RK.addLeaf, diagonal] <;> norm_num
  · simp at hw

/-- Order 2 needs two stages, so `heun` is minimal. -/
theorem heun_isMinimal : heun.IsMinimal 2 := by
  refine ⟨heun_hasOrder, fun m T' hT' => ?_⟩
  by_contra hlt
  push_neg at hlt
  have h0 := hT' [] (by simp)
  have h1 := hT' [Letter.C] (by simp)
  interval_cases m
  · simp [GTab.word, dotProduct, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL,
      RK.leaf] at h0
  · have hA : T'.A 0 0 = 0 := T'.strictLower 0 0 le_rfl
    have e := congrFun T'.eta 0
    rw [mulVec_diagonal] at e
    simp only [mulVec, dotProduct, Fin.sum_univ_one, hA, zero_mul] at e
    simp only [GTab.word, GTab.letter, mul_one, GTab.C, mulVec_diagonal, dotProduct,
      Fin.sum_univ_one] at h1
    rw [← e, mul_zero] at h1
    simp [tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf] at h1

theorem heun_last :
    heun.A *ᵥ Pi.single (⟨2 - 1, by norm_num⟩ : Fin 2) (1 : ℚ) = 0 ∧
      heun.c ⟨2 - 1, by norm_num⟩ = 1 := by
  refine ⟨?_, ?_⟩
  · ext i; fin_cases i <;> simp [heun, classicalTab, M2, mulVec, dotProduct, Fin.sum_univ_two]
  · rw [heun_c]; rfl

/-- `exists_sit_last` applies to the minimal tableau `heun`. -/
theorem heun_sit_last : ∃ S : Sit ℚ 2, S.p = 2 ∧ S.s0 = 1 := by
  obtain ⟨S, hp, hs, -⟩ := heun_isMinimal.exists_sit_last (by norm_num) heun_last.1 heun_last.2
  exact ⟨S, hp, hs⟩

/-- `exists_moved` applies to `heun` with `x = e₂`. -/
theorem heun_moved : ∃ (T' : GTab ℚ 2) (_ : 0 < 2), T'.IsMinimal 2 ∧
    T'.c ⟨2 - 1, by omega⟩ = 1 := by
  have hx : (Pi.single (⟨2 - 1, by norm_num⟩ : Fin 2) (1 : ℚ) : Fin 2 → ℚ) ≠ 0 := by
    intro h; simpa using congrFun h ⟨1, by norm_num⟩
  have hC : heun.C *ᵥ Pi.single (⟨2 - 1, by norm_num⟩ : Fin 2) (1 : ℚ) =
      Pi.single (⟨2 - 1, by norm_num⟩ : Fin 2) (1 : ℚ) := by
    ext i; rw [GTab.C_mulVec, heun_c]; fin_cases i <;> simp
  obtain ⟨T', hn, hT', -, hc, -, -⟩ := heun_isMinimal.exists_moved hx heun_last.1 hC
  exact ⟨T', hn, hT', hc⟩

#print axioms eul_isMinimal
#print axioms rkf_hasOrder
#print axioms rkf_isMinimal
#print axioms rkf_hb
#print axioms rkf_hker
#print axioms rkf_delta
#print axioms ex3_hasOrder
#print axioms ex3_hb
#print axioms ex3_eig
#print axioms eul_sit_i
#print axioms eul_sit_iii
#print axioms rkf_sit_i
#print axioms rkf_sit_iii
#print axioms heun_isMinimal
#print axioms heun_sit_last
#print axioms heun_moved

end RKShort.Round5Ex
