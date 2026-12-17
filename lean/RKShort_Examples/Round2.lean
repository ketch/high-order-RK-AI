import RKShort.Count

/-!
# Round 2 non-vacuity examples (independent checker; not imported by the library root)

* The 6-stage method of order 5 `rk5` (the member gamma = 1/4, sigma = 1/32 of the 6-stage order-5 family of J. D. Lawson (SIAM J. Numer. Anal. 3 (1966) 593–597), as given by Ruuth and Spiteri (SIAM J. Numer. Anal. 42 (2004), eq. (2.4)); `erk5` in `figures/structure/rkstruct.py`; rational coefficients, `c = (0, 1/4, 1/4, 1/2, 3/4, 1)`) is a generalized tableau with `HasOrder 5`, proved here by direct computation
  of all 31 word columns of length `≤ 4`. It satisfies `D(1)` (`b μ̂₁ = 0`), so it also meets the
  hypotheses of `lem:end`.
* `eq:pair`, `lem:sep` (`finrank_E`, `finrank_Ehat`), the classical bounds of `thm:count` (attained
  with equality: `3 (5 - 1) = 2 · 6`), minimality of `rk5` and `lem:end` (a), (b) are applied to it.
-/

open Matrix Polynomial Module RK

noncomputable section

namespace RKShort.Round2Ex

/-- The stage matrix of the 6-stage method of order 5 (`erk5` of `figures/structure/rkstruct.py`). -/
def M5 : Matrix (Fin 6) (Fin 6) ℚ :=
  !![0, 0, 0, 0, 0, 0;
     1/4, 0, 0, 0, 0, 0;
     1/8, 1/8, 0, 0, 0, 0;
     0, -1/2, 1, 0, 0, 0;
     3/16, 0, 0, 9/16, 0, 0;
     -3/7, 2/7, 12/7, -12/7, 8/7, 0]

theorem M5_strictLower : RK.StrictLower M5 := by
  intro i j h
  fin_cases i <;> fin_cases j <;> simp_all [M5]

/-- The weights. -/
def b5 : Fin 6 → ℚ := ![7/90, 0, 16/45, 2/15, 16/45, 7/90]

/-- The method as a generalized tableau. -/
def rk5 : GTab ℚ 6 := classicalTab M5 M5_strictLower b5

theorem hc5 : rk5.c = ![0, 1/4, 1/4, 1/2, 3/4, 1] := by
  ext i; fin_cases i <;> simp [rk5, classicalTab, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hb5 : rk5.b = b5 := rfl

theorem ex_col_cons (Z : Letter) (w : Word) :
    rk5.word (Z :: w) *ᵥ rk5.η = rk5.letter Z *ᵥ (rk5.word w *ᵥ rk5.η) := by
  rw [GTab.word_cons, ← mulVec_mulVec]

theorem hv_nil : rk5.word [] *ᵥ rk5.η = ![(1), (1), (1), (1), (1), (1)] := by
  ext i; fin_cases i <;> simp [rk5, classicalTab]

theorem hv_A : rk5.word [Letter.A] *ᵥ rk5.η = ![(0), (1/4), (1/4), (1/2), (3/4), (1)] := by
  rw [ex_col_cons, hv_nil]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_C : rk5.word [Letter.C] *ᵥ rk5.η = ![(0), (1/4), (1/4), (1/2), (3/4), (1)] := by
  rw [ex_col_cons, hv_nil]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_AA : rk5.word [Letter.A, Letter.A] *ᵥ rk5.η = ![(0), (0), (1/32), (1/8), (9/32), (1/2)] := by
  rw [ex_col_cons, hv_A]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_AC : rk5.word [Letter.A, Letter.C] *ᵥ rk5.η = ![(0), (0), (1/32), (1/8), (9/32), (1/2)] := by
  rw [ex_col_cons, hv_C]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_CA : rk5.word [Letter.C, Letter.A] *ᵥ rk5.η = ![(0), (1/16), (1/16), (1/4), (9/16), (1)] := by
  rw [ex_col_cons, hv_A]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CC : rk5.word [Letter.C, Letter.C] *ᵥ rk5.η = ![(0), (1/16), (1/16), (1/4), (9/16), (1)] := by
  rw [ex_col_cons, hv_C]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_AAA : rk5.word [Letter.A, Letter.A, Letter.A] *ᵥ rk5.η = ![(0), (0), (0), (1/32), (9/128), (9/56)] := by
  rw [ex_col_cons, hv_AA]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_AAC : rk5.word [Letter.A, Letter.A, Letter.C] *ᵥ rk5.η = ![(0), (0), (0), (1/32), (9/128), (9/56)] := by
  rw [ex_col_cons, hv_AC]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_ACA : rk5.word [Letter.A, Letter.C, Letter.A] *ᵥ rk5.η = ![(0), (0), (1/128), (1/32), (9/64), (19/56)] := by
  rw [ex_col_cons, hv_CA]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_ACC : rk5.word [Letter.A, Letter.C, Letter.C] *ᵥ rk5.η = ![(0), (0), (1/128), (1/32), (9/64), (19/56)] := by
  rw [ex_col_cons, hv_CC]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_CAA : rk5.word [Letter.C, Letter.A, Letter.A] *ᵥ rk5.η = ![(0), (0), (1/128), (1/16), (27/128), (1/2)] := by
  rw [ex_col_cons, hv_AA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CAC : rk5.word [Letter.C, Letter.A, Letter.C] *ᵥ rk5.η = ![(0), (0), (1/128), (1/16), (27/128), (1/2)] := by
  rw [ex_col_cons, hv_AC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CCA : rk5.word [Letter.C, Letter.C, Letter.A] *ᵥ rk5.η = ![(0), (1/64), (1/64), (1/8), (27/64), (1)] := by
  rw [ex_col_cons, hv_CA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CCC : rk5.word [Letter.C, Letter.C, Letter.C] *ᵥ rk5.η = ![(0), (1/64), (1/64), (1/8), (27/64), (1)] := by
  rw [ex_col_cons, hv_CC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_AAAA : rk5.word [Letter.A, Letter.A, Letter.A, Letter.A] *ᵥ rk5.η = ![(0), (0), (0), (0), (9/512), (3/112)] := by
  rw [ex_col_cons, hv_AAA]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_AAAC : rk5.word [Letter.A, Letter.A, Letter.A, Letter.C] *ᵥ rk5.η = ![(0), (0), (0), (0), (9/512), (3/112)] := by
  rw [ex_col_cons, hv_AAC]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_AACA : rk5.word [Letter.A, Letter.A, Letter.C, Letter.A] *ᵥ rk5.η = ![(0), (0), (0), (1/128), (9/512), (27/224)] := by
  rw [ex_col_cons, hv_ACA]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_AACC : rk5.word [Letter.A, Letter.A, Letter.C, Letter.C] *ᵥ rk5.η = ![(0), (0), (0), (1/128), (9/512), (27/224)] := by
  rw [ex_col_cons, hv_ACC]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_ACAA : rk5.word [Letter.A, Letter.C, Letter.A, Letter.A] *ᵥ rk5.η = ![(0), (0), (0), (1/128), (9/256), (33/224)] := by
  rw [ex_col_cons, hv_CAA]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_ACAC : rk5.word [Letter.A, Letter.C, Letter.A, Letter.C] *ᵥ rk5.η = ![(0), (0), (0), (1/128), (9/256), (33/224)] := by
  rw [ex_col_cons, hv_CAC]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_ACCA : rk5.word [Letter.A, Letter.C, Letter.C, Letter.A] *ᵥ rk5.η = ![(0), (0), (1/512), (1/128), (9/128), (67/224)] := by
  rw [ex_col_cons, hv_CCA]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_ACCC : rk5.word [Letter.A, Letter.C, Letter.C, Letter.C] *ᵥ rk5.η = ![(0), (0), (1/512), (1/128), (9/128), (67/224)] := by
  rw [ex_col_cons, hv_CCC]
  ext i; fin_cases i <;> simp [rk5, classicalTab, GTab.letter, M5, mulVec, dotProduct, Fin.sum_univ_six] <;> norm_num

theorem hv_CAAA : rk5.word [Letter.C, Letter.A, Letter.A, Letter.A] *ᵥ rk5.η = ![(0), (0), (0), (1/64), (27/512), (9/56)] := by
  rw [ex_col_cons, hv_AAA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CAAC : rk5.word [Letter.C, Letter.A, Letter.A, Letter.C] *ᵥ rk5.η = ![(0), (0), (0), (1/64), (27/512), (9/56)] := by
  rw [ex_col_cons, hv_AAC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CACA : rk5.word [Letter.C, Letter.A, Letter.C, Letter.A] *ᵥ rk5.η = ![(0), (0), (1/512), (1/64), (27/256), (19/56)] := by
  rw [ex_col_cons, hv_ACA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CACC : rk5.word [Letter.C, Letter.A, Letter.C, Letter.C] *ᵥ rk5.η = ![(0), (0), (1/512), (1/64), (27/256), (19/56)] := by
  rw [ex_col_cons, hv_ACC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CCAA : rk5.word [Letter.C, Letter.C, Letter.A, Letter.A] *ᵥ rk5.η = ![(0), (0), (1/512), (1/32), (81/512), (1/2)] := by
  rw [ex_col_cons, hv_CAA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CCAC : rk5.word [Letter.C, Letter.C, Letter.A, Letter.C] *ᵥ rk5.η = ![(0), (0), (1/512), (1/32), (81/512), (1/2)] := by
  rw [ex_col_cons, hv_CAC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CCCA : rk5.word [Letter.C, Letter.C, Letter.C, Letter.A] *ᵥ rk5.η = ![(0), (1/256), (1/256), (1/16), (81/256), (1)] := by
  rw [ex_col_cons, hv_CCA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem hv_CCCC : rk5.word [Letter.C, Letter.C, Letter.C, Letter.C] *ᵥ rk5.η = ![(0), (1/256), (1/256), (1/16), (81/256), (1)] := by
  rw [ex_col_cons, hv_CCC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc5] <;> norm_num

theorem ho_nil : rk5.b ⬝ᵥ (rk5.word [] *ᵥ rk5.η) = 1 / ((tau []).gamma : ℚ) := by
  rw [hv_nil]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_A : rk5.b ⬝ᵥ (rk5.word [Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.A]).gamma : ℚ) := by
  rw [hv_A]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_C : rk5.b ⬝ᵥ (rk5.word [Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.C]).gamma : ℚ) := by
  rw [hv_C]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AA : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_AA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AC : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_AC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CA : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_CA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CC : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_CC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AAA : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.A, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_AAA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AAC : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.A, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_AAC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_ACA : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.C, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_ACA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_ACC : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.C, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_ACC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CAA : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.A, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_CAA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CAC : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.A, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_CAC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CCA : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.C, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_CCA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CCC : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.C, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_CCC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AAAA : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.A, Letter.A, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.A, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_AAAA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AAAC : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.A, Letter.A, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.A, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_AAAC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AACA : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.A, Letter.C, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.A, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_AACA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AACC : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.A, Letter.C, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.A, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_AACC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_ACAA : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.C, Letter.A, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.C, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_ACAA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_ACAC : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.C, Letter.A, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.C, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_ACAC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_ACCA : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.C, Letter.C, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.C, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_ACCA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_ACCC : rk5.b ⬝ᵥ (rk5.word [Letter.A, Letter.C, Letter.C, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.A, Letter.C, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_ACCC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CAAA : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.A, Letter.A, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.A, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_CAAA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CAAC : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.A, Letter.A, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.A, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_CAAC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CACA : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.A, Letter.C, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.A, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_CACA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CACC : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.A, Letter.C, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.A, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_CACC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CCAA : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.C, Letter.A, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.C, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_CCAA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CCAC : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.C, Letter.A, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.C, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_CCAC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CCCA : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.C, Letter.C, Letter.A] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.C, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_CCCA]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CCCC : rk5.b ⬝ᵥ (rk5.word [Letter.C, Letter.C, Letter.C, Letter.C] *ᵥ rk5.η) = 1 / ((tau [Letter.C, Letter.C, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_CCCC]
  simp [rk5, classicalTab, b5, dotProduct, Fin.sum_univ_six, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem rk5_hasOrder : rk5.HasOrder 5 := by
  intro w hw
  rcases w with _ | ⟨Z1, _ | ⟨Z2, _ | ⟨Z3, _ | ⟨Z4, _ | ⟨Z5, w⟩⟩⟩⟩⟩
  rotate_right
  · simp at hw; omega
  all_goals
    (try cases Z1) <;> (try cases Z2) <;> (try cases Z3) <;> (try cases Z4) <;>
    simp only [ho_nil, ho_A, ho_C, ho_AA, ho_AC, ho_CA, ho_CC, ho_AAA, ho_AAC, ho_ACA, ho_ACC, ho_CAA, ho_CAC, ho_CCA, ho_CCC, ho_AAAA, ho_AAAC, ho_AACA, ho_AACC, ho_ACAA, ho_ACAC, ho_ACCA, ho_ACCC, ho_CAAA, ho_CAAC, ho_CACA, ho_CACC, ho_CCAA, ho_CCAC, ho_CCCA, ho_CCCC]

theorem rk5_not_hasOrder6 : ¬ rk5.HasOrder 6 := by
  intro h
  have e := h [Letter.A, Letter.A, Letter.A, Letter.A, Letter.A] (by simp)
  rw [ex_col_cons, hv_AAAA, GTab.letter_A, hb5, show rk5.A = M5 from rfl] at e
  simp only [dotProduct, mulVec, Fin.sum_univ_six] at e
  norm_num [M5, b5, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf] at e

theorem rk5_caterpillar : RK.MCaterpillarOrder M5 b5 5 :=
  (hasOrder_classicalTab_iff M5 M5_strictLower b5 5).mp rk5_hasOrder

/-! ## `eq:pair` and `lem:sep` -/

theorem ex_ang_eq_sum (p : ℚ[X]) (N : ℕ) (hN : p.natDegree < N) :
    ang p = ∑ i ∈ Finset.range N, ((i : ℚ) + 1)⁻¹ * p.coeff i := by
  simp only [ang, Polynomial.lsum_apply, LinearMap.smul_apply, LinearMap.id_apply, smul_eq_mul]
  exact Polynomial.sum_over_range' p (fun n => by simp) N hN

/-- `eq:pair` with the row `b A` (polynomial `1 - t`) and the column `C η` (polynomial `t`): the
pairing is `⟨(1 - t) t⟩ = 1/6`, which is also the direct value `b A c`. -/
example : rk5.row (Finsupp.single [Letter.A] 1) ⬝ᵥ rk5.col (Finsupp.single [Letter.C] 1) = 1 / 6 := by
  rw [rk5_hasOrder.eq_pair (k := 1) (ℓ := 1) (single_mem_exprLE (by simp) 1)
    (single_mem_exprLE (by simp) 1) (by norm_num)]
  simp only [rowPoly_single, colPoly_single, one_smul, rpoly, rpolyAux_cons, rpolyAux_nil]
  rw [show letterStar Letter.A (1 : ℚ[X]) = 1 - X from Jstar_one]
  rw [show RK.wpoly [Letter.C] (1 : ℚ[X]) = X ^ 1 from wpoly_replicate_C_one 1]
  rw [ex_ang_eq_sum _ 3 (by compute_degree!)]
  simp [Finset.sum_range_succ, coeff_X, coeff_one]
  norm_num

example : (rk5.b ᵥ* rk5.A) ⬝ᵥ (rk5.C *ᵥ rk5.η) = 1 / 6 := by
  have e : rk5.C *ᵥ rk5.η = rk5.word [Letter.C] *ᵥ rk5.η := by simp [GTab.word]
  rw [e, hv_C, hb5]
  simp [rk5, classicalTab, M5, b5, vecMul, dotProduct, Fin.sum_univ_six]
  norm_num

theorem rk5_eta_first : rk5.η ⟨0, by norm_num⟩ ≠ 0 := by simp [rk5, classicalTab]

example : finrank ℚ (rk5.E 2) = 2 + 1 + finrank ℚ (rk5.F 2) :=
  rk5_hasOrder.finrank_E (by norm_num) rk5_eta_first (by norm_num)

example : finrank ℚ (rk5.Ehat 2) = 2 + 1 + finrank ℚ (rk5.Fhat 2) :=
  rk5_hasOrder.finrank_Ehat (by norm_num)

/-! ## `thm:count`: the bounds are attained by `rk5` -/

theorem rk5_stages : 6 ≤ 6 := (classical_stages_567 M5_strictLower).1 rk5_caterpillar

theorem rk5_count_odd : 3 * (5 - 1) ≤ 2 * 6 :=
  classical_count_odd M5_strictLower rk5_caterpillar (q := 2) rfl (by norm_num)

/-- `rk5` is a minimal generalized tableau of order 5 (from the order-5 bound). -/
theorem rk5_isMinimal : rk5.IsMinimal 5 :=
  ⟨rk5_hasOrder, fun _ T' hT' => (GTab.HasOrder.stages_567 (T := T')).1 hT'⟩

theorem rk5_dims : finrank ℚ (rk5.F 2) = 1 ∧ finrank ℚ (rk5.E 2) = 4 := rk5_isMinimal.order5_dims

example : 3 ≤ finrank ℚ (rk5.F 3) + 1 := rk5_isMinimal.finrank_F_ge (j := 3) (by norm_num) (by norm_num)

/-! ## `lem:end`: `rk5` satisfies `D(1)`, so (a) and (b) apply together -/

theorem rk5_D1 : rk5.b ᵥ* rk5.muHat 1 = 0 := by
  ext j
  fin_cases j <;>
    simp [GTab.muHat, rk5, classicalTab, GTab.C, M5, b5, vecMul, dotProduct, Fin.sum_univ_six,
      Matrix.sub_apply, Matrix.one_apply, Matrix.diagonal_apply, mulVec] <;> norm_num

theorem rk5_end_a :
    rk5.c ⟨6 - 1, by norm_num⟩ = 1 ∧
      rk5.A *ᵥ Pi.single (⟨6 - 1, by norm_num⟩ : Fin 6) (1 : ℚ) = 0 ∧
      rk5.C *ᵥ Pi.single (⟨6 - 1, by norm_num⟩ : Fin 6) (1 : ℚ) =
        Pi.single (⟨6 - 1, by norm_num⟩ : Fin 6) (1 : ℚ) :=
  rk5_isMinimal.end_a (by norm_num) rk5_D1

example : rk5.c ⟨5, by norm_num⟩ = 1 := rk5_end_a.1

theorem rk5_e6_ne : (Pi.single (⟨6 - 1, by norm_num⟩ : Fin 6) (1 : ℚ) : Fin 6 → ℚ) ≠ 0 := by
  intro h
  have := congrFun h ⟨5, by norm_num⟩
  simp at this

theorem rk5_e6_notin : (Pi.single (⟨6 - 1, by norm_num⟩ : Fin 6) (1 : ℚ) : Fin 6 → ℚ) ∉ rk5.E 2 :=
  (rk5_isMinimal.end_b (q := 2) (by norm_num) rk5_e6_ne rk5_end_a.2.1 rk5_end_a.2.2).1

-- These lemmas use only the library's definitions, not its theorems:
#print axioms rk5_hasOrder
#print axioms rk5_not_hasOrder6
#print axioms rk5_D1
-- These use the library's theorems:
#print axioms rk5_caterpillar
#print axioms rk5_isMinimal
#print axioms rk5_end_a
#print axioms rk5_stages
#print axioms rk5_count_odd
#print axioms rk5_dims
#print axioms rk5_e6_notin

end RKShort.Round2Ex
