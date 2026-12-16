import RKShort

/-!
# Round 3 non-vacuity examples (independent checker; not imported by the library root)

* The classical 4-stage method of order 4 (`rk4`, Kutta 1901; `c = (0, 1/2, 1/2, 1)`,
  `b = (1/6, 1/3, 1/3, 1/6)`) is a generalized tableau with `HasOrder 4` (all 15 word columns of
  length `≤ 3` computed directly), satisfies `D(1)` and is minimal of order 4 (`thm:count`).
* `lem:reflection` is applied to it: the reflection `rk4.refl rk4_D1` is computed entry by entry
  (`Ã`, `c̃`, `η̃ = Π bᵀ`, `b̃`), and two of its order conditions are checked directly, independently
  of `refl_hasOrder`; `refl_hasOrder`, `refl_D1`, `refl_isMinimal`, `refl_matrices`,
  `map_Ehat_refl`, `map_Fhat_refl` are applied.
* `lem:prefix` is applied to `rk4`.
* The remark on lower triangular `C` (TeX 1343–1344): instances over `ℚ`, and `triC 3` is not
  diagonal.
* `lem:opening` and its corollaries: no minimal tableau of order `≥ 8` is available in Lean, so
  only the interface is checked here (the `ξ` of `IsMinimal.opening` feeds the hypothesis `hξ` of
  `cor_g` and `five_stage_orth`). Exact and numerical checks of the hypotheses and conclusions on
  known methods of orders 8, 9, 10 are recorded in `lean/notes/short/CHECK-round3.md`.
-/

open Matrix Polynomial Module RK

noncomputable section

namespace RKShort.Round3Ex

/-- The stage matrix of the classical 4-stage method of order 4. -/
def M4 : Matrix (Fin 4) (Fin 4) ℚ :=
  !![0, 0, 0, 0;
     1/2, 0, 0, 0;
     0, 1/2, 0, 0;
     0, 0, 1, 0]

theorem M4_strictLower : RK.StrictLower M4 := by
  intro i j h
  fin_cases i <;> fin_cases j <;> simp_all [M4]

/-- The weights. -/
def b4 : Fin 4 → ℚ := ![1/6, 1/3, 1/3, 1/6]

/-- The classical method as a generalized tableau. -/
def rk4 : GTab ℚ 4 := classicalTab M4 M4_strictLower b4

theorem hc4 : rk4.c = ![0, 1/2, 1/2, 1] := by
  ext i; fin_cases i <;> simp [rk4, classicalTab, M4, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem ex_col_cons (Z : Letter) (w : Word) :
    rk4.word (Z :: w) *ᵥ rk4.η = rk4.letter Z *ᵥ (rk4.word w *ᵥ rk4.η) := by
  rw [GTab.word_cons, ← mulVec_mulVec]

theorem hv_nil : rk4.word [] *ᵥ rk4.η = ![(1), (1), (1), (1)] := by
  ext i; fin_cases i <;> simp [rk4, classicalTab]

theorem hv_A : rk4.word [Letter.A] *ᵥ rk4.η = ![(0), (1/2), (1/2), (1)] := by
  rw [ex_col_cons, hv_nil]
  ext i; fin_cases i <;> simp [rk4, classicalTab, GTab.letter, M4, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem hv_C : rk4.word [Letter.C] *ᵥ rk4.η = ![(0), (1/2), (1/2), (1)] := by
  rw [ex_col_cons, hv_nil]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc4] <;> norm_num

theorem hv_AA : rk4.word [Letter.A, Letter.A] *ᵥ rk4.η = ![(0), (0), (1/4), (1/2)] := by
  rw [ex_col_cons, hv_A]
  ext i; fin_cases i <;> simp [rk4, classicalTab, GTab.letter, M4, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem hv_AC : rk4.word [Letter.A, Letter.C] *ᵥ rk4.η = ![(0), (0), (1/4), (1/2)] := by
  rw [ex_col_cons, hv_C]
  ext i; fin_cases i <;> simp [rk4, classicalTab, GTab.letter, M4, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem hv_CA : rk4.word [Letter.C, Letter.A] *ᵥ rk4.η = ![(0), (1/4), (1/4), (1)] := by
  rw [ex_col_cons, hv_A]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc4] <;> norm_num

theorem hv_CC : rk4.word [Letter.C, Letter.C] *ᵥ rk4.η = ![(0), (1/4), (1/4), (1)] := by
  rw [ex_col_cons, hv_C]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc4] <;> norm_num

theorem hv_AAA : rk4.word [Letter.A, Letter.A, Letter.A] *ᵥ rk4.η = ![(0), (0), (0), (1/4)] := by
  rw [ex_col_cons, hv_AA]
  ext i; fin_cases i <;> simp [rk4, classicalTab, GTab.letter, M4, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem hv_AAC : rk4.word [Letter.A, Letter.A, Letter.C] *ᵥ rk4.η = ![(0), (0), (0), (1/4)] := by
  rw [ex_col_cons, hv_AC]
  ext i; fin_cases i <;> simp [rk4, classicalTab, GTab.letter, M4, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem hv_ACA : rk4.word [Letter.A, Letter.C, Letter.A] *ᵥ rk4.η = ![(0), (0), (1/8), (1/4)] := by
  rw [ex_col_cons, hv_CA]
  ext i; fin_cases i <;> simp [rk4, classicalTab, GTab.letter, M4, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem hv_ACC : rk4.word [Letter.A, Letter.C, Letter.C] *ᵥ rk4.η = ![(0), (0), (1/8), (1/4)] := by
  rw [ex_col_cons, hv_CC]
  ext i; fin_cases i <;> simp [rk4, classicalTab, GTab.letter, M4, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem hv_CAA : rk4.word [Letter.C, Letter.A, Letter.A] *ᵥ rk4.η = ![(0), (0), (1/8), (1/2)] := by
  rw [ex_col_cons, hv_AA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc4] <;> norm_num

theorem hv_CAC : rk4.word [Letter.C, Letter.A, Letter.C] *ᵥ rk4.η = ![(0), (0), (1/8), (1/2)] := by
  rw [ex_col_cons, hv_AC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc4] <;> norm_num

theorem hv_CCA : rk4.word [Letter.C, Letter.C, Letter.A] *ᵥ rk4.η = ![(0), (1/8), (1/8), (1)] := by
  rw [ex_col_cons, hv_CA]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc4] <;> norm_num

theorem hv_CCC : rk4.word [Letter.C, Letter.C, Letter.C] *ᵥ rk4.η = ![(0), (1/8), (1/8), (1)] := by
  rw [ex_col_cons, hv_CC]
  ext i; fin_cases i <;> simp [GTab.letter, GTab.C_mulVec, hc4] <;> norm_num

theorem ho_nil : rk4.b ⬝ᵥ (rk4.word [] *ᵥ rk4.η) = 1 / ((tau []).gamma : ℚ) := by
  rw [hv_nil]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_A : rk4.b ⬝ᵥ (rk4.word [Letter.A] *ᵥ rk4.η) = 1 / ((tau [Letter.A]).gamma : ℚ) := by
  rw [hv_A]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_C : rk4.b ⬝ᵥ (rk4.word [Letter.C] *ᵥ rk4.η) = 1 / ((tau [Letter.C]).gamma : ℚ) := by
  rw [hv_C]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AA : rk4.b ⬝ᵥ (rk4.word [Letter.A, Letter.A] *ᵥ rk4.η) = 1 / ((tau [Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_AA]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AC : rk4.b ⬝ᵥ (rk4.word [Letter.A, Letter.C] *ᵥ rk4.η) = 1 / ((tau [Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_AC]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CA : rk4.b ⬝ᵥ (rk4.word [Letter.C, Letter.A] *ᵥ rk4.η) = 1 / ((tau [Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_CA]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CC : rk4.b ⬝ᵥ (rk4.word [Letter.C, Letter.C] *ᵥ rk4.η) = 1 / ((tau [Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_CC]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AAA : rk4.b ⬝ᵥ (rk4.word [Letter.A, Letter.A, Letter.A] *ᵥ rk4.η) = 1 / ((tau [Letter.A, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_AAA]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_AAC : rk4.b ⬝ᵥ (rk4.word [Letter.A, Letter.A, Letter.C] *ᵥ rk4.η) = 1 / ((tau [Letter.A, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_AAC]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_ACA : rk4.b ⬝ᵥ (rk4.word [Letter.A, Letter.C, Letter.A] *ᵥ rk4.η) = 1 / ((tau [Letter.A, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_ACA]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_ACC : rk4.b ⬝ᵥ (rk4.word [Letter.A, Letter.C, Letter.C] *ᵥ rk4.η) = 1 / ((tau [Letter.A, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_ACC]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CAA : rk4.b ⬝ᵥ (rk4.word [Letter.C, Letter.A, Letter.A] *ᵥ rk4.η) = 1 / ((tau [Letter.C, Letter.A, Letter.A]).gamma : ℚ) := by
  rw [hv_CAA]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CAC : rk4.b ⬝ᵥ (rk4.word [Letter.C, Letter.A, Letter.C] *ᵥ rk4.η) = 1 / ((tau [Letter.C, Letter.A, Letter.C]).gamma : ℚ) := by
  rw [hv_CAC]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CCA : rk4.b ⬝ᵥ (rk4.word [Letter.C, Letter.C, Letter.A] *ᵥ rk4.η) = 1 / ((tau [Letter.C, Letter.C, Letter.A]).gamma : ℚ) := by
  rw [hv_CCA]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem ho_CCC : rk4.b ⬝ᵥ (rk4.word [Letter.C, Letter.C, Letter.C] *ᵥ rk4.η) = 1 / ((tau [Letter.C, Letter.C, Letter.C]).gamma : ℚ) := by
  rw [hv_CCC]
  simp [rk4, classicalTab, b4, dotProduct, Fin.sum_univ_four, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]
  norm_num

theorem rk4_hasOrder : rk4.HasOrder 4 := by
  intro w hw
  rcases w with _ | ⟨Z1, _ | ⟨Z2, _ | ⟨Z3, _ | ⟨Z4, w⟩⟩⟩⟩
  rotate_right
  · simp at hw; omega
  all_goals
    (try cases Z1) <;> (try cases Z2) <;> (try cases Z3) <;>
    simp only [ho_nil, ho_A, ho_C, ho_AA, ho_AC, ho_CA, ho_CC, ho_AAA, ho_AAC, ho_ACA, ho_ACC, ho_CAA, ho_CAC, ho_CCA, ho_CCC]

theorem rk4_not_hasOrder5 : ¬ rk4.HasOrder 5 := by
  intro h
  have e := h [Letter.A, Letter.A, Letter.A, Letter.A] (by simp)
  rw [ex_col_cons, hv_AAA, GTab.letter_A, show rk4.b = b4 from rfl, show rk4.A = M4 from rfl] at e
  simp only [dotProduct, mulVec, Fin.sum_univ_four] at e
  norm_num [M4, b4, tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf] at e

theorem rk4_D1 : rk4.b ᵥ* rk4.muHat 1 = 0 := by
  ext j
  fin_cases j <;>
    simp [GTab.muHat, rk4, classicalTab, GTab.C, M4, b4, vecMul, dotProduct, Fin.sum_univ_four,
      Matrix.sub_apply, Matrix.one_apply, Matrix.diagonal_apply, mulVec] <;> norm_num

/-- `rk4` is minimal of order 4: every generalized tableau of order 4 has at least 4 stages. -/
theorem rk4_isMinimal : rk4.IsMinimal 4 :=
  ⟨rk4_hasOrder, fun _ T' hT' => by
    have := GTab.HasOrder.count_even (T := T') hT' (q := 2) rfl le_rfl; omega⟩

/-! ## `lem:reflection` applied to `rk4` -/

/-- The reflection of `rk4`. -/
def R4 : GTab ℚ 4 := rk4.refl rk4_D1

theorem R4_c : R4.c = ![0, 1/2, 1/2, 1] := by
  ext i; fin_cases i <;>
    simp [R4, GTab.refl, hc4, Fin.rev] <;> norm_num

theorem R4_eta : R4.η = ![1/6, 1/3, 1/3, 1/6] := by
  ext i; fin_cases i <;> simp [R4, GTab.refl, rk4, classicalTab, b4, Fin.rev]

theorem R4_b : R4.b = ![1, 1, 1, 1] := by
  ext i; fin_cases i <;> simp [R4, GTab.refl, rk4, classicalTab, Fin.rev]

theorem R4_A : R4.A = !![0, 0, 0, 0; 1, 0, 0, 0; 0, 1/2, 0, 0; 0, 0, 1/2, 0] := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [R4, GTab.refl, rk4, classicalTab, M4, Fin.rev]

/-- Direct check (not through `refl_hasOrder`): `b̃ Ã Ã Ã η̃ = 1/24`. -/
theorem R4_AAA : R4.b ⬝ᵥ (R4.word [Letter.A, Letter.A, Letter.A] *ᵥ R4.η) = 1 / 24 := by
  simp only [GTab.word_cons, GTab.word_nil, GTab.letter_A, Matrix.mul_one, R4_A, R4_b, R4_eta]
  simp [mulVec, dotProduct, Fin.sum_univ_four, Matrix.mul_apply]
  norm_num

/-- Direct check (not through `refl_hasOrder`): `b̃ C̃ Ã C̃ η̃ = 1/8` (the tree for `CAC`). -/
theorem R4_CAC : R4.b ⬝ᵥ (R4.word [Letter.C, Letter.A, Letter.C] *ᵥ R4.η) = 1 / 8 := by
  simp only [GTab.word_cons, GTab.word_nil, GTab.letter_A, GTab.letter_C, Matrix.mul_one, GTab.C,
    R4_A, R4_b, R4_eta, R4_c]
  simp [mulVec, dotProduct, Fin.sum_univ_four, Matrix.mul_apply, Matrix.diagonal_apply,
    vecMul_diagonal]
  norm_num

example : (1 : ℚ) / 8 = 1 / ((tau [Letter.C, Letter.A, Letter.C]).gamma : ℚ) := by
  simp [tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf]

/-- The reflection differs from `rk4` (`Ã ≠ A`, `η̃ ≠ 𝟙`), so the examples are not trivial. -/
example : R4.A ≠ rk4.A ∧ R4.η ≠ rk4.η := by
  constructor
  · intro h
    have := congrFun (congrFun h 1) 0
    rw [R4_A] at this
    simp [rk4, classicalTab, M4] at this
  · intro h
    have := congrFun h 0
    rw [R4_eta] at this
    simp [rk4, classicalTab] at this

theorem R4_hasOrder : R4.HasOrder 4 := rk4.refl_hasOrder rk4_D1 rk4_hasOrder

theorem R4_D1 : R4.b ᵥ* R4.muHat 1 = 0 := rk4.refl_D1 rk4_D1

theorem R4_isMinimal : R4.IsMinimal 4 := rk4.refl_isMinimal rk4_D1 rk4_isMinimal

/-- `refl_hasOrder` gives the value computed directly in `R4_CAC`. -/
example : R4.b ⬝ᵥ (R4.word [Letter.C, Letter.A, Letter.C] *ᵥ R4.η) =
    1 / ((tau [Letter.C, Letter.A, Letter.C]).gamma : ℚ) := R4_hasOrder _ (by simp)

example : R4.A = revMat 4 * rk4.Aᵀ * revMat 4 := (rk4.refl_matrices rk4_D1).1

example (k : ℕ) : (rk4.Ehat k).map (reflVec (K := ℚ) 4).toLinearMap = R4.E k :=
  rk4.map_Ehat_refl rk4_D1 k

example (k : ℕ) : (rk4.Fhat k).map (reflVec (K := ℚ) 4).toLinearMap = R4.F k :=
  rk4.map_Fhat_refl rk4_D1 k

/-- Reflecting twice: `R4` satisfies `D(1)`, so it can be reflected again; the result has order 4. -/
example : (R4.refl R4_D1).HasOrder 4 := R4.refl_hasOrder R4_D1 R4_hasOrder

/-! ## `lem:prefix` applied to `rk4` (minimal of order 4) -/

example (y : Fin 4 → ℚ) : ∃ x ∈ rk4.F 3, ∀ i : Fin 4, 2 ≤ (i : ℕ) + 1 → (i : ℕ) + 1 ≤ 3 → x i = y i :=
  rk4_isMinimal.prefix_surj 3 y

example (u : Fin 4 → ℚ) (hu : SupportedOn u 2 3) (hF : Annihilates u (rk4.F 3)) : u = 0 :=
  rk4_isMinimal.prefix_eq_zero hu hF

example : ∃ u₀ : Fin 4 → ℚ, ∀ u : Fin 4 → ℚ, SupportedOn u 2 3 → Annihilates u (rk4.F 2) →
    ∃ a : ℚ, u = a • u₀ :=
  rk4_isMinimal.prefix_next 2

/-! ## The remark on lower triangular `C` (TeX 1343–1344) -/

example : TriangularRemarkStatement ℚ := triangular_remark
example : TriangularCountFailsStatement ℚ := triangular_count_fails

/-- `triC 3` is lower triangular but not diagonal, so the example is not a `GTab`. -/
example : (triC 3 : Matrix (Fin 3) (Fin 3) ℚ) 1 0 = 1 := by simp [triC]

example (b : Fin 5 → ℚ) (hb : ∀ w : Word, w.length + 1 ≤ 5 →
    b ⬝ᵥ (triWord (triA 5) (triC 5) w *ᵥ triEta 5) = 1 / ((tau w).gamma : ℚ)) :
    b ᵥ* triA 5 ≠ b ᵥ* (1 - triC 5) := tri_not_D1 (by norm_num) b hb

/-! ## `lem:opening` and its corollaries: the `ξ` of the lemma feeds the corollaries -/

example {n p : ℕ} {T : GTab ℚ n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank ℚ (T.F j) + 1 = j) {k : ℕ} (hk : k + 5 ≤ p)
    {v : Fin n → ℚ} (hv : SupportedOn v 1 5) {ω : ℚ[X]} (hω : ω.natDegree ≤ k)
    (hvω : v - T.b ᵥ* aeval T.C ω ∈ T.Fhat k) :
    ∃ ξ : ℚ, ξ ≠ 0 ∧ (∀ i : Fin n, (i : ℕ) = 3 ∨ (i : ℕ) = 4 → T.c i = ξ) ∧
      OrthTo (X * (X - Polynomial.C ξ)) 2 ω := by
  obtain ⟨_, ξ, hξ0, hc, -⟩ := hT.opening hp hdim
  exact ⟨ξ, hξ0, hc, hT.five_stage_orth hp hdim (fun i hi => hc i (Or.inl hi)) hk hv hω hvω⟩

-- These use only the library's definitions:
#print axioms rk4_hasOrder
#print axioms rk4_D1
#print axioms R4_A
#print axioms R4_AAA
#print axioms R4_CAC
-- These use the library's theorems:
#print axioms rk4_isMinimal
#print axioms R4_hasOrder
#print axioms R4_D1
#print axioms R4_isMinimal
#print axioms triangular_remark
#print axioms triangular_count_fails
#print axioms GTab.IsMinimal.prefix_surj
#print axioms GTab.IsMinimal.opening
#print axioms GTab.IsMinimal.cor_g
#print axioms GTab.IsMinimal.five_stage_orth

end RKShort.Round3Ex
