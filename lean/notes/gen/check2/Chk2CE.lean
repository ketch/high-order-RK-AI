import RKGen.Endpoint
/-!
Independent check of RKGen round 2, item 2: the frozen statements of `EndData.secRow_supp` and
`EndData.weights_supp` (commit 4def3f93, without `D.Valid`) are false for `n = 0`.

* `secRow_supp` (frozen): `∀ σ j, D.sStage σ ≤ j → D.secRow σ j = 0`. Counterexample: `s0 = n = e = 0`, `n2 = 1`,
  `aT = 0`, `Bt d = ρ = single 0 1`, `xs = 0`, `σ = j = 0`: `secRow 0 0 = 1/2`.
* `weights_supp` (frozen): `∀ j, D.stages ≤ j → D.weights j = 0`. Counterexample: `s0 = n = n2 = 0`, `j = 0`:
  `weights 0 = 1`.
In both, `F_π` at `j = 0` is the constant `1`, because stage `0` evaluates `f` at `x_1` (`xStage 0 = 0`) and with
`n = 0` the interpolation has the single node `x_1`.
-/

open RKGen Polynomial Finset

noncomputable def chk2CeSec : EndData ℚ :=
  { n := 0, e := 0, s0 := 0, a0 := fun _ _ => 0, bp := fun _ => 0, n2 := 1, aT := fun _ _ => 0,
    Bt := fun _ => Finsupp.single 0 1, ρ := Finsupp.single 0 1, xs := fun _ => 0 }

noncomputable def chk2CeW : EndData ℚ :=
  { n := 0, e := 0, s0 := 0, a0 := fun _ _ => 0, bp := fun _ => 0, n2 := 0, aT := fun _ _ => 0,
    Bt := fun _ => 0, ρ := 0, xs := fun _ => 0 }

theorem chk2_Fpi_sec : chk2CeSec.Fpi 0 = 1 := by
  simp [EndData.Fpi, EndData.Fcoef, EndData.xStage, EndData.Ydcoef, chk2CeSec]

theorem chk2_Fpi_W : chk2CeW.Fpi 0 = 1 := by
  simp [EndData.Fpi, EndData.Fcoef, EndData.xStage, EndData.Ydcoef, chk2CeW]

theorem chk2_ce_sec : chk2CeSec.sStage 0 ≤ 0 ∧ chk2CeSec.secRow 0 0 = 1 / 2 := by
  refine ⟨by simp [EndData.sStage, chk2CeSec], ?_⟩
  have hJ : RK.polyJ (chk2CeSec.Fpi 0) = X := by
    rw [chk2_Fpi_sec, ← pow_zero (X : ℚ[X]), RK.polyJ_X_pow]; simp
  have hang : RKShort.ang (X : ℚ[X]) = 1 / 2 := by
    rw [show (X : ℚ[X]) = C 1 * X ^ 1 by simp, C_mul_X_pow_eq_monomial]
    simp [RKShort.ang, Polynomial.lsum_apply, Polynomial.sum_monomial_index]
    norm_num
  have hW : chk2CeSec.Wcoef 0 0 = 1 / 2 := by
    simp only [EndData.Wcoef, hJ, EndData.ycol, range_zero, sum_empty, add_zero]
    simp [chk2CeSec, hang]
  have hz : chk2CeSec.z2 0 = 1 := by
    simp [EndData.z2, EndData.piPoly, EndData.X2, chk2CeSec, RK.nodes, RK.mulA]
  simp only [EndData.secRow, hW, hz]
  simp [EndData.Ycoef, chk2CeSec]

theorem chk2_ce_W : chk2CeW.stages ≤ 0 ∧ chk2CeW.weights 0 = 1 := by
  refine ⟨by simp [EndData.stages, chk2CeW], ?_⟩
  have hang : RKShort.ang (1 : ℚ[X]) = 1 := by
    rw [show (1 : ℚ[X]) = monomial 0 1 by simp, RKShort.ang, Polynomial.lsum_apply,
      Polynomial.sum_monomial_index _ _ (by simp)]
    simp
  simp only [EndData.weights, chk2_Fpi_W, hang]
  simp [EndData.Ycoef, chk2CeW]

/-- The frozen `secRow_supp` (no `D.Valid`) is false. -/
theorem chk2_frozen_secRow_false :
    ¬ ∀ (D : EndData ℚ) (σ j : ℕ), D.sStage σ ≤ j → D.secRow σ j = 0 := by
  intro h
  have := h chk2CeSec 0 0 chk2_ce_sec.1
  rw [chk2_ce_sec.2] at this; norm_num at this

/-- The frozen `weights_supp` (no `D.Valid`) is false. -/
theorem chk2_frozen_weights_false :
    ¬ ∀ (D : EndData ℚ) (j : ℕ), D.stages ≤ j → D.weights j = 0 := by
  intro h
  have := h chk2CeW 0 chk2_ce_W.1
  rw [chk2_ce_W.2] at this; norm_num at this

/-- Positive control: with `D.Valid`, the new statements apply (they are the library's). -/
example (D : EndData ℚ) (hD : D.Valid) (σ j : ℕ) (hj : D.sStage σ ≤ j) : D.secRow σ j = 0 :=
  D.secRow_supp hD σ j hj

#print axioms chk2_frozen_secRow_false
#print axioms chk2_frozen_weights_false
