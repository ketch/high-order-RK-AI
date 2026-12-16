import RKShort

/-!
# Round 4 checks (independent checker; not imported by the library root)

* **Interfaces.** The public statements of round 4 fit together as the TeX's proofs use them:
  - `thm:eight`, TeX 768–795: `eight_dims` (for `D(1)`), `eight_half` for `S` and for its reflection
    `S.refl hD` (`refl_isMinimal`), the entries of the reflection (`refl_c_apply`, `Fin.rev`), the
    substitution `t ↦ 1 - t` (`orthTo_wt01_comp`) and the factor `-1` (`orthTo_smul_iff`) give
    exactly the two hypotheses of `order8_closing` (`eight_from_halves`).
  - `thm:nine`, Step 3: `nine_setup`'s case split, `nine_orth_a76` / `nine_orth_c67` and
    `order9_case_a76` / `order9_case_c67` give `False` for a minimal 12-stage tableau of order 9
    (`nine_from_cases`).
  These derivations are independent of the authors' proofs of `eight` and `nine`.
* **Applications.** `classical_eight` and `classical_nine` over `ℚ` and `ℂ` (fields of
  characteristic 0 that are not ordered, resp. not real closed): no 10-stage method of caterpillar
  order 8 and no 12-stage method of caterpillar order 9. `HasOrder.eight`/`nine` rule out such
  generalized tableaux as well, and `IsMinimal.fourteen` gives the order-10 count.
* No exact method of order 8 with 11 stages or of order 9 with 13 stages is available in the
  repository with rational coefficients, so the lower bounds are not shown to be attained here; see
  `lean/notes/short/CHECK-round4.md` for the exact check over `F_{139²}` and the numerical checks.
-/

open Matrix Polynomial Module RK

noncomputable section

namespace RKShort.Round4Ex

open GTab

variable {K : Type*} [Field K]

/-- `(1 - t)` substituted into the reflected cubic of `eight_half` is `-1` times the second cubic
of `Order8ClosingStatement`. -/
theorem r4_cubic_comp [CharZero K] (a b : K) :
    ((X - Polynomial.C (1 - a)) * (X - Polynomial.C (1 - b)) *
        (X - Polynomial.C ((1 + (1 - b)) / 2))).comp (1 - X) =
      (-1 : K) • ((X - Polynomial.C b) * (X - Polynomial.C a) * (X - Polynomial.C (b / 2))) := by
  have h : Polynomial.C ((1 + (1 - b)) / 2) = 1 - Polynomial.C (b / 2) := by
    rw [← Polynomial.C_1, ← Polynomial.C_sub]; congr 1; field_simp; ring
  rw [h, Polynomial.C_sub, Polynomial.C_sub, Polynomial.C_1, smul_eq_C_mul, Polynomial.C_neg,
    Polynomial.C_1]
  simp only [mul_comp, sub_comp, X_comp, C_comp, one_comp]
  ring

/-- `thm:eight` (TeX 768–795) from the public statements: `eight_half` for a minimal 10-stage
tableau of order 8 and for its reflection give the two hypotheses of `order8_closing`. -/
theorem eight_from_halves [CharZero K] (S : GTab K 10) (hS : S.IsMinimal 8) : False := by
  obtain ⟨hD, -⟩ := hS.eight_dims
  have hR : (S.refl hD).IsMinimal 8 := refl_isMinimal S hD hS
  have h1 := hS.eight_half
  have h2 := hR.eight_half
  have e3 : (S.refl hD).c 3 = 1 - S.c 6 := by rw [refl_c_apply]; rfl
  have e6 : (S.refl hD).c 6 = 1 - S.c 3 := by rw [refl_c_apply]; rfl
  rw [e3, e6, orthTo_wt01_comp, r4_cubic_comp, orthTo_smul_iff (by norm_num)] at h2
  exact order8_closing K (S.c 3) (S.c 6) h1 h2

/-- `thm:nine`, Step 3 (TeX 885–925), from the public statements: the case split of `nine_setup`,
the two cases `nine_orth_*` and the closing algebra `order9_case_*`. -/
theorem nine_from_cases [CharZero K] (T : GTab K 12) (hT : T.IsMinimal 9) : False := by
  obtain ⟨ξ, ξ', x, v, h⟩ := hT.nine_setup rfl
  have hξ : T.c 3 = ξ := h.c45 3 (Or.inl rfl)
  have hξ' : T.c 7 = ξ' := h.c89 7 (Or.inl rfl)
  rcases h.split with ha | hc
  · obtain ⟨h1, h2⟩ := hT.nine_orth_a76 hξ hξ' (ha 6 5 rfl rfl)
    exact order9_case_a76 K ξ ξ' h1 h2
  · obtain ⟨h1, h2⟩ := hT.nine_orth_c67 hξ hξ' (hc 5 6 rfl rfl) rfl
    exact order9_case_c67 K ξ ξ' (T.c 6) h1 h2

/-- No 10-stage explicit method over `ℚ` satisfies the caterpillar conditions of order 8. -/
theorem no_ten_stage_eight_Q (M : Matrix (Fin 10) (Fin 10) ℚ) (hM : StrictLower M) (b : Fin 10 → ℚ) :
    ¬ MCaterpillarOrder M b 8 := fun h => by
  have := classical_eight hM h; omega

/-- No 12-stage explicit method over `ℂ` satisfies the caterpillar conditions of order 9 (a field of
characteristic 0 where the integral in eq:square can vanish). -/
theorem no_twelve_stage_nine_C (M : Matrix (Fin 12) (Fin 12) ℂ) (hM : StrictLower M) (b : Fin 12 → ℂ) :
    ¬ MCaterpillarOrder M b 9 := fun h => by
  have := classical_nine hM h; omega

/-- The same for generalized tableaux (any start column `η`). -/
theorem no_gtab_C (T : GTab ℂ 12) : ¬ T.HasOrder 9 := fun h => by
  have := h.nine; omega

theorem no_gtab8_C (T : GTab ℂ 10) : ¬ T.HasOrder 8 := fun h => by
  have := h.eight; omega

/-- `eq:fourteen` over `ℂ`. -/
theorem fourteen_C {n : ℕ} (T : GTab ℂ n) (hT : T.IsMinimal 10) : 14 ≤ n := hT.fourteen

end RKShort.Round4Ex

end

#print axioms RKShort.Round4Ex.eight_from_halves
#print axioms RKShort.Round4Ex.nine_from_cases
#print axioms RKShort.Round4Ex.no_ten_stage_eight_Q
#print axioms RKShort.Round4Ex.no_twelve_stage_nine_C
#print axioms RKShort.Round4Ex.fourteen_C
#print axioms RKShort.GTab.IsMinimal.six_eq_zero
#print axioms RKShort.GTab.IsMinimal.six_finrank
#print axioms RKShort.GTab.IsMinimal.surplus
#print axioms RKShort.GTab.IsMinimal.fourteen_count
#print axioms RKShort.GTab.IsMinimal.fourteen
#print axioms RKShort.GTab.IsMinimal.end_opening
#print axioms RKShort.GTab.IsMinimal.end_exists_row
#print axioms RKShort.GTab.IsMinimal.end_row_poly
#print axioms RKShort.GTab.IsMinimal.eight_half
#print axioms RKShort.GTab.IsMinimal.eight
#print axioms RKShort.GTab.HasOrder.eight
#print axioms RKShort.classical_eight
#print axioms RKShort.GTab.IsMinimal.nine_D1
#print axioms RKShort.GTab.IsMinimal.nine_dims
#print axioms RKShort.GTab.IsMinimal.nine_setup
#print axioms RKShort.GTab.HasOrder.nine_square
#print axioms RKShort.GTab.IsMinimal.nine_orth_a76
#print axioms RKShort.GTab.IsMinimal.nine_orth_c67
#print axioms RKShort.GTab.IsMinimal.nine
#print axioms RKShort.GTab.HasOrder.nine
#print axioms RKShort.classical_nine
