import RKShort.Cut
import RKShort.Normalize
import RKShort.Algebra.Orth

/-!
# Column and row polynomials, and the pairing `eq:pair` (TeX 419–460)

Blueprint: `lean/notes/short/pair_blueprint.md`.

* An *expression* is a formal linear combination of words, `y : Word →₀ K`; `exprLE K ℓ` is the
  submodule of expressions all of whose words have length `≤ ℓ`.
* The column of an expression is `T.col y = ∑ y w • (w η)` and its column polynomial is
  `colPoly y = ∑ y w • Q_w` with `Q_w = w(J, t) 1 = RK.wpoly w 1` (TeX 422–429).
* The row of an expression is `T.row x = ∑ x u • (b u)` and its row polynomial is
  `rowPoly x = ∑ x u • rpoly u`, where `rpoly u` reads `u` from left to right starting with `1`,
  applying `J^*` for `A` and multiplication by `t` for `C` (TeX 437–439).
* `HasOrder.eq_pair` is eq. `eq:pair` (TeX 442–449).
* `col_sub_aeval_mem_F`, `row_sub_aeval_mem_Fhat`, `mem_F_iff`, `mem_Fhat_iff` are TeX 452–456
  (no order conditions and no characteristic assumption are needed for them).
* `col_apply_zero` is the first fact of TeX 458–459.

All four maps `col`, `row`, `colPoly`, `rowPoly` are `K`-linear maps on `Word →₀ K`
(`Finsupp.linearCombination`), so "extend by linearity" (TeX 440) is built in.
-/

open Matrix Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K]

/-! ## Definitions -/

variable (K) in
/-- Expressions whose words all have length `≤ ℓ` (the "expressions of lengths at most `ℓ`" of
TeX 450–451). -/
def exprLE (ℓ : ℕ) : Submodule K (Word →₀ K) :=
  Finsupp.supported K K {w : Word | w.length ≤ ℓ}

/-- The column polynomial of an expression: `∑ y w • Q_w`, `Q_w = w(J, t) 1` (TeX 422–429, 440). -/
def colPoly : (Word →₀ K) →ₗ[K] K[X] :=
  Finsupp.linearCombination K (fun w => RK.wpoly w (1 : K[X]))

/-- The adjoint action of one letter on row polynomials: `A ↦ J^*`, `C ↦ t ·` (TeX 437–439). -/
def letterStar : Letter → K[X] → K[X]
  | Letter.A, P => Jstar P
  | Letter.C, P => X * P

/-- `rpolyAux u P` reads `u` from left to right starting with `P`, applying `letterStar` to each
letter in turn: `rpolyAux [] P = P`, `rpolyAux (Z :: u) P = rpolyAux u (Z^* P)`. -/
def rpolyAux : Word → K[X] → K[X]
  | [], P => P
  | Z :: u, P => rpolyAux u (letterStar Z P)

/-- The row polynomial of the word row `b u` (TeX 437–439): `rpolyAux u 1`. -/
def rpoly (u : Word) : K[X] := rpolyAux u 1

/-- The row polynomial of an expression: `∑ x u • rpoly u` (TeX 440). -/
def rowPoly : (Word →₀ K) →ₗ[K] K[X] :=
  Finsupp.linearCombination K (fun u => (rpoly u : K[X]))

/-- The expression of the column residual `w μ_j η`: `w A C^(j-1) - (1/j) w C^j`. -/
def muExpr (w : Word) (j : ℕ) : Word →₀ K :=
  Finsupp.single (w ++ Letter.A :: List.replicate (j - 1) Letter.C) 1 -
    (1 / (j : K)) • Finsupp.single (w ++ List.replicate j Letter.C) 1

/-- The expression of the row residual `b μ̂_j w`: `C^(j-1) A w - (1/j) (w - C^j w)`. -/
def muHatExpr (j : ℕ) (w : Word) : Word →₀ K :=
  Finsupp.single (List.replicate (j - 1) Letter.C ++ Letter.A :: w) 1 -
    (1 / (j : K)) • (Finsupp.single w 1 - Finsupp.single (List.replicate j Letter.C ++ w) 1)

namespace GTab

variable {n : ℕ} (T : GTab K n)

/-- The column of an expression: `∑ y w • (w η)`. -/
def col : (Word →₀ K) →ₗ[K] (Fin n → K) :=
  Finsupp.linearCombination K (fun w => T.word w *ᵥ T.η)

/-- The row of an expression: `∑ x u • (b u)`. -/
def row : (Word →₀ K) →ₗ[K] (Fin n → K) :=
  Finsupp.linearCombination K (fun u => T.b ᵥ* T.word u)

end GTab

/-! ## Basic API -/

@[simp] theorem colPoly_single (w : Word) (a : K) :
    colPoly (Finsupp.single w a) = a • RK.wpoly w (1 : K[X]) := by
  simp only [colPoly, Finsupp.linearCombination_single]

@[simp] theorem rowPoly_single (u : Word) (a : K) :
    rowPoly (Finsupp.single u a) = a • (rpoly u : K[X]) := by
  simp only [rowPoly, Finsupp.linearCombination_single]

@[simp] theorem rpolyAux_nil (P : K[X]) : rpolyAux [] P = P := rfl

@[simp] theorem rpolyAux_cons (Z : Letter) (u : Word) (P : K[X]) :
    rpolyAux (Z :: u) P = rpolyAux u (letterStar Z P) := rfl

theorem rpolyAux_append (u v : Word) (P : K[X]) :
    rpolyAux (u ++ v) P = rpolyAux v (rpolyAux u P) := by
  induction u generalizing P with
  | nil => rfl
  | cons Z u ih => simp only [List.cons_append, rpolyAux_cons]; exact ih _

@[simp] theorem rpoly_nil : (rpoly [] : K[X]) = 1 := rfl

/-- `J^* 1 = 1 - t`. -/
theorem Jstar_one : Jstar (1 : K[X]) = 1 - X := by
  have h1 := alg_ang_X_pow (K := K) 0
  have h2 := RK.polyJ_X_pow (K := K) 0
  simp only [pow_zero, Nat.cast_zero, zero_add, inv_one, map_one, one_mul, pow_one] at h1 h2
  simp only [Jstar, h1, h2, map_one]

/-- `C^a η` has column polynomial `t^a`. -/
theorem wpoly_replicate_C_one (a : ℕ) :
    RK.wpoly (List.replicate a Letter.C) (1 : K[X]) = X ^ a := by
  induction a with
  | zero => simp [RK.wpoly]
  | succ a ih =>
    rw [List.replicate_succ, pow_succ']
    show X * RK.wpoly (List.replicate a Letter.C) (1 : K[X]) = _
    rw [ih]

theorem pair_rpolyAux_replicate_C (a : ℕ) (P : K[X]) :
    rpolyAux (List.replicate a Letter.C) P = X ^ a * P := by
  induction a generalizing P with
  | zero => simp
  | succ a ih =>
    rw [List.replicate_succ, rpolyAux_cons, ih]
    show X ^ a * (X * P) = X ^ (a + 1) * P
    ring

/-- `b C^a` has row polynomial `t^a`. -/
theorem rpoly_replicate_C (a : ℕ) : (rpoly (List.replicate a Letter.C) : K[X]) = X ^ a := by
  rw [rpoly, pair_rpolyAux_replicate_C, mul_one]

theorem single_mem_exprLE {w : Word} {ℓ : ℕ} (hw : w.length ≤ ℓ) (a : K) :
    Finsupp.single w a ∈ exprLE K ℓ :=
  Finsupp.single_mem_supported K a hw

theorem exprLE_mono {k ℓ : ℕ} (h : k ≤ ℓ) : exprLE K k ≤ exprLE K ℓ :=
  Finsupp.supported_mono (M := K) (R := K) fun w (hw : w.length ≤ k) =>
    (show w.length ≤ ℓ from le_trans hw h)

/-- Induction over the expressions of lengths `≤ ℓ`: they are spanned by the single words. -/
theorem pair_exprLE_induction {ℓ : ℕ} (P : (Word →₀ K) → Prop) (h0 : P 0)
    (hadd : ∀ y y', P y → P y' → P (y + y')) (hsmul : ∀ (a : K) y, P y → P (a • y))
    (hsingle : ∀ w : Word, w.length ≤ ℓ → P (Finsupp.single w 1))
    {y : Word →₀ K} (hy : y ∈ exprLE K ℓ) : P y := by
  rw [exprLE, Finsupp.supported_eq_span_single] at hy
  induction hy using Submodule.span_induction with
  | mem x hx =>
    obtain ⟨w, hw, rfl⟩ := hx
    exact hsingle w hw
  | zero => exact h0
  | add x y _ _ hx hy => exact hadd x y hx hy
  | smul a x _ hx => exact hsmul a x hx

/-! ### Linearity and degrees of the letter actions -/

theorem pair_Jstar_add (P Q : K[X]) : Jstar (P + Q) = Jstar P + Jstar Q := by
  simp only [Jstar, map_add]; ring

theorem pair_Jstar_sub (P Q : K[X]) : Jstar (P - Q) = Jstar P - Jstar Q := by
  simp only [Jstar, map_sub]; ring

theorem pair_Jstar_smul (c : K) (P : K[X]) : Jstar (c • P) = c • Jstar P := by
  unfold Jstar
  rw [LinearMap.map_smul, LinearMap.map_smul, smul_sub, smul_eq_mul, C_mul, ← smul_eq_C_mul]

theorem pair_letterStar_sub (Z : Letter) (P Q : K[X]) :
    letterStar Z (P - Q) = letterStar Z P - letterStar Z Q := by
  cases Z
  · exact pair_Jstar_sub P Q
  · exact mul_sub X P Q

theorem pair_letterStar_smul (Z : Letter) (c : K) (P : K[X]) :
    letterStar Z (c • P) = c • letterStar Z P := by
  cases Z
  · exact pair_Jstar_smul c P
  · exact mul_smul_comm c X P

theorem pair_rpolyAux_sub (u : Word) (P Q : K[X]) :
    rpolyAux u (P - Q) = rpolyAux u P - rpolyAux u Q := by
  induction u generalizing P Q with
  | nil => rfl
  | cons Z u ih => simp only [rpolyAux_cons, pair_letterStar_sub, ih]

theorem pair_rpolyAux_smul (u : Word) (c : K) (P : K[X]) :
    rpolyAux u (c • P) = c • rpolyAux u P := by
  induction u generalizing P with
  | nil => rfl
  | cons Z u ih => simp only [rpolyAux_cons, pair_letterStar_smul, ih]

theorem pair_wpoly_smul (w : Word) (c : K) (f : K[X]) :
    RK.wpoly w (c • f) = c • RK.wpoly w f := by
  induction w with
  | nil => rfl
  | cons Z w ih =>
    cases Z with
    | A =>
      show RK.polyJ (RK.wpoly w (c • f)) = c • RK.polyJ (RK.wpoly w f)
      rw [ih, map_smul]
    | C =>
      show X * RK.wpoly w (c • f) = c • (X * RK.wpoly w f)
      rw [ih, mul_smul_comm]

theorem pair_polyJ_C_mul_X_pow (c : K) (m : ℕ) :
    RK.polyJ (C c * X ^ m) = C (((m : K) + 1)⁻¹ * c) * X ^ (m + 1) := by
  rw [C_mul_X_pow_eq_monomial, C_mul_X_pow_eq_monomial, RK.polyJ_monomial]

theorem pair_natDegree_polyJ_le (P : K[X]) : (RK.polyJ P).natDegree ≤ P.natDegree + 1 := by
  conv_lhs => rw [P.as_sum_range_C_mul_X_pow]
  rw [map_sum]
  refine Polynomial.natDegree_sum_le_of_forall_le _ _ fun i hi => ?_
  have hi' : i ≤ P.natDegree := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
  show (RK.polyJ (C (P.coeff i) * X ^ i)).natDegree ≤ P.natDegree + 1
  rw [pair_polyJ_C_mul_X_pow]
  refine (natDegree_C_mul_le _ _).trans ?_
  rw [natDegree_X_pow]; omega

theorem pair_natDegree_Jstar_le (P : K[X]) : (Jstar P).natDegree ≤ P.natDegree + 1 := by
  unfold Jstar
  refine (natDegree_sub_le _ _).trans (max_le ?_ (pair_natDegree_polyJ_le P))
  rw [natDegree_C]; omega

theorem pair_natDegree_X_mul_le (P : K[X]) : (X * P).natDegree ≤ P.natDegree + 1 := by
  have h1 : (X * P).natDegree ≤ (X : K[X]).natDegree + P.natDegree := natDegree_mul_le
  have h2 : (X : K[X]).natDegree ≤ 1 := natDegree_X_le
  omega

theorem pair_natDegree_wpoly_le (w : Word) (f : K[X]) :
    (RK.wpoly w f).natDegree ≤ f.natDegree + w.length := by
  induction w with
  | nil => simp [RK.wpoly]
  | cons Z w ih =>
    cases Z with
    | A =>
      show (RK.polyJ (RK.wpoly w f)).natDegree ≤ f.natDegree + (w.length + 1)
      have := pair_natDegree_polyJ_le (RK.wpoly w f)
      omega
    | C =>
      show (X * RK.wpoly w f).natDegree ≤ f.natDegree + (w.length + 1)
      have := pair_natDegree_X_mul_le (RK.wpoly w f)
      omega

theorem pair_natDegree_rpolyAux_le (u : Word) (P : K[X]) :
    (rpolyAux u P).natDegree ≤ P.natDegree + u.length := by
  induction u generalizing P with
  | nil => simp
  | cons Z u ih =>
    rw [rpolyAux_cons]
    have h1 := ih (letterStar Z P)
    have h2 : (letterStar Z P).natDegree ≤ P.natDegree + 1 := by
      cases Z
      · exact pair_natDegree_Jstar_le P
      · exact pair_natDegree_X_mul_le P
    simp only [List.length_cons]
    omega

theorem natDegree_colPoly_le {ℓ : ℕ} {y : Word →₀ K} (hy : y ∈ exprLE K ℓ) :
    (colPoly y).natDegree ≤ ℓ := by
  refine pair_exprLE_induction (fun y => (colPoly y).natDegree ≤ ℓ) ?_ ?_ ?_ ?_ hy
  · simp
  · intro y y' h h'
    rw [map_add]
    exact (natDegree_add_le _ _).trans (max_le h h')
  · intro a y h
    rw [map_smul]
    exact (natDegree_smul_le _ _).trans h
  · intro w hw
    rw [colPoly_single, one_smul]
    have := pair_natDegree_wpoly_le w (1 : K[X])
    rw [natDegree_one, zero_add] at this
    omega

theorem natDegree_rowPoly_le {k : ℕ} {x : Word →₀ K} (hx : x ∈ exprLE K k) :
    (rowPoly x).natDegree ≤ k := by
  refine pair_exprLE_induction (fun x => (rowPoly x).natDegree ≤ k) ?_ ?_ ?_ ?_ hx
  · simp
  · intro y y' h h'
    rw [map_add]
    exact (natDegree_add_le _ _).trans (max_le h h')
  · intro a y h
    rw [map_smul]
    exact (natDegree_smul_le _ _).trans h
  · intro u hu
    rw [rowPoly_single, one_smul, rpoly]
    have := pair_natDegree_rpolyAux_le u (1 : K[X])
    rw [natDegree_one, zero_add] at this
    omega

namespace GTab

variable {n : ℕ} (T : GTab K n)

@[simp] theorem col_single (w : Word) (a : K) :
    T.col (Finsupp.single w a) = a • (T.word w *ᵥ T.η) := by
  simp only [col, Finsupp.linearCombination_single]

@[simp] theorem row_single (u : Word) (a : K) :
    T.row (Finsupp.single u a) = a • (T.b ᵥ* T.word u) := by
  simp only [row, Finsupp.linearCombination_single]

/-- `E_ℓ` consists of the columns of the expressions of lengths `≤ ℓ`. -/
theorem mem_E_iff {ℓ : ℕ} {x : Fin n → K} : x ∈ T.E ℓ ↔ ∃ y ∈ exprLE K ℓ, T.col y = x := by
  show x ∈ Submodule.span K ((fun w => T.word w *ᵥ T.η) '' {w : Word | w.length ≤ ℓ}) ↔ _
  exact Finsupp.mem_span_image_iff_linearCombination K

/-- `Ê_k` consists of the rows of the expressions of lengths `≤ k`. -/
theorem mem_Ehat_iff {k : ℕ} {v : Fin n → K} : v ∈ T.Ehat k ↔ ∃ x ∈ exprLE K k, T.row x = v := by
  show v ∈ Submodule.span K ((fun u => T.b ᵥ* T.word u) '' {w : Word | w.length ≤ k}) ↔ _
  exact Finsupp.mem_span_image_iff_linearCombination K

theorem col_mem_E {ℓ : ℕ} {y : Word →₀ K} (hy : y ∈ exprLE K ℓ) : T.col y ∈ T.E ℓ :=
  (T.mem_E_iff).2 ⟨y, hy, rfl⟩

theorem row_mem_Ehat {k : ℕ} {x : Word →₀ K} (hx : x ∈ exprLE K k) : T.row x ∈ T.Ehat k :=
  (T.mem_Ehat_iff).2 ⟨x, hx, rfl⟩

/-- `muExpr w j` is an expression for the column residual `w μ_j η`. -/
theorem col_muExpr (w : Word) (j : ℕ) : T.col (muExpr w j) = (T.word w * T.mu j) *ᵥ T.η := by
  simp only [muExpr, map_sub, map_smul, col_single, one_smul, T.base_word_mu, sub_mulVec,
    smul_mulVec]

/-- `muHatExpr j w` is an expression for the row residual `b μ̂_j w`. -/
theorem row_muHatExpr (j : ℕ) (w : Word) :
    T.row (muHatExpr j w) = T.b ᵥ* (T.muHat j * T.word w) := by
  simp only [muHatExpr, map_sub, map_smul, row_single, one_smul, T.base_muHat_word, vecMul_sub,
    vecMul_smul]

end GTab

theorem muExpr_mem (w : Word) {j : ℕ} (hj : 1 ≤ j) :
    (muExpr w j : Word →₀ K) ∈ exprLE K (w.length + j) := by
  unfold muExpr
  refine sub_mem (single_mem_exprLE ?_ 1) (Submodule.smul_mem _ _ (single_mem_exprLE ?_ 1))
  · simp only [List.length_append, List.length_cons, List.length_replicate]; omega
  · simp only [List.length_append, List.length_replicate]; omega

theorem muHatExpr_mem {j : ℕ} (w : Word) (hj : 1 ≤ j) :
    (muHatExpr j w : Word →₀ K) ∈ exprLE K (j + w.length) := by
  unfold muHatExpr
  refine sub_mem (single_mem_exprLE ?_ 1)
    (Submodule.smul_mem _ _ (sub_mem (single_mem_exprLE ?_ 1) (single_mem_exprLE ?_ 1)))
  · simp only [List.length_append, List.length_cons, List.length_replicate]; omega
  · omega
  · simp only [List.length_append, List.length_replicate]; omega

/-! ## Target 1: the polynomials of words (TeX 422–439, 452–453) -/

/-- `Q_w = (r/γ(τ_w)) t^(r-1)` with `r = |w| + 1` (TeX 422–429). -/
theorem wpoly_one_eq [CharZero K] (w : Word) :
    RK.wpoly w (1 : K[X]) =
      Polynomial.C (((w.length : K) + 1) / ((tau w).gamma : K)) * X ^ w.length := by
  induction w with
  | nil => simp [RK.wpoly, tau, RK.gamma_leaf]
  | cons Z w ih =>
    have hg : ((tau w).gamma : K) ≠ 0 := base_gamma_ne_zero w
    have hm : (w.length : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero w.length
    cases Z with
    | A =>
      have hm2 : (w.length : K) + 2 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (w.length + 1)
      have e : ((w.length : K) + 1)⁻¹ * (((w.length : K) + 1) / ((tau w).gamma : K)) =
          (((w.length + 1 : ℕ) : K) + 1) / (((w.length + 2) * (tau w).gamma : ℕ) : K) := by
        simp only [Nat.cast_mul, Nat.cast_add, Nat.cast_one, Nat.cast_ofNat]
        rw [← mul_div_assoc, inv_mul_cancel₀ hm,
          show (w.length : K) + 1 + 1 = (w.length : K) + 2 by ring, div_mul_eq_div_div,
          div_self hm2]
      show RK.polyJ (RK.wpoly w 1) = _
      rw [ih, pair_polyJ_C_mul_X_pow, gamma_tau_A]
      simp only [List.length_cons]
      rw [e]
    | C =>
      show X * RK.wpoly w 1 = _
      have hC := gamma_tau_C w
      have hC' : ((tau (Letter.C :: w)).gamma : K) * ((w.length : K) + 1) =
          ((w.length : K) + 2) * ((tau w).gamma : K) := by exact_mod_cast hC
      have hg' : ((tau (Letter.C :: w)).gamma : K) ≠ 0 := base_gamma_ne_zero _
      rw [ih, mul_left_comm, ← pow_succ']
      simp only [List.length_cons]
      congr 2
      push_cast
      rw [div_eq_div_iff hg hg']
      linear_combination hC'

/-- `⟨Q_w⟩ = 1/γ(τ_w)` (TeX 426–427). -/
theorem ang_wpoly_one [CharZero K] (w : Word) :
    ang (RK.wpoly w (1 : K[X])) = 1 / ((tau w).gamma : K) := by
  have hm : (w.length : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero w.length
  rw [wpoly_one_eq, alg_ang_C_mul_X_pow, div_mul_eq_mul_div, mul_inv_cancel₀ hm]

/-- `⟨P JQ⟩ + ⟨(JP) Q⟩ = ⟨P⟩⟨Q⟩` (integration by parts). -/
theorem pair_ang_J_add [CharZero K] (P Q : K[X]) :
    ang (P * RK.polyJ Q) + ang (RK.polyJ P * Q) = ang P * ang Q := by
  induction P using Polynomial.induction_on' with
  | add P P' hP hP' =>
    simp only [add_mul, map_add]
    linear_combination hP + hP'
  | monomial a c =>
    induction Q using Polynomial.induction_on' with
    | add Q Q' hQ hQ' =>
      simp only [mul_add, map_add]
      linear_combination hQ + hQ'
    | monomial b d =>
      rw [RK.polyJ_monomial, RK.polyJ_monomial, monomial_mul_monomial, monomial_mul_monomial,
        show a + (b + 1) = a + b + 1 by omega, show a + 1 + b = a + b + 1 by omega]
      simp only [alg_ang_monomial]
      have ha : (a : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero a
      have hb : (b : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero b
      have hS : (((a + b + 1 : ℕ) : K) + 1) = ((a : K) + 1) + ((b : K) + 1) := by push_cast; ring
      have hab : ((a : K) + 1) + ((b : K) + 1) ≠ 0 := by
        rw [← hS]; exact Nat.cast_add_one_ne_zero _
      rw [hS]
      field_simp

/-- `⟨P · J Q⟩ = ⟨(J^* P) · Q⟩` (TeX 434–435). -/
theorem ang_mul_polyJ [CharZero K] (P Q : K[X]) : ang (P * RK.polyJ Q) = ang (Jstar P * Q) := by
  have h := pair_ang_J_add P Q
  rw [Jstar, sub_mul, map_sub, alg_ang_C_mul]
  linear_combination h

/-- Moving a whole prefix across `⟨·⟩`: `⟨(rpolyAux u P) Q⟩ = ⟨P · u(J, t) Q⟩` (TeX 431–439). -/
theorem ang_rpolyAux_mul [CharZero K] (u : Word) (P Q : K[X]) :
    ang (rpolyAux u P * Q) = ang (P * RK.wpoly u Q) := by
  induction u generalizing P Q with
  | nil => rfl
  | cons Z u ih =>
    rw [rpolyAux_cons, ih]
    cases Z with
    | A => exact (ang_mul_polyJ P (RK.wpoly u Q)).symm
    | C =>
      show ang (X * P * RK.wpoly u Q) = ang (P * (X * RK.wpoly u Q))
      congr 1
      ring

/-- Each column residual has polynomial zero (TeX 452–453, `J(t^(j-1)) = t^j/j`). -/
theorem colPoly_muExpr (w : Word) {j : ℕ} (hj : 1 ≤ j) : colPoly (muExpr w j : Word →₀ K) = 0 := by
  obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
  have hJ : RK.wpoly (Letter.A :: List.replicate i Letter.C) (1 : K[X]) =
      (1 / ((i + 1 : ℕ) : K)) • RK.wpoly (List.replicate (i + 1) Letter.C) 1 := by
    show RK.polyJ (RK.wpoly (List.replicate i Letter.C) 1) = _
    rw [wpoly_replicate_C_one, wpoly_replicate_C_one, RK.polyJ_X_pow, smul_eq_C_mul]
    simp only [one_div, Nat.cast_add, Nat.cast_one]
  simp only [muExpr, map_sub, map_smul, colPoly_single, one_smul, Nat.add_sub_cancel,
    RK.wpoly_append]
  rw [hJ, pair_wpoly_smul, sub_self]

/-- Each row residual has polynomial zero (TeX 452–453, `J^*(t^(j-1)) = (1 - t^j)/j`). -/
theorem rowPoly_muHatExpr {j : ℕ} (w : Word) (hj : 1 ≤ j) :
    rowPoly (muHatExpr j w : Word →₀ K) = 0 := by
  obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
  have hJ : Jstar (X ^ i : K[X]) = (1 / ((i + 1 : ℕ) : K)) • (1 - X ^ (i + 1)) := by
    rw [Jstar, alg_ang_X_pow, RK.polyJ_X_pow, smul_sub, smul_eq_C_mul, smul_eq_C_mul, mul_one]
    simp only [one_div, Nat.cast_add, Nat.cast_one]
  simp only [muHatExpr, map_sub, map_smul, rowPoly_single, one_smul, Nat.add_sub_cancel, rpoly,
    rpolyAux_append, pair_rpolyAux_replicate_C, mul_one, rpolyAux_cons]
  rw [show letterStar Letter.A (X ^ i : K[X]) = Jstar (X ^ i) from rfl, hJ, pair_rpolyAux_smul,
    pair_rpolyAux_sub, sub_self]

/-! ## Target 2: eq:pair (TeX 442–449) -/

/-- `eq:pair` for single words: `(b u)(w η) = ⟨rpoly u · Q_w⟩`. -/
theorem pair_single_pair [CharZero K] {n : ℕ} {T : GTab K n} {p : ℕ} (hT : T.HasOrder p)
    (u w : Word) (h : u.length + w.length + 1 ≤ p) :
    (T.b ᵥ* T.word u) ⬝ᵥ (T.word w *ᵥ T.η) = ang (rpoly u * RK.wpoly w 1) := by
  rw [← dotProduct_mulVec, mulVec_mulVec, ← T.word_append,
    hT (u ++ w) (by simp only [List.length_append]; omega), ← ang_wpoly_one, RK.wpoly_append,
    rpoly, ang_rpolyAux_mul, one_mul]

/-- **eq. `eq:pair`** (TeX 442–449): for a row expression `x` of lengths `≤ k` and a column
expression `y` of lengths `≤ ℓ` with `k + ℓ ≤ p - 1`, the product of the row and the column is
`⟨P Q⟩`, `P` and `Q` the row and column polynomials of the two expressions. -/
theorem GTab.HasOrder.eq_pair [CharZero K] {n : ℕ} {T : GTab K n} {p k ℓ : ℕ}
    (hT : T.HasOrder p) {x y : Word →₀ K} (hx : x ∈ exprLE K k) (hy : y ∈ exprLE K ℓ)
    (hkl : k + ℓ + 1 ≤ p) :
    T.row x ⬝ᵥ T.col y = ang (rowPoly x * colPoly y) := by
  refine pair_exprLE_induction (fun x => T.row x ⬝ᵥ T.col y = ang (rowPoly x * colPoly y))
    ?_ ?_ ?_ ?_ hx
  · simp
  · intro x x' h h'
    simp only [map_add, add_dotProduct, add_mul, h, h']
  · intro a x h
    simp only [map_smul, smul_dotProduct, smul_mul_assoc, h]
  · intro u hu
    refine pair_exprLE_induction (fun y => T.row (Finsupp.single u 1) ⬝ᵥ T.col y =
      ang (rowPoly (Finsupp.single u 1) * colPoly y)) ?_ ?_ ?_ ?_ hy
    · simp
    · intro y y' h h'
      simp only [map_add, dotProduct_add, mul_add, h, h']
    · intro a y h
      simp only [map_smul, dotProduct_smul, mul_smul_comm, h]
    · intro w hw
      simp only [GTab.row_single, GTab.col_single, rowPoly_single, colPoly_single, one_smul]
      exact pair_single_pair hT u w (by omega)

/-! ## Target 3: the residual spaces through polynomials (TeX 454–456) -/

namespace GTab

variable {n : ℕ} (T : GTab K n)

theorem pair_F_mono {ℓ ℓ' : ℕ} (h : ℓ ≤ ℓ') : T.F ℓ ≤ T.F ℓ' := by
  apply Submodule.span_mono
  rintro _ ⟨w, j, hj, hl, rfl⟩
  exact ⟨w, j, hj, by omega, rfl⟩

theorem pair_Fhat_mono {k k' : ℕ} (h : k ≤ k') : T.Fhat k ≤ T.Fhat k' := by
  apply Submodule.span_mono
  rintro _ ⟨j, w, hj, hl, rfl⟩
  exact ⟨j, w, hj, by omega, rfl⟩

/-- Induction over the polynomials of degree `≤ m`: they are spanned by `X^i`, `i ≤ m`. -/
theorem pair_poly_induction {m : ℕ} (Pr : K[X] → Prop) (h0 : Pr 0)
    (hadd : ∀ P Q, Pr P → Pr Q → Pr (P + Q)) (hsmul : ∀ (a : K) P, Pr P → Pr (a • P))
    (hX : ∀ i ≤ m, Pr (X ^ i)) {P : K[X]} (hP : P.natDegree ≤ m) : Pr P := by
  rw [P.as_sum_range' (m + 1) (by omega)]
  refine Finset.sum_induction _ Pr hadd h0 fun i hi => ?_
  rw [← C_mul_X_pow_eq_monomial, ← smul_eq_C_mul]
  exact hsmul _ _ (hX i (Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)))

/-- `A P(C) η - (JP)(C) η ∈ F_(m+1)` for `deg P ≤ m`. -/
theorem pair_A_aeval_sub_mem_F {m : ℕ} {P : K[X]} (hP : P.natDegree ≤ m) :
    T.A *ᵥ (Polynomial.aeval T.C P *ᵥ T.η) - Polynomial.aeval T.C (RK.polyJ P) *ᵥ T.η ∈
      T.F (m + 1) := by
  refine pair_poly_induction (fun (P : K[X]) => T.A *ᵥ (Polynomial.aeval T.C P *ᵥ T.η) -
    Polynomial.aeval T.C (RK.polyJ P) *ᵥ T.η ∈ T.F (m + 1)) ?_ ?_ ?_ ?_ hP
  · simp
  · intro P Q hP hQ
    simp only [map_add, add_mulVec, mulVec_add]
    convert add_mem hP hQ using 1
    abel
  · intro a P hP
    simp only [map_smul, smul_mulVec, mulVec_smul, ← smul_sub]
    exact Submodule.smul_mem _ a hP
  · intro i hi
    have key : T.mu (i + 1) *ᵥ T.η = T.A *ᵥ (Polynomial.aeval T.C (X ^ i : K[X]) *ᵥ T.η) -
        Polynomial.aeval T.C (RK.polyJ (X ^ i : K[X])) *ᵥ T.η := by
      simp only [GTab.mu, Nat.add_sub_cancel, sub_mulVec, smul_mulVec, one_div, Nat.cast_add,
        Nat.cast_one, RK.polyJ_X_pow, map_mul, aeval_C, aeval_X_pow,
        Algebra.algebraMap_eq_smul_one, smul_mul_assoc, one_mul, mulVec_mulVec]
    rw [← key]
    rcases Nat.eq_zero_or_pos i with rfl | hpos
    · rw [zero_add, T.mu_one_eta]; exact zero_mem _
    · refine Submodule.subset_span ⟨[], i + 1, by omega, by simp only [List.length_nil]; omega, ?_⟩
      rw [T.word_nil, Matrix.one_mul]

/-- `(b P(C)) A - b (J^*P)(C) ∈ F̂_(m+1)` for `deg P ≤ m`. -/
theorem pair_aeval_A_sub_mem_Fhat {m : ℕ} {P : K[X]} (hP : P.natDegree ≤ m) :
    (T.b ᵥ* Polynomial.aeval T.C P) ᵥ* T.A - T.b ᵥ* Polynomial.aeval T.C (Jstar P) ∈
      T.Fhat (m + 1) := by
  refine pair_poly_induction (fun (P : K[X]) => (T.b ᵥ* Polynomial.aeval T.C P) ᵥ* T.A -
    T.b ᵥ* Polynomial.aeval T.C (Jstar P) ∈ T.Fhat (m + 1)) ?_ ?_ ?_ ?_ hP
  · have h0 : Jstar (0 : K[X]) = 0 := by simp [Jstar]
    simp [h0]
  · intro P Q hP hQ
    simp only [map_add, pair_Jstar_add, vecMul_add, add_vecMul]
    convert add_mem hP hQ using 1
    abel
  · intro a P hP
    simp only [map_smul, pair_Jstar_smul, vecMul_smul, smul_vecMul, ← smul_sub]
    exact Submodule.smul_mem _ a hP
  · intro i hi
    have key : T.b ᵥ* (T.muHat (i + 1) * T.word []) =
        (T.b ᵥ* Polynomial.aeval T.C (X ^ i : K[X])) ᵥ* T.A -
          T.b ᵥ* Polynomial.aeval T.C (Jstar (X ^ i : K[X])) := by
      rw [T.word_nil, Matrix.mul_one, aeval_X_pow, vecMul_vecMul, ← vecMul_sub]
      congr 1
      simp only [GTab.muHat, Jstar, alg_ang_X_pow, RK.polyJ_X_pow, map_sub, map_mul, aeval_C,
        aeval_X_pow, Algebra.algebraMap_eq_smul_one, smul_mul_assoc, one_mul, smul_sub,
        Nat.add_sub_cancel, one_div, Nat.cast_add, Nat.cast_one]
    rw [← key]
    exact Submodule.subset_span ⟨i + 1, [], by omega, by simp only [List.length_nil]; omega, rfl⟩

/-- `w η - Q_w(C) η ∈ F_|w|`. -/
theorem pair_word_sub_mem_F (w : Word) :
    T.word w *ᵥ T.η - Polynomial.aeval T.C (RK.wpoly w (1 : K[X])) *ᵥ T.η ∈ T.F w.length := by
  induction w with
  | nil => simp [RK.wpoly]
  | cons Z w ih =>
    rw [T.word_cons, ← mulVec_mulVec]
    cases Z with
    | A =>
      show T.A *ᵥ (T.word w *ᵥ T.η) - Polynomial.aeval T.C (RK.polyJ (RK.wpoly w 1)) *ᵥ T.η ∈
        T.F (w.length + 1)
      have h1 := T.A_mulVec_mem_F ih
      have hd := pair_natDegree_wpoly_le w (1 : K[X])
      rw [natDegree_one, zero_add] at hd
      have h2 := T.pair_A_aeval_sub_mem_F hd
      rw [mulVec_sub] at h1
      convert add_mem h1 h2 using 1
      abel
    | C =>
      show T.C *ᵥ (T.word w *ᵥ T.η) - Polynomial.aeval T.C (X * RK.wpoly w 1) *ᵥ T.η ∈
        T.F (w.length + 1)
      have h1 := T.C_mulVec_mem_F ih
      rw [map_mul, aeval_X, ← mulVec_mulVec, ← mulVec_sub]
      exact h1

/-- `b u - b (rpoly u)(C) ∈ F̂_|u|`. -/
theorem pair_word_sub_mem_Fhat (u : Word) :
    T.b ᵥ* T.word u - T.b ᵥ* Polynomial.aeval T.C (rpoly u : K[X]) ∈ T.Fhat u.length := by
  induction u using List.reverseRecOn with
  | nil => simp
  | append_singleton u Z ih =>
    rw [T.word_append, rpoly, rpolyAux_append, ← rpoly, List.length_append, List.length_singleton,
      T.word_cons, T.word_nil, Matrix.mul_one, ← vecMul_vecMul]
    cases Z with
    | A =>
      show (T.b ᵥ* T.word u) ᵥ* T.A - T.b ᵥ* Polynomial.aeval T.C (Jstar (rpoly u)) ∈
        T.Fhat (u.length + 1)
      have h1 := T.vecMul_A_mem_Fhat ih
      have hd := pair_natDegree_rpolyAux_le u (1 : K[X])
      rw [natDegree_one, zero_add] at hd
      have h2 := T.pair_aeval_A_sub_mem_Fhat (P := rpoly u) hd
      rw [sub_vecMul] at h1
      convert add_mem h1 h2 using 1
      abel
    | C =>
      show (T.b ᵥ* T.word u) ᵥ* T.C - T.b ᵥ* Polynomial.aeval T.C (X * rpoly u) ∈
        T.Fhat (u.length + 1)
      have h1 := T.vecMul_C_mem_Fhat ih
      rw [mul_comm (X : K[X]) (rpoly u), map_mul, aeval_X, ← vecMul_vecMul, ← sub_vecMul]
      exact h1

/-- `x - Q(C) η ∈ F_ℓ` for the column `x` of an expression of lengths `≤ ℓ` with polynomial `Q`
(TeX 454–455). Any field; no order conditions. -/
theorem col_sub_aeval_mem_F {ℓ : ℕ} {y : Word →₀ K} (hy : y ∈ exprLE K ℓ) :
    T.col y - Polynomial.aeval T.C (colPoly y) *ᵥ T.η ∈ T.F ℓ := by
  refine pair_exprLE_induction
    (fun y => T.col y - Polynomial.aeval T.C (colPoly y) *ᵥ T.η ∈ T.F ℓ) ?_ ?_ ?_ ?_ hy
  · simp
  · intro y y' h h'
    simp only [map_add, add_mulVec]
    convert add_mem h h' using 1
    abel
  · intro a y h
    simp only [map_smul, smul_mulVec, ← smul_sub]
    exact Submodule.smul_mem _ a h
  · intro w hw
    simp only [col_single, colPoly_single, one_smul]
    exact T.pair_F_mono hw (T.pair_word_sub_mem_F w)

/-- `v - b P(C) ∈ F̂_k` for the row `v` of an expression of lengths `≤ k` with row polynomial `P`
(TeX 454–455). Any field; no order conditions. -/
theorem row_sub_aeval_mem_Fhat {k : ℕ} {x : Word →₀ K} (hx : x ∈ exprLE K k) :
    T.row x - T.b ᵥ* Polynomial.aeval T.C (rowPoly x) ∈ T.Fhat k := by
  refine pair_exprLE_induction
    (fun x => T.row x - T.b ᵥ* Polynomial.aeval T.C (rowPoly x) ∈ T.Fhat k) ?_ ?_ ?_ ?_ hx
  · simp
  · intro x x' h h'
    simp only [map_add, vecMul_add]
    convert add_mem h h' using 1
    abel
  · intro a x h
    simp only [map_smul, vecMul_smul, ← smul_sub]
    exact Submodule.smul_mem _ a h
  · intro u hu
    simp only [row_single, rowPoly_single, one_smul]
    exact T.pair_Fhat_mono hu (T.pair_word_sub_mem_Fhat u)

/-- `F_ℓ` consists of the columns of the expressions of lengths `≤ ℓ` with polynomial zero
(TeX 456). -/
theorem mem_F_iff {ℓ : ℕ} {x : Fin n → K} :
    x ∈ T.F ℓ ↔ ∃ y ∈ exprLE K ℓ, colPoly y = 0 ∧ T.col y = x := by
  constructor
  · intro hx
    induction hx using Submodule.span_induction with
    | mem x hx =>
      obtain ⟨w, j, hj, hl, rfl⟩ := hx
      exact ⟨muExpr w j, exprLE_mono hl (muExpr_mem w (by omega)), colPoly_muExpr w (by omega),
        T.col_muExpr w j⟩
    | zero => exact ⟨0, zero_mem _, map_zero _, map_zero _⟩
    | add x x' _ _ hx hx' =>
      obtain ⟨y, hy, hy0, rfl⟩ := hx
      obtain ⟨y', hy', hy0', rfl⟩ := hx'
      exact ⟨y + y', add_mem hy hy', by rw [map_add, hy0, hy0', add_zero], map_add _ _ _⟩
    | smul a x _ hx =>
      obtain ⟨y, hy, hy0, rfl⟩ := hx
      exact ⟨a • y, Submodule.smul_mem _ a hy, by rw [map_smul, hy0, smul_zero], map_smul _ _ _⟩
  · rintro ⟨y, hy, hy0, rfl⟩
    have h := T.col_sub_aeval_mem_F hy
    rwa [hy0, map_zero, zero_mulVec, sub_zero] at h

/-- `F̂_k` consists of the rows of the expressions of lengths `≤ k` with row polynomial zero
(TeX 456). -/
theorem mem_Fhat_iff {k : ℕ} {v : Fin n → K} :
    v ∈ T.Fhat k ↔ ∃ x ∈ exprLE K k, rowPoly x = 0 ∧ T.row x = v := by
  constructor
  · intro hv
    induction hv using Submodule.span_induction with
    | mem v hv =>
      obtain ⟨j, w, hj, hl, rfl⟩ := hv
      exact ⟨muHatExpr j w, exprLE_mono hl (muHatExpr_mem w hj), rowPoly_muHatExpr w hj,
        T.row_muHatExpr j w⟩
    | zero => exact ⟨0, zero_mem _, map_zero _, map_zero _⟩
    | add v v' _ _ hv hv' =>
      obtain ⟨x, hx, hx0, rfl⟩ := hv
      obtain ⟨x', hx', hx0', rfl⟩ := hv'
      exact ⟨x + x', add_mem hx hx', by rw [map_add, hx0, hx0', add_zero], map_add _ _ _⟩
    | smul a v _ hv =>
      obtain ⟨x, hx, hx0, rfl⟩ := hv
      exact ⟨a • x, Submodule.smul_mem _ a hx, by rw [map_smul, hx0, smul_zero], map_smul _ _ _⟩
  · rintro ⟨x, hx, hx0, rfl⟩
    have h := T.row_sub_aeval_mem_Fhat hx
    rwa [hx0, map_zero, vecMul_zero, sub_zero] at h

/-! ## Target 4 (first part): the first entry of a column (TeX 458–459) -/

/-- If `η₁ ≠ 0` then `c₁ = 0` (TeX 354, from the first component of `A η = C η`). -/
theorem c_zero_of_eta (hn : 0 < n) (hη : T.η ⟨0, hn⟩ ≠ 0) : T.c ⟨0, hn⟩ = 0 := by
  have h := congrFun T.eta ⟨0, hn⟩
  rw [base_strictLower_mulVec_first T.strictLower T.η hn, mulVec_diagonal] at h
  exact (mul_eq_zero.mp h.symm).resolve_right hη

theorem pair_polyJ_eval_zero (f : K[X]) : (RK.polyJ f).eval 0 = 0 := by
  induction f using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, eval_add, hp, hq, add_zero]
  | monomial k c => rw [RK.polyJ_monomial, eval_monomial, zero_pow (Nat.succ_ne_zero k), mul_zero]

theorem pair_word_apply_zero (hn : 0 < n) (hc : T.c ⟨0, hn⟩ = 0) (w : Word) :
    (T.word w *ᵥ T.η) ⟨0, hn⟩ = (RK.wpoly w (1 : K[X])).eval 0 * T.η ⟨0, hn⟩ := by
  cases w with
  | nil => simp [RK.wpoly]
  | cons Z w =>
    rw [T.word_cons, ← mulVec_mulVec]
    cases Z with
    | A =>
      rw [T.letter_A, base_strictLower_mulVec_first T.strictLower _ hn]
      show (0 : K) = (RK.polyJ (RK.wpoly w 1)).eval 0 * _
      rw [pair_polyJ_eval_zero, zero_mul]
    | C =>
      rw [T.letter_C, T.C_mulVec, hc, zero_mul]
      show (0 : K) = (X * RK.wpoly w 1).eval 0 * _
      simp

/-- A column with polynomial `P` has first entry `P(0) η₁` when `c₁ = 0` (TeX 458–459). -/
theorem col_apply_zero (hn : 0 < n) (hc : T.c ⟨0, hn⟩ = 0) (y : Word →₀ K) :
    T.col y ⟨0, hn⟩ = (colPoly y).eval 0 * T.η ⟨0, hn⟩ := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add f g hf hg => rw [map_add, map_add, Pi.add_apply, hf, hg, eval_add, add_mul]
  | single w a =>
    simp only [col_single, colPoly_single, Pi.smul_apply, smul_eq_mul,
      T.pair_word_apply_zero hn hc, eval_smul, mul_assoc]

/-- All columns in `F_ℓ` vanish at stage 1 when `c₁ = 0` (TeX 459). -/
theorem F_apply_zero (hn : 0 < n) (hc : T.c ⟨0, hn⟩ = 0) {ℓ : ℕ} {x : Fin n → K}
    (hx : x ∈ T.F ℓ) : x ⟨0, hn⟩ = 0 := by
  obtain ⟨y, -, hy0, rfl⟩ := (T.mem_F_iff).1 hx
  rw [T.col_apply_zero hn hc, hy0, eval_zero, zero_mul]

end GTab

end RKShort

end
