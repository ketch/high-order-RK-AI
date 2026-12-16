import RKShort.Pair

/-!
# Lower triangular `C` (remark of TeX 1343–1344)

The last two sentences of the paragraph "Where the special form of a tableau enters" (TeX
1343–1344): if `C` is only required to be lower triangular, then on polynomials modulo `t^p` (basis
`1, t, …, t^(p-1)`), `A = J` (integration from `0`) and `C` = multiplication by `t` satisfy all
conditions of order `p` in dimension `p`, so none of the stage bounds above `p` follow from
triangularity alone.

"All conditions of order `p`" is read as in the rest of the paper: `A η = C η` and the caterpillar
conditions `b w η = 1/γ(τ_w)` for every word `w` with `|w| ≤ p - 1` (eq. `eq:cat`, Definition at TeX
320–324), with `η = 1` (the constant polynomial) and `b P = ⟨P⟩ = ∫₀¹ P`.

`GTab` has a diagonal `C`, so the statement is made for matrices directly; `triWord A C w` is the
word product, defined like `GTab.word`. Lower triangular is written out: `∀ i j, i < j → C i j = 0`.

Coordinates: `triCoeff p P = (P₀, …, P_(p-1))`, the coefficients of `P` modulo `t^p`.

* `triA_mulVec`, `triC_mulVec`: the matrices `triA p`, `triC p` are `J` and `t ·` modulo `t^p`.
* `triangular_remark`: the remark, for every `p` (over any field of characteristic 0).
* `tri_not_D1`: these `A`, `C`, `η` admit no `b` with the order conditions and `D(1)`
  (`bA = b(I - C)`) when `p ≥ 1`: the last entry of `bA` is `0` and that of `b(I - C)` is `1/p`.
* `triangular_count_fails`: for `p ≥ 5` the analogues of `thm:count` (`3p ≤ 2s + 4`, `3(p-1) ≤ 2s`)
  fail for lower triangular `C`.

Blueprint: `lean/notes/short/refl_blueprint.md`.
-/

open Matrix Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

/-! ## Definitions -/

/-- The word product with arbitrary matrices `A`, `C`: `triWord A C [] = 1`,
`triWord A C (Z :: w) = Z * triWord A C w` (the pattern of `GTab.word`). -/
def triWord {m : Type*} [Fintype m] [DecidableEq m] (A C : Matrix m m K) : Word → Matrix m m K
  | [] => 1
  | Letter.A :: w => A * triWord A C w
  | Letter.C :: w => C * triWord A C w

/-- The coordinates of `P` modulo `t^p` in the basis `1, t, …, t^(p-1)`. -/
def triCoeff (p : ℕ) : K[X] →ₗ[K] (Fin p → K) :=
  LinearMap.pi (fun i : Fin p => Polynomial.lcoeff K (i : ℕ))

/-- `J` modulo `t^p`: `t^j ↦ t^(j+1)/(j+1)` (and `t^(p-1) ↦ 0`). -/
def triA (p : ℕ) : Matrix (Fin p) (Fin p) K :=
  Matrix.of fun i j => if (i : ℕ) = j + 1 then ((j : K) + 1)⁻¹ else 0

/-- Multiplication by `t` modulo `t^p`: `t^j ↦ t^(j+1)` (and `t^(p-1) ↦ 0`). -/
def triC (p : ℕ) : Matrix (Fin p) (Fin p) K :=
  Matrix.of fun i j => if (i : ℕ) = j + 1 then 1 else 0

/-- The start column: the constant polynomial `1`. -/
def triEta (p : ℕ) : Fin p → K := fun i => if (i : ℕ) = 0 then 1 else 0

/-- The row `b P = ⟨P⟩`: `b (t^j) = 1/(j+1)`. -/
def triB (p : ℕ) : Fin p → K := fun j => ((j : K) + 1)⁻¹

/-! ## Statements -/

variable (K) in
/-- **Remark, TeX 1343–1344** ("If `C` is only required to be lower triangular, polynomials modulo
`t^p`, with `A = J` and `C` multiplication by `t`, satisfy all conditions of order `p` in dimension
`p`"): for every `p` there are `A`, `C` of size `p` with `A` strictly lower triangular, `C` lower
triangular, `A η = C η`, and the caterpillar conditions `b w η = 1/γ(τ_w)` for `|w| ≤ p - 1`. -/
def TriangularRemarkStatement : Prop :=
  ∀ p : ℕ, ∃ (A C : Matrix (Fin p) (Fin p) K) (η b : Fin p → K),
    RK.StrictLower A ∧ (∀ i j : Fin p, i < j → C i j = 0) ∧ A *ᵥ η = C *ᵥ η ∧
    ∀ w : Word, w.length + 1 ≤ p → b ⬝ᵥ (triWord A C w *ᵥ η) = 1 / ((tau w).gamma : K)

variable (K) in
/-- The bounds of `thm:count` do not hold for lower triangular `C` (TeX 1344, "none of the bounds
above `p` can be proved from triangularity alone"): for every `p ≥ 5` there are such data of order
`p` with `s = p` stages and `2s + 4 < 3p` and `2s < 3(p - 1)`. -/
def TriangularCountFailsStatement : Prop :=
  ∀ p : ℕ, 5 ≤ p → ∃ (s : ℕ) (A C : Matrix (Fin s) (Fin s) K) (η b : Fin s → K),
    RK.StrictLower A ∧ (∀ i j : Fin s, i < j → C i j = 0) ∧ A *ᵥ η = C *ᵥ η ∧
    (∀ w : Word, w.length + 1 ≤ p → b ⬝ᵥ (triWord A C w *ᵥ η) = 1 / ((tau w).gamma : K)) ∧
    2 * s + 4 < 3 * p ∧ 2 * s < 3 * (p - 1)

/-! ## The example -/

variable {p : ℕ}

@[simp] theorem triWord_nil {m : Type*} [Fintype m] [DecidableEq m] (A C : Matrix m m K) :
    triWord A C [] = 1 := rfl

@[simp] theorem triWord_cons_A {m : Type*} [Fintype m] [DecidableEq m] (A C : Matrix m m K)
    (w : Word) : triWord A C (Letter.A :: w) = A * triWord A C w := rfl

@[simp] theorem triWord_cons_C {m : Type*} [Fintype m] [DecidableEq m] (A C : Matrix m m K)
    (w : Word) : triWord A C (Letter.C :: w) = C * triWord A C w := rfl

theorem refl_coeff_polyJ_zero (P : K[X]) : (RK.polyJ P).coeff 0 = 0 := by
  induction P using Polynomial.induction_on' with
  | add P Q hP hQ => rw [LinearMap.map_add, coeff_add, hP, hQ, add_zero]
  | monomial k c => rw [RK.polyJ_monomial]; simp [coeff_monomial]

theorem refl_coeff_polyJ_succ (P : K[X]) (j : ℕ) :
    (RK.polyJ P).coeff (j + 1) = ((j : K) + 1)⁻¹ * P.coeff j := by
  induction P using Polynomial.induction_on' with
  | add P Q hP hQ => rw [LinearMap.map_add, coeff_add, hP, hQ, coeff_add, mul_add]
  | monomial k c =>
    rw [RK.polyJ_monomial]
    by_cases h : k = j
    · subst h; simp [coeff_monomial]
    · simp [coeff_monomial, h]

theorem refl_sum_shift (f : Fin p → K) (i : Fin p) :
    (∑ j : Fin p, if (i : ℕ) = j + 1 then f j else 0) =
      if h : (i : ℕ) = 0 then 0 else f ⟨i - 1, by omega⟩ := by
  split_ifs with h
  · exact Finset.sum_eq_zero (fun j _ => ite_eq_right (by omega))
  · rw [Finset.sum_eq_single ⟨(i : ℕ) - 1, by omega⟩]
    · rw [ite_eq_left (show (i : ℕ) = (i : ℕ) - 1 + 1 by omega)]
    · intro j _ hj
      rw [ite_eq_right]
      intro h'
      apply hj
      ext
      simp only
      omega
    · intro h'
      exact absurd (Finset.mem_univ _) h'

theorem refl_triCoeff_apply (P : K[X]) (i : Fin p) : triCoeff p P i = P.coeff i := rfl

/-- `triA p` is `J` modulo `t^p`. -/
theorem triA_mulVec (P : K[X]) : triA p *ᵥ triCoeff p P = triCoeff p (RK.polyJ P) := by
  funext i
  simp only [mulVec, dotProduct, triA, of_apply, refl_triCoeff_apply, ite_mul, zero_mul]
  refine (refl_sum_shift (fun j : Fin p => ((j : K) + 1)⁻¹ * P.coeff j) i).trans ?_
  split_ifs with h
  · rw [h, refl_coeff_polyJ_zero]
  · obtain ⟨m, hm⟩ : ∃ m, (i : ℕ) = m + 1 := ⟨(i : ℕ) - 1, by omega⟩
    conv_rhs => rw [hm, refl_coeff_polyJ_succ]
    simp only [show (i : ℕ) - 1 = m by omega]

/-- `triC p` is multiplication by `t` modulo `t^p`. -/
theorem triC_mulVec (P : K[X]) : triC p *ᵥ triCoeff p P = triCoeff p (X * P) := by
  funext i
  simp only [mulVec, dotProduct, triC, of_apply, refl_triCoeff_apply, ite_mul, zero_mul, one_mul]
  refine (refl_sum_shift (fun j : Fin p => P.coeff j) i).trans ?_
  split_ifs with h
  · rw [h, coeff_X_mul_zero]
  · obtain ⟨m, hm⟩ : ∃ m, (i : ℕ) = m + 1 := ⟨(i : ℕ) - 1, by omega⟩
    conv_rhs => rw [hm, coeff_X_mul]
    simp only [show (i : ℕ) - 1 = m by omega]

theorem triEta_eq : (triEta p : Fin p → K) = triCoeff p 1 := by
  funext i
  rw [refl_triCoeff_apply, triEta, coeff_one]

/-- `b P = ⟨P⟩` for `deg P < p`. -/
theorem triB_dot {P : K[X]} (hP : P.natDegree + 1 ≤ p) : triB p ⬝ᵥ triCoeff p P = ang P := by
  rw [ang, Polynomial.lsum_apply,
    Polynomial.sum_over_range' _ (fun n => by simp) p (by omega), ← Fin.sum_univ_eq_sum_range]
  simp only [dotProduct, triB, refl_triCoeff_apply, LinearMap.smul_apply, LinearMap.id_apply,
    smul_eq_mul]

/-- The column `w η` is the coefficient vector of `Q_w = w(J, t) 1` modulo `t^p`. -/
theorem triWord_mulVec (w : Word) :
    triWord (triA p) (triC p) w *ᵥ triEta p = triCoeff p (RK.wpoly w (1 : K[X])) := by
  induction w with
  | nil => rw [triWord_nil, one_mulVec, triEta_eq]; rfl
  | cons Z w ih =>
    cases Z with
    | A => rw [triWord_cons_A, ← mulVec_mulVec, ih, triA_mulVec]; rfl
    | C => rw [triWord_cons_C, ← mulVec_mulVec, ih, triC_mulVec]; rfl

theorem triA_strictLower : RK.StrictLower (triA p : Matrix (Fin p) (Fin p) K) := by
  intro i j hij
  have := Fin.le_def.1 hij
  rw [triA, of_apply, ite_eq_right (by omega)]

theorem triC_lower (i j : Fin p) (h : i < j) : (triC p : Matrix (Fin p) (Fin p) K) i j = 0 := by
  have := Fin.lt_def.1 h
  rw [triC, of_apply, ite_eq_right (by omega)]

theorem triA_mulVec_eta : (triA p : Matrix (Fin p) (Fin p) K) *ᵥ triEta p = triC p *ᵥ triEta p := by
  have h2 := RK.polyJ_X_pow (K := K) 0
  simp only [pow_zero, Nat.cast_zero, zero_add, inv_one, map_one, one_mul, pow_one] at h2
  rw [triEta_eq, triA_mulVec, triC_mulVec, h2, mul_one]

/-- The caterpillar conditions of order `p`. -/
theorem tri_order [CharZero K] (w : Word) (hw : w.length + 1 ≤ p) :
    triB p ⬝ᵥ (triWord (triA p) (triC p) w *ᵥ triEta p) = 1 / ((tau w).gamma : K) := by
  have hd := pair_natDegree_wpoly_le w (1 : K[X])
  rw [natDegree_one, zero_add] at hd
  rw [triWord_mulVec, triB_dot (by omega), ang_wpoly_one]

/-- **Remark, TeX 1343–1344.** -/
theorem triangular_remark [CharZero K] : TriangularRemarkStatement K := fun p =>
  ⟨triA p, triC p, triEta p, triB p, triA_strictLower, triC_lower, triA_mulVec_eta,
    fun w hw => tri_order w hw⟩

/-- `D(1)` fails: for `p ≥ 1`, no row `b` satisfying the caterpillar conditions of order `p` with
`A = triA p`, `C = triC p`, `η = triEta p` has `bA = b(I - C)`. -/
theorem tri_not_D1 [CharZero K] (hp : 1 ≤ p) (b : Fin p → K)
    (hb : ∀ w : Word, w.length + 1 ≤ p →
      b ⬝ᵥ (triWord (triA p) (triC p) w *ᵥ triEta p) = 1 / ((tau w).gamma : K)) :
    b ᵥ* triA p ≠ b ᵥ* (1 - triC p) := by
  obtain ⟨k, rfl⟩ : ∃ k, p = k + 1 := ⟨p - 1, by omega⟩
  intro h
  have hkp : k < k + 1 := Nat.lt_succ_self k
  have hbk : b ⟨k, hkp⟩ = ((k : K) + 1)⁻¹ := by
    have h1 := hb (List.replicate k Letter.C) (by rw [List.length_replicate])
    rw [triWord_mulVec, ← ang_wpoly_one, wpoly_replicate_C_one, alg_ang_X_pow] at h1
    rw [← h1]
    simp only [dotProduct, refl_triCoeff_apply, coeff_X_pow]
    rw [Finset.sum_eq_single ⟨k, hkp⟩]
    · simp
    · intro j _ hj
      rw [ite_eq_right, mul_zero]
      intro h'
      exact hj (Fin.ext h')
    · intro h'
      exact absurd (Finset.mem_univ _) h'
  have h2 := congrFun h ⟨k, hkp⟩
  have lhs : (b ᵥ* triA (k + 1)) ⟨k, hkp⟩ = 0 := by
    simp only [vecMul, dotProduct, triA, of_apply]
    refine Finset.sum_eq_zero (fun j _ => ?_)
    have := j.isLt
    rw [ite_eq_right (by omega), mul_zero]
  have rhs : (b ᵥ* (1 - triC (k + 1))) ⟨k, hkp⟩ = b ⟨k, hkp⟩ := by
    rw [vecMul_sub, vecMul_one, Pi.sub_apply, sub_eq_self]
    simp only [vecMul, dotProduct, triC, of_apply]
    refine Finset.sum_eq_zero (fun j _ => ?_)
    have := j.isLt
    rw [ite_eq_right (by omega), mul_zero]
  rw [lhs, rhs, hbk] at h2
  exact inv_ne_zero (Nat.cast_add_one_ne_zero k) h2.symm

/-- **TeX 1344**: the count bounds of `thm:count` fail for lower triangular `C`. -/
theorem triangular_count_fails [CharZero K] : TriangularCountFailsStatement K := fun p hp =>
  ⟨p, triA p, triC p, triEta p, triB p, triA_strictLower, triC_lower, triA_mulVec_eta,
    fun w hw => tri_order w hw, by omega, by omega⟩

end RKShort

end
