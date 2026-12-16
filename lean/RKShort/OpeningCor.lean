import RKShort.Opening

/-!
# `cor:g` and `cor:five-stage-orthogonality` (TeX 722–754)

`writeup/proof/short_proofs.tex`, Section "The first five stages", the two corollaries of
`lem:opening` (`RKShort/Opening.lean`).

**The node `ξ`.** Both corollaries refer to the `ξ` of `lem:opening`, which is `c₄ = c₅`. They are
stated with the hypotheses of `lem:opening` and a scalar `ξ` with `c₄ = ξ`
(`hξ : ∀ i : Fin n, (i : ℕ) = 3 → T.c i = ξ`; index `3` is TeX stage 4). Since `n ≥ 10`
(`IsMinimal.open_ten_le`), `hξ` determines `ξ`, and by `IsMinimal.opening` it is the `ξ` of
`lem:opening`. Reason for this form: `ξ` is intrinsic to the tableau, while the rows `u₃`, `u₄` of
`lem:opening` are only determined up to a factor, so the corollaries need not mention them.

Helper lemmas carry the prefix `open_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

/-! ## Polynomial helpers -/

/-- A polynomial of degree `≤ 4` with double zeros at `0` and at `ξ ≠ 0` is a multiple of
`ϑ² = (t (t - ξ))²` (TeX 731–732). -/
theorem open_double_roots [CharZero K] {ξ : K} (hξ : ξ ≠ 0) {Q : K[X]} (hQ : Q.natDegree ≤ 4)
    (h0 : Q.eval 0 = 0) (h0' : (derivative Q).eval 0 = 0) (h1 : Q.eval ξ = 0)
    (h1' : (derivative Q).eval ξ = 0) : ∃ a : K, Q = a • (X * (X - Polynomial.C ξ)) ^ 2 := by
  have hQe : Q = Polynomial.C (Q.coeff 0) + Polynomial.C (Q.coeff 1) * X +
      Polynomial.C (Q.coeff 2) * X ^ 2 + Polynomial.C (Q.coeff 3) * X ^ 3 +
      Polynomial.C (Q.coeff 4) * X ^ 4 := by
    conv_lhs => rw [Q.as_sum_range' 5 (by omega)]
    simp [Finset.sum_range_succ, ← C_mul_X_pow_eq_monomial]
  generalize Q.coeff 0 = a₀ at hQe
  generalize Q.coeff 1 = a₁ at hQe
  generalize Q.coeff 2 = a₂ at hQe
  generalize Q.coeff 3 = a₃ at hQe
  generalize Q.coeff 4 = a₄ at hQe
  subst hQe
  simp at h0 h0' h1 h1'
  have k1 : ξ ^ 2 * (a₂ + a₃ * ξ + a₄ * ξ ^ 2) = 0 := by
    linear_combination h1 - h0 - ξ * h0'
  have k2 : ξ * (2 * a₂ + 3 * a₃ * ξ + 4 * a₄ * ξ ^ 2) = 0 := by
    linear_combination h1' - h0'
  have l1 := (mul_eq_zero.mp k1).resolve_left (pow_ne_zero 2 hξ)
  have l2 := (mul_eq_zero.mp k2).resolve_left hξ
  have k3 : ξ * (a₃ + 2 * a₄ * ξ) = 0 := by linear_combination l2 - 2 * l1
  have l3 := (mul_eq_zero.mp k3).resolve_left hξ
  have ha₃ : a₃ = -(2 * a₄ * ξ) := by linear_combination l3
  have ha₂ : a₂ = a₄ * ξ ^ 2 := by linear_combination l1 - ξ * l3
  refine ⟨a₄, ?_⟩
  rw [h0, h0', ha₂, ha₃, Polynomial.smul_eq_C_mul]
  simp only [map_zero, map_mul, map_neg, map_pow, map_ofNat]
  ring

/-- `ϑ ℙ₂` is spanned by `g = (ϑ²)'`, `t g` and `ϑ²` when `ξ ≠ 0` (TeX 750–752: `2t - ξ`,
`t (2t - ξ)` and `t (t - ξ)` are linearly independent). -/
theorem open_span_P2 [CharZero K] {ξ : K} (hξ : ξ ≠ 0) {r : K[X]} (hr : r.natDegree ≤ 2) :
    ∃ α β γ : K, X * (X - Polynomial.C ξ) * r =
      α • derivative ((X * (X - Polynomial.C ξ)) ^ 2) +
        β • (X * derivative ((X * (X - Polynomial.C ξ)) ^ 2)) +
          γ • (X * (X - Polynomial.C ξ)) ^ 2 := by
  have hre : r = Polynomial.C (r.coeff 0) + Polynomial.C (r.coeff 1) * X +
      Polynomial.C (r.coeff 2) * X ^ 2 := by
    conv_lhs => rw [r.as_sum_range' 3 (by omega)]
    simp [Finset.sum_range_succ, ← C_mul_X_pow_eq_monomial]
  generalize r.coeff 0 = r₀ at hre
  generalize r.coeff 1 = r₁ at hre
  generalize r.coeff 2 = r₂ at hre
  subst hre
  have hg : derivative ((X * (X - Polynomial.C ξ)) ^ 2) =
      2 * (X * (X - Polynomial.C ξ)) * (2 * X - Polynomial.C ξ) := by
    rw [derivative_sq]
    simp only [derivative_mul, derivative_X, derivative_sub, derivative_C, map_ofNat]
    ring
  obtain ⟨α, hα⟩ : ∃ α : K, α = -r₀ / (2 * ξ) := ⟨_, rfl⟩
  obtain ⟨β, hβ⟩ : ∃ β : K, β = (r₁ + ξ * r₂ - 4 * α) / (2 * ξ) := ⟨_, rfl⟩
  obtain ⟨γ, hγ⟩ : ∃ γ : K, γ = r₂ - 4 * β := ⟨_, rfl⟩
  have hr₀ : r₀ = -2 * α * ξ := by rw [hα]; field_simp
  have h2β : 2 * β * ξ = r₁ + ξ * r₂ - 4 * α := by rw [hβ]; field_simp
  have hr₂ : r₂ = 4 * β + γ := by rw [hγ]; ring
  have hr₁ : r₁ = 4 * α - 2 * β * ξ - γ * ξ := by
    rw [hγ]; linear_combination -h2β
  refine ⟨α, β, γ, ?_⟩
  rw [hg, hr₀, hr₁, hr₂]
  simp only [Polynomial.smul_eq_C_mul, map_add, map_sub, map_mul, map_neg, map_ofNat]
  ring

namespace GTab

variable {n p : ℕ}

/-! ## Columns and rows through polynomials -/

/-- `P(C) η ∈ E_ℓ` for `deg P ≤ ℓ`. -/
theorem open_aeval_mem_E (T : GTab K n) {ℓ : ℕ} {Q : K[X]} (hQ : Q.natDegree ≤ ℓ) :
    aeval T.C Q *ᵥ T.η ∈ T.E ℓ := by
  obtain ⟨y, hy, -, hyc⟩ := T.open_exists_expr hQ
  rw [← hyc]
  exact T.col_mem_E hy

/-- `b ω(C) ∈ Ê_k` for `deg ω ≤ k`. -/
theorem open_vecMul_aeval_mem_Ehat (T : GTab K n) {k : ℕ} {ω : K[X]} (hω : ω.natDegree ≤ k) :
    T.b ᵥ* aeval T.C ω ∈ T.Ehat k := by
  refine pair_poly_induction (fun ω : K[X] => T.b ᵥ* aeval T.C ω ∈ T.Ehat k) ?_ ?_ ?_ ?_ hω
  · simp
  · intro P Q hP hQ
    rw [map_add, vecMul_add]
    exact add_mem hP hQ
  · intro a P hP
    rw [map_smul, vecMul_smul]
    exact Submodule.smul_mem _ a hP
  · intro i hi
    rw [aeval_X_pow, ← T.word_replicate_C]
    exact Submodule.subset_span ⟨List.replicate i Letter.C, by simpa using hi, rfl⟩

/-- `eq:pair` for the rows `b ω(C)` and the columns `Q(C) η`: `b ω(C) Q(C) η = ⟨ω Q⟩` for
`deg ω + deg Q ≤ p - 1` (the order conditions of the bushy trees). -/
theorem HasOrder.open_pair_poly [CharZero K] {T : GTab K n} (hT : T.HasOrder p) {k ℓ : ℕ}
    (hkl : k + ℓ + 1 ≤ p) {ω Q : K[X]} (hω : ω.natDegree ≤ k) (hQ : Q.natDegree ≤ ℓ) :
    (T.b ᵥ* aeval T.C ω) ⬝ᵥ (aeval T.C Q *ᵥ T.η) = ang (ω * Q) := by
  refine pair_poly_induction (fun ω : K[X] =>
    (T.b ᵥ* aeval T.C ω) ⬝ᵥ (aeval T.C Q *ᵥ T.η) = ang (ω * Q)) ?_ ?_ ?_ ?_ hω
  · simp
  · intro P P' h h'
    rw [map_add, vecMul_add, add_dotProduct, h, h', add_mul, map_add]
  · intro a P h
    rw [map_smul, vecMul_smul, smul_dotProduct, h, smul_mul_assoc, map_smul]
  · intro i hi
    refine pair_poly_induction (fun Q : K[X] =>
      (T.b ᵥ* aeval T.C (X ^ i)) ⬝ᵥ (aeval T.C Q *ᵥ T.η) = ang (X ^ i * Q)) ?_ ?_ ?_ ?_ hQ
    · simp
    · intro P P' h h'
      rw [map_add, add_mulVec, dotProduct_add, h, h', mul_add, map_add]
    · intro a P h
      rw [map_smul, smul_mulVec, dotProduct_smul, h, mul_smul_comm, map_smul]
    · intro j hj
      rw [aeval_X_pow, aeval_X_pow, ← T.word_replicate_C, ← T.word_replicate_C,
        pair_single_pair hT _ _ (by simp only [List.length_replicate]; omega), rpoly_replicate_C,
        wpoly_replicate_C_one]

/-- `eq:pair` in the form used in `cor:five-stage-orthogonality` (TeX 753): a row `v` with row
polynomial `ω` (`v - b ω(C) ∈ F̂_k`, `deg ω ≤ k`) and a column `z` with polynomial `Q`
(`z - Q(C) η ∈ F_ℓ`, `deg Q ≤ ℓ`) satisfy `v z = ⟨ω Q⟩` when `k + ℓ ≤ p - 1`. -/
theorem HasOrder.open_row_pair [CharZero K] {T : GTab K n} (hT : T.HasOrder p) {k ℓ : ℕ}
    (hkl : k + ℓ + 1 ≤ p) {v : Fin n → K} {ω : K[X]} (hω : ω.natDegree ≤ k)
    (hvω : v - T.b ᵥ* aeval T.C ω ∈ T.Fhat k) {z : Fin n → K} {Q : K[X]}
    (hQ : Q.natDegree ≤ ℓ) (hzQ : z - aeval T.C Q *ᵥ T.η ∈ T.F ℓ) :
    v ⬝ᵥ z = ang (ω * Q) := by
  have hz : z ∈ T.E ℓ := by
    have h := add_mem (T.F_le_E ℓ hzQ) (T.open_aeval_mem_E hQ)
    rwa [sub_add_cancel] at h
  have h1 := hT.Fhat_orth_E hkl _ hvω z hz
  have h2 := hT.Ehat_orth_F hkl _ (T.open_vecMul_aeval_mem_Ehat hω) _ hzQ
  have h3 := hT.open_pair_poly hkl hω hQ
  rw [sub_dotProduct] at h1
  rw [dotProduct_sub] at h2
  linear_combination h1 + h2 + h3

/-- A column with polynomial `P` and first entry zero has `P(0) = 0` (TeX 729: `x₁ = P(0) η₁`). -/
theorem IsMinimal.open_eval_zero [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hn : 0 < n)
    {ℓ : ℕ} {x : Fin n → K} {P : K[X]} (hxP : x - aeval T.C P *ᵥ T.η ∈ T.F ℓ)
    (hx1 : x ⟨0, hn⟩ = 0) : P.eval 0 = 0 := by
  have hc := hT.c_first hn
  obtain ⟨y, -, hyP, hyc⟩ := T.open_exists_expr (le_refl P.natDegree)
  have h1 := T.F_apply_zero hn hc hxP
  rw [Pi.sub_apply, hx1, ← hyc, T.col_apply_zero hn hc, hyP, zero_sub, neg_eq_zero] at h1
  exact (mul_eq_zero.mp h1).resolve_right (hT.eta_first_ne hn)

/-- TeX 746–747: since `dim E₃ = 6`, some nonzero `x ∈ E₃` vanishes on stages `1, …, 5`. -/
theorem IsMinimal.open_exists_col [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hdim3 : finrank K (T.F 3) + 1 = 3) :
    ∃ x ∈ T.E 3, x ≠ 0 ∧ ∀ i : Fin n, (i : ℕ) + 1 ≤ 5 → x i = 0 := by
  have h10 := hT.open_ten_le hp
  have hn : 0 < n := by omega
  have hE := hT.1.finrank_E hn (hT.eta_first_ne hn) (ℓ := 3) (by omega)
  let π : T.E 3 →ₗ[K] (Fin 5 → K) :=
    (LinearMap.pi fun j : Fin 5 =>
      LinearMap.proj (R := K) (φ := fun _ : Fin n => K) ⟨j, by have := j.isLt; omega⟩) ∘ₗ
      (T.E 3).subtype
  have hker : LinearMap.ker π ≠ ⊥ :=
    LinearMap.ker_ne_bot_of_finrank_lt (by rw [Module.finrank_fin_fun]; omega)
  obtain ⟨x, hx, hx0⟩ := (Submodule.ne_bot_iff _).mp hker
  refine ⟨x, x.2, fun h => hx0 (Subtype.ext h), fun i hi => ?_⟩
  have := congrFun (LinearMap.mem_ker.mp hx) ⟨i, by omega⟩
  simpa [π] using this

/-- A row supported on stages `1, …, 5` annihilates a column vanishing there. -/
theorem open_dot_zero {u x : Fin n → K} (hu : SupportedOn u 1 5)
    (hx : ∀ i : Fin n, (i : ℕ) + 1 ≤ 5 → x i = 0) : u ⬝ᵥ x = 0 := by
  simp only [dotProduct]
  refine Finset.sum_eq_zero fun i _ => ?_
  by_cases h : (i : ℕ) + 1 ≤ 5
  · rw [hx i h, mul_zero]
  · rw [hu i (by omega), zero_mul]

/-! ## The corollaries -/

/-- **`cor:g`** (TeX 722–734). In the situation of `lem:opening` (`T` minimal of order `p ≥ 8`,
`dim F_j = j - 1` for `1 ≤ j ≤ 4`), with `ξ = c₄` (the `ξ` of `lem:opening`), let `x ∈ E₃` be nonzero
and vanish on stages `1, …, 5`. Then every polynomial `P` of `x` (`deg P ≤ 3`,
`x - P(C) η ∈ F₃`; by `lem:sep` there is exactly one) is a nonzero multiple of
`g = (ϑ²)'`, `ϑ = t (t - ξ)`. The hypothesis `x ∈ E₃` is the TeX's; the proof does not use it, since
`deg P ≤ 3` and `x - P(C) η ∈ F₃` already imply it. -/
theorem IsMinimal.cor_g [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) {ξ : K}
    (hξ : ∀ i : Fin n, (i : ℕ) = 3 → T.c i = ξ) {x : Fin n → K} (_hx : x ∈ T.E 3)
    (hx0 : x ≠ 0) (hx5 : ∀ i : Fin n, (i : ℕ) + 1 ≤ 5 → x i = 0) {P : K[X]}
    (hP : P.natDegree ≤ 3) (hxP : x - aeval T.C P *ᵥ T.η ∈ T.F 3) :
    ∃ a : K, a ≠ 0 ∧ P = a • derivative ((X * (X - Polynomial.C ξ)) ^ 2) := by
  -- `hx` (x ∈ E₃) is implied by `hP` and `hxP`; the proof does not use it
  obtain ⟨h5, ξ₀, hξ0, hc45, u₄, u₃, hu₄, hu₄F, -, hu₃, hu₃F, -, hP₄, hP₃, -⟩ :=
    hT.opening hp hdim
  have h10 := hT.open_ten_le hp
  have hξξ : ξ₀ = ξ := by rw [← hξ ⟨3, by omega⟩ rfl, hc45 ⟨3, by omega⟩ (Or.inl rfl)]
  subst hξξ
  have hn : 0 < n := by omega
  have hP0 : P.eval 0 = 0 := hT.open_eval_zero hn hxP (hx5 ⟨0, hn⟩ (by simp))
  -- `u₃ x = u₄ x = 0` (TeX 730)
  have h3 : u₃ ⬝ᵥ (aeval T.C P *ᵥ T.η) = 0 := by
    have a1 := hu₃F _ hxP
    rw [dotProduct_sub, open_dot_zero (open_supp_mono hu₃ (by norm_num) (by norm_num)) hx5,
      zero_sub, neg_eq_zero] at a1
    exact a1
  have h4 : u₄ ⬝ᵥ (aeval T.C P *ᵥ T.η) = 0 := by
    have a1 := hu₄F _ (T.pair_F_mono (by norm_num) hxP)
    rw [dotProduct_sub, open_dot_zero (open_supp_mono hu₄ (by norm_num) (by norm_num)) hx5,
      zero_sub, neg_eq_zero] at a1
    exact a1
  rw [hP₃ P hP0 hP] at h3
  rw [hP₄ P hP0 (by omega)] at h4
  -- `J P` has double zeros at `0` and `ξ` (TeX 731–732)
  obtain ⟨a, ha⟩ := open_double_roots hξ0 (Q := RK.polyJ P)
    ((pair_natDegree_polyJ_le P).trans (by omega)) (pair_polyJ_eval_zero P)
    (by rw [open_derivative_polyJ]; exact hP0) h3 (by rw [open_derivative_polyJ]; exact h4)
  have hPa : P = a • derivative ((X * (X - Polynomial.C ξ₀)) ^ 2) := by
    rw [← open_derivative_polyJ P, ha, map_smul]
  refine ⟨a, ?_, hPa⟩
  -- `a ≠ 0`: otherwise `x ∈ F₃` vanishes at stages 2, 3 (TeX 732–733)
  rintro rfl
  rw [zero_smul] at hPa
  rw [hPa, map_zero, zero_mulVec, sub_zero] at hxP
  exact hx0 (hT.prefix_col_eq_zero (hdim 3 (by norm_num) (by norm_num)) hxP
    (fun i _ hi => hx5 i (by omega)))

/-- **`cor:five-stage-orthogonality`** (TeX 736–754). In the situation of `lem:opening`, with
`ξ = c₄` (the `ξ` of `lem:opening`), let `v` be a row supported on the first five stages with row
polynomial `ω` (`deg ω ≤ k` and `v - b ω(C) ∈ F̂_k`, the form of `row_sub_aeval_mem_Fhat`; this
implies `v ∈ Ê_k`). If `k + 4 ≤ p - 1`, then `⟨ω t (t - ξ) r⟩ = 0` for every `r ∈ ℙ₂`, i.e. `ω` is
orthogonal to `ℙ₂` for the weight `t (t - ξ)`. -/
theorem IsMinimal.five_stage_orth [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) {ξ : K}
    (hξ : ∀ i : Fin n, (i : ℕ) = 3 → T.c i = ξ) {k : ℕ} (hk : k + 5 ≤ p) {v : Fin n → K}
    (hv : SupportedOn v 1 5) {ω : K[X]} (hω : ω.natDegree ≤ k)
    (hvω : v - T.b ᵥ* aeval T.C ω ∈ T.Fhat k) :
    OrthTo (X * (X - Polynomial.C ξ)) 2 ω := by
  obtain ⟨h5, ξ₀, hξ0, hc45, -⟩ := hT.opening hp hdim
  have h10 := hT.open_ten_le hp
  have hξξ : ξ₀ = ξ := by rw [← hξ ⟨3, by omega⟩ rfl, hc45 ⟨3, by omega⟩ (Or.inl rfl)]
  subst hξξ
  -- a column `x ∈ E₃` vanishing on stages 1..5 with polynomial `a g` (TeX 746–748)
  obtain ⟨x, hxE, hx0, hx5⟩ := hT.open_exists_col hp (hdim 3 (by norm_num) (by norm_num))
  obtain ⟨y, hy, hyx⟩ := (T.mem_E_iff).1 hxE
  have hP := natDegree_colPoly_le hy
  have hxP : x - aeval T.C (colPoly y) *ᵥ T.η ∈ T.F 3 := hyx ▸ T.col_sub_aeval_mem_F hy
  obtain ⟨a, ha, hPa⟩ := hT.cor_g hp hdim hξ hxE hx0 hx5 hP hxP
  generalize colPoly y = P at hP hxP hPa
  -- the columns `x, C x, A x ∈ E₄` (TeX 748–750)
  have hkl : k + 4 + 1 ≤ p := by omega
  have hCx : T.C *ᵥ x - aeval T.C (X * P) *ᵥ T.η ∈ T.F 4 := by
    have e : T.C *ᵥ x - aeval T.C (X * P) *ᵥ T.η = T.C *ᵥ (x - aeval T.C P *ᵥ T.η) := by
      rw [map_mul, aeval_X, ← mulVec_mulVec, mulVec_sub]
    rw [e]
    exact T.C_mulVec_mem_F hxP
  have hAx : T.A *ᵥ x - aeval T.C (RK.polyJ P) *ᵥ T.η ∈ T.F 4 := by
    have e : T.A *ᵥ x - aeval T.C (RK.polyJ P) *ᵥ T.η = T.A *ᵥ (x - aeval T.C P *ᵥ T.η) +
        (T.A *ᵥ (aeval T.C P *ᵥ T.η) - aeval T.C (RK.polyJ P) *ᵥ T.η) := by
      rw [mulVec_sub]
      abel
    rw [e]
    exact add_mem (T.A_mulVec_mem_F hxP) (T.pair_A_aeval_sub_mem_F hP)
  have z1 := hT.1.open_row_pair hkl hω hvω (by omega) (T.pair_F_mono (by norm_num) hxP)
  have z2 := hT.1.open_row_pair hkl hω hvω
    ((pair_natDegree_X_mul_le P).trans (by omega)) hCx
  have z3 := hT.1.open_row_pair hkl hω hvω
    ((pair_natDegree_polyJ_le P).trans (by omega)) hAx
  rw [open_dot_zero hv hx5] at z1
  rw [open_dot_zero hv (fun i hi => by rw [T.C_mulVec, hx5 i hi, mul_zero])] at z2
  rw [open_dot_zero hv (fun i hi => T.open_A_vanish (m := 5) (fun j hj => hx5 j (by omega)) i
    (by omega))] at z3
  -- `⟨ω g⟩ = ⟨ω t g⟩ = ⟨ω ϑ²⟩ = 0`
  have hϑ0 : ((X * (X - Polynomial.C ξ₀)) ^ 2 : K[X]).eval 0 = 0 := by simp
  have hg1 : ang (ω * derivative ((X * (X - Polynomial.C ξ₀)) ^ 2)) = 0 := by
    rw [hPa, mul_smul_comm, map_smul, smul_eq_mul] at z1
    exact (mul_eq_zero.mp z1.symm).resolve_left ha
  have hg2 : ang (ω * (X * derivative ((X * (X - Polynomial.C ξ₀)) ^ 2))) = 0 := by
    rw [hPa, mul_smul_comm, mul_smul_comm, map_smul, smul_eq_mul] at z2
    exact (mul_eq_zero.mp z2.symm).resolve_left ha
  have hg3 : ang (ω * (X * (X - Polynomial.C ξ₀)) ^ 2) = 0 := by
    rw [hPa, map_smul, open_polyJ_derivative, hϑ0, map_zero, sub_zero, mul_smul_comm, map_smul,
      smul_eq_mul] at z3
    exact (mul_eq_zero.mp z3.symm).resolve_left ha
  -- `ϑ ℙ₂` is spanned by `g, t g, ϑ²` (TeX 750–752)
  refine fun r hr => ?_
  obtain ⟨α, β, γ, hαβγ⟩ := open_span_P2 hξ0 hr
  have e : X * (X - Polynomial.C ξ₀) * ω * r = ω * (X * (X - Polynomial.C ξ₀) * r) := by ring
  rw [e, hαβγ, mul_add, mul_add, mul_smul_comm, mul_smul_comm, mul_smul_comm, map_add, map_add,
    map_smul, map_smul, map_smul, hg1, hg2, hg3]
  simp

end GTab

end RKShort

end
