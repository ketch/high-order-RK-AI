import RKShort.Pair
import RKBound.P2.Hankel
import RKBound.P2.Moments

/-!
# Uniqueness of the column and row polynomials (`lem:sep`, TeX 458–473)

Blueprint: `lean/notes/short/pair_blueprint.md`.

* `orthTo_eq_zero` (TeX 459–460): a polynomial `Q` of degree `≤ k` orthogonal to `ℙ_k` for the
  weight `t^i (1-t)^j` is zero (over any field of characteristic 0, from `RK.hankel_a`).
* `HasOrder.colPoly_unique`, `HasOrder.finrank_E`, `HasOrder.exists_polyE`: `lem:sep`, columns
  (`2ℓ ≤ p`, and `η₁ ≠ 0`, which the TeX takes from minimality).
* `HasOrder.rowPoly_unique`, `HasOrder.finrank_Ehat`, `HasOrder.exists_polyEhat`: `lem:sep`, rows
  (`2k ≤ p - 1`, written `2k + 1 ≤ p`; no hypothesis on `η`).
-/

open Matrix Polynomial Module

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K]

/-- `⟨f⟩ = L_0(f)`. -/
theorem pair_ang_eq_Lmom0 [CharZero K] (f : K[X]) : ang f = RK.Lmom 0 f := by
  induction f using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, map_add, hp, hq]
  | monomial k c => rw [alg_ang_monomial, RK.Lmom_monomial, RK.catMom_zero, one_div]

/-- The Gram fact of TeX 459–460: if `deg Q ≤ k` and `⟨t^i (1-t)^j Q r⟩ = 0` for every `r ∈ ℙ_k`,
then `Q = 0`. -/
theorem orthTo_eq_zero [CharZero K] (i j k : ℕ) {Q : K[X]} (hQ : Q.natDegree ≤ k)
    (h : OrthTo (X ^ i * (1 - X) ^ j) k Q) : Q = 0 := by
  refine RK.hankel_a j i (k + 1) (by omega) fun m hm => ?_
  have h1 := h (X ^ m) (by rw [natDegree_X_pow]; omega)
  rw [show X ^ i * (1 - X) ^ j * Q * X ^ m = (1 - X) ^ j * (Q * X ^ (i + m)) by ring,
    pair_ang_eq_Lmom0, RK.Lmom_one_sub_pow_mul, zero_add] at h1
  have hf : ((j.factorial : ℕ) : K) / ((Nat.factorial 0 : ℕ) : K) ≠ 0 := by
    rw [Nat.factorial_zero, Nat.cast_one, div_one]
    exact Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero j)
  rw [RK.momR_def]
  exact (mul_eq_zero.mp h1).resolve_left hf

namespace GTab

variable {n : ℕ} {T : GTab K n}

/-! ## Columns: `lem:sep`, first part (TeX 462–464, 469–472) -/

/-- **`lem:sep`, columns** (TeX 462–463, 469–472): if `2ℓ ≤ p` (and `η₁ ≠ 0`), two expressions of
lengths `≤ ℓ` with the same column have the same polynomial. -/
theorem HasOrder.colPoly_unique [CharZero K] {p ℓ : ℕ} (hT : T.HasOrder p) (hn : 0 < n)
    (hη : T.η ⟨0, hn⟩ ≠ 0) (hℓ : 2 * ℓ ≤ p) {y y' : Word →₀ K} (hy : y ∈ exprLE K ℓ)
    (hy' : y' ∈ exprLE K ℓ) (h : T.col y = T.col y') : colPoly y = colPoly y' := by
  rw [← sub_eq_zero, ← map_sub]
  have hzmem : y - y' ∈ exprLE K ℓ := sub_mem hy hy'
  have hcol : T.col (y - y') = 0 := by rw [map_sub, h, sub_self]
  have hc := T.c_zero_of_eta hn hη
  have h0 : (colPoly (y - y')).eval 0 = 0 := by
    have := T.col_apply_zero hn hc (y - y')
    rw [hcol, Pi.zero_apply] at this
    exact (mul_eq_zero.mp this.symm).resolve_right hη
  have hdeg := natDegree_colPoly_le hzmem
  rcases Nat.eq_zero_or_pos ℓ with rfl | hℓpos
  · rw [eq_C_of_natDegree_eq_zero (Nat.le_zero.mp hdeg), coeff_zero_eq_eval_zero, h0, map_zero]
  · obtain ⟨Q, hQ⟩ : X ∣ colPoly (y - y') := X_dvd_iff.mpr (by rw [coeff_zero_eq_eval_zero]; exact h0)
    have hdQ : Q.natDegree ≤ ℓ - 1 := by
      by_cases hne : Q = 0
      · rw [hne, natDegree_zero]; exact Nat.zero_le _
      · rw [hQ, natDegree_X_mul hne] at hdeg; omega
    have hQ0 : Q = 0 := by
      refine orthTo_eq_zero 1 0 (ℓ - 1) hdQ ((alg_orthTo_iff _ _ _).2 fun a ha => ?_)
      have hp := hT.eq_pair (k := ℓ - 1) (ℓ := ℓ)
        (single_mem_exprLE (K := K) (w := List.replicate a Letter.C)
        (by rw [List.length_replicate]; exact ha) 1) hzmem (by omega)
      rw [hcol, dotProduct_zero, rowPoly_single, one_smul, rpoly_replicate_C, hQ] at hp
      calc ang (X ^ 1 * (1 - X) ^ 0 * Q * X ^ a) = ang (X ^ a * (X * Q)) := by congr 1; ring
        _ = 0 := hp.symm
    rw [hQ, hQ0, mul_zero]

/-- **`lem:sep`, columns** (TeX 469–472): for `2ℓ ≤ p` (and `η₁ ≠ 0`), the column polynomial is a
linear map on `E_ℓ`, onto `ℙ_ℓ`, with kernel `F_ℓ`. -/
theorem HasOrder.exists_polyE [CharZero K] {p ℓ : ℕ} (hT : T.HasOrder p) (hn : 0 < n)
    (hη : T.η ⟨0, hn⟩ ≠ 0) (hℓ : 2 * ℓ ≤ p) :
    ∃ φ : T.E ℓ →ₗ[K] K[X],
      (∀ (y : Word →₀ K) (hy : y ∈ exprLE K ℓ), φ ⟨T.col y, T.col_mem_E hy⟩ = colPoly y) ∧
      LinearMap.ker φ = (T.F ℓ).comap (T.E ℓ).subtype ∧
      LinearMap.range φ = Polynomial.degreeLE K (ℓ : WithBot ℕ) := by
  classical
  let f : exprLE K ℓ →ₗ[K] (Fin n → K) := T.col ∘ₗ (exprLE K ℓ).subtype
  let g : exprLE K ℓ →ₗ[K] K[X] := colPoly ∘ₗ (exprLE K ℓ).subtype
  have hker : LinearMap.ker f ≤ LinearMap.ker g := by
    intro z hz
    rw [LinearMap.mem_ker] at hz ⊢
    have := hT.colPoly_unique hn hη hℓ z.2 (zero_mem _) (by simpa [f] using hz)
    simpa [g] using this
  have hrange : LinearMap.range f = T.E ℓ := by
    ext x
    rw [LinearMap.mem_range, T.mem_E_iff]
    constructor
    · rintro ⟨z, rfl⟩
      exact ⟨z.1, z.2, rfl⟩
    · rintro ⟨y, hy, rfl⟩
      exact ⟨⟨y, hy⟩, rfl⟩
  let φ : T.E ℓ →ₗ[K] K[X] := (LinearMap.ker f).liftQ g hker ∘ₗ
    (f.quotKerEquivRange.symm : LinearMap.range f →ₗ[K] _) ∘ₗ
    (LinearEquiv.ofEq _ _ hrange.symm : T.E ℓ →ₗ[K] LinearMap.range f)
  have hφ : ∀ (y : Word →₀ K) (hy : y ∈ exprLE K ℓ),
      φ ⟨T.col y, T.col_mem_E hy⟩ = colPoly y := by
    intro y hy
    show (LinearMap.ker f).liftQ g hker
      (f.quotKerEquivRange.symm ⟨f ⟨y, hy⟩, LinearMap.mem_range_self f _⟩) = colPoly y
    rw [LinearMap.quotKerEquivRange_symm_apply_image, Submodule.mkQ_apply,
      Submodule.liftQ_apply]
    rfl
  refine ⟨φ, hφ, ?_, ?_⟩
  · ext ⟨x, hx⟩
    obtain ⟨y, hy, rfl⟩ := T.mem_E_iff.1 hx
    rw [LinearMap.mem_ker, hφ y hy]
    show colPoly y = 0 ↔ T.col y ∈ T.F ℓ
    constructor
    · intro h0
      exact T.mem_F_iff.2 ⟨y, hy, h0, rfl⟩
    · intro hF
      obtain ⟨y', hy', h0', he⟩ := T.mem_F_iff.1 hF
      rw [← hT.colPoly_unique hn hη hℓ hy' hy he, h0']
  · apply le_antisymm
    · intro q hq
      obtain ⟨⟨x, hx⟩, rfl⟩ := LinearMap.mem_range.1 hq
      obtain ⟨y, hy, rfl⟩ := T.mem_E_iff.1 hx
      rw [hφ y hy, Polynomial.mem_degreeLE]
      exact degree_le_of_natDegree_le (natDegree_colPoly_le hy)
    · rw [Polynomial.degreeLE_eq_span_X_pow, Submodule.span_le]
      intro q hq
      obtain ⟨a, ha, rfl⟩ := Finset.mem_image.mp (Finset.mem_coe.mp hq)
      have ha' : a ≤ ℓ := Nat.lt_succ_iff.mp (Finset.mem_range.mp ha)
      have hmem : (Finsupp.single (List.replicate a Letter.C) 1 : Word →₀ K) ∈ exprLE K ℓ :=
        single_mem_exprLE (by rw [List.length_replicate]; exact ha') 1
      refine LinearMap.mem_range.2 ⟨⟨_, T.col_mem_E hmem⟩, ?_⟩
      rw [hφ _ hmem, colPoly_single, one_smul, wpoly_replicate_C_one]

/-- **`lem:sep`, columns** (TeX 463–464): `dim E_ℓ = ℓ + 1 + dim F_ℓ` for `2ℓ ≤ p` (and
`η₁ ≠ 0`). -/
theorem HasOrder.finrank_E [CharZero K] {p ℓ : ℕ} (hT : T.HasOrder p) (hn : 0 < n)
    (hη : T.η ⟨0, hn⟩ ≠ 0) (hℓ : 2 * ℓ ≤ p) :
    finrank K (T.E ℓ) = ℓ + 1 + finrank K (T.F ℓ) := by
  obtain ⟨φ, -, hker, hrange⟩ := hT.exists_polyE hn hη hℓ
  have h1 := LinearMap.finrank_range_add_finrank_ker φ
  rw [hrange, hker, ← Polynomial.degreeLT_succ_eq_degreeLE,
    (Polynomial.degreeLTEquiv (R := K) (ℓ + 1)).finrank_eq, Module.finrank_fin_fun,
    (Submodule.comapSubtypeEquivOfLe (T.F_le_E ℓ)).finrank_eq] at h1
  omega

/-! ## Rows: `lem:sep`, second part (TeX 464–465, 472–473) -/

/-- **`lem:sep`, rows** (TeX 464–465, 472): if `2k ≤ p - 1`, two expressions of lengths `≤ k` with
the same row have the same row polynomial. -/
theorem HasOrder.rowPoly_unique [CharZero K] {p k : ℕ} (hT : T.HasOrder p) (hk : 2 * k + 1 ≤ p)
    {x x' : Word →₀ K} (hx : x ∈ exprLE K k) (hx' : x' ∈ exprLE K k) (h : T.row x = T.row x') :
    rowPoly x = rowPoly x' := by
  rw [← sub_eq_zero, ← map_sub]
  have hmem : x - x' ∈ exprLE K k := sub_mem hx hx'
  have hrow : T.row (x - x') = 0 := by rw [map_sub, h, sub_self]
  refine orthTo_eq_zero 0 0 k (natDegree_rowPoly_le hmem) ((alg_orthTo_iff _ _ _).2 fun a ha => ?_)
  have hp := hT.eq_pair (k := k) (ℓ := k) hmem
    (single_mem_exprLE (K := K) (w := List.replicate a Letter.C)
    (by rw [List.length_replicate]; exact ha) 1) (by omega)
  rw [hrow, zero_dotProduct, colPoly_single, one_smul, wpoly_replicate_C_one] at hp
  calc ang (X ^ 0 * (1 - X) ^ 0 * rowPoly (x - x') * X ^ a) = ang (rowPoly (x - x') * X ^ a) := by
        congr 1; ring
    _ = 0 := hp.symm

/-- **`lem:sep`, rows** (TeX 472–473): for `2k ≤ p - 1`, the row polynomial is a linear map on
`Ê_k`, onto `ℙ_k`, with kernel `F̂_k`. -/
theorem HasOrder.exists_polyEhat [CharZero K] {p k : ℕ} (hT : T.HasOrder p) (hk : 2 * k + 1 ≤ p) :
    ∃ φ : T.Ehat k →ₗ[K] K[X],
      (∀ (x : Word →₀ K) (hx : x ∈ exprLE K k), φ ⟨T.row x, T.row_mem_Ehat hx⟩ = rowPoly x) ∧
      LinearMap.ker φ = (T.Fhat k).comap (T.Ehat k).subtype ∧
      LinearMap.range φ = Polynomial.degreeLE K (k : WithBot ℕ) := by
  classical
  let f : exprLE K k →ₗ[K] (Fin n → K) := T.row ∘ₗ (exprLE K k).subtype
  let g : exprLE K k →ₗ[K] K[X] := rowPoly ∘ₗ (exprLE K k).subtype
  have hker : LinearMap.ker f ≤ LinearMap.ker g := by
    intro z hz
    rw [LinearMap.mem_ker] at hz ⊢
    have := hT.rowPoly_unique hk z.2 (zero_mem _) (by simpa [f] using hz)
    simpa [g] using this
  have hrange : LinearMap.range f = T.Ehat k := by
    ext v
    rw [LinearMap.mem_range, T.mem_Ehat_iff]
    constructor
    · rintro ⟨z, rfl⟩
      exact ⟨z.1, z.2, rfl⟩
    · rintro ⟨x, hx, rfl⟩
      exact ⟨⟨x, hx⟩, rfl⟩
  let φ : T.Ehat k →ₗ[K] K[X] := (LinearMap.ker f).liftQ g hker ∘ₗ
    (f.quotKerEquivRange.symm : LinearMap.range f →ₗ[K] _) ∘ₗ
    (LinearEquiv.ofEq _ _ hrange.symm : T.Ehat k →ₗ[K] LinearMap.range f)
  have hφ : ∀ (x : Word →₀ K) (hx : x ∈ exprLE K k),
      φ ⟨T.row x, T.row_mem_Ehat hx⟩ = rowPoly x := by
    intro x hx
    show (LinearMap.ker f).liftQ g hker
      (f.quotKerEquivRange.symm ⟨f ⟨x, hx⟩, LinearMap.mem_range_self f _⟩) = rowPoly x
    rw [LinearMap.quotKerEquivRange_symm_apply_image, Submodule.mkQ_apply,
      Submodule.liftQ_apply]
    rfl
  refine ⟨φ, hφ, ?_, ?_⟩
  · ext ⟨v, hv⟩
    obtain ⟨x, hx, rfl⟩ := T.mem_Ehat_iff.1 hv
    rw [LinearMap.mem_ker, hφ x hx]
    show rowPoly x = 0 ↔ T.row x ∈ T.Fhat k
    constructor
    · intro h0
      exact T.mem_Fhat_iff.2 ⟨x, hx, h0, rfl⟩
    · intro hF
      obtain ⟨x', hx', h0', he⟩ := T.mem_Fhat_iff.1 hF
      rw [← hT.rowPoly_unique hk hx' hx he, h0']
  · apply le_antisymm
    · intro q hq
      obtain ⟨⟨v, hv⟩, rfl⟩ := LinearMap.mem_range.1 hq
      obtain ⟨x, hx, rfl⟩ := T.mem_Ehat_iff.1 hv
      rw [hφ x hx, Polynomial.mem_degreeLE]
      exact degree_le_of_natDegree_le (natDegree_rowPoly_le hx)
    · rw [Polynomial.degreeLE_eq_span_X_pow, Submodule.span_le]
      intro q hq
      obtain ⟨a, ha, rfl⟩ := Finset.mem_image.mp (Finset.mem_coe.mp hq)
      have ha' : a ≤ k := Nat.lt_succ_iff.mp (Finset.mem_range.mp ha)
      have hmem : (Finsupp.single (List.replicate a Letter.C) 1 : Word →₀ K) ∈ exprLE K k :=
        single_mem_exprLE (by rw [List.length_replicate]; exact ha') 1
      refine LinearMap.mem_range.2 ⟨⟨_, T.row_mem_Ehat hmem⟩, ?_⟩
      rw [hφ _ hmem, rowPoly_single, one_smul, rpoly_replicate_C]

/-- **`lem:sep`, rows** (TeX 464–465): `dim Ê_k = k + 1 + dim F̂_k` for `2k ≤ p - 1`. -/
theorem HasOrder.finrank_Ehat [CharZero K] {p k : ℕ} (hT : T.HasOrder p) (hk : 2 * k + 1 ≤ p) :
    finrank K (T.Ehat k) = k + 1 + finrank K (T.Fhat k) := by
  obtain ⟨φ, -, hker, hrange⟩ := hT.exists_polyEhat hk
  have h1 := LinearMap.finrank_range_add_finrank_ker φ
  rw [hrange, hker, ← Polynomial.degreeLT_succ_eq_degreeLE,
    (Polynomial.degreeLTEquiv (R := K) (k + 1)).finrank_eq, Module.finrank_fin_fun,
    (Submodule.comapSubtypeEquivOfLe (T.Fhat_le_Ehat k)).finrank_eq] at h1
  omega

end GTab

end RKShort

end
