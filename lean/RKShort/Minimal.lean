import RKShort.Delete

/-!
# Minimal generalized tableaux (TeX 335–414)

* `exists_isMinimal` (TeX 335–337): a generalized tableau of order `p` with `n` stages gives a
  minimal one with at most `n` stages.
* Minimality facts (TeX 348–354): `n ≥ 1` (for `p ≥ 1`), `η₁ ≠ 0`, `b_n ≠ 0`, `c₁ = 0`.
* `lem:min` (TeX 356–390): the columns `w η` span `K^n`, and the rows `b w` span all rows.
* `cor:common-eigenvectors` (TeX 392–405).
* `eq:second-stage` (TeX 407–414), and `n ≥ 2` for `p ≥ 2`.

Stage indices are 0-based: the TeX's stage 1 is `⟨0, _⟩`, stage 2 is `⟨1, _⟩`, stage `n` is
`⟨n - 1, _⟩`.
-/

open Matrix

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

variable {n : ℕ} {p : ℕ}

/-! ## Existence (TeX 335–337) -/

/-- **Existence of a minimal tableau** (TeX 335–337): if some generalized tableau of order `p`
has `n` stages, a minimal one exists, with at most `n` stages. -/
theorem exists_isMinimal (T : GTab K n) (hT : T.HasOrder p) :
    ∃ m ≤ n, ∃ T' : GTab K m, T'.IsMinimal p := by
  classical
  have h : ∃ m, ∃ T' : GTab K m, T'.HasOrder p := ⟨n, T, hT⟩
  obtain ⟨T', hT'⟩ := Nat.find_spec h
  exact ⟨Nat.find h, Nat.find_min' h ⟨T, hT⟩, T', hT',
    fun m T'' hT'' => Nat.find_min' h ⟨T'', hT''⟩⟩

/-! ## Minimality facts (TeX 348–354) -/

/-- A minimal tableau of order `p ≥ 1` has at least one stage (`b η = 1` for the empty word). -/
theorem IsMinimal.pos {T : GTab K n} (hT : T.IsMinimal p) (hp : 1 ≤ p) : 0 < n := by
  rcases Nat.eq_zero_or_pos n with h | h
  · subst h
    have e := hT.1 [] (by simpa using hp)
    simp [tau, RK.gamma_leaf, dotProduct] at e
  · exact h

/-- `η₁ ≠ 0` (TeX 348–351). -/
theorem IsMinimal.eta_first_ne {T : GTab K n} (hT : T.IsMinimal p) (hn : 0 < n) :
    T.η ⟨0, hn⟩ ≠ 0 := by
  intro h0
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hA : ∀ k, T.A ⟨0, hn⟩ k = 0 := fun k =>
    T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (Nat.zero_le _))
  have := hT.2 m (T.delete ⟨0, hn⟩ (min_delete_h_of_eta T _ h0))
    (hasOrder_of_dot_eq (delete_dot_of_row T _ hA h0) hT.1)
  omega

/-- `b_n ≠ 0` (TeX 351–352). -/
theorem IsMinimal.b_last_ne {T : GTab K n} (hT : T.IsMinimal p) (hn : 0 < n) :
    T.b ⟨n - 1, by omega⟩ ≠ 0 := by
  intro h0
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hA : ∀ i, T.A i ⟨m + 1 - 1, by omega⟩ = 0 := fun i =>
    T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (by have := i.isLt; show i.val ≤ m + 1 - 1; omega))
  have := hT.2 m (T.delete _ (min_delete_h_of_col T _ hA))
    (hasOrder_of_dot_eq (delete_dot_of_col T _ hA h0) hT.1)
  omega

/-- `c₁ η₁ = 0` for every generalized tableau (first component of `A η = C η`). -/
theorem c_first_mul_eta (T : GTab K n) (hn : 0 < n) : T.c ⟨0, hn⟩ * T.η ⟨0, hn⟩ = 0 := by
  have e := congrFun T.eta ⟨0, hn⟩
  rw [mulVec_diagonal] at e
  rw [← e]
  simp only [mulVec, dotProduct]
  exact Finset.sum_eq_zero fun k _ => by
    rw [T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (Nat.zero_le _)), zero_mul]

/-- `c₁ = 0` (TeX 353–354). -/
theorem IsMinimal.c_first {T : GTab K n} (hT : T.IsMinimal p) (hn : 0 < n) :
    T.c ⟨0, hn⟩ = 0 :=
  (mul_eq_zero.mp (T.c_first_mul_eta hn)).resolve_right (hT.eta_first_ne hn)

/-! ## `lem:min` (TeX 356–390) -/

/-- `lem:min`, columns, in orthogonality form: a row annihilating every column `w η` is zero. -/
theorem IsMinimal.eq_zero_of_orth_cols {T : GTab K n} (hT : T.IsMinimal p) {u : Fin n → K}
    (hu : ∀ w : Word, u ⬝ᵥ (T.word w *ᵥ T.η) = 0) : u = 0 := by
  classical
  by_contra hne
  let P : ℕ → Prop := fun j => ∃ v : Fin n → K, v ≠ 0 ∧
    (∀ w : Word, v ⬝ᵥ (T.word w *ᵥ T.η) = 0) ∧ ∀ k : Fin n, j < k.val → v k = 0
  have hP : ∃ j, P j := ⟨n, u, hne, hu, fun k hk => absurd k.isLt (by omega)⟩
  obtain ⟨v, hv0, hvw, hvk⟩ := Nat.find_spec hP
  set j0 := Nat.find hP with hj0
  have hn : 0 < n := by
    rcases Nat.eq_zero_or_pos n with h | h
    · subst h; exact absurd (funext fun k => k.elim0) hv0
    · exact h
  have hj0n : j0 < n := by
    have := Nat.find_min' hP (m := n - 1)
      ⟨v, hv0, hvw, fun k hk => absurd k.isLt (by omega)⟩
    omega
  -- a row annihilating all columns and vanishing at indices `≥ j0` is zero
  have key : ∀ v' : Fin n → K, (∀ w : Word, v' ⬝ᵥ (T.word w *ᵥ T.η) = 0) →
      (∀ k : Fin n, j0 ≤ k.val → v' k = 0) → v' = 0 := by
    intro v' h1 h2
    by_contra h3
    rcases Nat.eq_zero_or_pos j0 with h | h
    · exact h3 (funext fun k => h2 k (by omega))
    · exact Nat.find_min hP (show j0 - 1 < j0 by omega) ⟨v', h3, h1, fun k hk => h2 k (by omega)⟩
  set jj : Fin n := ⟨j0, hj0n⟩ with hjj
  have hvj : v jj ≠ 0 := by
    intro h
    refine hv0 (key v hvw fun k hk => ?_)
    rcases Nat.lt_or_eq_of_le hk with hk | hk
    · exact hvk k hk
    · rw [show k = jj from Fin.ext hk.symm, h]
  -- `v A = 0`
  have hvA : v ᵥ* T.A = 0 := by
    refine key _ (fun w => ?_) (fun k hk => ?_)
    · rw [← dotProduct_mulVec, mulVec_mulVec]
      exact hvw (Letter.A :: w)
    · simp only [vecMul, dotProduct]
      refine Finset.sum_eq_zero fun i _ => ?_
      by_cases hi : j0 < i.val
      · rw [hvk i hi, zero_mul]
      · rw [T.strictLower i k (Fin.le_iff_val_le_val.mpr (by omega)), mul_zero]
  -- `v C = c_j v`
  have hvC : v ᵥ* T.C = T.c jj • v := by
    rw [← sub_eq_zero]
    refine key _ (fun w => ?_) (fun k hk => ?_)
    · rw [sub_dotProduct, smul_dotProduct, ← dotProduct_mulVec, mulVec_mulVec, hvw, smul_zero,
        sub_zero]
      exact hvw (Letter.C :: w)
    · rw [Pi.sub_apply, vecMul_C, Pi.smul_apply, smul_eq_mul]
      rcases Nat.lt_or_eq_of_le hk with hk | hk
      · rw [hvk k hk, zero_mul, mul_zero, sub_zero]
      · rw [show k = jj from Fin.ext hk.symm]; ring
  -- the change of coordinates `S` = identity with row `j` replaced by `v`
  obtain ⟨S, hSdef⟩ : ∃ S : Matrix (Fin n) (Fin n) K, S = updateRow 1 jj v := ⟨_, rfl⟩
  have hlow : S.IsLowerTriangular := by
    intro i k hik
    have hik' : i < k := OrderDual.toDual_lt_toDual.mp hik
    rw [hSdef, updateRow_apply]
    split_ifs with h
    · rw [h] at hik'; exact hvk k hik'
    · exact one_apply_ne (ne_of_lt hik')
  have hSdet : IsUnit S.det := by
    rw [det_of_isLowerTriangular S hlow]
    refine isUnit_iff_ne_zero.mpr (Finset.prod_ne_zero_iff.mpr fun i _ => ?_)
    rw [hSdef, updateRow_apply]
    split_ifs with h
    · rw [h]; exact hvj
    · rw [one_apply_eq]; exact one_ne_zero
  have hC : S * T.C = T.C * S := by
    ext i k
    simp only [GTab.C, mul_diagonal, diagonal_mul, hSdef, updateRow_apply]
    split_ifs with h
    · rw [h]
      have := congrFun hvC k
      rw [vecMul_C] at this
      rw [this, Pi.smul_apply, smul_eq_mul]
    · rw [Matrix.one_apply]
      split_ifs with h' <;> simp [h']
  -- in the new coordinates, row `j` of `A` and entry `j` of `η` vanish
  have hrow : ∀ k, (T.conj S hSdet hlow hC).A jj k = 0 := by
    intro k
    show (S * T.A * S⁻¹) jj k = 0
    have hSA : ∀ l, (S * T.A) jj l = 0 := by
      intro l
      have := congrFun hvA l
      rw [Matrix.mul_apply, hSdef]
      simpa [vecMul, dotProduct, updateRow_self] using this
    rw [Matrix.mul_apply]
    exact Finset.sum_eq_zero fun l _ => by rw [hSA l, zero_mul]
  have heta : (T.conj S hSdet hlow hC).η jj = 0 := by
    show (S *ᵥ T.η) jj = 0
    have := hvw []
    rw [word_nil, one_mulVec] at this
    rw [hSdef]
    simpa [mulVec, dotProduct, updateRow_self] using this
  -- delete stage `j`: a tableau of order `p` with `n - 1` stages
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have := hT.2 m ((T.conj S hSdet hlow hC).delete jj (min_delete_h_of_eta _ jj heta))
    (hasOrder_of_dot_eq (fun w => (delete_dot_of_row _ jj hrow heta w).trans
      (conj_dot_word T S hSdet hlow hC w)) hT.1)
  omega

/-- `lem:min`, rows, in orthogonality form: a column annihilated by every row `b w` is zero. -/
theorem IsMinimal.eq_zero_of_orth_rows {T : GTab K n} (hT : T.IsMinimal p) {x : Fin n → K}
    (hx : ∀ w : Word, (T.b ᵥ* T.word w) ⬝ᵥ x = 0) : x = 0 := by
  classical
  by_contra hne
  let Q : ℕ → Prop := fun j => ∃ y : Fin n → K, y ≠ 0 ∧
    (∀ w : Word, (T.b ᵥ* T.word w) ⬝ᵥ y = 0) ∧ ∀ k : Fin n, k.val < j → y k = 0
  have hQ0 : Q 0 := ⟨x, hne, hx, fun k hk => absurd hk (Nat.not_lt_zero _)⟩
  set j0 := Nat.findGreatest Q n with hj0
  obtain ⟨y, hy0, hyw, hyk⟩ : Q j0 := Nat.findGreatest_spec (Nat.zero_le n) hQ0
  have hj0le : j0 ≤ n := Nat.findGreatest_le n
  -- a column annihilated by all rows and vanishing at indices `≤ j0` is zero
  have key : ∀ y' : Fin n → K, (∀ w : Word, (T.b ᵥ* T.word w) ⬝ᵥ y' = 0) →
      (∀ k : Fin n, k.val ≤ j0 → y' k = 0) → y' = 0 := by
    intro y' h1 h2
    by_contra h3
    obtain ⟨k, hk⟩ := Function.ne_iff.mp h3
    have hk' : j0 < k.val := by
      by_contra hle; exact hk (h2 k (by omega))
    exact Nat.findGreatest_is_greatest (show j0 < j0 + 1 by omega)
      (show j0 + 1 ≤ n by have := k.isLt; omega)
      ⟨y', h3, h1, fun l hl => h2 l (by omega)⟩
  have hj0n : j0 < n := by
    obtain ⟨k, hk⟩ := Function.ne_iff.mp hy0
    have : j0 ≤ k.val := by
      by_contra hlt; exact hk (hyk k (by omega))
    have := k.isLt
    omega
  set jj : Fin n := ⟨j0, hj0n⟩ with hjj
  have hyj : y jj ≠ 0 := by
    intro h
    refine hy0 (key y hyw fun k hk => ?_)
    rcases Nat.lt_or_eq_of_le hk with hk | hk
    · exact hyk k hk
    · rw [show k = jj from Fin.ext hk, h]
  -- `A y = 0`
  have hyA : T.A *ᵥ y = 0 := by
    refine key _ (fun w => ?_) (fun k hk => ?_)
    · have := hyw (w ++ [Letter.A])
      rw [word_append] at this
      simp only [word_cons, word_nil, letter_A, Matrix.mul_one] at this
      rw [dotProduct_mulVec, vecMul_vecMul]
      exact this
    · simp only [mulVec, dotProduct]
      refine Finset.sum_eq_zero fun l _ => ?_
      by_cases hl : l.val < j0
      · rw [hyk l hl, mul_zero]
      · rw [T.strictLower k l (Fin.le_iff_val_le_val.mpr (by omega)), zero_mul]
  -- `C y = c_j y`
  have hyC : T.C *ᵥ y = T.c jj • y := by
    rw [← sub_eq_zero]
    refine key _ (fun w => ?_) (fun k hk => ?_)
    · have := hyw (w ++ [Letter.C])
      rw [word_append] at this
      simp only [word_cons, word_nil, letter_C, Matrix.mul_one] at this
      rw [dotProduct_sub, dotProduct_smul, hyw, smul_zero, sub_zero, dotProduct_mulVec,
        vecMul_vecMul]
      exact this
    · rw [Pi.sub_apply, T.C_mulVec, Pi.smul_apply, smul_eq_mul]
      rcases Nat.lt_or_eq_of_le hk with hk | hk
      · rw [hyk k hk, mul_zero, mul_zero, sub_zero]
      · rw [show k = jj from Fin.ext hk]; ring
  -- the change of coordinates `S` = identity with column `j` replaced by `y`
  obtain ⟨S, hSdef⟩ : ∃ S : Matrix (Fin n) (Fin n) K, S = updateCol 1 jj y := ⟨_, rfl⟩
  have hlow : S.IsLowerTriangular := by
    intro i k hik
    have hik' : i < k := OrderDual.toDual_lt_toDual.mp hik
    rw [hSdef, updateCol_apply]
    split_ifs with h
    · rw [h] at hik'; exact hyk i hik'
    · exact one_apply_ne (ne_of_lt hik')
  have hSdet : IsUnit S.det := by
    rw [det_of_isLowerTriangular S hlow]
    refine isUnit_iff_ne_zero.mpr (Finset.prod_ne_zero_iff.mpr fun i _ => ?_)
    rw [hSdef, updateCol_apply]
    split_ifs with h
    · rw [h]; exact hyj
    · rw [one_apply_eq]; exact one_ne_zero
  have hC : S * T.C = T.C * S := by
    ext i k
    simp only [GTab.C, mul_diagonal, diagonal_mul, hSdef, updateCol_apply]
    split_ifs with h
    · rw [h]
      have := congrFun hyC i
      rw [T.C_mulVec] at this
      rw [this, Pi.smul_apply, smul_eq_mul, mul_comm]
    · rw [Matrix.one_apply]
      split_ifs with h' <;> simp [h']
  -- conjugate by `S⁻¹`: `(S⁻¹ A S, C, S⁻¹ η, b S)`
  have hSi : IsUnit (S⁻¹).det := isUnit_nonsing_inv_det S hSdet
  have hSilow : (S⁻¹).IsLowerTriangular := min_inv_lower hSdet hlow
  have hSiC : S⁻¹ * T.C = T.C * S⁻¹ := by
    calc S⁻¹ * T.C = S⁻¹ * T.C * (S * S⁻¹) := by rw [mul_nonsing_inv S hSdet, Matrix.mul_one]
      _ = S⁻¹ * (S * T.C) * S⁻¹ := by rw [hC]; simp only [Matrix.mul_assoc]
      _ = T.C * S⁻¹ := by rw [← Matrix.mul_assoc, nonsing_inv_mul S hSdet, Matrix.one_mul]
  have hcol : ∀ i, (T.conj S⁻¹ hSi hSilow hSiC).A i jj = 0 := by
    intro i
    show (S⁻¹ * T.A * S⁻¹⁻¹) i jj = 0
    rw [nonsing_inv_nonsing_inv S hSdet, Matrix.mul_assoc, Matrix.mul_apply]
    refine Finset.sum_eq_zero fun l _ => ?_
    have hAS : (T.A * S) l jj = 0 := by
      have := congrFun hyA l
      rw [Matrix.mul_apply, hSdef]
      simpa [mulVec, dotProduct, updateCol_self] using this
    rw [hAS, mul_zero]
  have hbj : (T.conj S⁻¹ hSi hSilow hSiC).b jj = 0 := by
    show (T.b ᵥ* S⁻¹⁻¹) jj = 0
    rw [nonsing_inv_nonsing_inv S hSdet]
    have := hyw []
    rw [word_nil, vecMul_one] at this
    rw [hSdef]
    simpa [vecMul, dotProduct, updateCol_self] using this
  -- delete stage `j`: a tableau of order `p` with `n - 1` stages
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have := hT.2 m ((T.conj S⁻¹ hSi hSilow hSiC).delete jj (min_delete_h_of_col _ jj hcol))
    (hasOrder_of_dot_eq (fun w => (delete_dot_of_col _ jj hcol hbj w).trans
      (conj_dot_word T S⁻¹ hSi hSilow hSiC w)) hT.1)
  omega

/-- **`lem:min`, columns** (TeX 356–358): the columns `w η` span `K^n`. -/
theorem IsMinimal.span_cols {T : GTab K n} (hT : T.IsMinimal p) :
    Submodule.span K (Set.range fun w : Word => T.word w *ᵥ T.η) = ⊤ := by
  by_contra hne
  obtain ⟨f, hf0, hle⟩ := Submodule.exists_le_ker_of_lt_top _ (lt_top_iff_ne_top.mpr hne)
  let e := dotProductEquiv K (Fin n)
  have hfu : ∀ x, f x = (e.symm f) ⬝ᵥ x := fun x => by
    conv_lhs => rw [← e.apply_symm_apply f]
    rfl
  have hu : e.symm f = 0 := hT.eq_zero_of_orth_cols fun w => by
    rw [← hfu]
    exact LinearMap.mem_ker.mp (hle (Submodule.subset_span ⟨w, rfl⟩))
  exact hf0 (by rw [← e.apply_symm_apply f, hu, map_zero])

/-- **`lem:min`, rows** (TeX 356–358): the rows `b w` span the space of all rows. -/
theorem IsMinimal.span_rows {T : GTab K n} (hT : T.IsMinimal p) :
    Submodule.span K (Set.range fun w : Word => T.b ᵥ* T.word w) = ⊤ := by
  by_contra hne
  obtain ⟨f, hf0, hle⟩ := Submodule.exists_le_ker_of_lt_top _ (lt_top_iff_ne_top.mpr hne)
  let e := dotProductEquiv K (Fin n)
  have hfu : ∀ x, f x = (e.symm f) ⬝ᵥ x := fun x => by
    conv_lhs => rw [← e.apply_symm_apply f]
    rfl
  have hu : e.symm f = 0 := hT.eq_zero_of_orth_rows fun w => by
    rw [dotProduct_comm, ← hfu]
    exact LinearMap.mem_ker.mp (hle (Submodule.subset_span ⟨w, rfl⟩))
  exact hf0 (by rw [← e.apply_symm_apply f, hu, map_zero])

/-! ## `cor:common-eigenvectors` (TeX 392–405) -/

/-- **`cor:common-eigenvectors`, columns**: `A x = 0`, `C x = λ x`, `b x = 0` imply `x = 0`. -/
theorem IsMinimal.col_eigen_eq_zero {T : GTab K n} (hT : T.IsMinimal p) {x : Fin n → K}
    {lam : K} (hA : T.A *ᵥ x = 0) (hC : T.C *ᵥ x = lam • x) (hb : T.b ⬝ᵥ x = 0) : x = 0 := by
  have hw : ∀ w : Word, ∃ a : K, T.word w *ᵥ x = a • x := by
    intro w
    induction w with
    | nil => exact ⟨1, by rw [word_nil, one_mulVec, one_smul]⟩
    | cons Z w ih =>
      obtain ⟨a, ha⟩ := ih
      cases Z with
      | A => exact ⟨0, by rw [word_cons, letter_A, ← mulVec_mulVec, ha, mulVec_smul, hA,
          smul_zero, zero_smul]⟩
      | C => exact ⟨a * lam, by rw [word_cons, letter_C, ← mulVec_mulVec, ha, mulVec_smul, hC,
          smul_smul]⟩
  refine hT.eq_zero_of_orth_rows fun w => ?_
  obtain ⟨a, ha⟩ := hw w
  rw [← dotProduct_mulVec, ha, dotProduct_smul, hb, smul_zero]

/-- **`cor:common-eigenvectors`, rows**: `u A = 0`, `u C = λ u`, `u η = 0` imply `u = 0`. -/
theorem IsMinimal.row_eigen_eq_zero {T : GTab K n} (hT : T.IsMinimal p) {u : Fin n → K}
    {lam : K} (hA : u ᵥ* T.A = 0) (hC : u ᵥ* T.C = lam • u) (hη : u ⬝ᵥ T.η = 0) : u = 0 := by
  have hw : ∀ (w : Word) (a : K), ∃ a' : K, (a • u) ᵥ* T.word w = a' • u := by
    intro w
    induction w with
    | nil => intro a; exact ⟨a, by rw [word_nil, vecMul_one]⟩
    | cons Z w ih =>
      intro a
      cases Z with
      | A =>
        obtain ⟨a', ha'⟩ := ih 0
        refine ⟨a', ?_⟩
        rw [word_cons, letter_A, ← vecMul_vecMul, smul_vecMul, hA, smul_zero, ← ha', zero_smul]
      | C =>
        obtain ⟨a', ha'⟩ := ih (a * lam)
        refine ⟨a', ?_⟩
        rw [word_cons, letter_C, ← vecMul_vecMul, smul_vecMul, hC, smul_smul, ha']
  refine hT.eq_zero_of_orth_cols fun w => ?_
  obtain ⟨a, ha⟩ := hw w 1
  rw [one_smul] at ha
  rw [dotProduct_mulVec, ha, smul_dotProduct, hη, smul_zero]

/-! ## `eq:second-stage` (TeX 407–414) -/

/-- Row 1 (0-based) of `A` has only the entry `A₁₀`. -/
theorem min_A_mulVec_second (T : GTab K n) (hn : 2 ≤ n) (y : Fin n → K) :
    (T.A *ᵥ y) ⟨1, by omega⟩ = T.A ⟨1, by omega⟩ ⟨0, by omega⟩ * y ⟨0, by omega⟩ := by
  simp only [mulVec, dotProduct]
  rw [Finset.sum_eq_single ⟨0, by omega⟩]
  · intro k _ hk
    have hk' : k.val ≠ 0 := fun h => hk (Fin.ext h)
    rw [T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (by show 1 ≤ k.val; omega)), zero_mul]
  · intro h; exact absurd (Finset.mem_univ _) h

/-- Row 0 of `A` is zero. -/
theorem min_A_mulVec_first (T : GTab K n) (hn : 0 < n) (y : Fin n → K) :
    (T.A *ᵥ y) ⟨0, hn⟩ = 0 := by
  simp only [mulVec, dotProduct]
  exact Finset.sum_eq_zero fun k _ => by
    rw [T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (Nat.zero_le _)), zero_mul]

/-- A minimal tableau of order `p ≥ 2` has at least two stages (`b η = 1`, `b C η = 1/2`,
`c₁ = 0`). -/
theorem IsMinimal.two_le [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 2 ≤ p) :
    2 ≤ n := by
  have h1 := hT.pos (by omega)
  by_contra hlt
  obtain rfl : n = 1 := by omega
  have hc := hT.c_first h1
  have e := hT.1 [Letter.C] (by simp only [List.length_singleton]; omega)
  have hz : T.word [Letter.C] *ᵥ T.η = 0 := by
    funext i
    obtain rfl : i = ⟨0, h1⟩ := Subsingleton.elim _ _
    rw [word_cons, word_nil, letter_C, Matrix.mul_one, T.C_mulVec, hc, zero_mul]
    rfl
  rw [hz, dotProduct_zero] at e
  have hg := gamma_tau_C []
  have hg0 : (tau []).gamma = 1 := by simp [tau, RK.gamma_leaf]
  simp only [List.length_nil, hg0, zero_add, mul_one] at hg
  rw [hg] at e
  norm_num at e

/-- **`eq:second-stage`, first part** (TeX 412): `c₂ η₂ = a₂₁ η₁ ≠ 0`. -/
theorem IsMinimal.second_stage {T : GTab K n} (hT : T.IsMinimal p) (hn : 2 ≤ n) :
    T.c ⟨1, by omega⟩ * T.η ⟨1, by omega⟩ = T.A ⟨1, by omega⟩ ⟨0, by omega⟩ * T.η ⟨0, by omega⟩ ∧
      T.A ⟨1, by omega⟩ ⟨0, by omega⟩ * T.η ⟨0, by omega⟩ ≠ 0 := by
  have h1 : T.c ⟨1, by omega⟩ * T.η ⟨1, by omega⟩ =
      T.A ⟨1, by omega⟩ ⟨0, by omega⟩ * T.η ⟨0, by omega⟩ := by
    have e := congrFun T.eta ⟨1, by omega⟩
    rw [mulVec_diagonal, min_A_mulVec_second T hn] at e
    exact e.symm
  refine ⟨h1, fun h0 => ?_⟩
  have hη0 := hT.eta_first_ne (by omega)
  have hA10 : T.A ⟨1, by omega⟩ ⟨0, by omega⟩ = 0 := (mul_eq_zero.mp h0).resolve_right hη0
  have hc0 := hT.c_first (by omega)
  -- every nonempty word column vanishes at stages 0 and 1
  have hcols : ∀ w : Word, w = [] ∨
      ((T.word w *ᵥ T.η) ⟨0, by omega⟩ = 0 ∧ (T.word w *ᵥ T.η) ⟨1, by omega⟩ = 0) := by
    intro w
    induction w with
    | nil => exact Or.inl rfl
    | cons Z w ih =>
      right
      rw [word_cons, ← mulVec_mulVec]
      cases Z with
      | A =>
        rw [letter_A, min_A_mulVec_second T hn, hA10, zero_mul]
        exact ⟨min_A_mulVec_first T _ _, rfl⟩
      | C =>
        rw [letter_C, T.C_mulVec, T.C_mulVec, hc0, zero_mul]
        refine ⟨rfl, ?_⟩
        rcases ih with rfl | ⟨_, h⟩
        · rw [word_nil, one_mulVec, h1, h0]
        · rw [h, mul_zero]
  let u : Fin n → K := Pi.single ⟨0, by omega⟩ (T.η ⟨1, by omega⟩) -
    Pi.single ⟨1, by omega⟩ (T.η ⟨0, by omega⟩)
  have hu : ∀ y : Fin n → K, u ⬝ᵥ y =
      T.η ⟨1, by omega⟩ * y ⟨0, by omega⟩ - T.η ⟨0, by omega⟩ * y ⟨1, by omega⟩ := fun y => by
    simp only [u, sub_dotProduct, single_dotProduct]
  have hu0 : u = 0 := hT.eq_zero_of_orth_cols fun w => by
    rw [hu]
    rcases hcols w with rfl | ⟨ha, hb⟩
    · rw [word_nil, one_mulVec]; ring
    · rw [ha, hb]; ring
  have := congrFun hu0 ⟨1, by omega⟩
  have hne : (⟨1, by omega⟩ : Fin n) ≠ ⟨0, by omega⟩ := Fin.ne_of_val_ne (by show (1 : ℕ) ≠ 0; omega)
  simp only [u, Pi.sub_apply, Pi.single_eq_of_ne hne, Pi.single_eq_same, Pi.zero_apply,
    zero_sub, neg_eq_zero] at this
  exact hη0 this

/-- **`eq:second-stage`, second part** (TeX 413): `(μ₂ η)₂ = -½ c₂² η₂ ≠ 0`. -/
theorem IsMinimal.mu_two_second [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hn : 2 ≤ n) :
    (T.mu 2 *ᵥ T.η) ⟨1, by omega⟩ = -(1 / 2) * T.c ⟨1, by omega⟩ ^ 2 * T.η ⟨1, by omega⟩ ∧
      (T.mu 2 *ᵥ T.η) ⟨1, by omega⟩ ≠ 0 := by
  have hmu : (T.mu 2 *ᵥ T.η) ⟨1, by omega⟩ =
      -(1 / 2) * T.c ⟨1, by omega⟩ ^ 2 * T.η ⟨1, by omega⟩ := by
    have h21 : (2 : ℕ) - 1 = 1 := rfl
    simp only [GTab.mu, h21, pow_one, sub_mulVec, ← mulVec_mulVec, Pi.sub_apply, smul_mulVec,
      Pi.smul_apply, smul_eq_mul]
    rw [min_A_mulVec_second T hn, T.C_mulVec, T.c_first_mul_eta (by omega), mul_zero]
    simp only [GTab.C, diagonal_pow, mulVec_diagonal, Pi.pow_apply, Nat.cast_ofNat]
    ring
  refine ⟨hmu, ?_⟩
  rw [hmu]
  have h := (hT.second_stage hn).2
  rw [← (hT.second_stage hn).1] at h
  have hc : T.c ⟨1, by omega⟩ ≠ 0 := left_ne_zero_of_mul h
  have hη : T.η ⟨1, by omega⟩ ≠ 0 := right_ne_zero_of_mul h
  exact mul_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 2 hc)) hη

end GTab

end RKShort

end
