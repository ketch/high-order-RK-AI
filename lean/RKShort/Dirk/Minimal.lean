import RKShort.Dirk.Sim

/-!
# Minimal DIRK tableaux and the normalization of the first stage (TeX 108–127)

Blueprint: `lean/notes/dirk/blueprint.md`, step C. Helper prefix `dk_`.

* `DTab.exists_isMinimal`, `DTab.IsMinimal.refl`.
* `DTab.IsMinimal.span_cols`, `span_rows` (`lem:min`, TeX 108–113, for minimality among all
  DIRK tableaux; the list version of the TeX is needed only for `thm:quad`, not formalized).
* `DTab.IsMinimal.exists_normalized` (TeX 123–125): a minimal tableau is equivalent to a
  normalized one with the same `n`, `ι`, `ι̂` and the same dimensions of `F_k` and `F̂_k`.
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K]

namespace DTab

variable {n p : ℕ}

/-- A DIRK tableau of order `p` gives a minimal one with at most as many stages. -/
theorem exists_isMinimal (T : DTab K n) (hT : T.HasOrder p) :
    ∃ m ≤ n, ∃ T' : DTab K m, T'.IsMinimal p := by
  classical
  have h : ∃ m, ∃ T' : DTab K m, T'.HasOrder p := ⟨n, T, hT⟩
  obtain ⟨T', hT'⟩ := Nat.find_spec h
  exact ⟨Nat.find h, Nat.find_min' h ⟨T, hT⟩, T', hT',
    fun m T'' hT'' => Nat.find_min' h ⟨T'', hT''⟩⟩

/-- The reflection of a minimal tableau is minimal (TeX 115). -/
theorem IsMinimal.refl [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) : T.refl.IsMinimal p := by
  exact ⟨hT.1.refl, hT.2⟩

theorem IsMinimal.eq_zero_of_orth_cols {T : DTab K n} (hT : T.IsMinimal p) {u : Fin n → K}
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
  -- `v A = a_jj v`
  have hvA : v ᵥ* T.A = T.A jj jj • v := by
    rw [← sub_eq_zero]
    refine key _ (fun w => ?_) (fun k hk => ?_)
    · rw [sub_dotProduct, smul_dotProduct, ← dotProduct_mulVec, mulVec_mulVec, hvw, smul_zero,
        sub_zero]
      exact hvw (Letter.A :: w)
    · rw [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
      simp only [vecMul, dotProduct]
      rw [Finset.sum_eq_single jj]
      · rcases Nat.lt_or_eq_of_le hk with hk | hk
        · rw [T.lowerTri jj k (Fin.lt_def.mpr hk), hvk k hk]; ring
        · rw [show k = jj from Fin.ext hk.symm]; ring
      · intro i _ hi
        by_cases hij : j0 < i.val
        · rw [hvk i hij, zero_mul]
        · have : i.val < j0 := lt_of_le_of_ne (by omega) (fun h => hi (Fin.ext h))
          rw [T.lowerTri i k (Fin.lt_def.mpr (by omega)), mul_zero]
      · intro h; exact absurd (Finset.mem_univ _) h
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
    simp only [DTab.C, mul_diagonal, diagonal_mul, hSdef, updateRow_apply]
    split_ifs with h
    · rw [h]
      have := congrFun hvC k
      rw [vecMul_C] at this
      rw [this, Pi.smul_apply, smul_eq_mul]
    · rw [Matrix.one_apply]
      split_ifs with h' <;> simp [h']
  -- in the new coordinates, row `j` of `A` and entry `j` of `η` vanish
  have hrow : ∀ k, k ≠ jj → (T.conj S hSdet hlow hC).A jj k = 0 := by
    intro k hk
    show (S * T.A * S⁻¹) jj k = 0
    have hSA : ∀ l, (S * T.A) jj l = T.A jj jj * S jj l := by
      intro l
      have := congrFun hvA l
      rw [Matrix.mul_apply, hSdef]
      simpa [vecMul, dotProduct, updateRow_self] using this
    have hSS : (S * S⁻¹) jj k = 0 := by
      rw [mul_nonsing_inv S hSdet]; exact one_apply_ne (Ne.symm hk)
    rw [Matrix.mul_apply]
    simp only [hSA, mul_assoc]
    rw [← Finset.mul_sum, ← Matrix.mul_apply, hSS, mul_zero]
  have heta : (T.conj S hSdet hlow hC).η jj = 0 := by
    show (S *ᵥ T.η) jj = 0
    have := hvw []
    rw [word_nil, one_mulVec] at this
    rw [hSdef]
    simpa [mulVec, dotProduct, updateRow_self] using this
  -- delete stage `j`: a tableau of order `p` with `n - 1` stages
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have := hT.2 m ((T.conj S hSdet hlow hC).delete jj)
    (hasOrder_of_dot_eq (fun w => (delete_dot_of_row _ jj hrow heta w).trans
      (conj_dot_word T S hSdet hlow hC w)) hT.1)
  omega

/-- `lem:min`, rows, in orthogonality form: a column annihilated by every row `b w` is zero. -/
theorem IsMinimal.eq_zero_of_orth_rows {T : DTab K n} (hT : T.IsMinimal p) {x : Fin n → K}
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
  -- `A y = a_jj y`
  have hyA : T.A *ᵥ y = T.A jj jj • y := by
    rw [← sub_eq_zero]
    refine key _ (fun w => ?_) (fun k hk => ?_)
    · have := hyw (w ++ [Letter.A])
      rw [word_append] at this
      simp only [word_cons, word_nil, letter_A, Matrix.mul_one] at this
      rw [dotProduct_sub, dotProduct_smul, hyw, smul_zero, sub_zero, dotProduct_mulVec,
        vecMul_vecMul]
      exact this
    · rw [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
      simp only [mulVec, dotProduct]
      rw [Finset.sum_eq_single jj]
      · rcases Nat.lt_or_eq_of_le hk with hk | hk
        · rw [T.lowerTri k jj (Fin.lt_def.mpr hk), hyk k hk]; ring
        · rw [show k = jj from Fin.ext hk]; ring
      · intro l _ hl
        by_cases hlj : l.val < j0
        · rw [hyk l hlj, mul_zero]
        · have : j0 < l.val := lt_of_le_of_ne (by omega) (fun h => hl (Fin.ext h.symm))
          rw [T.lowerTri k l (Fin.lt_def.mpr (by omega)), zero_mul]
      · intro h; exact absurd (Finset.mem_univ _) h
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
    simp only [DTab.C, mul_diagonal, diagonal_mul, hSdef, updateCol_apply]
    split_ifs with h
    · rw [h]
      have := congrFun hyC i
      rw [T.C_mulVec] at this
      rw [this, Pi.smul_apply, smul_eq_mul, mul_comm]
    · rw [Matrix.one_apply]
      split_ifs with h' <;> simp [h']
  -- conjugate by `S⁻¹`: `(S⁻¹ A S, C, S⁻¹ η, b S)`
  have hSi : IsUnit (S⁻¹).det := isUnit_nonsing_inv_det S hSdet
  have hSilow : (S⁻¹).IsLowerTriangular := dk_inv_lower hSdet hlow
  have hSiC : S⁻¹ * T.C = T.C * S⁻¹ := by
    calc S⁻¹ * T.C = S⁻¹ * T.C * (S * S⁻¹) := by rw [mul_nonsing_inv S hSdet, Matrix.mul_one]
      _ = S⁻¹ * (S * T.C) * S⁻¹ := by rw [hC]; simp only [Matrix.mul_assoc]
      _ = T.C * S⁻¹ := by rw [← Matrix.mul_assoc, nonsing_inv_mul S hSdet, Matrix.one_mul]
  have hcol : ∀ i, i ≠ jj → (T.conj S⁻¹ hSi hSilow hSiC).A i jj = 0 := by
    intro i hi
    show (S⁻¹ * T.A * S⁻¹⁻¹) i jj = 0
    rw [nonsing_inv_nonsing_inv S hSdet, Matrix.mul_assoc, Matrix.mul_apply]
    have hAS : ∀ l, (T.A * S) l jj = T.A jj jj * S l jj := by
      intro l
      have := congrFun hyA l
      rw [Matrix.mul_apply, hSdef]
      simpa [mulVec, dotProduct, updateCol_self] using this
    have hSS : (S⁻¹ * S) i jj = 0 := by
      rw [nonsing_inv_mul S hSdet]; exact one_apply_ne hi
    simp only [hAS, mul_left_comm _ (T.A jj jj)]
    rw [← Finset.mul_sum, ← Matrix.mul_apply, hSS, mul_zero]
  have hbj : (T.conj S⁻¹ hSi hSilow hSiC).b jj = 0 := by
    show (T.b ᵥ* S⁻¹⁻¹) jj = 0
    rw [nonsing_inv_nonsing_inv S hSdet]
    have := hyw []
    rw [word_nil, vecMul_one] at this
    rw [hSdef]
    simpa [vecMul, dotProduct, updateCol_self] using this
  -- delete stage `j`: a tableau of order `p` with `n - 1` stages
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have := hT.2 m ((T.conj S⁻¹ hSi hSilow hSiC).delete jj)
    (hasOrder_of_dot_eq (fun w => (delete_dot_of_col _ jj hcol hbj w).trans
      (conj_dot_word T S⁻¹ hSi hSilow hSiC w)) hT.1)
  omega

/-- **`lem:min`, columns** (TeX 356–358): the columns `w η` span `K^n`. -/
theorem IsMinimal.dk_span_cols_range {T : DTab K n} (hT : T.IsMinimal p) :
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
theorem IsMinimal.dk_span_rows_range {T : DTab K n} (hT : T.IsMinimal p) :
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

/-- **`lem:min`, columns** (TeX 108–113): the columns `w η` span `K^n`. -/
theorem IsMinimal.span_cols {T : DTab K n} (hT : T.IsMinimal p) :
    Submodule.span K {x | ∃ w : Word, T.word w *ᵥ T.η = x} = ⊤ := by
  rw [← hT.dk_span_cols_range]
  congr 1

/-- **`lem:min`, rows** (TeX 108–113): the rows `b w` span all rows. -/
theorem IsMinimal.span_rows {T : DTab K n} (hT : T.IsMinimal p) :
    Submodule.span K {v | ∃ w : Word, T.b ᵥ* T.word w = v} = ⊤ := by
  rw [← hT.dk_span_rows_range]
  congr 1

/-! ## Helpers for the normalization -/

theorem dk_perm_mul (e : Equiv.Perm (Fin n)) (M : Matrix (Fin n) (Fin n) K) :
    (1 : Matrix (Fin n) (Fin n) K).submatrix e id * M = M.submatrix e id := by
  ext i j; simp [Matrix.mul_apply, Matrix.one_apply]

theorem dk_mul_perm (e : Equiv.Perm (Fin n)) (M : Matrix (Fin n) (Fin n) K) :
    M * (1 : Matrix (Fin n) (Fin n) K).submatrix id e = M.submatrix id e := by
  ext i j; simp [Matrix.mul_apply, Matrix.one_apply]

theorem dk_cycleRange_val (l a : Fin n) :
    ((Fin.cycleRange l a : Fin n) : ℕ) =
      if (a : ℕ) < l then (a : ℕ) + 1 else if a = l then 0 else (a : ℕ) := by
  rcases lt_trichotomy a l with h | h | h
  · rw [Fin.coe_cycleRange_of_lt h, if_pos (Fin.lt_def.mp h)]
  · subst h
    rw [Fin.coe_cycleRange_of_le le_rfl]
    simp
  · rw [Fin.cycleRange_of_gt h, if_neg (by have := Fin.lt_def.mp h; omega), if_neg h.ne']

/-- **Normalization** (TeX 123–125): every minimal tableau is equivalent to a normalized minimal
tableau with the same number of stages, the same `ι` and `ι̂`, and the same dimensions of `F_k`
and `F̂_k`. -/
theorem IsMinimal.exists_normalized [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) :
    ∃ T' : DTab K n, T'.IsMinimal p ∧ T'.Normalized ∧ T'.iota = T.iota ∧
      T'.refl.iota = T.refl.iota ∧ (∀ k, finrank K (T'.F k) = finrank K (T.F k)) ∧
      (∀ k, finrank K (T'.Fhat k) = finrank K (T.Fhat k)) := by
  classical
  by_cases hfr : T.HasFirstRow
  swap
  · exact ⟨T, hT, fun h => absurd h hfr, rfl, rfl, fun _ => rfl, fun _ => rfl⟩
  obtain ⟨u, hu0, huA, huC⟩ := hfr
  -- the last stage `l` where `u` is not zero
  have hsupp : (Finset.univ.filter fun i => u i ≠ 0).Nonempty := by
    obtain ⟨i, hi⟩ := Function.ne_iff.mp hu0
    exact ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hi⟩⟩
  set l := (Finset.univ.filter fun i => u i ≠ 0).max' hsupp with hl
  have hul : u l ≠ 0 := (Finset.mem_filter.mp (Finset.max'_mem _ hsupp)).2
  have hlast : ∀ k, l < k → u k = 0 := by
    intro k hk
    by_contra h
    exact absurd (Finset.le_max' _ k (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩))
      (not_le.mpr hk)
  have huc : ∀ k, u k * T.c k = 0 := fun k => by
    have := congrFun huC k
    rwa [T.vecMul_C] at this
  have hcl : T.c l = 0 := by
    have := huc l
    exact (mul_eq_zero.mp this).resolve_left hul
  -- `Z` = identity with row `l` replaced by `u`
  obtain ⟨Z, hZdef⟩ : ∃ Z : Matrix (Fin n) (Fin n) K, Z = updateRow 1 l u := ⟨_, rfl⟩
  have hlow : Z.IsLowerTriangular := by
    intro i k hik
    have hik' : i < k := OrderDual.toDual_lt_toDual.mp hik
    rw [hZdef, updateRow_apply]
    split_ifs with h
    · rw [h] at hik'; exact hlast k hik'
    · exact one_apply_ne (ne_of_lt hik')
  have hZdet : IsUnit Z.det := by
    rw [det_of_isLowerTriangular Z hlow]
    refine isUnit_iff_ne_zero.mpr (Finset.prod_ne_zero_iff.mpr fun i _ => ?_)
    rw [hZdef, updateRow_apply]
    split_ifs with h
    · rw [h]; exact hul
    · rw [one_apply_eq]; exact one_ne_zero
  have hZC : Z * T.C = T.C * Z := by
    ext i k
    simp only [DTab.C, mul_diagonal, diagonal_mul, hZdef, updateRow_apply]
    split_ifs with h
    · rw [h, hcl, huc k, zero_mul]
    · rw [Matrix.one_apply]
      split_ifs with h' <;> simp [h']
  have hZZ : Z * Z⁻¹ = 1 := mul_nonsing_inv Z hZdet
  have hZZ' : Z⁻¹ * Z = 1 := nonsing_inv_mul Z hZdet
  set M := Z * T.A * Z⁻¹ with hM
  have hMlow : RK.LowerTri M := dk_conj_lowerTri T.lowerTri hZdet hlow
  have hMrow : ∀ k, M l k = 0 := by
    intro k
    have hZA : ∀ m, (Z * T.A) l m = 0 := by
      intro m
      have := congrFun huA m
      rw [Matrix.mul_apply, hZdef]
      simpa [vecMul, dotProduct, updateRow_self] using this
    rw [hM, Matrix.mul_apply]
    exact Finset.sum_eq_zero fun m _ => by rw [hZA m, zero_mul]
  have hCconj : Z * T.C * Z⁻¹ = T.C := by
    rw [hZC, Matrix.mul_assoc, hZZ, Matrix.mul_one]
  -- move stage `l` to the front
  have hn : 0 < n := Fin.pos l
  have : NeZero n := NeZero.of_pos hn
  set σ := Fin.cycleRange l with hσ
  set e : Equiv.Perm (Fin n) := σ.symm with he
  have he0 : e ⟨0, hn⟩ = l := by
    rw [he, Equiv.symm_apply_eq, hσ, Fin.cycleRange_self]
    rfl
  have hMlow' : RK.LowerTri (M.submatrix e e) := by
    intro i j hij
    simp only [submatrix_apply]
    obtain ⟨a, rfl⟩ : ∃ a, i = σ a := ⟨e i, by rw [he, Equiv.apply_symm_apply]⟩
    obtain ⟨b, rfl⟩ : ∃ b, j = σ b := ⟨e j, by rw [he, Equiv.apply_symm_apply]⟩
    rw [he, Equiv.symm_apply_apply, Equiv.symm_apply_apply]
    by_cases ha : a = l
    · rw [ha]; exact hMrow b
    · have hv := Fin.lt_def.mp hij
      rw [hσ, dk_cycleRange_val, dk_cycleRange_val] at hv
      by_cases hb : b = l
      · subst hb; simp at hv
      · have hab : a < b := by
          rw [Fin.lt_def]
          have h1 := Fin.val_ne_of_ne ha
          have h2 := Fin.val_ne_of_ne hb
          split_ifs at hv <;> omega
        exact hMlow a b hab
  let T' : DTab K n :=
    { A := M.submatrix e e, c := T.c ∘ e, η := (Z *ᵥ T.η) ∘ e, b := (T.b ᵥ* Z⁻¹) ∘ e,
      lowerTri := hMlow' }
  set Pp : Matrix (Fin n) (Fin n) K := (1 : Matrix (Fin n) (Fin n) K).submatrix e id with hPp
  set Qp : Matrix (Fin n) (Fin n) K := (1 : Matrix (Fin n) (Fin n) K).submatrix id e with hQp
  have hPQp : Pp * Qp = 1 := by
    rw [hPp, dk_perm_mul, hQp, submatrix_submatrix]
    exact submatrix_one_equiv e
  have hQPp : Qp * Pp = 1 := mul_eq_one_comm.mp hPQp
  have hconj : ∀ N : Matrix (Fin n) (Fin n) K, Pp * N * Qp = N.submatrix e e := by
    intro N
    rw [hPp, dk_perm_mul, hQp, dk_mul_perm, submatrix_submatrix]
    rfl
  let S : Sim T' T :=
    { P := Pp * Z
      Q := Z⁻¹ * Qp
      hPQ := by
        rw [Matrix.mul_assoc, ← Matrix.mul_assoc Z, hZZ, Matrix.one_mul, hPQp]
      hQP := by
        rw [Matrix.mul_assoc, ← Matrix.mul_assoc Qp, hQPp, Matrix.one_mul, hZZ']
      hA := by
        show M.submatrix e e = _
        rw [← hconj M, hM]
        simp only [Matrix.mul_assoc]
      hC := by
        show diagonal (T.c ∘ e) = _
        have : Pp * Z * T.C * (Z⁻¹ * Qp) = Pp * (Z * T.C * Z⁻¹) * Qp := by
          simp only [Matrix.mul_assoc]
        rw [this, hCconj, hconj]
        exact (submatrix_diagonal_equiv T.c e).symm
      hη := by
        show (Z *ᵥ T.η) ∘ e = _
        rw [← mulVec_mulVec, hPp]
        funext i
        simp [mulVec, dotProduct, Matrix.one_apply]
      hb := by
        show (T.b ᵥ* Z⁻¹) ∘ e = _
        rw [← vecMul_vecMul, hQp]
        funext i
        simp [vecMul, dotProduct, Matrix.one_apply] }
  refine ⟨T', S.isMinimal_iff.2 hT, fun _ => ⟨hn, fun j => ?_, ?_⟩, S.iota_eq, S.refl_iota,
    S.finrank_F, S.finrank_Fhat⟩
  · show M (e ⟨0, hn⟩) (e j) = 0
    rw [he0]; exact hMrow _
  · show T.c (e ⟨0, hn⟩) = 0
    rw [he0]; exact hcl

end DTab

end RKShort

end
