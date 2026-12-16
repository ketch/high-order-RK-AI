import RKShort.Situation
import RKShort.SitTr
import RKShort.End
import RKShort.Reflect
import RKShort.Sep
import RKShort.Delete

/-!
# Situation (ii): a common eigenvector `x` of `A` and `C` (TeX 1156–1157, 1166–1178)

Blueprint: `lean/notes/short/sit2_blueprint.md`. Helper prefix `sit2_`.

* `IsMinimal.exists_moved` (TeX 1156–1157, first part): if `x ≠ 0`, `A x = 0`, `C x = x`, a change
  of coordinates `(M⁻¹ A M, C, M⁻¹ η, b M)` (with `M` the identity whose column `j` is replaced by
  `x`, `j` the first index with `x j ≠ 0`) followed by moving stage `j` to the end gives a minimal
  tableau `T'` with the same `n`, the same `dim F̂_k`, the same value of `[b μ̂₁ = 0]`, and
  `A' e_n = 0`, `c'_n = 1`.
* `IsMinimal.exists_sit_last` (TeX 1157, second part, and 1166–1178): for a minimal tableau with
  `A e_n = 0` and `c_n = 1`, the transposed and reversed data `A'' = Π Aᵀ Π`, `d = 1 - c ∘ rev`,
  `z = b ∘ rev`, `F_k = Π F̂_kᵀ` form a `Sit` with `s0 = 1`.
* `IsMinimal.exists_sit_eig` (situation (ii)): the composition.
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-! ## Similar tableaux -/

/-- The tableau `(Qi A Q, c', Qi η, b Q)` for `Qi = Q⁻¹` with `Qi C Q = diag c'` and `Qi A Q`
strictly lower triangular. -/
def sit2_sim (T : GTab K n) (Q Qi : Matrix (Fin n) (Fin n) K) (c' : Fin n → K)
    (h2 : Q * Qi = 1) (hC : Qi * T.C * Q = diagonal c') (hA : RK.StrictLower (Qi * T.A * Q)) :
    GTab K n where
  A := Qi * T.A * Q
  c := c'
  η := Qi *ᵥ T.η
  b := T.b ᵥ* Q
  strictLower := hA
  eta := by
    have e : ∀ Y : Matrix (Fin n) (Fin n) K, (Qi * Y * Q) *ᵥ (Qi *ᵥ T.η) = Qi *ᵥ (Y *ᵥ T.η) := by
      intro Y
      rw [mulVec_mulVec, Matrix.mul_assoc (Qi * Y) Q Qi, h2, Matrix.mul_one, ← mulVec_mulVec]
    rw [← hC, e, e, T.A_mulVec_eta]

theorem sit2_sim_word (T : GTab K n) {Q Qi : Matrix (Fin n) (Fin n) K} {c' : Fin n → K}
    (h1 : Qi * Q = 1) (h2 : Q * Qi = 1) (hC : Qi * T.C * Q = diagonal c')
    (hA : RK.StrictLower (Qi * T.A * Q)) (w : Word) :
    (sit2_sim T Q Qi c' h2 hC hA).word w = Qi * T.word w * Q := by
  induction w with
  | nil => rw [word_nil, word_nil, Matrix.mul_one, h1]
  | cons Z w ih =>
    have hL : (sit2_sim T Q Qi c' h2 hC hA).letter Z = Qi * T.letter Z * Q := by
      cases Z with
      | A => rfl
      | C => exact hC.symm
    rw [word_cons, word_cons, hL, ih]
    simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc Q Qi, h2, Matrix.one_mul]

theorem sit2_sim_dot (T : GTab K n) {Q Qi : Matrix (Fin n) (Fin n) K} {c' : Fin n → K}
    (h1 : Qi * Q = 1) (h2 : Q * Qi = 1) (hC : Qi * T.C * Q = diagonal c')
    (hA : RK.StrictLower (Qi * T.A * Q)) (w : Word) :
    (sit2_sim T Q Qi c' h2 hC hA).b ⬝ᵥ
        ((sit2_sim T Q Qi c' h2 hC hA).word w *ᵥ (sit2_sim T Q Qi c' h2 hC hA).η) =
      T.b ⬝ᵥ (T.word w *ᵥ T.η) := by
  rw [sit2_sim_word T h1 h2 hC hA]
  show (T.b ᵥ* Q) ⬝ᵥ ((Qi * T.word w * Q) *ᵥ (Qi *ᵥ T.η)) = _
  rw [← dotProduct_mulVec, mulVec_mulVec, mulVec_mulVec]
  congr 2
  simp only [Matrix.mul_assoc]
  rw [h2, Matrix.mul_one, ← Matrix.mul_assoc, h2, Matrix.one_mul]

theorem sit2_sim_row (T : GTab K n) {Q Qi : Matrix (Fin n) (Fin n) K} {c' : Fin n → K}
    (h1 : Qi * Q = 1) (h2 : Q * Qi = 1) (hC : Qi * T.C * Q = diagonal c')
    (hA : RK.StrictLower (Qi * T.A * Q)) (x : Word →₀ K) :
    (sit2_sim T Q Qi c' h2 hC hA).row x = T.row x ᵥ* Q := by
  induction x using Finsupp.induction_linear with
  | zero => simp
  | add f g hf hg => rw [map_add, map_add, hf, hg, add_vecMul]
  | single u a =>
    rw [row_single, row_single, smul_vecMul, sit2_sim_word T h1 h2 hC hA]
    show a • ((T.b ᵥ* Q) ᵥ* (Qi * T.word u * Q)) = _
    rw [vecMul_vecMul, vecMul_vecMul, ← Matrix.mul_assoc, ← Matrix.mul_assoc, h2, Matrix.one_mul]

theorem sit2_sim_finrank (T : GTab K n) {Q Qi : Matrix (Fin n) (Fin n) K} {c' : Fin n → K}
    (h1 : Qi * Q = 1) (h2 : Q * Qi = 1) (hC : Qi * T.C * Q = diagonal c')
    (hA : RK.StrictLower (Qi * T.A * Q)) (k : ℕ) :
    finrank K ((sit2_sim T Q Qi c' h2 hC hA).Fhat k) = finrank K (T.Fhat k) := by
  let e : (Fin n → K) ≃ₗ[K] (Fin n → K) :=
    LinearEquiv.ofLinearMap (Matrix.vecMulLinear Q) (Matrix.vecMulLinear Qi)
      (LinearMap.ext fun v => by
        show (v ᵥ* Qi) ᵥ* Q = v
        rw [vecMul_vecMul, h1, vecMul_one])
      (LinearMap.ext fun v => by
        show (v ᵥ* Q) ᵥ* Qi = v
        rw [vecMul_vecMul, h2, vecMul_one])
  have hF : (sit2_sim T Q Qi c' h2 hC hA).Fhat k = (T.Fhat k).map (e : (Fin n → K) →ₗ[K] _) := by
    ext v
    rw [Submodule.mem_map, mem_Fhat_iff]
    constructor
    · rintro ⟨x, hx, h0, rfl⟩
      exact ⟨T.row x, (T.mem_Fhat_iff).2 ⟨x, hx, h0, rfl⟩, (sit2_sim_row T h1 h2 hC hA x).symm⟩
    · rintro ⟨u, hu, rfl⟩
      obtain ⟨x, hx, h0, rfl⟩ := (T.mem_Fhat_iff).1 hu
      exact ⟨x, hx, h0, sit2_sim_row T h1 h2 hC hA x⟩
  rw [hF]
  exact LinearEquiv.finrank_map_eq e (T.Fhat k)

theorem sit2_perm_conj {m : ℕ} (σ : Equiv.Perm (Fin m)) (X : Matrix (Fin m) (Fin m) K) :
    (1 : Matrix (Fin m) (Fin m) K).submatrix σ id * X * (1 : Matrix (Fin m) (Fin m) K).submatrix id σ =
      X.submatrix σ σ := by
  ext a b
  simp [Matrix.mul_apply, Matrix.one_apply]

theorem sit2_perm_one {m : ℕ} (σ : Equiv.Perm (Fin m)) :
    (1 : Matrix (Fin m) (Fin m) K).submatrix σ id * (1 : Matrix (Fin m) (Fin m) K).submatrix id σ =
      1 := by
  have h := sit2_perm_conj (K := K) σ 1
  rw [Matrix.mul_one] at h
  rw [h]
  ext a b
  simp [Matrix.one_apply, σ.injective.eq_iff]

/-! ## Spanning in the transposed and reversed coordinates -/

/-- A subspace containing `z = Π bᵀ` and stable under `Π Aᵀ Π` and `D` is everything
(`lem:min`, rows, transposed and reversed). -/
theorem sit2_top {T : GTab K n} (hT : T.IsMinimal p) (Q : Submodule K (Fin n → K))
    (hz : T.trZ ∈ Q) (hA : ∀ y ∈ Q, T.trA *ᵥ y ∈ Q) (hD : ∀ y ∈ Q, diagonal T.trD *ᵥ y ∈ Q) :
    Q = ⊤ := by
  have hrow : ∀ w : Word, ∀ v : Fin n → K, reflVec n v ∈ Q → reflVec n (v ᵥ* T.word w) ∈ Q := by
    intro w
    induction w with
    | nil => intro v hv; rwa [word_nil, vecMul_one]
    | cons Z w ih =>
      intro v hv
      rw [word_cons, ← vecMul_vecMul]
      apply ih
      cases Z with
      | A =>
        rw [letter_A, ← refl_tr_mulVec]
        exact hA _ hv
      | C =>
        have e : reflVec n (v ᵥ* T.C) = reflVec n v - diagonal T.trD *ᵥ reflVec n v := by
          rw [tr_diag_eq, refl_tr_mulVec, vecMul_sub, vecMul_one, map_sub, sub_sub_cancel]
        rw [letter_C, e]
        exact sub_mem hv (hD _ hv)
  have hz' : reflVec n T.b ∈ Q := by rw [← tr_trZ_eq]; exact hz
  have hle : Submodule.span K (Set.range fun w : Word => T.b ᵥ* T.word w) ≤
      Q.comap (reflVec (K := K) n).toLinearMap := by
    rw [Submodule.span_le]
    rintro _ ⟨w, rfl⟩
    exact hrow w T.b hz'
  rw [hT.span_rows] at hle
  rw [eq_top_iff]
  intro y _
  have := hle (Submodule.mem_top (x := reflVec n y))
  rwa [Submodule.mem_comap, LinearEquiv.coe_coe, refl_reflVec_reflVec] at this

/-- **Moving the eigenvector to the last stage** (TeX 1156–1157): if `x ≠ 0`, `A x = 0` and
`C x = x`, there is a minimal tableau `T'` of the same order with the same number of stages, the
same dimensions `dim F̂_k`, `b' μ̂'₁ = 0` exactly when `b μ̂₁ = 0`, and whose last unit vector
`e_n` satisfies `A' e_n = 0` and `c'_n = 1` (so `C' e_n = e_n`). -/
theorem IsMinimal.exists_moved {T : GTab K n} (hT : T.IsMinimal p) {x : Fin n → K} (hx : x ≠ 0)
    (hA : T.A *ᵥ x = 0) (hC : T.C *ᵥ x = x) :
    ∃ (T' : GTab K n) (hn : 0 < n), T'.IsMinimal p ∧
      T'.A *ᵥ Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) = 0 ∧
      T'.c ⟨n - 1, by omega⟩ = 1 ∧
      (T'.b ᵥ* T'.muHat 1 = 0 ↔ T.b ᵥ* T.muHat 1 = 0) ∧
      ∀ k, finrank K (T'.Fhat k) = finrank K (T.Fhat k) := by
  classical
  have hn : 0 < n := by
    rcases Nat.eq_zero_or_pos n with h | h
    · subst h; exact absurd (funext fun i => Fin.elim0 i) hx
    · exact h
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hex : (Finset.univ.filter fun i => x i ≠ 0).Nonempty := by
    obtain ⟨i, hi⟩ := Function.ne_iff.mp hx
    exact ⟨i, Finset.mem_filter.2 ⟨Finset.mem_univ _, hi⟩⟩
  obtain ⟨j, hjdef⟩ : ∃ j, j = (Finset.univ.filter fun i => x i ≠ 0).min' hex := ⟨_, rfl⟩
  have hxj : x j ≠ 0 := by
    have := Finset.min'_mem _ hex
    rw [← hjdef] at this
    exact (Finset.mem_filter.1 this).2
  have hlt : ∀ i, i < j → x i = 0 := by
    intro i hi
    by_contra h
    have hmem : i ∈ Finset.univ.filter (fun i => x i ≠ 0) :=
      Finset.mem_filter.2 ⟨Finset.mem_univ _, h⟩
    have := Finset.min'_le _ i hmem
    rw [← hjdef] at this
    exact absurd hi (not_lt.mpr this)
  have hcx : ∀ i, x i ≠ 0 → T.c i = 1 := by
    intro i hi
    have h := congrFun hC i
    rw [T.C_mulVec] at h
    have h' : (T.c i - 1) * x i = 0 := by linear_combination h
    exact sub_eq_zero.1 ((mul_eq_zero.1 h').resolve_right hi)
  -- `M` = identity with column `j` replaced by `x`
  obtain ⟨M, hMdef⟩ : ∃ M : Matrix (Fin (m + 1)) (Fin (m + 1)) K, M = updateCol 1 j x := ⟨_, rfl⟩
  have hlow : M.IsLowerTriangular := by
    intro i k hik
    have hik' : i < k := OrderDual.toDual_lt_toDual.mp hik
    rw [hMdef, updateCol_apply]
    split_ifs with h
    · rw [h] at hik'; exact hlt i hik'
    · exact one_apply_ne (ne_of_lt hik')
  have hMdet : IsUnit M.det := by
    rw [det_of_isLowerTriangular M hlow]
    refine isUnit_iff_ne_zero.mpr (Finset.prod_ne_zero_iff.mpr fun i _ => ?_)
    rw [hMdef, updateCol_apply]
    split_ifs with h
    · rw [h]; exact hxj
    · rw [one_apply_eq]; exact one_ne_zero
  have hMC : M * T.C = T.C * M := by
    ext i k
    simp only [GTab.C, mul_diagonal, diagonal_mul, hMdef, updateCol_apply]
    split_ifs with h
    · rw [h, hcx j hxj, mul_one]
      by_cases hi : x i = 0
      · rw [hi, mul_zero]
      · rw [hcx i hi, one_mul]
    · rw [Matrix.one_apply]
      split_ifs with h' <;> simp [h']
  have hAM : ∀ l, (T.A * M) l j = 0 := by
    intro l
    have := congrFun hA l
    rw [Matrix.mul_apply, hMdef]
    simpa [mulVec, dotProduct, updateCol_self] using this
  have hMinv : M⁻¹ * M = 1 := nonsing_inv_mul M hMdet
  have hMinv' : M * M⁻¹ = 1 := mul_nonsing_inv M hMdet
  have hMiCM : M⁻¹ * T.C * M = T.C := by
    rw [Matrix.mul_assoc, ← hMC, ← Matrix.mul_assoc, hMinv, Matrix.one_mul]
  have hcol : ∀ i, (M⁻¹ * T.A * M) i j = 0 := by
    intro i
    rw [Matrix.mul_assoc, Matrix.mul_apply]
    exact Finset.sum_eq_zero fun l _ => by rw [hAM, mul_zero]
  have hA₁ : RK.StrictLower (M⁻¹ * T.A * M) := by
    have h := min_conj_strictLower T.strictLower (isUnit_nonsing_inv_det M hMdet)
      (min_inv_lower hMdet hlow)
    rwa [nonsing_inv_nonsing_inv M hMdet] at h
  -- `σ`: new stage `last` is old stage `j`, the others in order
  let σ : Equiv.Perm (Fin (m + 1)) := finSuccEquivLast.trans (finSuccEquiv' j).symm
  have hσl : σ (Fin.last m) = j := by
    simp [σ, finSuccEquivLast_last, finSuccEquiv'_symm_none]
  have hσc : ∀ i : Fin m, σ i.castSucc = j.succAbove i := by
    intro i
    simp [σ, finSuccEquivLast_castSucc, finSuccEquiv'_symm_some]
  let P : Matrix (Fin (m + 1)) (Fin (m + 1)) K := (1 : Matrix _ _ K).submatrix id σ
  let P' : Matrix (Fin (m + 1)) (Fin (m + 1)) K := (1 : Matrix _ _ K).submatrix σ id
  have hPP : P' * P = 1 := sit2_perm_one σ
  have hPP' : P * P' = 1 := mul_eq_one_comm.1 hPP
  have h1 : (P' * M⁻¹) * (M * P) = 1 := by
    rw [Matrix.mul_assoc, ← Matrix.mul_assoc M⁻¹ M P, hMinv, Matrix.one_mul, hPP]
  have h2 : (M * P) * (P' * M⁻¹) = 1 := by
    rw [Matrix.mul_assoc, ← Matrix.mul_assoc P P', hPP', Matrix.one_mul, hMinv']
  have hQX : ∀ X : Matrix (Fin (m + 1)) (Fin (m + 1)) K,
      P' * M⁻¹ * X * (M * P) = (M⁻¹ * X * M).submatrix σ σ := by
    intro X
    rw [← sit2_perm_conj σ (M⁻¹ * X * M)]
    simp only [P, P', Matrix.mul_assoc]
  have hCQ : P' * M⁻¹ * T.C * (M * P) = diagonal (T.c ∘ σ) := by
    rw [hQX, hMiCM, GTab.C, submatrix_diagonal_equiv]
  have hstrict : RK.StrictLower (P' * M⁻¹ * T.A * (M * P)) := by
    rw [hQX]
    intro i k hik
    rw [submatrix_apply]
    induction k using Fin.lastCases with
    | last => rw [hσl]; exact hcol _
    | cast k' =>
      induction i using Fin.lastCases with
      | last => exact absurd hik (not_le.mpr (Fin.castSucc_lt_last k'))
      | cast i' =>
        rw [hσc, hσc]
        exact hA₁ _ _ ((Fin.strictMono_succAbove j).monotone (Fin.castSucc_le_castSucc_iff.mp hik))
  let T' := sit2_sim T (M * P) (P' * M⁻¹) (T.c ∘ σ) h2 hCQ hstrict
  have hfin := sit2_sim_finrank T h1 h2 hCQ hstrict
  have he : ∀ h : m + 1 - 1 < m + 1, (⟨m + 1 - 1, h⟩ : Fin (m + 1)) = Fin.last m :=
    fun h => Fin.ext (by simp)
  have key : ∀ S : GTab K (m + 1), S.b ᵥ* S.muHat 1 = 0 ↔ finrank K (S.Fhat 1) = 0 := by
    intro S
    rw [Fhat_one]
    constructor
    · intro h
      rw [h, Submodule.span_singleton_eq_bot.2 rfl, finrank_bot]
    · intro h
      by_contra h'
      rw [finrank_span_singleton h'] at h
      exact one_ne_zero h
  refine ⟨T', hn, ⟨hasOrder_of_dot_eq (sit2_sim_dot T h1 h2 hCQ hstrict) hT.1, hT.2⟩, ?_, ?_,
    ?_, hfin⟩
  · rw [he]
    funext i
    show ((P' * M⁻¹ * T.A * (M * P)) *ᵥ Pi.single (Fin.last m) 1) i = 0
    rw [mulVec_single_one, hQX]
    simp [hσl, hcol]
  · show T.c (σ _) = 1
    rw [he, hσl]
    exact hcx j hxj
  · rw [key, key, hfin 1]

/-- **Transpose and reverse when the last stage is an eigenvector** (TeX 1157, 1166–1178): for a
minimal tableau with `A e_n = 0` and `c_n = 1`, the data `A'' = Π Aᵀ Π` (`refl_tr T.A`),
`d = 1 - c ∘ rev`, `z = b ∘ rev` and `F_k = Π F̂_kᵀ` satisfy the facts of TeX 1158–1179 with
relevant stages `2, …, n` (`s0 = 1`). -/
theorem IsMinimal.exists_sit_last [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hn : 0 < n)
    (hA : T.A *ᵥ Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) = 0)
    (hc : T.c ⟨n - 1, by omega⟩ = 1) :
    ∃ S : Sit K n, S.p = p ∧ S.s0 = 1 ∧ S.A = refl_tr T.A ∧ S.d = (fun i => 1 - T.c i.rev) ∧
      S.z = (fun i => T.b i.rev) ∧
      ∀ k, S.F k = (T.Fhat k).map (reflVec (K := K) n).toLinearMap := by
  have hClast : T.C *ᵥ Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) =
      Pi.single (⟨n - 1, by omega⟩ : Fin n) (1 : K) := by
    funext i
    rw [C_mulVec]
    by_cases h : i = ⟨n - 1, by omega⟩
    · subst h; simp [hc]
    · simp [h]
  set i0 : Fin n := ⟨0, hn⟩ with hi0
  have hrev : i0.rev = ⟨n - 1, by omega⟩ := Fin.ext (by simp [i0, Fin.val_rev])
  have hsmall : ∀ i : Fin n, (i : ℕ) < 1 → i = i0 := fun i hi => Fin.ext (by simp [i0]; omega)
  refine ⟨Sit.mk T.trA T.trD T.trZ T.trF p 1 le_rfl (strictLower_trA T) (trF_mono T)
    (trA_mem_trF T) (trD_mem_trF T) (fun j hj => resid_mem_trF T j hj) (delta_mem_trF T) ?_
    hT.col_eig_trF ?_ (fun l k hlk hk => hT.1.pow_notMem_trF l k hlk hk) ?_
    (fun k h1 h2 => hT.growth_trF k h1 h2), rfl, rfl, rfl, rfl, rfl, fun k => rfl⟩
  · -- F_irrel (TeX 1166)
    rintro k _ ⟨v, hv, rfl⟩ i hi
    have h := T.cnt_Fhat_orth_eigen hA hClast k v hv
    rw [dotProduct_single, mul_one] at h
    rw [LinearEquiv.coe_coe, refl_vec_apply, hsmall i hi, hrev]
    exact h
  · -- row_eig, fact (b) (TeX 1176)
    intro u lam hu0 hann hAu hDu
    have hd0 : T.trD i0 = 0 := by simp only [trD, hrev, hc, sub_self]
    have hz0 : T.trZ i0 ≠ 0 := by
      simp only [trZ, hrev]
      exact hT.b_last_ne hn
    have hu00 : u i0 = 0 := hu0 i0 (by simp [i0])
    have hAy : ∀ y, (T.trA *ᵥ y) i0 = 0 := fun y =>
      base_strictLower_mulVec_first (strictLower_trA T) y hn
    have hDy : ∀ y, (diagonal T.trD *ᵥ y) i0 = 0 := fun y => by
      rw [mulVec_diagonal, hd0, zero_mul]
    have hres : ∀ w y : Fin n → K, y i0 = 0 → w ⬝ᵥ y = restrFrom 1 w ⬝ᵥ y := by
      intro w y hy
      simp only [dotProduct, restrFrom]
      refine Finset.sum_congr rfl fun i _ => ?_
      split_ifs with h
      · rw [hsmall i h, hy, mul_zero, zero_mul]
      · rfl
    have hDfull : u ᵥ* diagonal T.trD = lam • u := by
      funext i
      by_cases h : (i : ℕ) < 1
      · rw [hsmall i h, vecMul_diagonal, hu00, zero_mul, Pi.smul_apply, hu00, smul_zero]
      · have := congrFun hDu i
        simp only [restrFrom, h] at this
        exact this
    have hLA : ∀ y, y i0 = 0 → u ⬝ᵥ (T.trA *ᵥ y) = 0 := by
      intro y hy
      rw [dotProduct_mulVec, hres _ y hy, hAu, zero_dotProduct]
    have hLD : ∀ y, u ⬝ᵥ (diagonal T.trD *ᵥ y) = lam * (u ⬝ᵥ y) := by
      intro y
      rw [dotProduct_mulVec, hDfull, smul_dotProduct, smul_eq_mul]
    have e1 := hann _ (resid_mem_trF T 1 le_rfl)
    have eδ := hann _ (trF_mono T 1 (delta_mem_trF T))
    have hADz : u ⬝ᵥ ((T.trA * diagonal T.trD ^ 1) *ᵥ T.trZ) = 0 := by
      rw [pow_one, ← mulVec_mulVec]
      exact hLA _ (hDy _)
    have hD2z : u ⬝ᵥ (diagonal T.trD ^ (1 + 1) *ᵥ T.trZ) =
        lam * (u ⬝ᵥ (diagonal T.trD *ᵥ T.trZ)) := by
      rw [pow_two, ← mulVec_mulVec, hLD]
    rw [dotProduct_sub, dotProduct_smul, hADz, smul_zero, zero_sub, hD2z, neg_eq_zero] at e1
    have hDz : u ⬝ᵥ (diagonal T.trD *ᵥ T.trZ) = 0 := by
      rcases mul_eq_zero.1 e1 with h | h
      · rw [hLD, h, zero_mul]
      · exact h
    have hAz : u ⬝ᵥ (T.trA *ᵥ T.trZ) = 0 := by
      rw [dotProduct_sub, hDz, sub_zero] at eδ
      exact eδ
    let Pm : Submodule K (Fin n → K) :=
      { carrier := {y | y i0 = 0 ∧ u ⬝ᵥ y = 0}
        add_mem' := fun {a b} ha hb => ⟨by simp [ha.1, hb.1], by rw [dotProduct_add, ha.2, hb.2, add_zero]⟩
        zero_mem' := ⟨rfl, dotProduct_zero u⟩
        smul_mem' := fun a y hy => ⟨by simp [hy.1], by rw [dotProduct_smul, hy.2, smul_zero]⟩ }
    have hPm : ∀ y, y i0 = 0 → u ⬝ᵥ y = 0 → y ∈ Pm := fun y h1 h2 => ⟨h1, h2⟩
    have hPm' : ∀ y ∈ Pm, y i0 = 0 ∧ u ⬝ᵥ y = 0 := fun y h => h
    have hQ := sit2_top hT (Submodule.span K {T.trZ} ⊔ Pm)
      (Submodule.mem_sup_left (Submodule.mem_span_singleton_self _)) ?_ ?_
    · funext i
      by_cases hi : i = i0
      · rw [hi, hu00]; rfl
      · have hy : Pi.single i (1 : K) ∈ Submodule.span K {T.trZ} ⊔ Pm := by
          rw [hQ]; trivial
        obtain ⟨y1, hy1, y2, hy2, hsum⟩ := Submodule.mem_sup.1 hy
        obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hy1
        have h0 := congrFun hsum i0
        rw [Pi.add_apply, (hPm' _ hy2).1, add_zero, Pi.smul_apply, smul_eq_mul,
          Pi.single_eq_of_ne (fun h => hi h.symm)] at h0
        have ha : a = 0 := (mul_eq_zero.1 h0).resolve_right hz0
        rw [ha, zero_smul, zero_add] at hsum
        have := (hPm' _ hy2).2
        rw [hsum, dotProduct_single, mul_one] at this
        exact this
    · intro y hy
      obtain ⟨y1, hy1, y2, hy2, rfl⟩ := Submodule.mem_sup.1 hy
      obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hy1
      refine Submodule.mem_sup_right ?_
      rw [mulVec_add, mulVec_smul]
      exact add_mem (Submodule.smul_mem _ a (hPm _ (hAy _) hAz))
        (hPm _ (hAy _) (hLA _ (hPm' _ hy2).1))
    · intro y hy
      obtain ⟨y1, hy1, y2, hy2, rfl⟩ := Submodule.mem_sup.1 hy
      obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hy1
      refine Submodule.mem_sup_right ?_
      rw [mulVec_add, mulVec_smul]
      exact add_mem (Submodule.smul_mem _ a (hPm _ (hDy _) hDz))
        (hPm _ (hDy _) (by rw [hLD, (hPm' _ hy2).2, mul_zero]))
  · -- annih, fact (d) (TeX 1178)
    intro k hk5 hkp
    let R := Submodule.span K (Set.range fun a : Fin 4 => T.trRow a)
    have hli := hT.linearIndependent_trRow (by omega)
    have hR : finrank K R = 4 := by rw [finrank_span_eq_card hli, Fintype.card_fin]
    let f : R →ₗ[K] K := (LinearMap.proj i0).comp R.subtype
    have hrk := LinearMap.finrank_range_add_finrank_ker f
    have hrange : finrank K (LinearMap.range f) ≤ 1 :=
      (Submodule.finrank_le _).trans (by simp)
    have hRann : ∀ v ∈ R, Annihilates v (T.trF (k + 1)) := by
      intro v hv y hy
      induction hv using Submodule.span_induction with
      | mem v hv =>
        obtain ⟨a, rfl⟩ := hv
        exact hT.1.trRow_annihilates (by have := a.isLt; omega) hkp y hy
      | zero => exact zero_dotProduct y
      | add v w _ _ hv hw => rw [add_dotProduct, hv, hw, add_zero]
      | smul c v _ hv => rw [smul_dotProduct, hv, smul_zero]
    have hker : (LinearMap.ker f).map R.subtype ≤ relAnn 1 (T.trF (k + 1)) := by
      rintro _ ⟨r, hr, rfl⟩
      refine Submodule.subset_span ⟨fun i hi => ?_, ?_⟩
      · rw [hsmall i hi]
        exact LinearMap.mem_ker.1 hr
      · exact hRann r r.2
    have h3 := Submodule.finrank_mono hker
    rw [← ((LinearMap.ker f).equivMapOfInjective R.subtype Subtype.val_injective).finrank_eq] at h3
    omega

/-- **Situation (ii)** (TeX 1156–1157): if `b μ̂₁ ≠ 0` and some `x ≠ 0` satisfies `A x = 0` and
`C x = x`, there is a `Sit` with `s0 = 1` and `dim F_k = dim F̂_k` for all `k`. The hypothesis
`hb` names the TeX's situation (ii); the proof does not use it. -/
theorem IsMinimal.exists_sit_eig [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    (_hb : T.b ᵥ* T.muHat 1 ≠ 0) {x : Fin n → K} (hx : x ≠ 0) (hA : T.A *ᵥ x = 0)
    (hC : T.C *ᵥ x = x) :
    ∃ S : Sit K n, S.p = p ∧ S.s0 = 1 ∧ ∀ k, finrank K (S.F k) = finrank K (T.Fhat k) := by
  obtain ⟨T', hn, hT', hA', hc', -, hfin⟩ := hT.exists_moved hx hA hC
  obtain ⟨S, hp, hs0, -, -, -, hF⟩ := hT'.exists_sit_last hn hA' hc'
  exact ⟨S, hp, hs0, fun k => by rw [hF]; exact (finrank_trF T' k).trans (hfin k)⟩

end GTab

end RKShort

end
