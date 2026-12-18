import RKShort.Dirk.Minimal
import RKShort.Sep
import RKShort.End

/-!
# `lem:facts`, `lem:sep`, the counts `eq:odd`, `eq:even`, and `thm:low` (TeX 129–183)

Blueprint: `lean/notes/dirk/blueprint.md`, steps D–F. Helper prefix `dk_`.

`d_k = finrank K (T.F k)`, `d̂_k = finrank K (T.Fhat k)`, `ι = T.iota`, `ι̂ = T.refl.iota`.
Statements that the TeX proves for the normalized tableau carry the hypothesis `T.Normalized`;
statements about dimensions only (`F_ge`) hold for every minimal tableau.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K]

namespace DTab

variable {n p : ℕ}

/-! ## Helpers -/

theorem dk_b_mem_Ehat (T : DTab K n) : T.b ∈ T.Ehat 0 :=
  Submodule.subset_span ⟨[], le_rfl, by simp⟩

/-- `b ⬝ x = 0` for `x ∈ F_k`, `k ≤ p - 1`. -/
theorem HasOrder.dk_b_orth_F [CharZero K] {T : DTab K n} (hT : T.HasOrder p) {k : ℕ}
    (hk : k + 1 ≤ p) {x : Fin n → K} (hx : x ∈ T.F k) : T.b ⬝ᵥ x = 0 :=
  hT.Ehat_orth_F (k := 0) (by omega) (dk_b_mem_Ehat T) hx

theorem dk_iota_one {T : DTab K n} (h : T.iota = 1) : T.HasFirstRow := by
  by_contra h'; unfold iota at h; rw [if_neg h'] at h; omega

theorem dk_iota_zero {T : DTab K n} (h : T.iota = 0) : ¬ T.HasFirstRow := by
  intro h'; unfold iota at h; rw [if_pos h'] at h; omega

/-- In a normalized tableau with `ι = 1`, `A x` and `C x` vanish at stage `0`. -/
theorem dk_vanish_A {T : DTab K n} (hN : T.Normalized) (x : Fin n → K) (i : Fin n)
    (hi : (i : ℕ) < T.iota) : (T.A *ᵥ x) i = 0 := by
  have h1 : T.iota = 1 := by have := T.iota_le_one; omega
  obtain ⟨h0, hA0, -⟩ := hN (dk_iota_one h1)
  have : i = ⟨0, h0⟩ := Fin.ext (by simp; omega)
  subst this
  simp [mulVec, dotProduct, hA0]

theorem dk_vanish_C {T : DTab K n} (hN : T.Normalized) (x : Fin n → K) (i : Fin n)
    (hi : (i : ℕ) < T.iota) : (T.C *ᵥ x) i = 0 := by
  have h1 : T.iota = 1 := by have := T.iota_le_one; omega
  obtain ⟨h0, -, hc0⟩ := hN (dk_iota_one h1)
  have : i = ⟨0, h0⟩ := Fin.ext (by simp; omega)
  subst this
  rw [T.C_mulVec, hc0, zero_mul]

theorem dk_vanish_word {T : DTab K n} (hN : T.Normalized) (w : Word) {x : Fin n → K}
    (hx : ∀ i : Fin n, (i : ℕ) < T.iota → x i = 0) (i : Fin n) (hi : (i : ℕ) < T.iota) :
    (T.word w *ᵥ x) i = 0 := by
  cases w with
  | nil => simpa using hx i hi
  | cons Z w =>
    rw [word_cons, ← mulVec_mulVec]
    cases Z with
    | A => exact dk_vanish_A hN _ i hi
    | C => exact dk_vanish_C hN _ i hi

/-- **`lem:facts` (a)** (TeX 131, 139): a common eigencolumn of `A` and `C` in `F_k`,
`k ≤ p - 1`, is zero. -/
theorem IsMinimal.F_eigen [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {k : ℕ}
    (hk : k + 1 ≤ p) {y : Fin n → K} {κ l : K} (hy : y ∈ T.F k) (hA : T.A *ᵥ y = κ • y)
    (hC : T.C *ᵥ y = l • y) : y = 0 := by
  have hw : ∀ w : Word, ∃ a : K, T.word w *ᵥ y = a • y := by
    intro w
    induction w with
    | nil => exact ⟨1, by simp⟩
    | cons Z w ih =>
      obtain ⟨a, ha⟩ := ih
      rw [word_cons, ← mulVec_mulVec, ha, mulVec_smul]
      cases Z with
      | A => exact ⟨a * κ, by rw [letter_A, hA, smul_smul]⟩
      | C => exact ⟨a * l, by rw [letter_C, hC, smul_smul]⟩
  have hb := hT.1.dk_b_orth_F hk hy
  refine hT.eq_zero_of_orth_rows fun w => ?_
  obtain ⟨a, ha⟩ := hw w
  rw [← dotProduct_mulVec, ha, dotProduct_smul, hb, smul_zero]

/-- **`lem:facts` (b)** (TeX 132, 141–147, the *eigenrow rule*): a row on the relevant stages,
orthogonal to `F_{ι+2}`, that is a common eigenrow of `A` and `C` on the relevant stages
(TeX 127: rows are compared at the relevant stages only), is zero. -/
theorem IsMinimal.row_eigen [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    {u : Fin n → K} {κ l : K} (hu : T.Relevant u) (horth : ∀ x ∈ T.F (T.iota + 2), u ⬝ᵥ x = 0)
    (hA : ∀ i : Fin n, T.iota ≤ (i : ℕ) → (u ᵥ* T.A) i = κ * u i)
    (hC : ∀ i : Fin n, T.iota ≤ (i : ℕ) → (u ᵥ* T.C) i = l * u i) : u = 0 := by
  by_contra hu0
  have hι := T.iota_le_one
  -- `u` acts on columns as `κ` and `λ`
  have hAu : ∀ x : Fin n → K, (∀ i : Fin n, (i : ℕ) < T.iota → x i = 0) →
      u ⬝ᵥ (T.A *ᵥ x) = κ * (u ⬝ᵥ x) := by
    intro x hx
    rw [dotProduct_mulVec]
    simp only [dotProduct]
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    by_cases hi : T.iota ≤ (i : ℕ)
    · rw [hA i hi]; ring
    · rw [hx i (by omega)]; ring
  have hCfull : u ᵥ* T.C = l • u := by
    funext i
    by_cases hi : T.iota ≤ (i : ℕ)
    · rw [hC i hi, Pi.smul_apply, smul_eq_mul]
    · rw [T.vecMul_C, Pi.smul_apply, hu i (by omega)]; simp
  have hCu : ∀ x : Fin n → K, u ⬝ᵥ (T.C *ᵥ x) = l * (u ⬝ᵥ x) := by
    intro x
    rw [dotProduct_mulVec, hCfull, smul_dotProduct, smul_eq_mul]
  have hvanPow : ∀ j, T.iota ≤ j → ∀ i : Fin n, (i : ℕ) < T.iota → (T.C ^ j *ᵥ T.η) i = 0 := by
    intro j hj i hi
    cases j with
    | zero => omega
    | succ j => rw [pow_succ', ← mulVec_mulVec]; exact dk_vanish_C hN _ i hi
  have horth' : ∀ j, j + 1 ≤ T.iota + 2 →
      ((j : K) + 1) * (u ⬝ᵥ (T.A *ᵥ (T.C ^ j *ᵥ T.η))) - u ⬝ᵥ (T.C ^ (j + 1) *ᵥ T.η) = 0 := by
    intro j hj
    have := horth _ (T.F_mono hj (T.resid_mem_F j))
    rwa [dotProduct_sub, dotProduct_smul, smul_eq_mul] at this
  have hpow : ∀ j, T.C ^ (j + 1) *ᵥ T.η = T.C *ᵥ (T.C ^ j *ᵥ T.η) := fun j => by
    rw [pow_succ', ← mulVec_mulVec]
  set h := u ⬝ᵥ (T.C ^ T.iota *ᵥ T.η) with hh
  have e1 := horth' T.iota (by omega)
  rw [hAu _ (hvanPow _ le_rfl), hpow, hCu] at e1
  have e2 := horth' (T.iota + 1) (by omega)
  rw [hAu _ (hvanPow _ (by omega)), hpow (T.iota + 1), hCu, hpow T.iota, hCu] at e2
  rw [← hh] at e1 e2
  have hιK : ((T.iota : ℕ) : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero _
  by_cases h0 : h = 0
  swap
  · -- `κ = λ = 0`
    have hl : l = ((T.iota : K) + 1) * κ := by
      have : (((T.iota : K) + 1) * κ - l) * h = 0 := by linear_combination e1
      exact (sub_eq_zero.mp ((mul_eq_zero.mp this).resolve_right h0)).symm
    have hκ : κ = 0 := by
      have : (((T.iota : K) + 1) * κ ^ 2) * h = 0 := by
        rw [hl] at e2; push_cast at e2; linear_combination e2
      have := (mul_eq_zero.mp this).resolve_right h0
      exact pow_eq_zero_iff (n := 2) (by norm_num) |>.mp ((mul_eq_zero.mp this).resolve_left hιK)
    have hl0 : l = 0 := by rw [hl, hκ, mul_zero]
    rcases Nat.eq_zero_or_pos T.iota with hι0 | hι1
    · apply dk_iota_zero hι0
      refine ⟨u, hu0, ?_, ?_⟩
      · funext i; rw [hA i (by omega), hκ, zero_mul]; rfl
      · rw [hCfull, hl0, zero_smul]
    · apply h0
      have hι1' : T.iota = 1 := by omega
      rw [hh, hι1', pow_one, hCu, hl0, zero_mul]
  · rcases Nat.eq_zero_or_pos T.iota with hι0 | hι1
    · -- `ι = 0`: `u η = 0`, so `u` annihilates every column `w η`
      have hη : u ⬝ᵥ T.η = 0 := by rw [hh, hι0, pow_zero, one_mulVec] at h0; exact h0
      apply hu0
      refine hT.eq_zero_of_orth_cols fun w => ?_
      induction w with
      | nil => simpa using hη
      | cons Z w ih =>
        rw [word_cons, ← mulVec_mulVec]
        cases Z with
        | A => rw [letter_A, hAu _ (fun i hi => by omega), ih, mul_zero]
        | C => rw [letter_C, hCu, ih, mul_zero]
    · -- `ι = 1`
      have hι1' : T.iota = 1 := by omega
      obtain ⟨hn0, -, -⟩ := hN (dk_iota_one hι1')
      have hCη : u ⬝ᵥ (T.C *ᵥ T.η) = 0 := by rw [hh, hι1', pow_one] at h0; exact h0
      have hAη : u ⬝ᵥ (T.A *ᵥ T.η) = 0 := by
        have := horth' 0 (by omega)
        simp only [Nat.cast_zero, zero_add, one_mul, pow_zero, one_mulVec, pow_one] at this
        rw [hCη, sub_zero] at this; exact this
      -- `u` annihilates `w Z η`
      have hw : ∀ (w : Word) (x : Fin n → K), (∀ i : Fin n, (i : ℕ) < T.iota → x i = 0) →
          u ⬝ᵥ x = 0 → u ⬝ᵥ (T.word w *ᵥ x) = 0 := by
        intro w
        induction w with
        | nil => intro x _ hx; simpa using hx
        | cons Z w ih =>
          intro x hxv hx
          rw [word_cons, ← mulVec_mulVec]
          cases Z with
          | A => rw [letter_A, hAu _ (dk_vanish_word hN w hxv), ih x hxv hx, mul_zero]
          | C => rw [letter_C, hCu, ih x hxv hx, mul_zero]
      have hne : ∀ w : Word, w ≠ [] → u ⬝ᵥ (T.word w *ᵥ T.η) = 0 := by
        intro w hw0
        obtain ⟨w', Z, rfl⟩ : ∃ w' Z, w = w' ++ [Z] :=
          ⟨w.dropLast, w.getLast hw0, (List.dropLast_append_getLast hw0).symm⟩
        rw [word_append, ← mulVec_mulVec]
        cases Z with
        | A =>
          simp only [word_cons, word_nil, letter_A, Matrix.mul_one]
          exact hw w' _ (fun i hi => dk_vanish_A hN _ i hi) hAη
        | C =>
          simp only [word_cons, word_nil, letter_C, Matrix.mul_one]
          exact hw w' _ (fun i hi => dk_vanish_C hN _ i hi) hCη
      have hvan : ∀ w : Word, w ≠ [] → (T.word w *ᵥ T.η) ⟨0, hn0⟩ = 0 := by
        intro w hw0
        obtain ⟨Z, w', rfl⟩ : ∃ Z w', w = Z :: w' := by
          cases w with
          | nil => exact absurd rfl hw0
          | cons Z w' => exact ⟨Z, w', rfl⟩
        rw [word_cons, ← mulVec_mulVec]
        cases Z with
        | A => exact dk_vanish_A hN _ _ (by simp [hι1'])
        | C => exact dk_vanish_C hN _ _ (by simp [hι1'])
      set e0 : Fin n → K := Pi.single ⟨0, hn0⟩ 1 with he0
      have hη0 : T.η ⟨0, hn0⟩ ≠ 0 := by
        intro hη0
        have : e0 = 0 := hT.eq_zero_of_orth_cols fun w => by
          rw [he0, single_dotProduct, one_mul]
          by_cases hw0 : w = []
          · subst hw0; simpa using hη0
          · exact hvan w hw0
        have := congrFun this ⟨0, hn0⟩
        simp [he0] at this
      set t := (u ⬝ᵥ T.η) / T.η ⟨0, hn0⟩ with ht
      have hu' : u - t • e0 = 0 := hT.eq_zero_of_orth_cols fun w => by
        rw [sub_dotProduct, smul_dotProduct, he0, single_dotProduct, one_mul, smul_eq_mul]
        by_cases hw0 : w = []
        · subst hw0
          simp only [word_nil, one_mulVec]
          rw [ht, div_mul_cancel₀ _ hη0, sub_self]
        · rw [hne w hw0, hvan w hw0, mul_zero, sub_zero]
      apply hu0
      funext i
      have := congrFun hu' i
      by_cases hi : i = ⟨0, hn0⟩
      · subst hi; exact hu _ (by simp [hι1'])
      · simpa [he0, Pi.single_apply, hi] using this

/-- **`lem:facts` (c)** (TeX 133, 149): the zero column does not have the polynomial `t^l` in
`E_k`, `l ≤ k ≤ p - 1`. -/
theorem HasOrder.not_monomial [CharZero K] {T : DTab K n} (hT : T.HasOrder p) {k l : ℕ}
    (hl : l ≤ k) (hk : k + 1 ≤ p) {y : Word →₀ K} (hy : y ∈ exprLE K k) (h0 : T.col y = 0) :
    colPoly y ≠ X ^ l := by
  intro hP
  have h1 := DTab.dk_pair_col hT [] (by simpa using hk) hy
  rw [h0, dotProduct_zero, hP] at h1
  simp only [rpoly, rpolyAux_nil, one_mul, alg_ang_X_pow] at h1
  exact (inv_ne_zero (Nat.cast_add_one_ne_zero l)) h1.symm

/-- **`lem:facts` (d)** (TeX 134, 151): if `F_k ≠ 0` and `k ≤ p - 1`, then `d_{k+1} ≥ d_k + 1`. -/
theorem IsMinimal.F_succ [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {k : ℕ}
    (hk : k + 1 ≤ p) (hF : T.F k ≠ ⊥) : finrank K (T.F k) + 1 ≤ finrank K (T.F (k + 1)) := by
  by_contra hlt
  have hle := T.F_mono (Nat.le_succ k)
  have heq : T.F k = T.F (k + 1) :=
    Submodule.eq_of_le_of_finrank_le hle (by omega)
  have hinv : ∀ w : Word, ∀ x ∈ T.F k, T.word w *ᵥ x ∈ T.F k := by
    intro w
    induction w with
    | nil => intro x hx; simpa using hx
    | cons Z w ih =>
      intro x hx
      rw [word_cons, ← mulVec_mulVec]
      have := ih x hx
      cases Z with
      | A => rw [letter_A, heq]; exact T.A_mulVec_mem_F this
      | C => rw [letter_C, heq]; exact T.C_mulVec_mem_F this
  apply hF
  rw [Submodule.eq_bot_iff]
  intro x hx
  refine hT.eq_zero_of_orth_rows fun w => ?_
  rw [← dotProduct_mulVec]
  exact hT.1.dk_b_orth_F hk (hinv w x hx)

/-- A tableau of order `p ≥ 2` that is normalized has more than `ι` stages (TeX 153). -/
theorem IsMinimal.dk_iota_lt [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    (hp : 2 ≤ p) : T.iota < n := by
  have hι := T.iota_le_one
  by_contra hlt
  have h0 := hT.1 [] (by simp; omega)
  have h1 := hT.1 [Letter.C] (by simp; omega)
  have g0 := base_gamma_ne_zero (K := K) []
  have g1 := base_gamma_ne_zero (K := K) [Letter.C]
  rcases Nat.eq_zero_or_pos n with hn | hn
  · subst hn
    simp [dotProduct] at h0
    exact g0 (by simpa using h0.symm)
  · have hn1 : n = 1 := by omega
    have hι1 : T.iota = 1 := by omega
    obtain ⟨h0', -, hc0⟩ := hN (dk_iota_one hι1)
    have hz : T.word [Letter.C] *ᵥ T.η = 0 := by
      funext i
      have : i = ⟨0, h0'⟩ := Fin.ext (by have := i.isLt; omega)
      subst this
      simp [T.C_mulVec, hc0]
    rw [hz, dotProduct_zero] at h1
    exact g1 (by simpa using h1.symm)

/-- `F_{ι+2} ≠ 0` for a normalized minimal tableau of order `p ≥ 2` (TeX 153). -/
theorem IsMinimal.dk_F_ne_bot [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    (hp : 2 ≤ p) : T.F (T.iota + 2) ≠ ⊥ := by
  intro hbot
  have hlt := hT.dk_iota_lt hN hp
  set j : Fin n := ⟨T.iota, hlt⟩ with hj
  have := hT.row_eigen hN (u := Pi.single j 1) (κ := T.A j j) (l := T.c j)
    (fun i hi => by rw [Pi.single_apply, if_neg]; intro h; rw [h] at hi; simp [hj] at hi)
    (fun x hx => by rw [hbot] at hx; rw [(Submodule.mem_bot K).mp hx, dotProduct_zero])
    (fun i hi => by
      rw [single_vecMul, one_smul]
      show T.A j i = T.A j j * (Pi.single j (1 : K) : Fin n → K) i
      rw [Pi.single_apply]
      split_ifs with h
      · subst h; ring
      · rw [mul_zero]
        exact T.lowerTri j i (lt_of_le_of_ne (Fin.le_def.mpr (by simpa [hj] using hi))
          (fun e => h e.symm)))
    (fun i hi => by
      rw [T.vecMul_C, Pi.single_apply]
      split_ifs with h
      · subst h; ring
      · ring)
  have := congrFun this j
  simp at this

/-- **`lem:facts` (e)** (TeX 135, 153): if `p ≥ 2`, then `d_k ≥ k - 1 - ι` for `ι + 1 ≤ k ≤ p`. -/
theorem IsMinimal.F_ge [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp : 2 ≤ p) {k : ℕ}
    (hk1 : T.iota + 1 ≤ k) (hkp : k ≤ p) : k ≤ finrank K (T.F k) + 1 + T.iota := by
  obtain ⟨T', hT', hN, hι, -, hF, -⟩ := hT.exists_normalized
  rw [← hF, ← hι]
  rw [← hι] at hk1
  have hne := hT'.dk_F_ne_bot hN hp
  -- `d_j ≥ j - ι - 1` for `ι + 2 ≤ j ≤ k` by induction
  have key : ∀ j, T'.iota + 2 ≤ j → j ≤ p → j ≤ finrank K (T'.F j) + 1 + T'.iota := by
    intro j hj hjp
    induction j, hj using Nat.le_induction with
    | base =>
      have : finrank K (T'.F (T'.iota + 2)) ≠ 0 := fun h => hne (Submodule.finrank_eq_zero.mp h)
      omega
    | succ j hj ih =>
      have hFj : T'.F j ≠ ⊥ := fun h => hne (le_bot_iff.mp (h ▸ T'.F_mono hj))
      have := hT'.F_succ (k := j) (by omega) hFj
      have := ih (by omega)
      omega
  rcases Nat.lt_or_ge k (T'.iota + 2) with hk | hk
  · omega
  · exact key k hk hkp

/-! ## Helpers for `lem:sep` -/

theorem dk_finrank_sup_indep {m : ℕ} (F : Submodule K (Fin n → K)) (v : Fin m → Fin n → K)
    (h : ∀ α : Fin m → K, ∑ i, α i • v i ∈ F → α = 0) :
    finrank K (F ⊔ Submodule.span K (Set.range v) : Submodule K (Fin n → K)) =
      finrank K F + m := by
  have hinj : LinearMap.ker (Fintype.linearCombination K v) = ⊥ := by
    rw [LinearMap.ker_eq_bot']
    intro α hα
    exact h α (by rw [← Fintype.linearCombination_apply K v, hα]; exact zero_mem _)
  have hrank : finrank K (Submodule.span K (Set.range v)) = m := by
    rw [← Fintype.range_linearCombination,
      LinearMap.finrank_range_of_inj (LinearMap.ker_eq_bot.mp hinj), Module.finrank_fin_fun]
  have hinf : F ⊓ Submodule.span K (Set.range v) = ⊥ := by
    rw [Submodule.eq_bot_iff]
    rintro x ⟨hxF, hxS⟩
    rw [← Fintype.range_linearCombination] at hxS
    obtain ⟨α, rfl⟩ := hxS
    have : α = 0 := h α (by rwa [Fintype.linearCombination_apply] at hxF)
    rw [this, map_zero]
  have := Submodule.finrank_sup_add_finrank_inf_eq F (Submodule.span K (Set.range v))
  rw [hinf, finrank_bot, hrank] at this
  omega

/-- For a normalized tableau with `ι = 1`, the first entry of a column is `P(0) η₀`. -/
theorem dk_col_apply_zero {T : DTab K n} (hN : T.Normalized) (h1 : T.iota = 1) (hn : 0 < n)
    (y : Word →₀ K) : T.col y ⟨0, hn⟩ = (colPoly y).eval 0 * T.η ⟨0, hn⟩ := by
  have hi : ((⟨0, hn⟩ : Fin n) : ℕ) < T.iota := by simp [h1]
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add f g hf hg => rw [map_add, map_add, Pi.add_apply, hf, hg, eval_add, add_mul]
  | single w a =>
    rw [col_single, colPoly_single, Pi.smul_apply, smul_eq_mul, eval_smul, smul_eq_mul, mul_assoc]
    congr 1
    cases w with
    | nil => simp [RK.wpoly]
    | cons Z w =>
      rw [word_cons, ← mulVec_mulVec]
      cases Z with
      | A =>
        rw [letter_A, dk_vanish_A hN _ _ hi]
        show (0 : K) = (RK.polyJ (RK.wpoly w 1)).eval 0 * _
        rw [GTab.pair_polyJ_eval_zero, zero_mul]
      | C =>
        rw [letter_C, dk_vanish_C hN _ _ hi]
        show (0 : K) = (X * RK.wpoly w 1).eval 0 * _
        simp

/-- For a minimal normalized tableau with `ι = 1`, `η₀ ≠ 0`. -/
theorem IsMinimal.dk_eta0_ne {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    (h1 : T.iota = 1) (hn : 0 < n) : T.η ⟨0, hn⟩ ≠ 0 := by
  intro hη0
  have hi : ((⟨0, hn⟩ : Fin n) : ℕ) < T.iota := by simp [h1]
  have : (Pi.single ⟨0, hn⟩ (1 : K) : Fin n → K) = 0 := hT.eq_zero_of_orth_cols fun w => by
    rw [single_dotProduct, one_mul]
    cases w with
    | nil => simpa using hη0
    | cons Z w =>
      rw [word_cons, ← mulVec_mulVec]
      cases Z with
      | A => exact dk_vanish_A hN _ _ hi
      | C => exact dk_vanish_C hN _ _ hi
  have := congrFun this ⟨0, hn⟩
  simp at this

/-- The columns `C^i η`, `i < m`, are independent modulo `F_k` in the three situations of
`lem:sep`. -/
theorem IsMinimal.dk_indep [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {k m : ℕ}
    (hcase : (m = k + 1 ∧ 2 * k + 1 ≤ p) ∨ (m ≤ k + 1 ∧ m + k ≤ p) ∨
      (m = k + 1 ∧ T.iota = 1 ∧ T.Normalized ∧ 2 * k ≤ p))
    (α : Fin m → K) (h : ∑ i, α i • (T.C ^ (i : ℕ) *ᵥ T.η) ∈ T.F k) : α = 0 := by
  have hm : m ≤ k + 1 := by omega
  obtain ⟨y, hy, hy0, hcol⟩ := (T.mem_F_iff).1 h
  set y0 : Word →₀ K := ∑ i, α i • Finsupp.single (List.replicate (i : ℕ) Letter.C) 1 with hy0def
  have hy0mem : y0 ∈ exprLE K k := Submodule.sum_mem _ fun i _ =>
    Submodule.smul_mem _ _ (single_mem_exprLE (by simp; omega) 1)
  set z := y0 - y with hz
  have hzmem : z ∈ exprLE K k := sub_mem hy0mem hy
  have hzcol : T.col z = 0 := by
    rw [hz, map_sub, hcol, hy0def]
    simp only [map_sum, map_smul, col_single, one_smul, word_replicate_C, sub_self]
  set P : K[X] := ∑ i : Fin m, Polynomial.C (α i) * X ^ (i : ℕ) with hPdef
  have hzP : colPoly z = P := by
    rw [hz, map_sub, hy0, sub_zero, hy0def]
    simp only [map_sum, map_smul, colPoly_single, one_smul, wpoly_replicate_C_one, smul_eq_C_mul]
    exact hPdef.symm
  have hpair : ∀ a, a + k + 1 ≤ p → ang (X ^ a * P) = 0 := by
    intro a ha
    have := DTab.dk_pair_col hT.1 (List.replicate a Letter.C) (by simp; omega) hzmem
    rw [hzcol, dotProduct_zero, rpoly_replicate_C, hzP] at this
    exact this.symm
  have hdeg : P.natDegree ≤ m - 1 := by
    rw [hPdef]
    refine Polynomial.natDegree_sum_le_of_forall_le _ _ fun i _ => ?_
    exact (natDegree_C_mul_X_pow_le _ _).trans (by have := i.isLt; omega)
  have hP0 : P = 0 := by
    rcases Nat.eq_zero_or_pos m with hm0 | hmpos
    · subst hm0; simp [hPdef]
    rcases hcase with ⟨hmk, hk⟩ | ⟨hmk, hk⟩ | ⟨hmk, hι1, hN, hk⟩
    · refine orthTo_eq_zero 0 0 k (by omega) ((alg_orthTo_iff _ _ _).2 fun j hj => ?_)
      rw [show X ^ 0 * (1 - X) ^ 0 * P * X ^ j = X ^ j * P by ring]
      exact hpair j (by omega)
    · refine orthTo_eq_zero 0 0 (m - 1) (by omega) ((alg_orthTo_iff _ _ _).2 fun j hj => ?_)
      rw [show X ^ 0 * (1 - X) ^ 0 * P * X ^ j = X ^ j * P by ring]
      exact hpair j (by omega)
    · have hn : 0 < n := (hN (dk_iota_one hι1)).1
      have hev : P.eval 0 = 0 := by
        have := dk_col_apply_zero hN hι1 hn z
        rw [hzcol, Pi.zero_apply, hzP] at this
        exact (mul_eq_zero.mp this.symm).resolve_right (hT.dk_eta0_ne hN hι1 hn)
      obtain ⟨Q, hQ⟩ : X ∣ P := X_dvd_iff.mpr (by rw [coeff_zero_eq_eval_zero]; exact hev)
      by_cases hQ0 : Q = 0
      · rw [hQ, hQ0, mul_zero]
      have hdQ : Q.natDegree + 1 ≤ k := by
        have := hdeg
        rw [hQ, natDegree_X_mul hQ0] at this
        omega
      have : Q = 0 := by
        refine orthTo_eq_zero 1 0 (k - 1) (by omega) ((alg_orthTo_iff _ _ _).2 fun j hj => ?_)
        rw [show X ^ 1 * (1 - X) ^ 0 * Q * X ^ j = X ^ j * (X * Q) by ring, ← hQ]
        exact hpair j (by omega)
      exact absurd this hQ0
  funext j
  have := congrArg (fun P : K[X] => P.coeff (j : ℕ)) hP0
  simp only [hPdef, finsetSum_coeff, coeff_C_mul, coeff_X_pow, coeff_zero] at this
  rw [Finset.sum_eq_single j] at this
  · simpa using this
  · intro i _ hij
    have : ((j : ℕ) = (i : ℕ)) = False := by
      simp only [eq_iff_iff, iff_false]; exact fun h => hij (Fin.ext h.symm)
    simp [this]
  · intro h; exact absurd (Finset.mem_univ _) h

theorem dk_set_eq_range {T : DTab K n} (k : ℕ) :
    {x | ∃ i : ℕ, i ≤ k ∧ T.C ^ i *ᵥ T.η = x} =
      Set.range (fun i : Fin (k + 1) => T.C ^ (i : ℕ) *ᵥ T.η) := by
  ext x
  constructor
  · rintro ⟨i, hi, rfl⟩; exact ⟨⟨i, by omega⟩, rfl⟩
  · rintro ⟨i, rfl⟩; exact ⟨i, by have := i.isLt; omega, rfl⟩

/-- **`lem:sep` (a)** (TeX 158, 164): if `2k ≤ p - 1`, or `ι = 1` (normalized) and `2k ≤ p`, then
`dim E_k = k + 1 + d_k`. -/
theorem IsMinimal.finrank_E [CharZero K] {T : DTab K n} (hT : T.IsMinimal p)
    {k : ℕ} (hk : 2 * k + 1 ≤ p ∨ (T.iota = 1 ∧ T.Normalized ∧ 2 * k ≤ p)) :
    finrank K (T.E k) = k + 1 + finrank K (T.F k) := by
  rw [T.E_eq_F_sup, dk_set_eq_range, dk_finrank_sup_indep _ _ (fun α hα => hT.dk_indep (m := k + 1)
    (by rcases hk with hk | ⟨h1, hN, hk⟩
        · exact Or.inl ⟨rfl, hk⟩
        · exact Or.inr (Or.inr ⟨rfl, h1, hN, hk⟩)) α hα)]
  ring

/-- **`lem:sep` (b)** (TeX 159, 164): if `p = 2q`, then `dim E_q ≥ q + d_q`. -/
theorem IsMinimal.finrank_E_even [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q) : q + finrank K (T.F q) ≤ finrank K (T.E q) := by
  have hle : T.F q ⊔ Submodule.span K (Set.range (fun i : Fin q => T.C ^ (i : ℕ) *ᵥ T.η)) ≤
      T.E q := by
    refine sup_le (T.F_le_E q) ?_
    rw [Submodule.span_le]
    rintro _ ⟨i, rfl⟩
    exact Submodule.subset_span ⟨List.replicate i Letter.C,
      by simp only [List.length_replicate]; omega, by rw [word_replicate_C]⟩
  have := Submodule.finrank_mono hle
  rw [dk_finrank_sup_indep _ _ (fun α hα => hT.dk_indep (m := q)
    (Or.inr (Or.inl ⟨by omega, by omega⟩)) α hα)] at this
  omega

/-- **`lem:sep` (c)** (TeX 160, 164; `SP` `lem:end` (b)): if `ι = 1` (normalized) and
`2q ≤ p - 1`, a column `x ≠ 0` with `A x = 0`, `C x = x` is not in `E_q`, and `F̂_q`
annihilates it. -/
theorem IsMinimal.end_x [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    (hι : T.iota = 1) {q : ℕ} (hq : 2 * q + 1 ≤ p) {x : Fin n → K} (hx : x ≠ 0)
    (hA : T.A *ᵥ x = 0) (hC : T.C *ᵥ x = x) :
    x ∉ T.E q ∧ ∀ v ∈ T.Fhat q, v ⬝ᵥ x = 0 := by
  obtain ⟨hn, -, hc0⟩ := hN (dk_iota_one hι)
  have hword : ∀ w : Word, T.word w *ᵥ x = (if Letter.A ∈ w then (0 : K) else 1) • x := by
    intro w
    induction w with
    | nil => simp
    | cons Z w ih =>
      rw [word_cons, ← mulVec_mulVec, ih, mulVec_smul]
      cases Z with
      | A => simp [hA]
      | C => simp [hC]
  have hrp : ∀ (u : Word) (P : K[X]),
      (rpolyAux u P).eval 1 = (if Letter.A ∈ u then (0 : K) else 1) * P.eval 1 := by
    intro u
    induction u with
    | nil => intro P; simp
    | cons Z u ih =>
      intro P
      rw [rpolyAux_cons, ih]
      cases Z with
      | A =>
        simp only [letterStar, Jstar, eval_sub, eval_C, refl_eval_one_polyJ, sub_self, mul_zero]
        simp
      | C => simp [letterStar]
  have hrow : ∀ z : Word →₀ K, T.row z ⬝ᵥ x = (rowPoly z).eval 1 * (T.b ⬝ᵥ x) := by
    intro z
    induction z using Finsupp.induction_linear with
    | zero => simp
    | add f g hf hg => rw [map_add, add_dotProduct, hf, hg, map_add, eval_add, add_mul]
    | single u a =>
      rw [row_single, smul_dotProduct, rowPoly_single, eval_smul, ← dotProduct_mulVec, hword,
        dotProduct_smul, rpoly, hrp, eval_one, mul_one, smul_eq_mul, smul_eq_mul, smul_eq_mul]
      ring
  have hFh : ∀ v ∈ T.Fhat q, v ⬝ᵥ x = 0 := by
    intro v hv
    obtain ⟨v', hv', rfl⟩ := Submodule.mem_map.1 hv
    obtain ⟨y, hy, hy0, rfl⟩ := (T.refl.mem_F_iff).1 hv'
    rw [LinearEquiv.coe_coe, ← DTab.dk_row_reflExpr, hrow, rowPoly_reflExpr, hy0, zero_comp,
      eval_zero, zero_mul]
  refine ⟨fun hxE => ?_, hFh⟩
  have hbx : T.b ⬝ᵥ x ≠ 0 := by
    intro h
    apply hx
    refine hT.eq_zero_of_orth_rows fun w => ?_
    rw [← dotProduct_mulVec, hword, dotProduct_smul, h, smul_zero]
  obtain ⟨y, hy, rfl⟩ := (T.mem_E_iff).1 hxE
  have hpair : ∀ a, a ≤ q → ang (X ^ a * colPoly y) = T.b ⬝ᵥ T.col y := by
    intro a ha
    have h := DTab.dk_pair_col hT.1 (List.replicate a Letter.C) (l := q) (by simp; omega) hy
    rw [rpoly_replicate_C] at h
    rw [← h, ← dotProduct_mulVec, hword, if_neg (by simp), one_smul]
  have hx1 : T.col y ⟨0, hn⟩ = 0 := by
    have h := congrFun hC ⟨0, hn⟩
    rw [C_mulVec, hc0, zero_mul] at h
    exact h.symm
  have hP0 : (colPoly y).eval 0 = 0 := by
    have h := dk_col_apply_zero hN hι hn y
    rw [hx1] at h
    exact (mul_eq_zero.1 h.symm).resolve_right (hT.dk_eta0_ne hN hι hn)
  have hdeg := natDegree_colPoly_le hy
  obtain ⟨Q, hQ⟩ : X ∣ colPoly y :=
    Polynomial.X_dvd_iff.2 (by rwa [Polynomial.coeff_zero_eq_eval_zero])
  have hQ0 : Q = 0 := by
    by_contra hQne
    have hdQ : Q.natDegree + 1 ≤ q := by
      rw [hQ, Polynomial.natDegree_X_mul hQne] at hdeg; exact hdeg
    apply hQne
    refine orthTo_eq_zero 1 1 (q - 1) (by omega) ?_
    rw [alg_orthTo_iff]
    intro j hj
    rw [show (X ^ 1 * (1 - X) ^ 1) * Q * X ^ j = X ^ j * colPoly y - X ^ (j + 1) * colPoly y by
        rw [hQ]; ring,
      map_sub, hpair j (by omega), hpair (j + 1) (by omega), sub_self]
  apply hbx
  rw [← hpair 0 (Nat.zero_le _), hQ, hQ0, mul_zero, mul_zero, map_zero]

/-- **eq. `eq:odd`** (TeX 169–172): `n ≥ (q+1) + d_q + d̂_q + [ι = ι̂ = 1]` for `p = 2q + 1`. -/
theorem IsMinimal.count_odd [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    {q : ℕ} (hpq : p = 2 * q + 1) :
    q + 1 + finrank K (T.F q) + finrank K (T.Fhat q) +
      (if T.iota = 1 ∧ T.refl.iota = 1 then 1 else 0) ≤ n := by
  subst hpq
  have hE := hT.finrank_E (k := q) (Or.inl (by omega))
  have horthE : ∀ v ∈ T.Fhat q, ∀ x ∈ T.E q, v ⬝ᵥ x = 0 := fun v hv x hx =>
    hT.1.Fhat_orth_E (k := q) (l := q) (by omega) hv hx
  split_ifs with h
  · obtain ⟨h1, h2⟩ := h
    obtain ⟨x, hx0, hA, hC⟩ := (T.refl_hasFirstRow_iff).1 (dk_iota_one h2)
    obtain ⟨hnot, hFx⟩ := hT.end_x hN h1 (q := q) (by omega) hx0 hA hC
    have hor : ∀ v ∈ T.Fhat q, ∀ y ∈ T.E q ⊔ Submodule.span K {x}, v ⬝ᵥ y = 0 := by
      intro v hv y hy
      obtain ⟨e, he, z, hz, rfl⟩ := Submodule.mem_sup.1 hy
      obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hz
      rw [dotProduct_add, dotProduct_smul, horthE v hv e he, hFx v hv, smul_zero, add_zero]
    have h1' := finrank_add_finrank_le_of_orth _ _ hor
    rw [cnt_finrank_sup_span hnot] at h1'
    omega
  · have := finrank_add_finrank_le_of_orth _ _ horthE
    omega

/-- **eq. `eq:even`** (TeX 173–176): `n ≥ q + ι + d_q + d̂_{q-1}` for `p = 2q`, `q ≥ 1`. -/
theorem IsMinimal.count_even [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    {q : ℕ} (hpq : p = 2 * q) (hq : 1 ≤ q) :
    q + T.iota + finrank K (T.F q) + finrank K (T.Fhat (q - 1)) ≤ n := by
  subst hpq
  have hE : q + T.iota + finrank K (T.F q) ≤ finrank K (T.E q) := by
    rcases Nat.eq_zero_or_pos T.iota with h0 | h1
    · have := hT.finrank_E_even (q := q) rfl
      omega
    · have h1' : T.iota = 1 := by have := T.iota_le_one; omega
      have := hT.finrank_E (k := q) (Or.inr ⟨h1', hN, by omega⟩)
      omega
  have horthE : ∀ v ∈ T.Fhat (q - 1), ∀ x ∈ T.E q, v ⬝ᵥ x = 0 := fun v hv x hx =>
    hT.1.Fhat_orth_E (k := q - 1) (l := q) (by omega) hv hx
  have := finrank_add_finrank_le_of_orth _ _ horthE
  omega

/-- **`thm:low`, odd orders** (TeX 45–47, 180): `n ≥ 3q - 2` for `p = 2q + 1 ≥ 5`. -/
theorem IsMinimal.low_odd [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q + 1) (hq : 2 ≤ q) : 3 * q ≤ n + 2 := by
  obtain ⟨T', hT', hN, hι, hι', hF, hFh⟩ := hT.exists_normalized
  have hc := hT'.count_odd hN hpq
  rw [hF, hFh, hι, hι', finrank_Fhat] at hc
  have h1 := T.iota_le_one
  have h2 := T.refl.iota_le_one
  have hd := hT.F_ge (by omega) (k := q) (by omega) (by omega)
  have hdr := hT.refl.F_ge (by omega) (k := q) (by omega) (by omega)
  split_ifs at hc <;> omega

/-- **`thm:low`, even orders** (TeX 45–47, 180): `n ≥ 3q - 4` for `p = 2q ≥ 6`. -/
theorem IsMinimal.low_even [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) {q : ℕ}
    (hpq : p = 2 * q) (hq : 3 ≤ q) : 3 * q ≤ n + 4 := by
  obtain ⟨T', hT', hN, hι, -, hF, hFh⟩ := hT.exists_normalized
  have hc := hT'.count_even hN hpq (by omega)
  rw [hF, hFh, hι, finrank_Fhat] at hc
  have h2 := T.refl.iota_le_one
  have h1 := T.iota_le_one
  have hd := hT.F_ge (by omega) (k := q) (by omega) (by omega)
  have hdr := hT.refl.F_ge (by omega) (k := q - 1) (by omega) (by omega)
  omega

/-- **`thm:low`, orders 1 to 4** (TeX 45–47, 182): `n ≥ 1, 1, 2, 3`. -/
theorem IsMinimal.low_small [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp1 : 1 ≤ p)
    (hp4 : p ≤ 4) : (if p ≤ 2 then 1 else p - 1) ≤ n := by
  have hn : 0 < n := by
    rcases Nat.eq_zero_or_pos n with h | h
    · subst h
      have h0 := hT.1 [] (by simp; omega)
      simp [dotProduct] at h0
      exact absurd (by simpa using h0.symm) (base_gamma_ne_zero (K := K) [])
    · exact h
  obtain ⟨T', hT', hN, hι, -, hF, -⟩ := hT.exists_normalized
  have h1 := T.iota_le_one
  rcases (show p = 1 ∨ p = 2 ∨ p = 3 ∨ p = 4 by omega) with h | h | h | h
  · subst h; simp; omega
  · subst h; simp; omega
  · have hc := hT'.count_odd hN (q := 1) (by omega)
    subst h
    simp only [show ¬ (3 ≤ 2) by omega, if_false]
    split_ifs at hc <;> omega
  · have hc := hT'.count_even hN (q := 2) (by omega) (by omega)
    rw [hF, hι] at hc
    subst h
    simp only [show ¬ (4 ≤ 2) by omega, if_false]
    rcases Nat.eq_zero_or_pos T.iota with h0 | h0
    · have := hT.F_ge (by omega) (k := 2) (by omega) (by omega)
      omega
    · omega

end DTab

end RKShort

end
