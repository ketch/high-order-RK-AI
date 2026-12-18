import RKShort.Dirk.OneStep

/-!
# If the dimension grows by one (TeX 199–276) and growth by at least two (TeX 278–445)

Blueprint: `lean/notes/dirk/blueprint.md`, steps G–J. Helper prefix `dk_`.

Index conventions (0-based stages): the TeX's `m = ι + d_k` is the 1-based index of the last of
the first `d_k` relevant stages, so the TeX's stage `m + i` (`1 ≤ i ≤ 5`) is the index
`ι + d_k + (i - 1)`. The rows `r₁, …, r₅` of TeX 209–211 are `r 0, …, r 4`.

* `IsMinimal.onestep` (`lem:onestep`, TeX 201–206).
* `IsMinimal.exists_rows` (TeX 208–215).
* `IsMinimal.zero_rule` (`lem:zeros`, TeX 240–249).
* `IsMinimal.two` (`lem:two` (a), TeX 282–285), in dimension form.

The row-level lemmas `lem:rtwo`, `lem:step`, the cases `α = 0`, `ξ ≠ 0`, `ξ = 0` and `lem:two`
(b) are stated in the files of phase 2 (blueprint, steps H–J).
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K] {n : ℕ}

/-! ## Helpers for the rows -/

/-- If `V` has dimension `< m`, some nonzero row supported on the `m` indices `e j` annihilates
`V`. -/
theorem dk_exists_annih {m : ℕ} (V : Submodule K (Fin n → K)) (e : Fin m → Fin n)
    (he : Function.Injective e) (hm : finrank K V < m) :
    ∃ u : Fin n → K, u ≠ 0 ∧ (∀ i, i ∉ Set.range e → u i = 0) ∧ Annihilates u V := by
  classical
  have : Nonempty (Fin m) := ⟨⟨0, by omega⟩⟩
  by_contra hcon
  push_neg at hcon
  have hs := two_surj_of_rows V (fun i => i ∈ Set.range e) (fun u hu huV => by
    by_contra h0; exact (hcon u h0 hu) huV)
  let L : V →ₗ[K] (Fin m → K) :=
    { toFun := fun y j => (y : Fin n → K) (e j), map_add' := fun _ _ => rfl,
      map_smul' := fun _ _ => rfl }
  have hL : Function.Surjective L := by
    intro g
    obtain ⟨y, hy, hyg⟩ := hs (fun i => g (Function.invFun e i))
    refine ⟨⟨y, hy⟩, funext fun j => ?_⟩
    show y (e j) = g j
    rw [hyg (e j) ⟨j, rfl⟩, Function.leftInverse_invFun he j]
  have := LinearMap.finrank_range_le L
  rw [LinearMap.range_eq_top.mpr hL, finrank_top, Module.finrank_fin_fun] at this
  omega

/-- A row supported where `V` takes all values and annihilating `V` is zero. -/
theorem dk_annih_zero_of_surj (V : Submodule K (Fin n → K)) (P : Fin n → Prop)
    (hs : ∀ g : Fin n → K, ∃ y ∈ V, ∀ i, P i → y i = g i) {u : Fin n → K}
    (hu : ∀ i, ¬ P i → u i = 0) (huV : Annihilates u V) : u = 0 := by
  classical
  funext j
  by_cases hj : P j
  · obtain ⟨y, hy, hyg⟩ := hs (Pi.single j 1)
    have := huV y hy
    rw [dotProduct, Finset.sum_eq_single j] at this
    · rw [hyg j hj, Pi.single_eq_same, mul_one] at this; exact this
    · intro i _ hij
      by_cases hi : P i
      · rw [hyg i hi, Pi.single_eq_of_ne hij, mul_zero]
      · rw [hu i hi, zero_mul]
    · intro h; exact absurd (Finset.mem_univ _) h
  · exact hu j hj

theorem dk_surj_of_iso {s0 m : ℕ} {V : Submodule K (Fin n → K)} (h : RestrictsIso s0 m V) :
    ∀ g : Fin n → K, ∃ y ∈ V, ∀ i : Fin n, (s0 ≤ (i : ℕ) ∧ (i : ℕ) < s0 + m) → y i = g i :=
  fun g => by
    obtain ⟨y, ⟨hy, hyg⟩, -⟩ := h g
    exact ⟨y, hy, fun i hi => hyg i hi.1 hi.2⟩

namespace DTab

variable {n p : ℕ}

theorem dk_A_van {T : DTab K n} {t : ℕ} {y : Fin n → K} (hy : ∀ i : Fin n, (i : ℕ) < t → y i = 0)
    (i : Fin n) (hi : (i : ℕ) < t) : (T.A *ᵥ y) i = 0 := by
  simp only [mulVec, dotProduct]
  refine Finset.sum_eq_zero fun j _ => ?_
  rcases Nat.lt_or_ge (i : ℕ) j with h | h
  · rw [T.lowerTri i j (Fin.lt_def.mpr h), zero_mul]
  · rw [hy j (by omega), mul_zero]

theorem dk_C_van {T : DTab K n} {t : ℕ} {y : Fin n → K} (hy : ∀ i : Fin n, (i : ℕ) < t → y i = 0)
    (i : Fin n) (hi : (i : ℕ) < t) : (T.C *ᵥ y) i = 0 := by
  rw [T.C_mulVec, hy i hi, mul_zero]

/-- `(A y)_i = a_ii y_i` if `y` vanishes before `i`. -/
theorem dk_A_first {T : DTab K n} {y : Fin n → K} {i : Fin n}
    (hy : ∀ j : Fin n, (j : ℕ) < i → y j = 0) : (T.A *ᵥ y) i = T.A i i * y i := by
  simp only [mulVec, dotProduct]
  rw [Finset.sum_eq_single i]
  · intro j _ hj
    rcases Nat.lt_or_ge (j : ℕ) i with h | h
    · rw [hy j h, mul_zero]
    · rw [T.lowerTri i j (Fin.lt_def.mpr (by have : (j : ℕ) ≠ i := fun e => hj (Fin.ext e); omega)),
        zero_mul]
  · intro h; exact absurd (Finset.mem_univ _) h

/-- `n ≥ d_{k+1} + 5` (TeX 213): the columns `C^i η`, `i ≤ 4`, are independent modulo
`F_{k+1}`. -/
theorem IsMinimal.dk_n_ge [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp : 9 ≤ p) {k : ℕ}
    (hk2 : k + 6 ≤ p) : finrank K (T.F (k + 1)) + 5 ≤ n := by
  set k' := max (k + 1) 4 with hk'
  have hind : ∀ α : Fin 5 → K, ∑ i, α i • (T.C ^ (i : ℕ) *ᵥ T.η) ∈ T.F (k + 1) → α = 0 :=
    fun α hα => hT.dk_indep (k := k') (m := 5) (Or.inr (Or.inl ⟨by omega, by omega⟩)) α
      (T.F_mono (by omega) hα)
  have := dk_finrank_sup_indep _ _ hind
  have hle := Submodule.finrank_le (T.F (k + 1) ⊔
    Submodule.span K (Set.range fun i : Fin 5 => T.C ^ (i : ℕ) *ᵥ T.η))
  rw [this, Module.finrank_fin_fun] at hle
  exact hle

end DTab

namespace DTab

variable {n p : ℕ}

/-- **`lem:onestep`** (TeX 201–206): if `ι + 2 ≤ k ≤ p - 2`, `F_k ≠ 0` and `d_{k+1} = d_k + 1`,
then `F_k` restricts injectively to the first `d_k` relevant stages and `F_{k+1}` to the first
`d_k + 1` relevant stages (injective restriction between spaces of equal dimension is the TeX's
"isomorphically"). -/
theorem IsMinimal.onestep [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    {k : ℕ} (hk1 : T.iota + 2 ≤ k) (hk2 : k + 2 ≤ p) (hF : T.F k ≠ ⊥)
    (hd : finrank K (T.F (k + 1)) = finrank K (T.F k) + 1) :
    (∀ y ∈ T.F k, (∀ i : Fin n, T.iota ≤ (i : ℕ) → (i : ℕ) < T.iota + finrank K (T.F k) →
        y i = 0) → y = 0) ∧
    (∀ y ∈ T.F (k + 1), (∀ i : Fin n, T.iota ≤ (i : ℕ) →
        (i : ℕ) < T.iota + finrank K (T.F k) + 1 → y i = 0) → y = 0) := by
  obtain ⟨h1, h2, -⟩ := hT.dk_onestep hN hk1 (by omega) hd
  exact ⟨fun y hy h0 => two_restrictsIso_eq_zero h1 hy h0,
    fun y hy h0 => two_restrictsIso_eq_zero h2 hy h0⟩

/-- **The rows `r₁, …, r₅`** (TeX 208–215): under the hypotheses of Section 4 (`p ≥ 9`,
`ι + 2 ≤ k ≤ p - 6`, `F_k ≠ 0`, `d_{k+1} = d_k + 1`) there are at least `ι + d_k + 5` stages, and
rows `r i` (`i < 5`) on the relevant stages that end at index `ι + d_k + i`, with `r 0`
orthogonal to `F_k` and `r 1, …, r 4` orthogonal to `F_{k+1}`. -/
theorem IsMinimal.exists_rows [CharZero K] {T : DTab K n} (hT : T.IsMinimal p)
    (hN : T.Normalized) (hp : 9 ≤ p) {k : ℕ} (hk1 : T.iota + 2 ≤ k) (hk2 : k + 6 ≤ p)
    (hF : T.F k ≠ ⊥) (hd : finrank K (T.F (k + 1)) = finrank K (T.F k) + 1) :
    T.iota + finrank K (T.F k) + 5 ≤ n ∧ ∃ r : Fin 5 → Fin n → K,
      (∀ i : Fin 5, ∀ j : Fin n, T.iota + finrank K (T.F k) + (i : ℕ) < j → r i j = 0) ∧
      (∀ i : Fin 5, ∃ j : Fin n, (j : ℕ) = T.iota + finrank K (T.F k) + i ∧ r i j ≠ 0) ∧
      (∀ i : Fin 5, T.Relevant (r i)) ∧
      (∀ x ∈ T.F k, r 0 ⬝ᵥ x = 0) ∧
      (∀ i : Fin 5, 1 ≤ (i : ℕ) → ∀ x ∈ T.F (k + 1), r i ⬝ᵥ x = 0) := by
  classical
  obtain ⟨h1, h2, -⟩ := hT.dk_onestep hN hk1 (by omega) hd
  set d := finrank K (T.F k) with hdd
  have hn := hT.dk_n_ge hp hk2
  rw [hd] at hn
  have hι := T.iota_le_one
  refine ⟨by omega, ?_⟩
  have hrow : ∀ i : Fin 5, ∃ u : Fin n → K,
      (∀ j : Fin n, T.iota + d + (i : ℕ) < j → u j = 0) ∧
      (∃ j : Fin n, (j : ℕ) = T.iota + d + i ∧ u j ≠ 0) ∧ T.Relevant u ∧
      ((i : ℕ) = 0 → ∀ x ∈ T.F k, u ⬝ᵥ x = 0) ∧
      (1 ≤ (i : ℕ) → ∀ x ∈ T.F (k + 1), u ⬝ᵥ x = 0) := by
    intro i
    rcases Nat.eq_zero_or_pos (i : ℕ) with hi0 | hi1
    · -- `r₁`: supported on `ι, …, ι + d`, orthogonal to `F_k`
      let e : Fin (d + 1) → Fin n := fun j => ⟨T.iota + j, by have := j.isLt; omega⟩
      have he : Function.Injective e := fun a b h => Fin.ext (by
        have := congrArg Fin.val h; simp [e] at this; omega)
      obtain ⟨u, hu0, hsupp, hann⟩ := dk_exists_annih (T.F k) e he (by omega)
      have hsupp' : ∀ j : Fin n, ¬ (T.iota ≤ (j : ℕ) ∧ (j : ℕ) ≤ T.iota + d) → u j = 0 :=
        fun j hj => hsupp j (fun ⟨a, ha⟩ => hj (by rw [← ha]; simp [e]; omega))
      refine ⟨u, fun j hj => hsupp' j (by omega), ?_, fun j hj => hsupp' j (by omega),
        fun _ => hann, fun h => absurd h (by omega)⟩
      by_contra hne
      push_neg at hne
      exact hu0 (dk_annih_zero_of_surj (T.F k) _ (dk_surj_of_iso h1) (fun j hj => by
        by_cases hj' : (j : ℕ) = T.iota + d
        · exact hne j (by rw [hj', hi0]; rfl)
        · exact hsupp' j (by omega)) hann)
    · -- `r_{i+1}`, `i ≥ 1`: supported on `ι, …, ι + d` and `ι + d + i`, orthogonal to `F_{k+1}`
      let e : Fin (d + 2) → Fin n := fun j =>
        if h : (j : ℕ) ≤ d then ⟨T.iota + j, by omega⟩
        else ⟨T.iota + d + i, by have := i.isLt; omega⟩
      have he : Function.Injective e := by
        intro a b h
        have := congrArg Fin.val h
        apply Fin.ext
        simp only [e] at this
        have ha := a.isLt
        have hb := b.isLt
        split_ifs at this <;> simp at this <;> omega
      obtain ⟨u, hu0, hsupp, hann⟩ := dk_exists_annih (T.F (k + 1)) e he (by omega)
      have hsupp' : ∀ j : Fin n, ¬ ((T.iota ≤ (j : ℕ) ∧ (j : ℕ) ≤ T.iota + d) ∨
          (j : ℕ) = T.iota + d + i) → u j = 0 := by
        intro j hj
        refine hsupp j (fun ⟨a, ha⟩ => hj ?_)
        rw [← ha]
        simp only [e]
        split_ifs with h
        · left; simp; omega
        · right; simp
      refine ⟨u, fun j hj => hsupp' j (by omega), ?_, fun j hj => hsupp' j (by omega),
        fun h => absurd h (by omega), fun _ => hann⟩
      by_contra hne
      push_neg at hne
      exact hu0 (dk_annih_zero_of_surj (T.F (k + 1)) _ (dk_surj_of_iso h2) (fun j hj => by
        by_cases hj' : (j : ℕ) = T.iota + d + i
        · exact hne j hj'
        · exact hsupp' j (by omega)) hann)
  choose r hr using hrow
  exact ⟨r, fun i => (hr i).1, fun i => (hr i).2.1, fun i => (hr i).2.2.1,
    (hr 0).2.2.2.1 rfl, fun i hi => (hr i).2.2.2.2 hi⟩

/-- **`lem:zeros`, the zero rule** (TeX 240–249): for a row `r₁` as in `exists_rows`, no three
consecutive moments `r₁ C^l η`, `ι ≤ l`, `l + 2 ≤ k`, vanish. -/
theorem IsMinimal.zero_rule [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hN : T.Normalized)
    (hp : 9 ≤ p) {k : ℕ} (hk1 : T.iota + 2 ≤ k) (hk2 : k + 6 ≤ p) (hF : T.F k ≠ ⊥)
    (hd : finrank K (T.F (k + 1)) = finrank K (T.F k) + 1) {r₁ : Fin n → K}
    (hend : ∀ j : Fin n, T.iota + finrank K (T.F k) < j → r₁ j = 0)
    (hne : ∃ j : Fin n, (j : ℕ) = T.iota + finrank K (T.F k) ∧ r₁ j ≠ 0)
    (horth : ∀ x ∈ T.F k, r₁ ⬝ᵥ x = 0) {l : ℕ} (hl : T.iota ≤ l) (hlk : l + 2 ≤ k) :
    ¬ (r₁ ⬝ᵥ (T.C ^ l *ᵥ T.η) = 0 ∧ r₁ ⬝ᵥ (T.C ^ (l + 1) *ᵥ T.η) = 0 ∧
      r₁ ⬝ᵥ (T.C ^ (l + 2) *ᵥ T.η) = 0) := by
  classical
  rintro ⟨ha0, ha1, ha2⟩
  obtain ⟨h1, h2, -⟩ := hT.dk_onestep hN hk1 (by omega) hd
  set d := finrank K (T.F k) with hdd
  have hinj2 := fun y hy h0 => two_restrictsIso_eq_zero h2 (y := y) hy h0
  obtain ⟨j0, hj0, hrj0⟩ := hne
  choose f hf hfg using fun l' : ℕ => dk_surj_of_iso h1 (T.C ^ l' *ᵥ T.η)
  set y : ℕ → Fin n → K := fun l' => T.C ^ l' *ᵥ T.η - f l' with hydef
  have hpowv : ∀ l', T.iota ≤ l' → ∀ i : Fin n, (i : ℕ) < T.iota → (T.C ^ l' *ᵥ T.η) i = 0 := by
    intro l' hl' i hi
    cases l' with
    | zero => omega
    | succ l' => rw [pow_succ', ← mulVec_mulVec]; exact dk_vanish_C hN _ i hi
  -- `y_l'` vanishes before `ι + d`
  have hyv : ∀ l', T.iota ≤ l' → ∀ i : Fin n, (i : ℕ) < T.iota + d → y l' i = 0 := by
    intro l' hl' i hi
    simp only [hydef, Pi.sub_apply]
    by_cases h : T.iota ≤ (i : ℕ)
    · rw [hfg l' i ⟨h, hi⟩, sub_self]
    · rw [hpowv l' hl' i (by omega), dk_F_irrel hN (hf l') i (by omega), sub_self]
  -- if `a_l' = 0`, `y_l'` vanishes also at `ι + d`
  have hyv' : ∀ l', T.iota ≤ l' → r₁ ⬝ᵥ (T.C ^ l' *ᵥ T.η) = 0 →
      ∀ i : Fin n, (i : ℕ) < T.iota + d + 1 → y l' i = 0 := by
    intro l' hl' ha i hi
    rcases Nat.lt_or_ge (i : ℕ) (T.iota + d) with h | h
    · exact hyv l' hl' i h
    have hi' : i = j0 := Fin.ext (by omega)
    subst hi'
    have hdot : r₁ ⬝ᵥ y l' = 0 := by
      simp only [hydef]
      rw [dotProduct_sub, ha, horth _ (hf l'), sub_zero]
    rw [dotProduct, Finset.sum_eq_single i] at hdot
    · exact (mul_eq_zero.mp hdot).resolve_left hrj0
    · intro j _ hj
      rcases Nat.lt_or_ge (j : ℕ) (T.iota + d) with h' | h'
      · rw [hyv l' hl' j h', mul_zero]
      · rw [hend j (by have : (j : ℕ) ≠ i := fun e => hj (Fin.ext e); omega), zero_mul]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hv0 := hyv' l hl ha0
  have hv1 := hyv' (l + 1) (by omega) ha1
  have hv2 := hyv' (l + 2) (by omega) ha2
  have hfk1 : ∀ l', f l' ∈ T.F (k + 1) := fun l' => T.F_mono (Nat.le_succ k) (hf l')
  have hzero : ∀ c ∈ T.F (k + 1), (∀ i : Fin n, (i : ℕ) < T.iota + d + 1 → c i = 0) → c = 0 :=
    fun c hc h0 => hinj2 c hc (fun i _ hi => h0 i hi)
  -- the four columns of TeX 245–247
  have e1 : T.C *ᵥ y l = y (l + 1) := by
    have := hzero (T.C *ᵥ y l - y (l + 1)) (by
      simp only [hydef, mulVec_sub, mulVec_mulVec, ← pow_succ']
      rw [show T.C ^ (l + 1) *ᵥ T.η - T.C *ᵥ f l - (T.C ^ (l + 1) *ᵥ T.η - f (l + 1)) =
        f (l + 1) - T.C *ᵥ f l by abel]
      exact sub_mem (hfk1 _) (T.C_mulVec_mem_F (hf l)))
      (fun i hi => by rw [Pi.sub_apply, dk_C_van hv0 i hi, hv1 i hi, sub_zero])
    exact sub_eq_zero.mp this
  have e2 : T.C *ᵥ y (l + 1) = y (l + 2) := by
    have := hzero (T.C *ᵥ y (l + 1) - y (l + 2)) (by
      simp only [hydef, mulVec_sub, mulVec_mulVec, ← pow_succ']
      rw [show T.C ^ (l + 1 + 1) *ᵥ T.η - T.C *ᵥ f (l + 1) - (T.C ^ (l + 2) *ᵥ T.η - f (l + 2)) =
        f (l + 2) - T.C *ᵥ f (l + 1) by abel]
      exact sub_mem (hfk1 _) (T.C_mulVec_mem_F (hf (l + 1))))
      (fun i hi => by rw [Pi.sub_apply, dk_C_van hv1 i hi, hv2 i hi, sub_zero])
    exact sub_eq_zero.mp this
  have e3 : ((l : K) + 2) • (T.A *ᵥ y (l + 1)) = y (l + 2) := by
    have hres := T.F_mono (show l + 1 + 1 ≤ k + 1 by omega) (T.resid_mem_F (l + 1))
    have := hzero (((l : K) + 2) • (T.A *ᵥ y (l + 1)) - y (l + 2)) (by
      simp only [hydef, mulVec_sub, smul_sub]
      push_cast at hres
      rw [show ((l : K) + 2) • (T.A *ᵥ (T.C ^ (l + 1) *ᵥ T.η)) - ((l : K) + 2) • (T.A *ᵥ f (l + 1)) -
          (T.C ^ (l + 2) *ᵥ T.η - f (l + 2)) =
          (((l : K) + 1 + 1) • (T.A *ᵥ (T.C ^ (l + 1) *ᵥ T.η)) - T.C ^ (l + 1 + 1) *ᵥ T.η) -
          ((l : K) + 2) • (T.A *ᵥ f (l + 1)) + f (l + 2) by
        rw [show (l : K) + 1 + 1 = (l : K) + 2 by ring]; abel]
      exact add_mem (sub_mem hres (Submodule.smul_mem _ _ (T.A_mulVec_mem_F (hf (l + 1)))))
        (hfk1 _))
      (fun i hi => by rw [Pi.sub_apply, Pi.smul_apply, dk_A_van hv1 i hi, hv2 i hi]; simp)
    exact sub_eq_zero.mp this
  have e4 : ((l : K) + 3) • (T.A *ᵥ y (l + 2)) = T.C *ᵥ y (l + 2) := by
    have hres := T.F_mono (show l + 2 + 1 ≤ k + 1 by omega) (T.resid_mem_F (l + 2))
    have := hzero (((l : K) + 3) • (T.A *ᵥ y (l + 2)) - T.C *ᵥ y (l + 2)) (by
      simp only [hydef, mulVec_sub, smul_sub]
      rw [mulVec_mulVec T.η T.C (T.C ^ (l + 2)), ← pow_succ']
      push_cast at hres
      rw [show ((l : K) + 3) • (T.A *ᵥ (T.C ^ (l + 2) *ᵥ T.η)) - ((l : K) + 3) • (T.A *ᵥ f (l + 2)) -
          (T.C ^ (l + 2 + 1) *ᵥ T.η - T.C *ᵥ f (l + 2)) =
          (((l : K) + 2 + 1) • (T.A *ᵥ (T.C ^ (l + 2) *ᵥ T.η)) - T.C ^ (l + 2 + 1) *ᵥ T.η) -
          ((l : K) + 3) • (T.A *ᵥ f (l + 2)) + T.C *ᵥ f (l + 2) by
        rw [show (l : K) + 2 + 1 = (l : K) + 3 by ring]; abel]
      exact add_mem (sub_mem hres (Submodule.smul_mem _ _ (T.A_mulVec_mem_F (hf (l + 2)))))
        (T.C_mulVec_mem_F (hf (l + 2))))
      (fun i hi => by
        rw [Pi.sub_apply, Pi.smul_apply, dk_A_van hv2 i hi, dk_C_van hv2 i hi]; simp)
    exact sub_eq_zero.mp this
  -- `y_{l+1} ≠ 0`
  have hy1 : y (l + 1) ≠ 0 := by
    intro h0
    have hcol : T.col (Finsupp.single (List.replicate (l + 1) Letter.C) 1 -
        Classical.choose ((T.mem_F_iff).1 (hf (l + 1)))) = 0 := by
      obtain ⟨-, -, hc⟩ := Classical.choose_spec ((T.mem_F_iff).1 (hf (l + 1)))
      rw [map_sub, hc, col_single, one_smul, word_replicate_C]
      simpa [hydef] using h0
    obtain ⟨hzm, hz0, -⟩ := Classical.choose_spec ((T.mem_F_iff).1 (hf (l + 1)))
    refine hT.1.not_monomial (k := k) (l := l + 1) (by omega) (by omega)
      (sub_mem (single_mem_exprLE (by simp; omega) 1) hzm) hcol ?_
    rw [map_sub, hz0, sub_zero, colPoly_single, one_smul, wpoly_replicate_C_one]
  -- the first nonzero entry of `y_{l+1}`
  have hsupp : (Finset.univ.filter fun i => y (l + 1) i ≠ 0).Nonempty := by
    obtain ⟨i, hi⟩ := Function.ne_iff.mp hy1
    exact ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hi⟩⟩
  set i := (Finset.univ.filter fun i => y (l + 1) i ≠ 0).min' hsupp
  have hyi : y (l + 1) i ≠ 0 := (Finset.mem_filter.mp (Finset.min'_mem _ hsupp)).2
  have hbefore : ∀ j : Fin n, (j : ℕ) < i → y (l + 1) j = 0 := by
    intro j hj
    by_contra h
    exact absurd (Finset.min'_le _ j (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩))
      (not_le.mpr (Fin.lt_def.mpr hj))
  have hbefore2 : ∀ j : Fin n, (j : ℕ) < i → y (l + 2) j = 0 := by
    intro j hj; rw [← e2, T.C_mulVec, hbefore j hj, mul_zero]
  have hci : T.c i ≠ 0 := by
    intro h
    apply hyi
    rw [← e1, T.C_mulVec, h, zero_mul]
  have hy2i : y (l + 2) i = T.c i * y (l + 1) i := by rw [← e2, T.C_mulVec]
  have hy2i' : y (l + 2) i ≠ 0 := by rw [hy2i]; exact mul_ne_zero hci hyi
  -- `c_i = (l+2) a_ii` and `c_i = (l+3) a_ii`
  have f1 : T.c i = ((l : K) + 2) * T.A i i := by
    have := congrFun e3 i
    rw [Pi.smul_apply, dk_A_first hbefore, hy2i, smul_eq_mul] at this
    exact (mul_right_cancel₀ hyi (by rw [← this]; ring)).symm
  have f2 : T.c i = ((l : K) + 3) * T.A i i := by
    have := congrFun e4 i
    rw [Pi.smul_apply, dk_A_first hbefore2, T.C_mulVec, smul_eq_mul] at this
    exact (mul_right_cancel₀ hy2i' (by rw [← this]; ring)).symm
  have : T.A i i = 0 := by linear_combination f1 - f2
  exact hci (by rw [f1, this, mul_zero])

/-- **`lem:two` (a)** (TeX 282–285, 296, 441–442), dimension form: if `p ≥ 12` and
`6 + ι ≤ k ≤ p - 6`, then `d_{k+1} ≥ d_k + 2`. -/
theorem IsMinimal.two [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp : 12 ≤ p) {k : ℕ}
    (hk1 : T.iota + 6 ≤ k) (hk2 : k + 6 ≤ p) :
    finrank K (T.F k) + 2 ≤ finrank K (T.F (k + 1)) := by
  sorry

end DTab

end RKShort

end
