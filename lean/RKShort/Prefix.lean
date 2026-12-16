import RKShort.Minimal
import RKShort.Pair
import RKShort.Support

/-!
# `lem:prefix` (TeX 627–661)

`writeup/proof/short_proofs.tex`, Section "The first five stages", `lem:prefix` and its proof.

Stages are numbered as in the TeX, from 1 (`SupportedOn v a b`, `RKShort/Support.lean`): TeX stage
`i` is the index `⟨i - 1, _⟩ : Fin n`. A row "on `H`" (TeX 630) is a row with first entry zero; a
product such as `u A` taken on `H` is `restrH (u ᵥ* T.A)`.

Hypotheses. All statements are about a minimal generalized tableau (`T.IsMinimal p`, any `p`); the
proof uses from minimality only `η₁ ≠ 0`, `c₁ = 0` and `cor:common-eigenvectors`. `[CharZero K]` is
used once, to divide by `2` in `2 A C η - C² η ∈ F₂` (TeX 645). The TeX's range `1 ≤ r ≤ n` is not
needed: for `r = 0, 1` the statements are trivial, and for `r > n` they follow from the case
`r = n` (`F_n ≤ F_r`) or, in `prefix_col_eq_zero`, from `x₁ = 0` for `x ∈ F_r`.

Helper lemmas carry the prefix `pre_`.
-/

open Matrix Module

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-- For a column `y` with first entry zero, `restrH v ⬝ᵥ y = v ⬝ᵥ y`. -/
theorem pre_dot_restrH (hn : 0 < n) (v y : Fin n → K) (hy : y ⟨0, hn⟩ = 0) :
    restrH v ⬝ᵥ y = v ⬝ᵥ y := by
  simp only [dotProduct, restrH]
  refine Finset.sum_congr rfl fun i _ => ?_
  split_ifs with h
  · rw [show i = ⟨0, hn⟩ from Fin.ext h, hy]; simp
  · rfl

/-- `restrH v = v` when the first entry of `v` is zero. -/
theorem pre_restrH_eq (hn : 0 < n) {v : Fin n → K} (hv : v ⟨0, hn⟩ = 0) : restrH v = v := by
  funext i
  unfold restrH
  split_ifs with h
  · rw [show i = ⟨0, hn⟩ from Fin.ext h, hv]
  · rfl

/-- A row that vanishes on `H` and on a column `η` with `η₁ ≠ 0` is zero. -/
theorem pre_eq_zero_of_restrH (hn : 0 < n) {v η : Fin n → K} (hη : η ⟨0, hn⟩ ≠ 0)
    (hv : restrH v = 0) (hvη : v ⬝ᵥ η = 0) : v = 0 := by
  have hoff : ∀ i : Fin n, i ≠ ⟨0, hn⟩ → v i = 0 := fun i hi => by
    have := congrFun hv i
    simp only [restrH, Pi.zero_apply] at this
    rwa [ite_eq_right (fun h => hi (Fin.ext h))] at this
  have h0 : v ⟨0, hn⟩ = 0 := by
    have e : v ⬝ᵥ η = v ⟨0, hn⟩ * η ⟨0, hn⟩ := by
      rw [dotProduct]
      exact Finset.sum_eq_single _ (fun i _ hi => by rw [hoff i hi, zero_mul])
        (fun h => absurd (Finset.mem_univ _) h)
    rw [e] at hvη
    exact (mul_eq_zero.mp hvη).resolve_right hη
  funext i
  by_cases hi : i = ⟨0, hn⟩
  · rw [hi, h0]; rfl
  · exact hoff i hi

/-- **First paragraph of the proof of `lem:prefix`** (TeX 642–650; used again in `lem:opening`,
Step 2, TeX 703–705). A row `u` on `H` (first entry zero) that annihilates `F₂` and satisfies
`u A = 0` and `u C = λ u` on `H` is zero.

Hypotheses: `T` minimal of any order (the proof uses `η₁ ≠ 0`, `c₁ = 0` and
`cor:common-eigenvectors`); `[CharZero K]` to divide by `2` in `μ₂ η = A C η - ½ C² η`. -/
theorem IsMinimal.prefix_eigen [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    {u : Fin n → K} {lam : K} (hu : SupportedOn u 2 n) (hF : Annihilates u (T.F 2))
    (hA : restrH (u ᵥ* T.A) = 0) (hC : restrH (u ᵥ* T.C) = lam • u) : u = 0 := by
  rcases Nat.eq_zero_or_pos n with hn | hn
  · subst hn; funext i; exact i.elim0
  have hη := hT.eta_first_ne hn
  have hc := hT.c_first hn
  have hu0 : u ⟨0, hn⟩ = 0 := hu _ (by show ¬ (2 ≤ 0 + 1 ∧ _); omega)
  rw [pre_restrH_eq hn (v := u ᵥ* T.C) (by rw [T.vecMul_C, hu0, zero_mul])] at hC
  have hCη0 : (T.C *ᵥ T.η) ⟨0, hn⟩ = 0 := by rw [T.C_mulVec, hc, zero_mul]
  have hACη : u ⬝ᵥ (T.A *ᵥ (T.C *ᵥ T.η)) = 0 := by
    rw [dotProduct_mulVec, ← pre_dot_restrH hn _ _ hCη0, hA, zero_dotProduct]
  have hmu : T.mu 2 *ᵥ T.η ∈ T.F 2 :=
    Submodule.subset_span ⟨[], 2, le_rfl, by simp, by rw [word_nil, Matrix.one_mul]⟩
  have e2 : T.mu 2 *ᵥ T.η =
      T.A *ᵥ (T.C *ᵥ T.η) - (1 / (2 : K)) • (T.C *ᵥ (T.C *ᵥ T.η)) := by
    simp only [GTab.mu, show (2 : ℕ) - 1 = 1 from rfl, pow_one, sub_mulVec, smul_mulVec,
      pow_two, ← mulVec_mulVec, Nat.cast_ofNat]
  have e1 := hF _ hmu
  rw [e2, dotProduct_sub, dotProduct_smul, hACη, smul_eq_mul, dotProduct_mulVec u T.C, hC,
    smul_dotProduct, smul_eq_mul] at e1
  have hCη : u ⬝ᵥ (T.C *ᵥ T.η) = 0 := by
    rcases eq_or_ne lam 0 with h | h
    · rw [dotProduct_mulVec, hC, h, zero_smul, zero_dotProduct]
    · have e3 : lam * (u ⬝ᵥ (T.C *ᵥ T.η)) = 0 := by linear_combination -2 * e1
      exact (mul_eq_zero.mp e3).resolve_left h
  -- the extension `u'` of `u` with `u' η = 0`
  set u' : Fin n → K := u - ((u ⬝ᵥ T.η) / T.η ⟨0, hn⟩) • Pi.single ⟨0, hn⟩ 1 with hu'
  have hu'η : u' ⬝ᵥ T.η = 0 := by
    rw [hu', sub_dotProduct, smul_dotProduct, single_dotProduct, one_mul, smul_eq_mul,
      div_mul_cancel₀ _ hη, sub_self]
  have hu'off : ∀ i : Fin n, i ≠ ⟨0, hn⟩ → u' i = u i := fun i hi => by
    rw [hu', Pi.sub_apply, Pi.smul_apply, Pi.single_eq_of_ne hi, smul_zero, sub_zero]
  have hu'C : u' ⬝ᵥ (T.C *ᵥ T.η) = 0 := by
    rw [hu', sub_dotProduct, smul_dotProduct, single_dotProduct, hCη0, mul_zero, smul_zero,
      sub_zero, hCη]
  have hrow : (Pi.single ⟨0, hn⟩ (1 : K)) ᵥ* T.A = 0 := by
    funext j
    simp only [vecMul, single_dotProduct, one_mul, Pi.zero_apply]
    exact T.strictLower _ _ (Fin.le_iff_val_le_val.mpr (Nat.zero_le _))
  have hu'A : u' ᵥ* T.A = 0 := by
    have e : u' ᵥ* T.A = u ᵥ* T.A := by
      rw [hu', sub_vecMul, smul_vecMul, hrow, smul_zero, sub_zero]
    refine pre_eq_zero_of_restrH hn hη (by rw [e]; exact hA) ?_
    rw [← dotProduct_mulVec, T.A_mulVec_eta, hu'C]
  have hu'Cl : u' ᵥ* T.C = lam • u' := by
    refine sub_eq_zero.mp (pre_eq_zero_of_restrH hn hη ?_ ?_)
    · funext i
      simp only [restrH, Pi.zero_apply]
      split_ifs with h
      · rfl
      · have hi : i ≠ ⟨0, hn⟩ := fun e => h (congrArg Fin.val e)
        have := congrFun hC i
        rw [T.vecMul_C, Pi.smul_apply] at this
        rw [Pi.sub_apply, T.vecMul_C, Pi.smul_apply, hu'off i hi, this, sub_self]
    · rw [sub_dotProduct, ← dotProduct_mulVec, hu'C, smul_dotProduct, hu'η, smul_zero, sub_zero]
  have hu'0 := hT.row_eigen_eq_zero hu'A hu'Cl hu'η
  funext i
  by_cases hi : i = ⟨0, hn⟩
  · rw [hi, hu0]; rfl
  · rw [← hu'off i hi, hu'0]

/-- `lem:prefix`, first assertion, for `r ≤ n` (induction on `r`, TeX 652–656). -/
theorem pre_eq_zero_le [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) :
    ∀ r : ℕ, r ≤ n → ∀ u : Fin n → K, SupportedOn u 2 r → Annihilates u (T.F r) → u = 0 := by
  intro r
  induction r with
  | zero =>
    intro _ u hu _
    funext i
    exact hu i (by omega)
  | succ r ih =>
    intro hrn u hu hF
    rcases Nat.eq_zero_or_pos r with hr0 | hr0
    · subst hr0
      funext i
      exact hu i (by omega)
    have hn : 0 < n := by omega
    have hc := hT.c_first hn
    set k : Fin n := ⟨r, by omega⟩ with hk
    -- `u A` on `H`
    have h1 : restrH (u ᵥ* T.A) = 0 := by
      refine ih (by omega) _ ?_ ?_
      · intro i hi
        unfold restrH
        split_ifs with h
        · rfl
        · simp only [vecMul, dotProduct]
          refine Finset.sum_eq_zero fun j _ => ?_
          rcases le_or_gt j i with hji | hji
          · rw [T.strictLower _ _ hji, mul_zero]
          · have := Fin.lt_def.mp hji
            rw [hu j (by omega), zero_mul]
      · intro x hx
        have hx0 := T.F_apply_zero hn hc hx
        rw [pre_dot_restrH hn _ _ hx0, ← dotProduct_mulVec]
        exact hF _ (T.A_mulVec_mem_F hx)
    -- `u (C - c_{r+1})` on `H`
    have h2 : restrH (u ᵥ* T.C) - T.c k • u = 0 := by
      refine ih (by omega) _ ?_ ?_
      · intro i hi
        simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, restrH]
        split_ifs with h
        · rw [hu i (by omega), mul_zero, sub_zero]
        · rw [T.vecMul_C]
          by_cases h' : (i : ℕ) = r
          · rw [show i = k from Fin.ext h']; ring
          · rw [hu i (by omega)]; ring
      · intro x hx
        have hx0 := T.F_apply_zero hn hc hx
        rw [sub_dotProduct, pre_dot_restrH hn _ _ hx0, ← dotProduct_mulVec, smul_dotProduct,
          hF _ (T.C_mulVec_mem_F hx), hF _ (T.pair_F_mono (Nat.le_succ r) hx), smul_zero,
          sub_zero]
    exact hT.prefix_eigen (fun i hi => hu i (by have := i.isLt; omega))
      (fun x hx => hF x (T.pair_F_mono (by omega) hx)) h1 (sub_eq_zero.mp h2)

/-- **`lem:prefix`, first assertion** (TeX 639): a row supported on stages `2, …, r` that
annihilates `F_r` is zero.

The TeX assumes `1 ≤ r ≤ n`; neither bound is needed (for `r ≤ 1` the row is zero by its support,
for `r > n` apply the case `r = n`, since `F_n ≤ F_r`). -/
theorem IsMinimal.prefix_eq_zero [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {r : ℕ}
    {u : Fin n → K} (hu : SupportedOn u 2 r) (hF : Annihilates u (T.F r)) : u = 0 := by
  by_cases hrn : r ≤ n
  · exact pre_eq_zero_le hT r hrn u hu hF
  · exact pre_eq_zero_le hT n le_rfl u (fun i hi => hu i (by have := i.isLt; omega))
      (fun x hx => hF x (T.pair_F_mono (by omega) hx))

/-- **`lem:prefix`, second assertion** (TeX 640): `x ↦ (x₂, …, x_r)` maps `F_r` onto `K^(r-1)`;
every assignment of values at stages `2, …, r` is attained by a column of `F_r`.

No bound on `r` is needed (for `r > n` the stages are `2, …, n`). -/
theorem IsMinimal.prefix_surj [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (r : ℕ)
    (y : Fin n → K) :
    ∃ x ∈ T.F r, ∀ i : Fin n, 2 ≤ (i : ℕ) + 1 → (i : ℕ) + 1 ≤ r → x i = y i := by
  classical
  let P : Fin n → Prop := fun i => 2 ≤ (i : ℕ) + 1 ∧ (i : ℕ) + 1 ≤ r
  let π : (Fin n → K) →ₗ[K] (Fin n → K) :=
    { toFun := fun x i => if P i then x i else 0
      map_add' := fun x x' => by funext i; simp only [Pi.add_apply]; split_ifs <;> simp
      map_smul' := fun a x => by
        funext i; simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; split_ifs <;> simp }
  have hπ : ∀ x i, π x i = if P i then x i else 0 := fun _ _ => rfl
  by_cases hy : π y ∈ (T.F r).map π
  · obtain ⟨x, hx, hxy⟩ := hy
    refine ⟨x, hx, fun i h1 h2 => ?_⟩
    have := congrFun hxy i
    rwa [hπ, hπ, ite_eq_left ⟨h1, h2⟩, ite_eq_left ⟨h1, h2⟩] at this
  · exfalso
    obtain ⟨f, hf, hfW⟩ := Submodule.exists_dual_map_eq_bot_of_notMem hy inferInstance
    let u : Fin n → K := fun i => if P i then f (Pi.single i 1) else 0
    have hu : ∀ x, u ⬝ᵥ x = f (π x) := by
      intro x
      conv_rhs => rw [← Finset.univ_sum_single (π x)]
      rw [map_sum, dotProduct]
      refine Finset.sum_congr rfl fun i _ => ?_
      have e : (Pi.single i ((π x) i) : Fin n → K) = (π x) i • Pi.single i 1 := by
        funext j
        rw [Pi.smul_apply, Pi.single_apply, Pi.single_apply]
        split_ifs <;> simp
      rw [e, map_smul, smul_eq_mul, hπ]
      simp only [u]
      split_ifs <;> ring
    have hu0 : u = 0 := by
      refine hT.prefix_eq_zero (r := r) (fun i hi => ?_) (fun x hx => ?_)
      · simp only [u]; exact ite_eq_right hi
      · rw [hu]
        have := Submodule.mem_map_of_mem (f := f) (Submodule.mem_map_of_mem (f := π) hx)
        rwa [hfW, Submodule.mem_bot] at this
    exact hf (by rw [← hu, hu0, zero_dotProduct])

/-- **`lem:prefix`, third assertion, entry part** (TeX 640–641): for `r < n`, a nonzero row
supported on stages `2, …, r + 1` that annihilates `F_r` has a nonzero entry at stage `r + 1`
(index `⟨r, hr⟩`). -/
theorem IsMinimal.prefix_next_ne [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {r : ℕ}
    (hr : r < n) {u : Fin n → K} (hu : SupportedOn u 2 (r + 1)) (hF : Annihilates u (T.F r))
    (hu0 : u ≠ 0) : u ⟨r, hr⟩ ≠ 0 := by
  intro h
  refine hu0 (hT.prefix_eq_zero (r := r) (fun i hi => ?_) hF)
  by_cases h' : (i : ℕ) = r
  · rw [show i = ⟨r, hr⟩ from Fin.ext h']; exact h
  · exact hu i (by omega)

/-- **`lem:prefix`, third assertion, dimension part** (TeX 640–641): the rows supported on stages
`2, …, r + 1` that annihilate `F_r` form a space of dimension at most one, i.e. they are all
multiples of one row `u₀`.

The TeX assumes `r < n`; it is not needed here (for `r ≥ n` all such rows are zero, by
`prefix_eq_zero`, and `u₀ = 0` works). -/
theorem IsMinimal.prefix_next [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (r : ℕ) :
    ∃ u₀ : Fin n → K, ∀ u : Fin n → K, SupportedOn u 2 (r + 1) → Annihilates u (T.F r) →
      ∃ a : K, u = a • u₀ := by
  by_cases hr : r < n
  · by_cases hex : ∃ u₀ : Fin n → K, SupportedOn u₀ 2 (r + 1) ∧ Annihilates u₀ (T.F r) ∧
        u₀ ⟨r, hr⟩ ≠ 0
    · obtain ⟨u₀, h1, h2, h3⟩ := hex
      refine ⟨u₀, fun u hu hF => ⟨u ⟨r, hr⟩ / u₀ ⟨r, hr⟩, ?_⟩⟩
      refine sub_eq_zero.mp ?_
      by_contra hne
      refine hT.prefix_next_ne hr (fun i hi => ?_) (fun x hx => ?_) hne ?_
      · rw [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, hu i hi, h1 i hi, mul_zero, sub_zero]
      · rw [sub_dotProduct, smul_dotProduct, hF x hx, h2 x hx, smul_zero, sub_zero]
      · rw [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, div_mul_cancel₀ _ h3, sub_self]
    · refine ⟨0, fun u hu hF => ⟨0, ?_⟩⟩
      rw [zero_smul]
      by_contra hne
      exact hex ⟨u, hu, hF, hT.prefix_next_ne hr hu hF hne⟩
  · refine ⟨0, fun u hu hF => ⟨0, ?_⟩⟩
    rw [zero_smul]
    exact hT.prefix_eq_zero (r := r) (fun i hi => hu i (by have := i.isLt; omega)) hF

/-- **A column of `F_r` is determined by its entries at stages `2, …, r` when `dim F_r = r - 1`**
(used in `lem:opening`, Step 1, TeX 696). From `prefix_surj` by counting dimensions: the map
`x ↦ (x₂, …, x_r)` from `F_r` onto `K^(r-1)` is injective when `dim F_r = r - 1`.

The dimension hypothesis is written `finrank K (T.F r) + 1 = r` (so `r ≥ 1`). The TeX's bound
`r ≤ n` is not needed: for `r ≥ n` every `x ∈ F_r` has `x₁ = 0` (`c₁ = 0`), so vanishing at stages
`2, …, n` already makes it zero. -/
theorem IsMinimal.prefix_col_eq_zero [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {r : ℕ}
    (hdim : finrank K (T.F r) + 1 = r) {x : Fin n → K} (hx : x ∈ T.F r)
    (hx0 : ∀ i : Fin n, 2 ≤ (i : ℕ) + 1 → (i : ℕ) + 1 ≤ r → x i = 0) : x = 0 := by
  rcases Nat.eq_zero_or_pos n with hn | hn
  · subst hn; funext i; exact i.elim0
  by_cases hrn : n ≤ r
  · funext i
    by_cases h0 : (i : ℕ) = 0
    · rw [show i = ⟨0, hn⟩ from Fin.ext h0]; exact T.F_apply_zero hn (hT.c_first hn) hx
    · exact hx0 i (by omega) (by have := i.isLt; omega)
  let S := {i : Fin n // 2 ≤ (i : ℕ) + 1 ∧ (i : ℕ) + 1 ≤ r}
  let φ : T.F r →ₗ[K] (S → K) :=
    { toFun := fun x i => (x : Fin n → K) i.1
      map_add' := fun _ _ => rfl
      map_smul' := fun _ _ => rfl }
  let e : S ≃ Fin (r - 1) :=
    { toFun := fun i => ⟨i.1.val - 1, by have := i.2; omega⟩
      invFun := fun j => ⟨⟨j.val + 1, by have := j.isLt; omega⟩,
        by show 2 ≤ j.val + 1 + 1; omega,
        by have := j.isLt; show j.val + 1 + 1 ≤ r; omega⟩
      left_inv := fun i => Subtype.ext (Fin.ext (by have := i.2; simp only; omega))
      right_inv := fun j => Fin.ext (by simp only; omega) }
  have hfin : finrank K (T.F r) = finrank K (S → K) := by
    rw [Module.finrank_fintype_fun_eq_card, Fintype.card_congr e, Fintype.card_fin]
    omega
  have hsurj : Function.Surjective φ := by
    intro g
    classical
    obtain ⟨x, hx, hxy⟩ := hT.prefix_surj r (fun i => if h : 2 ≤ (i : ℕ) + 1 ∧ (i : ℕ) + 1 ≤ r
      then g ⟨i, h⟩ else 0)
    refine ⟨⟨x, hx⟩, funext fun i => ?_⟩
    show x i.1 = g i
    rw [hxy i.1 i.2.1 i.2.2, dite_eq_left i.2]
  have hinj := (LinearMap.injective_iff_surjective_of_finrank_eq_finrank hfin).2 hsurj
  have h0 : (⟨x, hx⟩ : T.F r) = 0 :=
    hinj (by rw [map_zero]; funext i; exact hx0 i.1 i.2.1 i.2.2)
  exact congrArg Subtype.val h0

end GTab

end RKShort

end
