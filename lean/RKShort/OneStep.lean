import RKShort.Situation

/-!
# `lem:onestep` (TeX 1183–1197)

`writeup/proof/short_proofs.tex`, Section "A stronger bound from order 12 on", subsection "If the
dimension grows by one". The data are an arbitrary `S : Sit K n` (`RKShort/Situation.lean`).

Indices are 0-based; the relevant stages are the indices `i` with `S.s0 ≤ i`, so "the first `m`
relevant stages" are the indices `S.s0, …, S.s0 + m - 1`.

**Form of the conclusion.** "`F` restricts isomorphically to the first `m` relevant stages" is
`RestrictsIso S.s0 m F`: every assignment of values at the indices `S.s0 ≤ i < S.s0 + m` is attained
by exactly one column of `F`. Together with the index bound `S.s0 + m ≤ n` (also stated) this is
bijectivity of `y ↦ (y_{s0}, …, y_{s0+m-1})` from `F` to `K^m`. This form is the one `lem:two`
uses (TeX 1203–1205: "determined by its entries … where it takes all values"), and it avoids
reindexing by `Fin m`.

**Proof (no pivots).** The TeX argues with pivots. Here: let `T` be the largest `t` such that some
`y ∈ F_{k+1} \ F_k` vanishes at all indices `< t` (exists since `F_k ≠ F_{k+1}`). Then
(1) `F_k` and `F_{k+1}` have the same restriction to the indices `< T` (`F_{k+1} = F_k + K y`);
(2) so the relevant rows vanishing at indices `≥ T` that annihilate `F_k` annihilate `F_{k+1}`,
hence are closed under `A` and `D`, hence zero by fact (b) (induction on the end, the TeX's
"last nonzero entry as early as possible"); by duality `F_k` takes all values at `s0 ≤ i < T`;
(3) no nonzero column of `F_k` vanishes at all indices `< T` (the TeX's "`τ'` comes after all pivots
of `F_k`": a last such column `y`, with `y_U ≠ 0`, gives `A y`, `(D - d_U) y ∈ F_{k+1}` vanishing
at indices `≤ U`, not both zero by fact (a), contradicting the maximality of `T` or of `U`);
(4) counting gives `T = s0 + dim F_k`, and `F_{k+1}` restricts injectively, hence bijectively,
to `s0 ≤ i ≤ T`.

The TeX's hypotheses `F_k ≠ 0` and `k ≤ p - 2` are not needed: the proof uses `k ≤ p - 1` (for fact
(a)) and `k ≥ 2` (for fact (b), through `F_2 ⊆ F_k`).

Blueprint: `lean/notes/short/two_blueprint.md`. Helper lemmas carry the prefix `two_`.
-/

open Matrix Module

noncomputable section
namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-- `V` restricts isomorphically to the indices `s0 ≤ i < s0 + m` (the first `m` relevant stages):
every assignment of values at these indices is attained by exactly one column of `V`. -/
def RestrictsIso (s0 m : ℕ) (V : Submodule K (Fin n → K)) : Prop :=
  ∀ g : Fin n → K, ∃! y : Fin n → K,
    y ∈ V ∧ ∀ i : Fin n, s0 ≤ (i : ℕ) → (i : ℕ) < s0 + m → y i = g i

/-! ## General helpers -/

/-- A column of `V` that vanishes at the indices `s0 ≤ i < s0 + m` is zero. -/
theorem two_restrictsIso_eq_zero {s0 m : ℕ} {V : Submodule K (Fin n → K)}
    (h : RestrictsIso s0 m V) {y : Fin n → K} (hy : y ∈ V)
    (h0 : ∀ i : Fin n, s0 ≤ (i : ℕ) → (i : ℕ) < s0 + m → y i = 0) : y = 0 := by
  obtain ⟨y0, -, huniq⟩ := h 0
  rw [huniq y ⟨hy, fun i h1 h2 => by rw [h0 i h1 h2]; rfl⟩,
    ← huniq 0 ⟨V.zero_mem, fun i _ _ => rfl⟩]

/-- Existence and injectivity give `RestrictsIso`. -/
theorem two_restrictsIso_of {s0 m : ℕ} {V : Submodule K (Fin n → K)}
    (hex : ∀ g : Fin n → K, ∃ y ∈ V, ∀ i : Fin n, s0 ≤ (i : ℕ) → (i : ℕ) < s0 + m → y i = g i)
    (hinj : ∀ y ∈ V, (∀ i : Fin n, s0 ≤ (i : ℕ) → (i : ℕ) < s0 + m → y i = 0) → y = 0) :
    RestrictsIso s0 m V := by
  intro g
  obtain ⟨y, hy, hyg⟩ := hex g
  refine ⟨y, ⟨hy, hyg⟩, fun y' hy' => ?_⟩
  have := hinj (y' - y) (sub_mem hy'.1 hy) (fun i h1 h2 => by
    rw [Pi.sub_apply, hy'.2 i h1 h2, hyg i h1 h2, sub_self])
  exact sub_eq_zero.mp this

/-- Duality (as `six_surj_of_rows`, for any set of indices): if every row supported on the indices
with `P i` that annihilates `V` is zero, every assignment of values there is attained in `V`. -/
theorem two_surj_of_rows (V : Submodule K (Fin n → K)) (P : Fin n → Prop) [DecidablePred P]
    (h : ∀ u : Fin n → K, (∀ i : Fin n, ¬ P i → u i = 0) → Annihilates u V → u = 0)
    (g : Fin n → K) : ∃ y ∈ V, ∀ i : Fin n, P i → y i = g i := by
  let π : (Fin n → K) →ₗ[K] (Fin n → K) :=
    { toFun := fun x i => if P i then x i else 0
      map_add' := fun x x' => by funext i; simp only [Pi.add_apply]; split_ifs <;> simp
      map_smul' := fun a x => by
        funext i; simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; split_ifs <;> simp }
  have hπ : ∀ x i, π x i = if P i then x i else 0 := fun _ _ => rfl
  by_cases hy : π g ∈ V.map π
  · obtain ⟨x, hx, hxy⟩ := hy
    refine ⟨x, hx, fun i hi => ?_⟩
    have := congrFun hxy i
    rwa [hπ, hπ, ite_eq_left hi, ite_eq_left hi] at this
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
      refine h u (fun i hi => ?_) (fun x hx => ?_)
      · simp only [u]; exact ite_eq_right hi
      · rw [hu]
        have := Submodule.mem_map_of_mem (f := f) (Submodule.mem_map_of_mem (f := π) hx)
        rwa [hfW, Submodule.mem_bot] at this
    exact hf (by rw [← hu, hu0, zero_dotProduct])

/-- The restriction of the columns of `V` to the indices `a ≤ i < b` (`b ≤ n`), as a linear map
to `K^(b-a)`. -/
def twoRestr (V : Submodule K (Fin n → K)) (a b : ℕ) (hb : b ≤ n) :
    V →ₗ[K] (Fin (b - a) → K) where
  toFun y j := (y : Fin n → K) ⟨a + j, by have := j.isLt; omega⟩
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

theorem two_restr_at (V : Submodule K (Fin n → K)) {a b : ℕ} (hb : b ≤ n) (y : V) (i : Fin n)
    (h1 : a ≤ (i : ℕ)) (h2 : (i : ℕ) < b) :
    twoRestr V a b hb y ⟨(i : ℕ) - a, by omega⟩ = (y : Fin n → K) i := by
  show (y : Fin n → K) _ = _
  exact congrArg (y : Fin n → K) (Fin.ext (by show a + ((i : ℕ) - a) = (i : ℕ); omega))

theorem two_restr_inj (V : Submodule K (Fin n → K)) {a b : ℕ} (hb : b ≤ n)
    (h : ∀ y ∈ V, (∀ i : Fin n, a ≤ (i : ℕ) → (i : ℕ) < b → y i = 0) → y = 0) :
    Function.Injective (twoRestr V a b hb) := by
  rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
  intro y hy
  exact Subtype.ext (h y y.2 fun i h1 h2 => by rw [← two_restr_at V hb y i h1 h2, hy]; rfl)

theorem two_restr_surj (V : Submodule K (Fin n → K)) {a b : ℕ} (hb : b ≤ n)
    (h : ∀ g : Fin n → K, ∃ y ∈ V, ∀ i : Fin n, a ≤ (i : ℕ) → (i : ℕ) < b → y i = g i) :
    Function.Surjective (twoRestr V a b hb) := by
  intro g'
  classical
  obtain ⟨y, hy, hyg⟩ := h (fun i => if hi : a ≤ (i : ℕ) ∧ (i : ℕ) < b then
    g' ⟨(i : ℕ) - a, by omega⟩ else 0)
  refine ⟨⟨y, hy⟩, funext fun j => ?_⟩
  have hj := j.isLt
  have e := hyg ⟨a + j, by omega⟩ (by show a ≤ a + (j : ℕ); omega)
    (by show a + (j : ℕ) < b; omega)
  rw [dite_eq_left ⟨by show a ≤ a + (j : ℕ); omega, by show a + (j : ℕ) < b; omega⟩] at e
  refine e.trans (congrArg g' (Fin.ext (by show a + (j : ℕ) - a = j; omega)))

/-- Counting: if `V` takes all values at the indices `a ≤ i < b` (with `b ≤ n`), then
`b - a ≤ dim V`. -/
theorem two_le_finrank_of_surj (V : Submodule K (Fin n → K)) {a b : ℕ} (hb : b ≤ n)
    (h : ∀ g : Fin n → K, ∃ y ∈ V, ∀ i : Fin n, a ≤ (i : ℕ) → (i : ℕ) < b → y i = g i) :
    b - a ≤ finrank K V := by
  have := LinearMap.finrank_range_le (twoRestr V a b hb)
  rwa [LinearMap.range_eq_top.mpr (two_restr_surj V hb h), finrank_top,
    Module.finrank_fin_fun] at this

/-- Counting: if a column of `V` is determined by its entries at the indices `a ≤ i < b` (with
`b ≤ n`), then `dim V ≤ b - a`. -/
theorem two_finrank_le_of_inj (V : Submodule K (Fin n → K)) {a b : ℕ} (hb : b ≤ n)
    (h : ∀ y ∈ V, (∀ i : Fin n, a ≤ (i : ℕ) → (i : ℕ) < b → y i = 0) → y = 0) :
    finrank K V ≤ b - a := by
  have := LinearMap.finrank_le_finrank_of_injective (two_restr_inj V hb h)
  rwa [Module.finrank_fin_fun] at this

/-- Counting: if a column of `V` is determined by its entries at the indices `a ≤ i < b` (with
`b ≤ n`) and `dim V = b - a`, then `V` takes all values there. -/
theorem two_exists_of_inj (V : Submodule K (Fin n → K)) {a b : ℕ} (hb : b ≤ n)
    (hdim : finrank K V = b - a)
    (h : ∀ y ∈ V, (∀ i : Fin n, a ≤ (i : ℕ) → (i : ℕ) < b → y i = 0) → y = 0)
    (g : Fin n → K) : ∃ y ∈ V, ∀ i : Fin n, a ≤ (i : ℕ) → (i : ℕ) < b → y i = g i := by
  have hsurj := (LinearMap.injective_iff_surjective_of_finrank_eq_finrank
    (by rw [Module.finrank_fin_fun, hdim])).mp (two_restr_inj V hb h)
  obtain ⟨y, hy⟩ := hsurj (fun j => g ⟨a + j, by have := j.isLt; omega⟩)
  refine ⟨y, y.2, fun i h1 h2 => ?_⟩
  rw [← two_restr_at V hb y i h1 h2, hy]
  exact congrArg g (Fin.ext (by show a + ((i : ℕ) - a) = (i : ℕ); omega))

/-- `restrFrom` does not change the product with a column that vanishes before `s0`. -/
theorem two_restrFrom_dot {s0 : ℕ} (v : Fin n → K) {y : Fin n → K}
    (hy : ∀ i : Fin n, (i : ℕ) < s0 → y i = 0) : restrFrom s0 v ⬝ᵥ y = v ⬝ᵥ y := by
  simp only [dotProduct, restrFrom]
  refine Finset.sum_congr rfl fun i _ => ?_
  split_ifs with h
  · rw [hy i h, zero_mul, mul_zero]
  · rfl

/-- `restrFrom` does not change a row that vanishes before `s0`. -/
theorem two_restrFrom_of {s0 : ℕ} {v : Fin n → K} (hv : ∀ i : Fin n, (i : ℕ) < s0 → v i = 0) :
    restrFrom s0 v = v := by
  funext i
  simp only [restrFrom]
  split_ifs with h
  · exact (hv i h).symm
  · rfl

/-- `restrFrom` is linear (the case used). -/
theorem two_restrFrom_sub_smul (s0 : ℕ) (u v : Fin n → K) (c : K) :
    restrFrom s0 (u - c • v) = restrFrom s0 u - c • restrFrom s0 v := by
  funext i
  simp only [restrFrom, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  split_ifs <;> ring

namespace Sit

variable (S : Sit K n)

/-! ## Facts about a situation -/

theorem two_F_le {j k : ℕ} (h : j ≤ k) : S.F j ≤ S.F k := by
  induction h with
  | refl => exact le_rfl
  | step _ ih => exact ih.trans (S.F_mono _)

/-- `(D^j z)_i = 0` at the irrelevant stages, for `j ≥ 1` (from `δ ∈ F_1` and strict lower
triangularity: `d_1 z_1 = 0` when `s0 = 1`). -/
theorem two_z_irrel {i : Fin n} (hi : (i : ℕ) < S.s0) {j : ℕ} (hj : 1 ≤ j) :
    (diagonal S.d ^ j *ᵥ S.z) i = 0 := by
  have h1 := S.F_irrel 1 _ S.delta i hi
  have hA : (S.A *ᵥ S.z) i = 0 := by
    simp only [mulVec, dotProduct]
    refine Finset.sum_eq_zero fun l _ => ?_
    have := S.s0_le
    rw [S.strictLower i l (Fin.le_iff_val_le_val.mpr (by omega)), zero_mul]
  rw [Pi.sub_apply, hA, mulVec_diagonal, zero_sub, neg_eq_zero] at h1
  rw [diagonal_pow, mulVec_diagonal, Pi.pow_apply]
  obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
  rw [pow_succ, mul_assoc, h1, mul_zero]

/-- A row that vanishes at the indices `≥ t` gives `u A` vanishing at the indices `≥ t - 1`. -/
theorem two_vecMul_A {u : Fin n → K} {t : ℕ} (hu : ∀ i : Fin n, t ≤ (i : ℕ) → u i = 0)
    (j : Fin n) (hj : t ≤ (j : ℕ) + 1) : (u ᵥ* S.A) j = 0 := by
  simp only [vecMul, dotProduct]
  refine Finset.sum_eq_zero fun i _ => ?_
  by_cases h : (i : ℕ) ≤ j
  · rw [S.strictLower i j (Fin.le_iff_val_le_val.mpr h), mul_zero]
  · rw [hu i (by omega), zero_mul]

/-- A column that vanishes at the indices `< t` gives `A y` vanishing at the indices `≤ t`. -/
theorem two_mulVec_A {y : Fin n → K} {t : ℕ} (hy : ∀ i : Fin n, (i : ℕ) < t → y i = 0)
    (j : Fin n) (hj : (j : ℕ) ≤ t) : (S.A *ᵥ y) j = 0 := by
  simp only [mulVec, dotProduct]
  refine Finset.sum_eq_zero fun l _ => ?_
  by_cases h : (j : ℕ) ≤ l
  · rw [S.strictLower j l (Fin.le_iff_val_le_val.mpr h), zero_mul]
  · rw [hy l (by omega), mul_zero]

/-- The entries of `u (D - χ)`. -/
theorem two_vecMul_D_apply (u : Fin n → K) (χ : K) (i : Fin n) :
    (u ᵥ* (diagonal S.d - χ • (1 : Matrix (Fin n) (Fin n) K))) i = u i * (S.d i - χ) := by
  rw [vecMul_sub, vecMul_smul, vecMul_one, Pi.sub_apply, vecMul_diagonal, Pi.smul_apply,
    smul_eq_mul]
  ring

/-- `u (D - χ) = u D - χ u`. -/
theorem two_vecMul_D (u : Fin n → K) (χ : K) :
    u ᵥ* (diagonal S.d - χ • (1 : Matrix (Fin n) (Fin n) K)) = u ᵥ* diagonal S.d - χ • u := by
  rw [vecMul_sub, vecMul_smul, vecMul_one]

/-- `u` is a row on the relevant stages (zero before `s0`) that vanishes at the indices `≥ t`. -/
def TwoSupp (u : Fin n → K) (t : ℕ) : Prop :=
  (∀ i : Fin n, (i : ℕ) < S.s0 → u i = 0) ∧ ∀ i : Fin n, t ≤ (i : ℕ) → u i = 0

/-- `r A` (on the relevant stages) annihilates `F_k` if `r` annihilates `F_{k+1}`. -/
theorem two_annih_A {k : ℕ} {r : Fin n → K} (hF : Annihilates r (S.F (k + 1))) :
    Annihilates (restrFrom S.s0 (r ᵥ* S.A)) (S.F k) := by
  intro x hx
  rw [two_restrFrom_dot _ (S.F_irrel k x hx), ← dotProduct_mulVec]
  exact hF _ (S.A_mem k x hx)

/-- `r (D - χ)` annihilates `F_k` if `r` annihilates `F_{k+1}`. -/
theorem two_annih_D {k : ℕ} {r : Fin n → K} (χ : K) (hF : Annihilates r (S.F (k + 1))) :
    Annihilates (r ᵥ* (diagonal S.d - χ • (1 : Matrix (Fin n) (Fin n) K))) (S.F k) := by
  intro x hx
  rw [S.two_vecMul_D, sub_dotProduct, smul_dotProduct, ← dotProduct_mulVec,
    hF _ (S.D_mem k x hx), hF _ (S.F_mono k hx), smul_zero, sub_zero]

/-- `u A` ends earlier than `u`. -/
theorem two_supp_A {u : Fin n → K} {t : ℕ} (hu : S.TwoSupp u (t + 1)) :
    S.TwoSupp (restrFrom S.s0 (u ᵥ* S.A)) t := by
  refine ⟨fun i hi => by simp [restrFrom, hi], fun i hi => ?_⟩
  simp only [restrFrom]
  split_ifs
  · rfl
  · exact S.two_vecMul_A hu.2 i (by omega)

/-- `u (D - d_t)` ends earlier than `u` (`D` diagonal). -/
theorem two_supp_D {u : Fin n → K} {t : ℕ} (hu : S.TwoSupp u (t + 1)) (ht : t < n) :
    S.TwoSupp (u ᵥ* (diagonal S.d - S.d ⟨t, ht⟩ • (1 : Matrix (Fin n) (Fin n) K))) t := by
  refine ⟨fun i hi => by rw [S.two_vecMul_D_apply, hu.1 i hi, zero_mul], fun i hi => ?_⟩
  rw [S.two_vecMul_D_apply]
  by_cases h : (i : ℕ) = t
  · rw [show i = ⟨t, ht⟩ from Fin.ext h, sub_self, mul_zero]
  · rw [hu.2 i (by omega), zero_mul]

/-! ## The steps of the proof -/

/-- If `dim F_{k+1} = dim F_k + 1` and `y ∈ F_{k+1} \ F_k`, then `F_{k+1} = F_k + K y`. -/
theorem two_sup_span {k : ℕ} (hdim : finrank K (S.F (k + 1)) = finrank K (S.F k) + 1)
    {y : Fin n → K} (hy : y ∈ S.F (k + 1)) (hy' : y ∉ S.F k) :
    ∀ x ∈ S.F (k + 1), ∃ x' ∈ S.F k, ∃ c : K, x = x' + c • y := by
  set W := S.F k ⊔ Submodule.span K {y}
  have hle : W ≤ S.F (k + 1) := sup_le (S.F_mono k)
    (by rw [Submodule.span_le, Set.singleton_subset_iff]; exact hy)
  have hlt : S.F k < W := lt_of_le_of_ne le_sup_left (fun h => hy' (by
    rw [h]; exact Submodule.mem_sup_right (Submodule.mem_span_singleton_self y)))
  have h1 := Submodule.finrank_lt_finrank_of_lt hlt
  have h2 := Submodule.finrank_mono hle
  have hW : W = S.F (k + 1) := Submodule.eq_of_le_of_finrank_eq hle (by omega)
  intro x hx
  rw [← hW] at hx
  obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.mp hx
  obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.mp hb
  exact ⟨a, ha, c, rfl⟩

/-- The TeX's `W = 0` (TeX 1193–1195): if every relevant row vanishing at the indices `≥ T` that
annihilates `F_k` also annihilates `F_{k+1}`, then every such row is zero. By induction on the
end of the row: `u A` (on the relevant stages) and `u (D - d_t)` end earlier, so they vanish, and
fact (b) gives `u = 0`. -/
theorem two_rows_zero {k : ℕ} (hk : 2 ≤ k) {T : ℕ}
    (hT : ∀ u : Fin n → K, (∀ i : Fin n, (i : ℕ) < S.s0 → u i = 0) →
      (∀ i : Fin n, T ≤ (i : ℕ) → u i = 0) → Annihilates u (S.F k) → Annihilates u (S.F (k + 1)))
    (u : Fin n → K) (hrel : ∀ i : Fin n, (i : ℕ) < S.s0 → u i = 0)
    (hu : ∀ i : Fin n, T ≤ (i : ℕ) → u i = 0) (huF : Annihilates u (S.F k)) : u = 0 := by
  suffices H : ∀ t : ℕ, t ≤ T → ∀ u : Fin n → K, S.TwoSupp u t → Annihilates u (S.F k) → u = 0
    from H T le_rfl u ⟨hrel, hu⟩ huF
  intro t
  induction t with
  | zero =>
    intro _ u hu _
    funext i
    exact hu.2 i (Nat.zero_le _)
  | succ t ih =>
    intro ht u hu huF
    have huF1 : Annihilates u (S.F (k + 1)) :=
      hT u hu.1 (fun i hi => hu.2 i (by omega)) huF
    by_cases htn : t < n
    · have hA0 : restrFrom S.s0 (u ᵥ* S.A) = 0 :=
        ih (by omega) _ (S.two_supp_A hu) (S.two_annih_A huF1)
      have hD0 : u ᵥ* (diagonal S.d - S.d ⟨t, htn⟩ • (1 : Matrix (Fin n) (Fin n) K)) = 0 :=
        ih (by omega) _ (S.two_supp_D hu htn) (S.two_annih_D _ huF1)
      refine S.row_eig u (S.d ⟨t, htn⟩) hu.1 (fun x hx => huF x (S.two_F_le hk hx)) hA0 ?_
      rw [two_restrFrom_of (fun i hi => by rw [vecMul_diagonal, hu.1 i hi, zero_mul])]
      rw [S.two_vecMul_D] at hD0
      exact sub_eq_zero.mp hD0
    · exact ih (by omega) u ⟨hu.1, fun i hi => by have := i.isLt; omega⟩ huF

/-- The TeX's "`τ'` comes after all pivots of `F_k`" (TeX 1189–1191, 1196): if no column of
`F_{k+1} \ F_k` vanishes at all indices `< t` for `t > T`, then no nonzero column of `F_k` vanishes
at all indices `< T`. Uses fact (a). -/
theorem two_tail_zero {k : ℕ} (hk1 : k + 1 ≤ S.p) {T : ℕ}
    (hmax : ∀ t : ℕ, T < t → ∀ y ∈ S.F (k + 1), (∀ i : Fin n, (i : ℕ) < t → y i = 0) → y ∈ S.F k) :
    ∀ y ∈ S.F k, (∀ i : Fin n, (i : ℕ) < T → y i = 0) → y = 0 := by
  classical
  intro y0 hy0 hy0T
  by_contra hne
  let G : ℕ → Prop := fun t => ∃ y ∈ S.F k, y ≠ 0 ∧ ∀ i : Fin n, (i : ℕ) < t → y i = 0
  have hGT : G T := ⟨y0, hy0, hne, hy0T⟩
  have hGn : ¬ G n := fun ⟨y, _, hy, hyv⟩ => hy (funext fun i => hyv i i.isLt)
  have hTn : T ≤ n := by
    by_contra h
    exact hGn ⟨y0, hy0, hne, fun i hi => hy0T i (by omega)⟩
  have hGU : G (Nat.findGreatest G n) := Nat.findGreatest_spec hTn hGT
  have hTU : T ≤ Nat.findGreatest G n := Nat.le_findGreatest hTn hGT
  have hUn : Nat.findGreatest G n < n :=
    lt_of_le_of_ne (Nat.findGreatest_le n) (fun h => hGn (h ▸ hGU))
  have hmaxU : ¬ G (Nat.findGreatest G n + 1) :=
    Nat.findGreatest_is_greatest (Nat.lt_succ_self _) (by omega)
  set U := Nat.findGreatest G n
  obtain ⟨y, hy, hyne, hyU⟩ := hGU
  set iU : Fin n := ⟨U, hUn⟩
  have hcol : ∀ w ∈ S.F (k + 1), (∀ i : Fin n, (i : ℕ) < U + 1 → w i = 0) → w = 0 := by
    intro w hw hw0
    by_contra hw'
    by_cases hwk : w ∈ S.F k
    · exact hmaxU ⟨w, hwk, hw', hw0⟩
    · exact hwk (hmax (U + 1) (by omega) w hw hw0)
  have hA : S.A *ᵥ y = 0 :=
    hcol _ (S.A_mem k y hy) (fun i hi => S.two_mulVec_A hyU i (by omega))
  have hD : diagonal S.d *ᵥ y - S.d iU • y = 0 := by
    refine hcol _ (sub_mem (S.D_mem k y hy) (Submodule.smul_mem _ _ (S.F_mono k hy)))
      (fun i hi => ?_)
    rw [Pi.sub_apply, mulVec_diagonal, Pi.smul_apply, smul_eq_mul]
    by_cases h : (i : ℕ) = U
    · rw [show i = iU from Fin.ext h, sub_self]
    · rw [hyU i (by omega), mul_zero, mul_zero, sub_zero]
  exact hyne (S.col_eig k hk1 y hy (S.d iU) hA (sub_eq_zero.mp hD))

/-! ## `lem:onestep` -/

/-- **`lem:onestep`** (TeX 1183–1197): for `2 ≤ k ≤ p - 1` with `dim F_{k+1} = dim F_k + 1`,
`F_k` restricts isomorphically to the first `dim F_k` relevant stages and `F_{k+1}` to the first
`dim F_k + 1`; these stages exist (`s0 + dim F_k + 1 ≤ n`).

The TeX assumes also `F_k ≠ 0` and `k ≤ p - 2`; neither is needed (see the module docstring). -/
def OneStepStatement : Prop :=
  ∀ k : ℕ, 2 ≤ k → k + 1 ≤ S.p → finrank K (S.F (k + 1)) = finrank K (S.F k) + 1 →
    RestrictsIso S.s0 (finrank K (S.F k)) (S.F k) ∧
    RestrictsIso S.s0 (finrank K (S.F k) + 1) (S.F (k + 1)) ∧
    S.s0 + finrank K (S.F k) + 1 ≤ n

/-- **`lem:onestep`** (TeX 1183–1197). -/
theorem onestep : S.OneStepStatement := by
  classical
  intro k hk hkp hdim
  have hlt : S.F k < S.F (k + 1) :=
    lt_of_le_of_ne (S.F_mono k) (fun h => by rw [h] at hdim; omega)
  obtain ⟨y1, hy1, hy1'⟩ := IsConcreteLE.exists_of_lt hlt
  -- `T`: the largest `t` such that a column of `F_{k+1} \ F_k` vanishes at the indices `< t`
  let G : ℕ → Prop := fun t =>
    ∃ y ∈ S.F (k + 1), y ∉ S.F k ∧ ∀ i : Fin n, (i : ℕ) < t → y i = 0
  have hG0 : G 0 := ⟨y1, hy1, hy1', fun i hi => absurd hi (Nat.not_lt_zero _)⟩
  have hGn : ¬ G n := fun ⟨y, _, hy, hyv⟩ =>
    hy (by rw [show y = 0 from funext fun i => hyv i i.isLt]; exact zero_mem _)
  have hGT : G (Nat.findGreatest G n) := Nat.findGreatest_spec (Nat.zero_le n) hG0
  have hTn : Nat.findGreatest G n < n :=
    lt_of_le_of_ne (Nat.findGreatest_le n) (fun h => hGn (h ▸ hGT))
  have hs0T : S.s0 ≤ Nat.findGreatest G n :=
    Nat.le_findGreatest (by have := S.s0_le; omega)
      ⟨y1, hy1, hy1', fun i hi => S.F_irrel (k + 1) y1 hy1 i hi⟩
  have hmax : ∀ t : ℕ, Nat.findGreatest G n < t → ∀ y ∈ S.F (k + 1),
      (∀ i : Fin n, (i : ℕ) < t → y i = 0) → y ∈ S.F k := by
    intro t ht y hy hy0
    by_contra hyk
    by_cases htn : t ≤ n
    · exact Nat.findGreatest_is_greatest ht htn ⟨y, hy, hyk, hy0⟩
    · exact hyk (by
        rw [show y = 0 from funext fun i => hy0 i (by have := i.isLt; omega)]; exact zero_mem _)
  set T := Nat.findGreatest G n
  set d := finrank K (S.F k)
  obtain ⟨ys, hys, hys', hysT⟩ := hGT
  -- (1) `F_k` and `F_{k+1}` have the same restriction to the indices `< T`
  have hagree : ∀ u : Fin n → K, (∀ i : Fin n, (i : ℕ) < S.s0 → u i = 0) →
      (∀ i : Fin n, T ≤ (i : ℕ) → u i = 0) → Annihilates u (S.F k) →
      Annihilates u (S.F (k + 1)) := by
    intro u _ huT huF x hx
    obtain ⟨x', hx', c, rfl⟩ := S.two_sup_span hdim hys hys' x hx
    have : u ⬝ᵥ ys = 0 := by
      simp only [dotProduct]
      refine Finset.sum_eq_zero fun i _ => ?_
      rcases Nat.lt_or_ge i T with h | h
      · rw [hysT i h, mul_zero]
      · rw [huT i h, zero_mul]
    rw [dotProduct_add, dotProduct_smul, huF x' hx', this, smul_zero, add_zero]
  -- (2) `F_k` takes all values at `s0 ≤ i < T`
  have hsurj : ∀ g : Fin n → K, ∃ y ∈ S.F k,
      ∀ i : Fin n, S.s0 ≤ (i : ℕ) → (i : ℕ) < T → y i = g i := by
    intro g
    obtain ⟨y, hy, hyg⟩ := two_surj_of_rows (S.F k)
      (fun i : Fin n => S.s0 ≤ (i : ℕ) ∧ (i : ℕ) < T)
      (fun u hu huF => S.two_rows_zero hk hagree u (fun i hi => hu i (by omega))
        (fun i hi => hu i (by omega)) huF) g
    exact ⟨y, hy, fun i h1 h2 => hyg i ⟨h1, h2⟩⟩
  have hle1 : T - S.s0 ≤ d := two_le_finrank_of_surj (S.F k) hTn.le hsurj
  -- (3) no nonzero column of `F_k` vanishes before `T`
  have htail := S.two_tail_zero hkp hmax
  have hinj : ∀ y ∈ S.F k, (∀ i : Fin n, S.s0 ≤ (i : ℕ) → (i : ℕ) < T → y i = 0) → y = 0 :=
    fun y hy h0 => htail y hy (fun i hi =>
      if h : S.s0 ≤ (i : ℕ) then h0 i h hi else S.F_irrel k y hy i (by omega))
  have hle2 : d ≤ T - S.s0 := two_finrank_le_of_inj (S.F k) hTn.le hinj
  -- (4) counting
  have hT : T = S.s0 + d := by omega
  have hinj1 : ∀ y ∈ S.F (k + 1),
      (∀ i : Fin n, S.s0 ≤ (i : ℕ) → (i : ℕ) < S.s0 + (d + 1) → y i = 0) → y = 0 := by
    intro y hy h0
    have hy0 : ∀ i : Fin n, (i : ℕ) < T + 1 → y i = 0 := fun i hi =>
      if h : S.s0 ≤ (i : ℕ) then h0 i h (by omega) else S.F_irrel (k + 1) y hy i (by omega)
    exact htail y (hmax (T + 1) (by omega) y hy hy0) (fun i hi => hy0 i (by omega))
  refine ⟨two_restrictsIso_of (fun g => ?_) (fun y hy h0 => hinj y hy fun i h1 h2 =>
    h0 i h1 (by omega)), two_restrictsIso_of (fun g => ?_) hinj1, by omega⟩
  · obtain ⟨y, hy, hyg⟩ := hsurj g
    exact ⟨y, hy, fun i h1 h2 => hyg i h1 (by omega)⟩
  · exact two_exists_of_inj (S.F (k + 1)) (by omega) (by omega) hinj1 g

end Sit

end RKShort

end
