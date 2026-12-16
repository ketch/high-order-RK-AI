import RKShort.Opening
import RKShort.OpeningCor
import RKShort.Prefix
import RKShort.Growth
import RKShort.Count
import RKShort.Algebra.Differentiation
import RKShort.Support

/-!
# `lem:six`, `cor:surplus` and `eq:fourteen` (TeX 822–841, 936–946)

`writeup/proof/short_proofs.tex`: `lem:six` (Section "Order 9", TeX 822–841), `cor:surplus` and
`eq:fourteen` (Section "Order 10", TeX 936–946).

Stages are numbered as in the TeX, from 1 (`SupportedOn v a b`, `RKShort/Support.lean`): TeX stage
`i` is the index `⟨i - 1, _⟩ : Fin n`. A row "on `H`" (TeX 630) has first entry zero; a product
such as `v A` taken on `H` is `restrH (v ᵥ* T.A)`.

"The situation of `lem:opening`" (TeX 824) is: `T` minimal of order `p ≥ 8` with
`dim F_j = j - 1` for `1 ≤ j ≤ 4`, written `finrank K (T.F j) + 1 = j` (the hypotheses of
`IsMinimal.opening`).

Blueprint: `lean/notes/short/six_blueprint.md`. Helper lemmas carry the prefix `six_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-- Duality (as in `prefix_surj`): if every row supported on stages `2, …, r` that annihilates `W`
is zero, every assignment of values at stages `2, …, r` is attained by a column of `W`. -/
theorem six_surj_of_rows (W : Submodule K (Fin n → K)) (r : ℕ)
    (h : ∀ u : Fin n → K, SupportedOn u 2 r → Annihilates u W → u = 0) (y : Fin n → K) :
    ∃ x ∈ W, ∀ i : Fin n, 2 ≤ (i : ℕ) + 1 → (i : ℕ) + 1 ≤ r → x i = y i := by
  classical
  let P : Fin n → Prop := fun i => 2 ≤ (i : ℕ) + 1 ∧ (i : ℕ) + 1 ≤ r
  let π : (Fin n → K) →ₗ[K] (Fin n → K) :=
    { toFun := fun x i => if P i then x i else 0
      map_add' := fun x x' => by funext i; simp only [Pi.add_apply]; split_ifs <;> simp
      map_smul' := fun a x => by
        funext i; simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]; split_ifs <;> simp }
  have hπ : ∀ x i, π x i = if P i then x i else 0 := fun _ _ => rfl
  by_cases hy : π y ∈ W.map π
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
      refine h u (fun i hi => ?_) (fun x hx => ?_)
      · simp only [u]; exact ite_eq_right hi
      · rw [hu]
        have := Submodule.mem_map_of_mem (f := f) (Submodule.mem_map_of_mem (f := π) hx)
        rwa [hfW, Submodule.mem_bot] at this
    exact hf (by rw [← hu, hu0, zero_dotProduct])

/-- `P(0) = 0` and `P'(0) = 0` for `X² ∣ P`. -/
theorem six_eval_zero {P : K[X]} (hP : X ^ 2 ∣ P) :
    P.eval 0 = 0 ∧ (derivative P).eval 0 = 0 := by
  obtain ⟨R, rfl⟩ := hP
  constructor
  · simp
  · simp [derivative_mul]

/-- **`lem:six`, first sentence** (TeX 822–841). In the situation of `lem:opening` (`T` minimal of
order `p ≥ 8`, `dim F_j = j - 1` for `1 ≤ j ≤ 4`), a row supported on stages `2, …, 6` that
annihilates `F₅` is zero. -/
theorem IsMinimal.six_eq_zero [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) {v : Fin n → K}
    (hv : SupportedOn v 2 6) (hvF : Annihilates v (T.F 5)) : v = 0 := by
  have h10 := hT.open_ten_le hp
  have hn : 0 < n := by omega
  have hc := hT.c_first hn
  obtain ⟨-, ξ, hξ0, -, u₄, -, hu₄, hu₄F, -, -, -, -, hev, -, hu₄C⟩ := hT.opening hp hdim
  have hu₄0 : u₄ ≠ 0 := by
    intro h
    have := hev X (by simp) (by simp)
    rw [h, zero_dotProduct, eval_X] at this
    exact hξ0 this.symm
  -- TeX 829–832: `v A = κ u₄`, `v (C - c₆) = ρ u₄`
  obtain ⟨κ, ρ, hA, hC⟩ := hT.open_ab (r := 4) (by omega) hv hvF hu₄ hu₄F hu₄0
  -- TeX 833–835
  have key : ∀ P : K[X], P.natDegree ≤ 4 → X ^ 2 ∣ P →
      u₄ ⬝ᵥ (aeval (diagonal T.c) P *ᵥ T.η) = P.eval ξ ∧
      v ⬝ᵥ (aeval (diagonal T.c) P *ᵥ T.η) = κ * (derivative P).eval ξ := by
    intro P hP4 hP2
    obtain ⟨hP0, hQ0⟩ := six_eval_zero hP2
    have hQ3 : (derivative P).natDegree ≤ 3 :=
      (natDegree_derivative_le P).trans (by omega)
    refine ⟨hev P hP0 hP4, ?_⟩
    have hmem := T.pair_A_aeval_sub_mem_F (m := 3) hQ3
    rw [open_polyJ_derivative, hP0, map_zero, sub_zero] at hmem
    have h1 := hvF _ (T.pair_F_mono (by norm_num : 3 + 1 ≤ 5) hmem)
    rw [dotProduct_sub, sub_eq_zero] at h1
    have hz : (aeval T.C (derivative P) *ᵥ T.η) ⟨0, hn⟩ = 0 := by
      obtain ⟨R, hR⟩ : X ∣ derivative P := by
        rw [X_dvd_iff, coeff_zero_eq_eval_zero]; exact hQ0
      rw [hR, map_mul, aeval_X, ← mulVec_mulVec, T.C_mulVec, hc, zero_mul]
    change v ⬝ᵥ (aeval T.C P *ᵥ T.η) = _
    rw [← h1, dotProduct_mulVec, ← open_restrH_dot hn hz, hA, smul_dotProduct,
      hev _ hQ0 (by omega), smul_eq_mul]
  -- TeX 836–837: `lem:differentiation` with `D = C`, `z = η`, `χ = c₆`
  have hD := differentiation K n T.c T.η u₄ v ξ κ (T.c ⟨5, by omega⟩) ρ hu₄C hξ0 key (by
    rw [Matrix.vecMul_sub, Matrix.vecMul_smul, Matrix.vecMul_one]
    exact hC)
  -- TeX 838–839: `prefix_eigen`
  have hvC : v ᵥ* T.C = T.c ⟨5, by omega⟩ • v := by
    rw [← sub_eq_zero]
    rw [hD.2, zero_smul] at hC
    exact hC
  refine hT.prefix_eigen (lam := T.c ⟨5, by omega⟩) (open_supp_mono hv le_rfl (by omega))
    (open_annih_mono T (ℓ := 2) hvF (by norm_num)) ?_ ?_
  · rw [hA, hD.1, zero_smul]
  · rw [hvC, open_restrH_smul, open_restrH_of_supp le_rfl hv]

/-- **`lem:six`, second sentence** (TeX 824–825, 840): in the situation of `lem:opening`,
`dim F₅ ≥ 5` (`F₅` takes all values at the five stages `2, …, 6`). The TeX's "so" needs `n ≥ 6`,
which holds since `n ≥ 10` (`IsMinimal.open_ten_le`, from `thm:count`). -/
theorem IsMinimal.six_finrank [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) : 5 ≤ finrank K (T.F 5) := by
  have h10 := hT.open_ten_le hp
  let φ : T.F 5 →ₗ[K] (Fin 5 → K) :=
    { toFun := fun x k => (x : Fin n → K) ⟨k + 1, by have := k.isLt; omega⟩
      map_add' := fun _ _ => rfl
      map_smul' := fun _ _ => rfl }
  have hs : Function.Surjective φ := by
    intro y
    obtain ⟨x, hx, hxy⟩ := six_surj_of_rows (T.F 5) 6
      (fun u hu huF => hT.six_eq_zero hp hdim hu huF)
      (fun i => if h : 1 ≤ (i : ℕ) ∧ (i : ℕ) ≤ 5 then y ⟨i - 1, by omega⟩ else 0)
    refine ⟨⟨x, hx⟩, funext fun k => ?_⟩
    have hk := k.isLt
    have e := hxy ⟨k + 1, by omega⟩ (by simp) (by simp only; omega)
    show x ⟨k + 1, _⟩ = y k
    rw [e]
    split_ifs with h
    · congr 1
    · exact (h ⟨by simp, by simp only; omega⟩).elim
  have h := LinearMap.finrank_range_le φ
  rw [LinearMap.range_eq_top.2 hs, finrank_top, Module.finrank_fin_fun] at h
  exact h

/-- **`cor:surplus`** (TeX 936–941): for a minimal generalized tableau of order `p ≥ 8`,
`dim F₅ ≥ 5`, and `dim F_k ≥ k` for `5 ≤ k ≤ p - 1` (written `k + 1 ≤ p`). No hypothesis on
`dim F₄`: the case `dim F₄ ≥ 4` is `lem:growth`, the case `dim F₄ = 3` is `lem:six`. -/
theorem IsMinimal.surplus [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p) :
    5 ≤ finrank K (T.F 5) ∧ ∀ k, 5 ≤ k → k + 1 ≤ p → k ≤ finrank K (T.F k) := by
  have hlt : ∀ j, 1 ≤ j → j + 2 ≤ p → finrank K (T.F j) < finrank K (T.F (j + 1)) :=
    fun j h1 h2 => Submodule.finrank_lt_finrank_of_lt
      (lt_of_le_of_ne (T.pair_F_mono (by omega)) (hT.F_ne_F_succ h1 h2))
  have hF4 := hT.finrank_F_ge (j := 4) (by norm_num) (by omega)
  have h5 : 5 ≤ finrank K (T.F 5) := by
    by_cases h4 : 4 ≤ finrank K (T.F 4)
    · have : finrank K (T.F 4) < finrank K (T.F 5) := hlt 4 (by norm_num) (by omega)
      omega
    · have h1 : finrank K (T.F 1) = 0 := by rw [T.F_one, finrank_bot]
      have a1 : finrank K (T.F 1) < finrank K (T.F 2) := hlt 1 (by norm_num) (by omega)
      have a2 : finrank K (T.F 2) < finrank K (T.F 3) := hlt 2 (by norm_num) (by omega)
      have a3 : finrank K (T.F 3) < finrank K (T.F 4) := hlt 3 (by norm_num) (by omega)
      refine hT.six_finrank hp fun j hj1 hj4 => ?_
      interval_cases j <;> omega
  refine ⟨h5, fun k hk5 hkp => ?_⟩
  induction k, hk5 using Nat.le_induction with
  | base => exact h5
  | succ k hk ih =>
    have a := hlt k (by omega) (by omega)
    have b := ih (by omega)
    omega

open Classical in
/-- **`eq:fourteen`, in the TeX's form** (TeX 942–946): for `p = 10`,
`n ≥ dim E₅ + dim F̂₄ = 6 + dim F₅ + dim F̂₄` (eq:cut-E and `lem:sep`), with `dim F₅ ≥ 5`
(`cor:surplus`) and `dim F̂₄ ≥ 3 + [b μ̂₁ ≠ 0]` (`lem:growth`), so
`n ≥ (6 + 5) + 3 + [b μ̂₁ ≠ 0]`. The three terms are stated separately so that the case of
equality (used in `thm:ten`, TeX 958–960) can be read off. -/
theorem IsMinimal.fourteen_count [CharZero K] {T : GTab K n} (hT : T.IsMinimal 10) :
    6 + finrank K (T.F 5) + finrank K (T.Fhat 4) ≤ n ∧ 5 ≤ finrank K (T.F 5) ∧
      3 + (if T.b ᵥ* T.muHat 1 ≠ 0 then 1 else 0) ≤ finrank K (T.Fhat 4) := by
  have hn := hT.pos (by norm_num)
  have hη := hT.eta_first_ne hn
  have hcut := hT.1.cut_E (k := 4) (ℓ := 5) (by norm_num)
  have hE := hT.1.finrank_E hn hη (ℓ := 5) (by norm_num)
  have h5 := (hT.surplus (by norm_num)).1
  have hFh := hT.finrank_Fhat_ge (j := 4) (by norm_num) (by norm_num)
  refine ⟨by omega, h5, ?_⟩
  split_ifs at hFh ⊢ <;> omega

/-- **`eq:fourteen`** (TeX 942–946): a minimal generalized tableau of order 10 has at least 14
stages. -/
theorem IsMinimal.fourteen [CharZero K] {T : GTab K n} (hT : T.IsMinimal 10) : 14 ≤ n := by
  obtain ⟨h1, h2, h3⟩ := hT.fourteen_count
  have : 3 ≤ finrank K (T.Fhat 4) := le_trans (Nat.le_add_right _ _) h3
  omega

end GTab

end RKShort

end
