import RKShort.Prefix
import RKShort.Sep
import RKShort.Count

/-!
# `lem:opening` (TeX 663–720)

`writeup/proof/short_proofs.tex`, Section "The first five stages", `lem:opening` and its proof.
The corollaries `cor:g` and `cor:five-stage-orthogonality` are in `RKShort/OpeningCor.lean`.

Stages are numbered as in the TeX, from 1 (`SupportedOn v a b`, `RKShort/Support.lean`): TeX stage
`i` is the index `⟨i - 1, _⟩ : Fin n`, so `c₄ = T.c ⟨3, _⟩` and `c₅ = T.c ⟨4, _⟩`. A row "on `H`"
(TeX 630) has first entry zero; a product such as `u A` taken on `H` is `restrH (u ᵥ* T.A)`.

The hypothesis `dim F_j = j - 1` for `1 ≤ j ≤ 4` is written `finrank K (T.F j) + 1 = j`.

Notation of the proof (TeX 682–692), used in the helper lemmas: `u_j` (`j = 2, 3, 4`) is a nonzero
row on stages `2, …, j + 1` annihilating `F_j`; `eq:ab` is `u_j A = α_j u_{j-1}`,
`u_j (C - c_{j+1}) = β_j u_{j-1}` on `H`; instead of `ν_k(u) = u C^k η / k!` the Lean proof uses the
moments `u C^k η` (no factorials), so `eq:nu` reads
`u_j C^(k+1) η = (k+1) α_j u_{j-1} C^k η` and
`u_j C^(k+1) η - c_{j+1} u_j C^k η = β_j u_{j-1} C^k η`.

Helper lemmas carry the prefix `open_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

/-! ## Polynomial and scalar helpers -/

/-- `(J P)' = P`. -/
theorem open_derivative_polyJ [CharZero K] (P : K[X]) : derivative (RK.polyJ P) = P := by
  induction P using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, derivative_add, hp, hq]
  | monomial k c =>
    rw [RK.polyJ_monomial, derivative_monomial, Nat.add_sub_cancel]
    congr 1
    have hk : ((k : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero k
    push_cast
    rw [mul_comm, ← mul_assoc, mul_inv_cancel₀ hk, one_mul]

/-- `J (Q') = Q - Q(0)`. -/
theorem open_polyJ_derivative [CharZero K] (Q : K[X]) :
    RK.polyJ (derivative Q) = Q - Polynomial.C (Q.eval 0) := by
  induction Q using Polynomial.induction_on' with
  | add p q hp hq =>
    rw [derivative_add, map_add, hp, hq, eval_add, map_add]
    ring
  | monomial k c =>
    rcases k with _ | m
    · simp
    · rw [derivative_monomial, Nat.add_sub_cancel, RK.polyJ_monomial, eval_monomial,
        zero_pow (Nat.succ_ne_zero m), mul_zero, map_zero, sub_zero]
      congr 1
      have hm : ((m : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero m
      push_cast
      rw [mul_comm c, ← mul_assoc, inv_mul_cancel₀ hm, one_mul]

/-- Linearity: if a functional `L` and the row `u` agree on `C^k η` for `1 ≤ k ≤ m`, they agree
on `P(C) η` for every `P` with `P(0) = 0` and `deg P ≤ m`. -/
theorem open_dot_aeval {n : ℕ} (T : GTab K n) (u : Fin n → K) (L : K[X] →ₗ[K] K) (m : ℕ)
    (h : ∀ k, 1 ≤ k → k ≤ m → u ⬝ᵥ (T.C ^ k *ᵥ T.η) = L (X ^ k)) {P : K[X]}
    (hP0 : P.eval 0 = 0) (hPm : P.natDegree ≤ m) :
    u ⬝ᵥ (aeval T.C P *ᵥ T.η) = L P := by
  have key : ∀ Q : K[X], Q.natDegree ≤ m →
      u ⬝ᵥ (aeval T.C (Q - Polynomial.C (Q.coeff 0)) *ᵥ T.η) = L (Q - Polynomial.C (Q.coeff 0)) := by
    intro Q hQ
    refine GTab.pair_poly_induction (fun Q : K[X] =>
      u ⬝ᵥ (aeval T.C (Q - Polynomial.C (Q.coeff 0)) *ᵥ T.η) = L (Q - Polynomial.C (Q.coeff 0)))
      ?_ ?_ ?_ ?_ hQ
    · simp
    · intro P Q hP hQ
      have e : P + Q - Polynomial.C ((P + Q).coeff 0) =
          (P - Polynomial.C (P.coeff 0)) + (Q - Polynomial.C (Q.coeff 0)) := by
        rw [coeff_add, map_add]; ring
      rw [e, map_add, add_mulVec, dotProduct_add, map_add, hP, hQ]
    · intro a P hP
      have e : a • P - Polynomial.C ((a • P).coeff 0) = a • (P - Polynomial.C (P.coeff 0)) := by
        simp only [Polynomial.smul_eq_C_mul, coeff_C_mul, map_mul]; ring
      rw [e, map_smul, smul_mulVec, dotProduct_smul, map_smul, hP]
    · intro i hi
      rcases Nat.eq_zero_or_pos i with rfl | hi0
      · simp
      · simp only [coeff_X_pow, show (0 : ℕ) ≠ i by omega, ite_false, map_zero, sub_zero,
          aeval_X_pow]
        exact h i hi0 hi
  have := key P hPm
  rwa [coeff_zero_eq_eval_zero, hP0, map_zero, sub_zero] at this

/-- The scalar algebra of Step 3 (TeX 708–713), in moments `s_k = u₃ C^k η` (`s_k = k! a_k`):
the two forms of `eq:two` for `k = 1, 2` and Step 1 force `c₄ = c₅`. -/
theorem open_step3_alg [CharZero K] {s₁ s₂ s₃ θ θ' c₄ c₅ : K}
    (e1 : (3 - θ) * s₂ = 2 * c₅ * s₁) (e2 : (4 - θ) * s₃ = 3 * c₅ * s₂)
    (e3 : (2 - θ') * s₂ = 2 * c₄ * s₁) (e4 : (3 - θ') * s₃ = 3 * c₄ * s₂)
    (h12 : ¬ (s₁ = 0 ∧ s₂ = 0)) : c₄ = c₅ := by
  by_contra hne
  have hd : c₅ - c₄ ≠ 0 := sub_ne_zero.mpr (Ne.symm hne)
  have f1 : (1 - θ + θ') * s₂ = 2 * (c₅ - c₄) * s₁ := by linear_combination e1 - e3
  have f2 : (1 - θ + θ') * s₃ = 3 * (c₅ - c₄) * s₂ := by linear_combination e2 - e4
  by_cases hD : 1 - θ + θ' = 0
  · apply h12
    rw [hD, zero_mul] at f1 f2
    have g1 : (c₅ - c₄) * s₁ = 0 := by linear_combination -f1 / 2
    have g2 : (c₅ - c₄) * s₂ = 0 := by linear_combination -f2 / 3
    exact ⟨(mul_eq_zero.mp g1).resolve_left hd, (mul_eq_zero.mp g2).resolve_left hd⟩
  · have hs1 : s₁ ≠ 0 := by
      intro h0
      apply h12
      refine ⟨h0, ?_⟩
      rw [h0, mul_zero] at f1
      exact (mul_eq_zero.mp f1).resolve_left hD
    have hs2 : s₂ ≠ 0 := by
      intro h0
      rw [h0, mul_zero] at f1
      have : (c₅ - c₄) * s₁ = 0 := by linear_combination -f1 / 2
      exact (mul_eq_zero.mp this).elim hd hs1
    have k1 : ((3 - θ) * (c₅ - c₄) - c₅ * (1 - θ + θ')) * s₁ = 0 := by
      linear_combination (1 / 2 : K) * ((1 - θ + θ') * e1 - (3 - θ) * f1)
    have k2 : ((4 - θ) * (c₅ - c₄) - c₅ * (1 - θ + θ')) * s₂ = 0 := by
      linear_combination (1 / 3 : K) * ((1 - θ + θ') * e2 - (4 - θ) * f2)
    have m1 := (mul_eq_zero.mp k1).resolve_right hs1
    have m2 := (mul_eq_zero.mp k2).resolve_right hs2
    exact hd (by linear_combination m2 - m1)

namespace GTab

variable {n p : ℕ}

/-! ## Rows and columns near the first stages -/

/-- `n ≥ 10` for `p ≥ 8` (`thm:count`, quoted at TeX 684). -/
theorem IsMinimal.open_ten_le [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p) :
    10 ≤ n := by
  rcases Nat.even_or_odd p with ⟨q, hq⟩ | ⟨q, hq⟩
  · have := (hT.count_even (q := q) (by omega) (by omega)).2
    omega
  · have := (hT.count_odd (q := q) (by omega) (by omega)).2
    omega

/-- A row supported on stages `a, …` with `a ≥ 2` is unchanged by `restrH`. -/
theorem open_restrH_of_supp {u : Fin n → K} {a b : ℕ} (ha : 2 ≤ a) (hu : SupportedOn u a b) :
    restrH u = u := by
  funext i
  simp only [restrH]
  split_ifs with h
  · exact (hu i (fun h' => by omega)).symm
  · rfl

theorem open_restrH_smul (a : K) (u : Fin n → K) : restrH (a • u) = a • restrH u := by
  funext i
  simp only [restrH, Pi.smul_apply, smul_eq_mul]
  split_ifs <;> simp

/-- A row acting on a column with first entry zero: `restrH` does not change the product. -/
theorem open_restrH_dot {v x : Fin n → K} (hn : 0 < n) (hx : x ⟨0, hn⟩ = 0) :
    restrH v ⬝ᵥ x = v ⬝ᵥ x := by
  simp only [dotProduct, restrH]
  refine Finset.sum_congr rfl fun i _ => ?_
  split_ifs with h
  · have hi : i = ⟨0, hn⟩ := Fin.ext h
    simp [hi, hx]
  · rfl

theorem open_supp_mono {u : Fin n → K} {a b a' b' : ℕ} (hu : SupportedOn u a b) (ha : a' ≤ a)
    (hb : b ≤ b') : SupportedOn u a' b' :=
  fun i hi => hu i (fun h => hi ⟨by omega, by omega⟩)

theorem open_supp_smul {u : Fin n → K} {a b : ℕ} (c : K) (hu : SupportedOn u a b) :
    SupportedOn (c • u) a b := fun i hi => by simp [hu i hi]

theorem open_annih_smul {u : Fin n → K} {S : Submodule K (Fin n → K)} (c : K)
    (hu : Annihilates u S) : Annihilates (c • u) S := fun x hx => by
  rw [smul_dotProduct, hu x hx, smul_zero]

theorem open_annih_mono (T : GTab K n) {u : Fin n → K} {ℓ ℓ' : ℕ} (hu : Annihilates u (T.F ℓ'))
    (hl : ℓ ≤ ℓ') : Annihilates u (T.F ℓ) := fun x hx => hu x (T.pair_F_mono hl hx)

/-- `(C^k η)₁ = 0` for `k ≥ 1`, since `c₁ = 0`. -/
theorem IsMinimal.open_pow_eta_zero {T : GTab K n} (hT : T.IsMinimal p) (hn : 0 < n) {k : ℕ}
    (hk : 1 ≤ k) : (T.C ^ k *ᵥ T.η) ⟨0, hn⟩ = 0 := by
  rw [GTab.C, diagonal_pow, mulVec_diagonal, Pi.pow_apply, hT.c_first hn, zero_pow (by omega),
    zero_mul]

/-- A row on stages `2, 3, 4` against a column vanishing at stages `1, 2, 3`: only stage 4
contributes. -/
theorem open_stage4 {u y : Fin n → K} (h3 : 3 < n) (hu : SupportedOn u 2 4)
    (hy : ∀ i : Fin n, (i : ℕ) < 3 → y i = 0) : u ⬝ᵥ y = u ⟨3, h3⟩ * y ⟨3, h3⟩ := by
  rw [dotProduct, Finset.sum_eq_single ⟨3, h3⟩]
  · intro b _ hb
    have hb' : (b : ℕ) ≠ 3 := fun h => hb (Fin.ext h)
    rcases Nat.lt_or_ge (b : ℕ) 3 with h | h
    · rw [hy b h, mul_zero]
    · rw [hu b (by omega), zero_mul]
  · intro h
    exact absurd (Finset.mem_univ _) h

/-- Every `P(C) η` with `deg P ≤ ℓ` is the column of an expression of lengths `≤ ℓ` with
polynomial `P`. Any tableau. -/
theorem open_exists_expr (T : GTab K n) {ℓ : ℕ} {P : K[X]} (hP : P.natDegree ≤ ℓ) :
    ∃ y ∈ exprLE K ℓ, colPoly y = P ∧ T.col y = aeval T.C P *ᵥ T.η := by
  refine pair_poly_induction (fun P : K[X] =>
    ∃ y ∈ exprLE K ℓ, colPoly y = P ∧ T.col y = aeval T.C P *ᵥ T.η) ?_ ?_ ?_ ?_ hP
  · exact ⟨0, zero_mem _, map_zero _, by simp⟩
  · rintro P Q ⟨y, hy, h1, h2⟩ ⟨y', hy', h1', h2'⟩
    exact ⟨y + y', add_mem hy hy', by rw [map_add, h1, h1'],
      by rw [map_add, h2, h2', map_add, add_mulVec]⟩
  · rintro a P ⟨y, hy, h1, h2⟩
    exact ⟨a • y, Submodule.smul_mem _ a hy, by rw [map_smul, h1],
      by rw [map_smul, h2, map_smul, smul_mulVec]⟩
  · intro i hi
    refine ⟨Finsupp.single (List.replicate i Letter.C) 1,
      single_mem_exprLE (by simpa using hi) 1, ?_, ?_⟩
    · rw [colPoly_single, one_smul, wpoly_replicate_C_one]
    · rw [T.col_single, one_smul, T.word_replicate_C, aeval_X_pow]

/-- Existence of `u_r` (TeX 684): if `dim F_r < r` and `r < n`, some nonzero row on stages
`2, …, r + 1` annihilates `F_r`. Any generalized tableau. -/
theorem open_exists_row (T : GTab K n) {r : ℕ} (hr : r < n) (hdim : finrank K (T.F r) < r) :
    ∃ u : Fin n → K, u ≠ 0 ∧ SupportedOn u 2 (r + 1) ∧ Annihilates u (T.F r) := by
  classical
  let e : (Fin r → K) →ₗ[K] (Fin n → K) :=
    { toFun := fun y i => if h : 1 ≤ (i : ℕ) ∧ (i : ℕ) ≤ r then y ⟨i - 1, by omega⟩ else 0
      map_add' := by
        intro y y'
        funext i
        simp only [Pi.add_apply]
        split_ifs <;> simp
      map_smul' := by
        intro a y
        funext i
        simp only [Pi.smul_apply, RingHom.id_apply]
        split_ifs <;> simp }
  have he : ∀ y i, e y i = if h : 1 ≤ (i : ℕ) ∧ (i : ℕ) ≤ r then y ⟨i - 1, by omega⟩ else 0 :=
    fun _ _ => rfl
  let φ : (Fin r → K) →ₗ[K] (T.F r →ₗ[K] K) :=
    LinearMap.mk₂ K (fun y x => e y ⬝ᵥ (x : Fin n → K))
      (fun y y' x => by simp [add_dotProduct]) (fun a y x => by simp [smul_dotProduct])
      (fun y x x' => by simp [dotProduct_add]) (fun a y x => by simp [dotProduct_smul])
  have hφ : ∀ y (x : T.F r), φ y x = e y ⬝ᵥ (x : Fin n → K) := fun _ _ => rfl
  have hlt : finrank K (T.F r →ₗ[K] K) < finrank K (Fin r → K) := by
    rw [Module.finrank_fin_fun]
    have h : finrank K (Module.Dual K (T.F r)) = finrank K (T.F r) := Subspace.dual_finrank_eq
    exact h ▸ hdim
  obtain ⟨y, hy, hy0⟩ := (Submodule.ne_bot_iff _).mp (LinearMap.ker_ne_bot_of_finrank_lt hlt)
  refine ⟨e y, ?_, ?_, ?_⟩
  · obtain ⟨j, hj⟩ := Function.ne_iff.mp hy0
    intro h0
    apply hj
    have := congrFun h0 ⟨j + 1, by omega⟩
    rw [he] at this
    split_ifs at this with hc
    · simpa using this
    · exfalso
      apply hc
      simp only
      omega
  · intro i hi
    rw [he]
    split_ifs with hc
    · exfalso
      omega
    · rfl
  · intro x hx
    have := LinearMap.congr_fun (LinearMap.mem_ker.mp hy) ⟨x, hx⟩
    rw [hφ, LinearMap.zero_apply] at this
    exact this

/-- Uniqueness up to a factor (TeX 685, from `prefix_next`): every row on stages `2, …, r + 1`
annihilating `F_r` is a multiple of a given nonzero one. -/
theorem IsMinimal.open_multiple [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (r : ℕ)
    {u₁ u : Fin n → K} (h1 : SupportedOn u₁ 2 (r + 1)) (h1F : Annihilates u₁ (T.F r))
    (h10 : u₁ ≠ 0) (hu : SupportedOn u 2 (r + 1)) (huF : Annihilates u (T.F r)) :
    ∃ a : K, u = a • u₁ := by
  obtain ⟨u₀, h⟩ := hT.prefix_next r
  obtain ⟨a₁, e₁⟩ := h u₁ h1 h1F
  obtain ⟨a, e⟩ := h u hu huF
  have ha₁ : a₁ ≠ 0 := by
    rintro rfl
    exact h10 (by rw [e₁, zero_smul])
  exact ⟨a / a₁, by rw [e, e₁, smul_smul, div_mul_cancel₀ _ ha₁]⟩

/-- **`eq:ab`** (TeX 686–688), for the pair `(u_{r+2}, u_{r+1})` in the TeX's numbering (`r = 2, 3`
gives `j = 3, 4`): `u A = α u'` and `u (C - c_{r+2}) = β u'` on `H`. The second identity holds on all
of `K^n`, since `u` has first entry zero and `C` is diagonal. -/
theorem IsMinimal.open_ab [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {r : ℕ}
    (hr : r + 1 < n) {u u' : Fin n → K} (hu : SupportedOn u 2 (r + 2))
    (huF : Annihilates u (T.F (r + 1))) (hu' : SupportedOn u' 2 (r + 1))
    (hu'F : Annihilates u' (T.F r)) (hu'0 : u' ≠ 0) :
    ∃ α β : K, restrH (u ᵥ* T.A) = α • u' ∧ u ᵥ* T.C - T.c ⟨r + 1, hr⟩ • u = β • u' := by
  have hn : 0 < n := by omega
  have hc := hT.c_first hn
  have hF0 : ∀ x ∈ T.F r, x ⟨0, hn⟩ = 0 := fun x hx => T.F_apply_zero hn hc hx
  have hAs : SupportedOn (restrH (u ᵥ* T.A)) 2 (r + 1) := by
    intro i hi
    simp only [restrH]
    split_ifs with h0
    · rfl
    · simp only [vecMul, dotProduct]
      refine Finset.sum_eq_zero fun k _ => ?_
      by_cases hk : (k : ℕ) ≤ i
      · rw [T.strictLower _ _ (Fin.le_iff_val_le_val.mpr hk), mul_zero]
      · rw [hu k (by omega), zero_mul]
  have hAF : Annihilates (restrH (u ᵥ* T.A)) (T.F r) := by
    intro x hx
    rw [open_restrH_dot hn (hF0 x hx), ← dotProduct_mulVec]
    exact huF _ (T.A_mulVec_mem_F hx)
  have hCs : SupportedOn (u ᵥ* T.C - T.c ⟨r + 1, hr⟩ • u) 2 (r + 1) := by
    intro i hi
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, T.vecMul_C]
    by_cases hir : (i : ℕ) = r + 1
    · have : i = ⟨r + 1, hr⟩ := Fin.ext hir
      rw [this]
      ring
    · rw [hu i (by omega)]
      ring
  have hCF : Annihilates (u ᵥ* T.C - T.c ⟨r + 1, hr⟩ • u) (T.F r) := by
    intro x hx
    rw [sub_dotProduct, smul_dotProduct, ← dotProduct_mulVec, huF _ (T.C_mulVec_mem_F hx),
      huF _ (T.pair_F_mono (Nat.le_succ r) hx), smul_zero, sub_zero]
  obtain ⟨α, hα⟩ := hT.open_multiple r hu' hu'F hu'0 hAs hAF
  obtain ⟨β, hβ⟩ := hT.open_multiple r hu' hu'F hu'0 hCs hCF
  exact ⟨α, β, hα, hβ⟩

/-- **`eq:diag`** (TeX 689–692): if `c_{r+1} = c_{r+2}` (TeX numbering) and `u'` has a nonzero
entry at stage `r + 1`, then `β = 0` in `u (C - c_{r+2}) = β u'`. -/
theorem open_diag (T : GTab K n) {r : ℕ} (hr : r + 1 < n) {u u' : Fin n → K} {β : K}
    (hC : u ᵥ* T.C - T.c ⟨r + 1, hr⟩ • u = β • u') (hu'r : u' ⟨r, by omega⟩ ≠ 0)
    (hcc : T.c ⟨r, by omega⟩ = T.c ⟨r + 1, hr⟩) : β = 0 := by
  have h := congrFun hC ⟨r, by omega⟩
  simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, T.vecMul_C, hcc] at h
  have h' : β * u' ⟨r, by omega⟩ = 0 := by rw [← h]; ring
  exact (mul_eq_zero.mp h').resolve_right hu'r

/-- **`eq:nu`, first identity** (TeX 693–696), in moments: for `1 ≤ k ≤ j - 1`,
`u C^(k+1) η = (k+1) α u' C^k η` when `u` annihilates `F_j` and `u A = α u'` on `H`. -/
theorem IsMinimal.open_nu_A [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {j k : ℕ}
    (hk : 1 ≤ k) (hkj : k + 1 ≤ j) {u u' : Fin n → K} {α : K} (huF : Annihilates u (T.F j))
    (hA : restrH (u ᵥ* T.A) = α • u') :
    u ⬝ᵥ (T.C ^ (k + 1) *ᵥ T.η) = ((k : K) + 1) * α * (u' ⬝ᵥ (T.C ^ k *ᵥ T.η)) := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp [dotProduct]
  have hmem : T.mu (k + 1) *ᵥ T.η ∈ T.F j :=
    T.pair_F_mono hkj (Submodule.subset_span
      ⟨[], k + 1, by omega, by simp, by rw [T.word_nil, Matrix.one_mul]⟩)
  have h0 := huF _ hmem
  have hz := hT.open_pow_eta_zero hn hk
  have h1 : u ⬝ᵥ (T.A *ᵥ (T.C ^ k *ᵥ T.η)) = α * (u' ⬝ᵥ (T.C ^ k *ᵥ T.η)) := by
    rw [dotProduct_mulVec, ← open_restrH_dot hn hz, hA, smul_dotProduct, smul_eq_mul]
  have e : T.mu (k + 1) *ᵥ T.η =
      T.A *ᵥ (T.C ^ k *ᵥ T.η) - (1 / ((k : K) + 1)) • (T.C ^ (k + 1) *ᵥ T.η) := by
    simp only [GTab.mu, Nat.add_sub_cancel, sub_mulVec, smul_mulVec, mulVec_mulVec, Nat.cast_add,
      Nat.cast_one]
  rw [e, dotProduct_sub, dotProduct_smul, h1, smul_eq_mul] at h0
  have hk1 : ((k : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero k
  have hinv : ((k : K) + 1) * (1 / ((k : K) + 1)) = 1 := mul_one_div_cancel hk1
  linear_combination (-((k : K) + 1)) * h0 + (-(u ⬝ᵥ (T.C ^ (k + 1) *ᵥ T.η))) * hinv

/-- **`eq:nu`, second identity** (TeX 693–696), in moments. Any tableau, any `k`. -/
theorem open_nu_C (T : GTab K n) (k : ℕ) {u u' : Fin n → K} {c β : K}
    (hC : u ᵥ* T.C - c • u = β • u') :
    u ⬝ᵥ (T.C ^ (k + 1) *ᵥ T.η) - c * (u ⬝ᵥ (T.C ^ k *ᵥ T.η)) =
      β * (u' ⬝ᵥ (T.C ^ k *ᵥ T.η)) := by
  have h : (u ᵥ* T.C - c • u) ⬝ᵥ (T.C ^ k *ᵥ T.η) = (β • u') ⬝ᵥ (T.C ^ k *ᵥ T.η) := by rw [hC]
  rw [sub_dotProduct, smul_dotProduct, smul_dotProduct, ← dotProduct_mulVec, mulVec_mulVec,
    ← pow_succ', smul_eq_mul, smul_eq_mul] at h
  exact h

/-! ## Step 1 (TeX 693–701) -/

/-- A column vanishing at the indices `< m` (TeX stages `1, …, m`) is mapped by `A` to a column
vanishing at the indices `≤ m` (strict lower triangularity). -/
theorem open_A_vanish (T : GTab K n) {x : Fin n → K} {m : ℕ}
    (hx : ∀ i : Fin n, (i : ℕ) < m → x i = 0) : ∀ i : Fin n, (i : ℕ) ≤ m → (T.A *ᵥ x) i = 0 := by
  intro i hi
  simp only [mulVec, dotProduct]
  refine Finset.sum_eq_zero fun k _ => ?_
  by_cases hk : (i : ℕ) ≤ k
  · rw [T.strictLower _ _ (Fin.le_iff_val_le_val.mpr hk), zero_mul]
  · rw [hx k (by omega), mul_zero]

/-- The last paragraph of Step 1 (TeX 698–701): `C z = y` and `C y = m A y` force `y = 0`
(induction over the stages: at the first nonzero entry of `y`, `(A y)_j = 0` but `(C y)_j ≠ 0`). -/
theorem open_jordan (T : GTab K n) {y z : Fin n → K} {m : K} (hz : T.C *ᵥ z = y)
    (hy : T.C *ᵥ y = m • (T.A *ᵥ y)) : y = 0 := by
  have key : ∀ j : ℕ, ∀ i : Fin n, (i : ℕ) < j → y i = 0 := by
    intro j
    induction j with
    | zero => intro i hi; exact absurd hi (Nat.not_lt_zero _)
    | succ j ih =>
      intro i hi
      rcases Nat.lt_or_ge (i : ℕ) j with h | h
      · exact ih i h
      · have hAy := T.open_A_vanish ih i (by omega)
        have h1 := congrFun hy i
        have h2 := congrFun hz i
        rw [T.C_mulVec, Pi.smul_apply, hAy, smul_zero] at h1
        rw [T.C_mulVec] at h2
        rw [← h2] at h1 ⊢
        rcases mul_eq_zero.mp h1 with h3 | h3
        · rw [h3, zero_mul]
        · exact h3
  funext i
  exact key (i + 1) i (by omega)

/-- `lem:sep` applied to `P(C) η` (TeX 698): for `2ℓ ≤ p` and `deg P ≤ ℓ`, `P(C) η ∈ F_ℓ` forces
`P = 0`. -/
theorem IsMinimal.open_aeval_mem_F [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    (hp : 1 ≤ p) {ℓ : ℕ} (hℓ : 2 * ℓ ≤ p) {P : K[X]} (hP : P.natDegree ≤ ℓ)
    (hPF : aeval T.C P *ᵥ T.η ∈ T.F ℓ) : P = 0 := by
  obtain ⟨y, hy, hyP, hyc⟩ := T.open_exists_expr hP
  obtain ⟨y', hy', hy'0, hy'c⟩ := (T.mem_F_iff).1 hPF
  have hn := hT.pos hp
  have h := hT.1.colPoly_unique hn (hT.eta_first_ne hn) hℓ hy hy' (by rw [hyc, hy'c])
  rw [← hyP, h, hy'0]

/-- **Step 1** (TeX 693–701): for `i = 1, 2`, the moments `u₃ C^i η` and `u₃ C^(i+1) η` do not
both vanish (equivalently, not `a_i = a_{i+1} = 0`). -/
theorem IsMinimal.open_step1 [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hdim4 : finrank K (T.F 4) + 1 = 4) {u₃ : Fin n → K} (hu : SupportedOn u₃ 2 4)
    (huF : Annihilates u₃ (T.F 3)) (h3 : 3 < n) (hu4 : u₃ ⟨3, h3⟩ ≠ 0) {i : ℕ} (hi1 : 1 ≤ i)
    (hi2 : i ≤ 2) :
    ¬ (u₃ ⬝ᵥ (T.C ^ i *ᵥ T.η) = 0 ∧ u₃ ⬝ᵥ (T.C ^ (i + 1) *ᵥ T.η) = 0) := by
  rintro ⟨hs1, hs2⟩
  have h10 := hT.open_ten_le hp
  have hn : 0 < n := by omega
  have hc := hT.c_first hn
  -- the columns `y_j = C^j η - f_j`, `f_j ∈ F₃` agreeing with `C^j η` at stages 2, 3 (TeX 694–695)
  have mk : ∀ j : ℕ, 1 ≤ j → u₃ ⬝ᵥ (T.C ^ j *ᵥ T.η) = 0 →
      ∃ f ∈ T.F 3, ∀ k : Fin n, (k : ℕ) < 4 → (T.C ^ j *ᵥ T.η - f) k = 0 := by
    intro j hj1 hsj
    obtain ⟨f, hf, hfe⟩ := hT.prefix_surj 3 (T.C ^ j *ᵥ T.η)
    have hlow : ∀ k : Fin n, (k : ℕ) < 3 → (T.C ^ j *ᵥ T.η - f) k = 0 := by
      intro k hk
      rw [Pi.sub_apply, sub_eq_zero]
      rcases Nat.eq_zero_or_pos (k : ℕ) with h0 | h0
      · have hk0 : k = ⟨0, hn⟩ := Fin.ext h0
        rw [hk0, hT.open_pow_eta_zero hn hj1, T.F_apply_zero hn hc hf]
      · exact (hfe k (by omega) (by omega)).symm
    refine ⟨f, hf, fun k hk => ?_⟩
    rcases Nat.lt_or_ge (k : ℕ) 3 with h | h
    · exact hlow k h
    · have hk3 : k = ⟨3, h3⟩ := Fin.ext (show (k : ℕ) = 3 by omega)
      have h0 : u₃ ⟨3, h3⟩ * (T.C ^ j *ᵥ T.η - f) ⟨3, h3⟩ = 0 := by
        rw [← open_stage4 h3 hu hlow, dotProduct_sub, hsj, huF f hf, sub_zero]
      rw [hk3]
      exact (mul_eq_zero.mp h0).resolve_left hu4
  obtain ⟨f₁, hf₁, hy₁⟩ := mk i hi1 hs1
  obtain ⟨f₂, hf₂, hy₂⟩ := mk (i + 1) (by omega) hs2
  have hCC1 : T.C *ᵥ (T.C ^ i *ᵥ T.η) = T.C ^ (i + 1) *ᵥ T.η := by
    rw [mulVec_mulVec, ← pow_succ']
  have hCC2 : T.C *ᵥ (T.C ^ (i + 1) *ᵥ T.η) = T.C ^ (i + 2) *ᵥ T.η := by
    rw [mulVec_mulVec, ← pow_succ']
  -- `C y_i = y_{i+1}`
  have hz₁ : T.C *ᵥ (T.C ^ i *ᵥ T.η - f₁) = T.C ^ (i + 1) *ᵥ T.η - f₂ := by
    have hmem : T.C *ᵥ (T.C ^ i *ᵥ T.η - f₁) - (T.C ^ (i + 1) *ᵥ T.η - f₂) ∈ T.F 4 := by
      have e : T.C *ᵥ (T.C ^ i *ᵥ T.η - f₁) - (T.C ^ (i + 1) *ᵥ T.η - f₂) = f₂ - T.C *ᵥ f₁ := by
        rw [mulVec_sub, hCC1]
        abel
      rw [e]
      exact sub_mem (T.pair_F_mono (by norm_num) hf₂) (T.C_mulVec_mem_F hf₁)
    have h0 := hT.prefix_col_eq_zero (r := 4) hdim4 hmem (fun k hk1 hk4 => by
      rw [Pi.sub_apply, T.C_mulVec, hy₁ k (by omega), hy₂ k (by omega), mul_zero, sub_zero])
    exact sub_eq_zero.mp h0
  -- `C y_{i+1} = (i+2) A y_{i+1}`
  have hi2 : ((i : K) + 2) ≠ 0 := by
    have h : ((i + 2 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    push_cast at h
    exact h
  have hmu : T.mu (i + 2) *ᵥ T.η ∈ T.F (i + 2) :=
    Submodule.subset_span ⟨[], i + 2, by omega, by simp, by rw [T.word_nil, Matrix.one_mul]⟩
  have e : ((i : K) + 2) • (T.mu (i + 2) *ᵥ T.η) =
      ((i : K) + 2) • (T.A *ᵥ (T.C ^ (i + 1) *ᵥ T.η)) - T.C ^ (i + 2) *ᵥ T.η := by
    rw [GTab.mu, show i + 2 - 1 = i + 1 by omega, sub_mulVec, smul_mulVec, ← mulVec_mulVec,
      smul_sub, smul_smul]
    push_cast
    rw [mul_one_div_cancel hi2, one_smul]
  have hz₂ : T.C *ᵥ (T.C ^ (i + 1) *ᵥ T.η - f₂) =
      ((i : K) + 2) • (T.A *ᵥ (T.C ^ (i + 1) *ᵥ T.η - f₂)) := by
    have hmem : T.C *ᵥ (T.C ^ (i + 1) *ᵥ T.η - f₂) -
        ((i : K) + 2) • (T.A *ᵥ (T.C ^ (i + 1) *ᵥ T.η - f₂)) ∈ T.F 4 := by
      have e2 : T.C *ᵥ (T.C ^ (i + 1) *ᵥ T.η - f₂) -
          ((i : K) + 2) • (T.A *ᵥ (T.C ^ (i + 1) *ᵥ T.η - f₂)) =
          -(((i : K) + 2) • (T.mu (i + 2) *ᵥ T.η)) - T.C *ᵥ f₂ +
            ((i : K) + 2) • (T.A *ᵥ f₂) := by
        rw [e, mulVec_sub, mulVec_sub, hCC2, smul_sub]
        abel
      rw [e2]
      exact add_mem (sub_mem (neg_mem (Submodule.smul_mem _ _ (T.pair_F_mono (by omega) hmu)))
        (T.C_mulVec_mem_F hf₂)) (Submodule.smul_mem _ _ (T.A_mulVec_mem_F hf₂))
    have hAy := T.open_A_vanish hy₂
    have h0 := hT.prefix_col_eq_zero (r := 4) hdim4 hmem (fun k hk1 hk4 => by
      rw [Pi.sub_apply, T.C_mulVec, hy₂ k (by omega), Pi.smul_apply, hAy k (by omega), mul_zero,
        smul_zero, sub_zero])
    exact sub_eq_zero.mp h0
  -- the stage-by-stage argument (TeX 698–701) gives `y_{i+1} = 0`, so `C^(i+1) η ∈ F₃`
  have hy0 := T.open_jordan hz₁ hz₂
  have hPF : aeval T.C (X ^ (i + 1) : K[X]) *ᵥ T.η ∈ T.F 3 := by
    rw [aeval_X_pow, sub_eq_zero.mp hy0]
    exact hf₂
  have := hT.open_aeval_mem_F (by omega) (ℓ := 3) (by omega)
    (by rw [natDegree_X_pow]; omega) hPF
  exact pow_ne_zero _ X_ne_zero this

/-! ## `lem:opening` -/

/-- **`lem:opening`** (TeX 666–720). Let `T` be a minimal generalized tableau of order `p ≥ 8` with
`dim F_j = j - 1` for `1 ≤ j ≤ 4`. Then `n ≥ 5` (in fact `n ≥ 10`, `open_ten_le`), and there are
`ξ ≠ 0` with `c₄ = c₅ = ξ` (indices `3`, `4`), a row `u₄` on stages `2, …, 5` annihilating `F₄` and a
row `u₃` on stages `2, 3, 4` annihilating `F₃`, each unique up to a factor (every row with the same
support and annihilation property is a multiple of it), such that for every `P` with `P(0) = 0`:
`u₄ P(C) η = P(ξ)` (`deg P ≤ 4`) and `u₃ P(C) η = ∫₀^ξ P = (J P)(ξ)` (`deg P ≤ 3`); moreover
`u₄ C = ξ u₄`.

The rows are nonzero, since `u₄ C η = ξ` and `u₃ C η = ξ²/2`. The row products are full products
over all `n` stages; as `u₄` and `u₃` have first entry zero, they agree with the products on `H` of
the TeX, and `u₄ ᵥ* T.C = ξ • u₄` holds on all of `K^n`. -/
theorem IsMinimal.opening [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (hp : 8 ≤ p)
    (hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) :
    5 ≤ n ∧ ∃ ξ : K, ξ ≠ 0 ∧ (∀ i : Fin n, (i : ℕ) = 3 ∨ (i : ℕ) = 4 → T.c i = ξ) ∧
      ∃ u₄ u₃ : Fin n → K,
        SupportedOn u₄ 2 5 ∧ Annihilates u₄ (T.F 4) ∧
        (∀ u : Fin n → K, SupportedOn u 2 5 → Annihilates u (T.F 4) → ∃ a : K, u = a • u₄) ∧
        SupportedOn u₃ 2 4 ∧ Annihilates u₃ (T.F 3) ∧
        (∀ u : Fin n → K, SupportedOn u 2 4 → Annihilates u (T.F 3) → ∃ a : K, u = a • u₃) ∧
        (∀ P : K[X], P.eval 0 = 0 → P.natDegree ≤ 4 →
          u₄ ⬝ᵥ (aeval T.C P *ᵥ T.η) = P.eval ξ) ∧
        (∀ P : K[X], P.eval 0 = 0 → P.natDegree ≤ 3 →
          u₃ ⬝ᵥ (aeval T.C P *ᵥ T.η) = (RK.polyJ P).eval ξ) ∧
        u₄ ᵥ* T.C = ξ • u₄ := by
  have h10 := hT.open_ten_le hp
  have hd2 := hdim 2 (by norm_num) (by norm_num)
  have hd3 := hdim 3 (by norm_num) (by norm_num)
  have hd4 := hdim 4 (by norm_num) (by norm_num)
  refine ⟨by omega, ?_⟩
  -- the rows `u₂, u₃, u₄` (TeX 684–685)
  obtain ⟨u₂, hu₂0, hu₂, hu₂F⟩ := T.open_exists_row (r := 2) (by omega) (by omega)
  obtain ⟨u₃, hu₃0, hu₃, hu₃F⟩ := T.open_exists_row (r := 3) (by omega) (by omega)
  obtain ⟨u₄, hu₄0, hu₄, hu₄F⟩ := T.open_exists_row (r := 4) (by omega) (by omega)
  have e₃ : u₃ ⟨3, by omega⟩ ≠ 0 := hT.prefix_next_ne (r := 3) (by omega) hu₃ hu₃F hu₃0
  -- eq:ab
  obtain ⟨α₃, β₃, hA₃, hC₃⟩ := hT.open_ab (r := 2) (by omega) hu₃ hu₃F hu₂ hu₂F hu₂0
  obtain ⟨α₄, β₄, hA₄, hC₄⟩ := hT.open_ab (r := 3) (by omega) hu₄ hu₄F hu₃ hu₃F hu₃0
  obtain ⟨c₄, hc₄⟩ : ∃ c, T.c ⟨3, by omega⟩ = c := ⟨_, rfl⟩
  obtain ⟨c₅, hc₅⟩ : ∃ c, T.c ⟨4, by omega⟩ = c := ⟨_, rfl⟩
  -- eq:diag for `j = 4`
  have hdiag : c₄ = c₅ → β₄ = 0 := fun h =>
    T.open_diag (r := 3) (by omega) hC₄ e₃ (by rw [hc₄, h, ← hc₅])
  rw [hc₄] at hC₃
  rw [hc₅] at hC₄
  -- moments
  obtain ⟨m, hm⟩ : ∃ m : ℕ → K, ∀ k, u₂ ⬝ᵥ (T.C ^ k *ᵥ T.η) = m k := ⟨_, fun _ => rfl⟩
  obtain ⟨s, hs⟩ : ∃ s : ℕ → K, ∀ k, u₃ ⬝ᵥ (T.C ^ k *ᵥ T.η) = s k := ⟨_, fun _ => rfl⟩
  obtain ⟨q, hq⟩ : ∃ q : ℕ → K, ∀ k, u₄ ⬝ᵥ (T.C ^ k *ᵥ T.η) = q k := ⟨_, fun _ => rfl⟩
  -- eq:nu
  have A31 : s 2 = 2 * α₃ * m 1 := by
    have h := hT.open_nu_A (j := 3) (k := 1) le_rfl (by norm_num) hu₃F hA₃
    simp only [hs, hm] at h; norm_num at h; linear_combination h
  have A32 : s 3 = 3 * α₃ * m 2 := by
    have h := hT.open_nu_A (j := 3) (k := 2) (by norm_num) (by norm_num) hu₃F hA₃
    simp only [hs, hm] at h; norm_num at h; linear_combination h
  have C31 : s 2 - c₄ * s 1 = β₃ * m 1 := by
    have h := T.open_nu_C 1 hC₃
    simp only [hs, hm] at h; norm_num at h; linear_combination h
  have C32 : s 3 - c₄ * s 2 = β₃ * m 2 := by
    have h := T.open_nu_C 2 hC₃
    simp only [hs, hm] at h; norm_num at h; linear_combination h
  have A41 : q 2 = 2 * α₄ * s 1 := by
    have h := hT.open_nu_A (j := 4) (k := 1) le_rfl (by norm_num) hu₄F hA₄
    simp only [hs, hq] at h; norm_num at h; linear_combination h
  have A42 : q 3 = 3 * α₄ * s 2 := by
    have h := hT.open_nu_A (j := 4) (k := 2) (by norm_num) (by norm_num) hu₄F hA₄
    simp only [hs, hq] at h; norm_num at h; linear_combination h
  have A43 : q 4 = 4 * α₄ * s 3 := by
    have h := hT.open_nu_A (j := 4) (k := 3) (by norm_num) (by norm_num) hu₄F hA₄
    simp only [hs, hq] at h; norm_num at h; linear_combination h
  have C42 : q 3 - c₅ * q 2 = β₄ * s 2 := by
    have h := T.open_nu_C 2 hC₄
    simp only [hs, hq] at h; norm_num at h; linear_combination h
  have C43 : q 4 - c₅ * q 3 = β₄ * s 3 := by
    have h := T.open_nu_C 3 hC₄
    simp only [hs, hq] at h; norm_num at h; linear_combination h
  -- Step 1
  have S1 : ¬ (s 1 = 0 ∧ s 2 = 0) := by
    have h := hT.open_step1 hp hd4 hu₃ hu₃F (by omega) e₃ (i := 1) le_rfl (by norm_num)
    rwa [hs, hs] at h
  have S2 : ¬ (s 2 = 0 ∧ s 3 = 0) := by
    have h := hT.open_step1 hp hd4 hu₃ hu₃F (by omega) e₃ (i := 2) (by norm_num) le_rfl
    rwa [hs, hs] at h
  -- Step 2
  have hα₃ : α₃ ≠ 0 := by
    intro h0
    apply S2
    rw [A31, A32, h0]
    simp
  have hα₄ : α₄ ≠ 0 := by
    intro h0
    have k2 : β₄ * s 2 = 0 := by
      linear_combination -C42 + A42 - c₅ * A41 + (3 * s 2 - 2 * c₅ * s 1) * h0
    have k3 : β₄ * s 3 = 0 := by
      linear_combination -C43 + A43 - c₅ * A42 + (4 * s 3 - 3 * c₅ * s 2) * h0
    have hβ : β₄ = 0 := by
      by_contra hβ
      exact S2 ⟨(mul_eq_zero.mp k2).resolve_left hβ, (mul_eq_zero.mp k3).resolve_left hβ⟩
    have hAz : restrH (u₄ ᵥ* T.A) = 0 := by rw [hA₄, h0, zero_smul]
    have hCz : restrH (u₄ ᵥ* T.C) = c₅ • u₄ := by
      have h1 : u₄ ᵥ* T.C = c₅ • u₄ := by rw [← sub_eq_zero, hC₄, hβ, zero_smul]
      rw [h1, open_restrH_smul, open_restrH_of_supp le_rfl hu₄]
    exact hu₄0 (hT.prefix_eigen (open_supp_mono hu₄ le_rfl (by omega))
      (T.open_annih_mono hu₄F (by norm_num)) hAz hCz)
  -- Step 3
  have hc : c₄ = c₅ := by
    obtain ⟨θ, hθ⟩ : ∃ θ, θ * α₄ = β₄ := ⟨β₄ / α₄, div_mul_cancel₀ _ hα₄⟩
    obtain ⟨θ', hθ'⟩ : ∃ θ', θ' * α₃ = β₃ := ⟨β₃ / α₃, div_mul_cancel₀ _ hα₃⟩
    have e1 : (3 - θ) * s 2 = 2 * c₅ * s 1 := by
      have h : α₄ * ((3 - θ) * s 2 - 2 * c₅ * s 1) = 0 := by
        linear_combination -A42 + C42 - s 2 * hθ + c₅ * A41
      linear_combination (mul_eq_zero.mp h).resolve_left hα₄
    have e2 : (4 - θ) * s 3 = 3 * c₅ * s 2 := by
      have h : α₄ * ((4 - θ) * s 3 - 3 * c₅ * s 2) = 0 := by
        linear_combination -A43 + C43 - s 3 * hθ + c₅ * A42
      linear_combination (mul_eq_zero.mp h).resolve_left hα₄
    have e3 : (2 - θ') * s 2 = 2 * c₄ * s 1 := by
      linear_combination 2 * C31 - 2 * m 1 * hθ' - θ' * A31
    have e4 : (3 - θ') * s 3 = 3 * c₄ * s 2 := by
      linear_combination 3 * C32 - 3 * m 2 * hθ' - θ' * A32
    exact open_step3_alg e1 e2 e3 e4 S1
  -- Step 4
  have hβ₄ : β₄ = 0 := hdiag hc
  have hu4C : u₄ ᵥ* T.C = c₅ • u₄ := by rw [← sub_eq_zero, hC₄, hβ₄, zero_smul]
  have f1 : 3 * s 2 = 2 * c₅ * s 1 := by
    have h : α₄ * (3 * s 2 - 2 * c₅ * s 1) = 0 := by
      linear_combination -A42 + C42 + c₅ * A41 + s 2 * hβ₄
    linear_combination (mul_eq_zero.mp h).resolve_left hα₄
  have f2 : 4 * s 3 = 3 * c₅ * s 2 := by
    have h : α₄ * (4 * s 3 - 3 * c₅ * s 2) = 0 := by
      linear_combination -A43 + C43 + c₅ * A42 + s 3 * hβ₄
    linear_combination (mul_eq_zero.mp h).resolve_left hα₄
  have hξ : c₅ ≠ 0 := by
    intro h0
    apply S2
    rw [h0] at f1 f2
    constructor
    · have h : (3 : K) * s 2 = 0 := by linear_combination f1
      exact (mul_eq_zero.mp h).resolve_left (by norm_num)
    · have h : (4 : K) * s 3 = 0 := by linear_combination f2
      exact (mul_eq_zero.mp h).resolve_left (by norm_num)
  have hs1 : s 1 ≠ 0 := by
    intro h0
    apply S1
    refine ⟨h0, ?_⟩
    rw [h0] at f1
    have h : (3 : K) * s 2 = 0 := by linear_combination f1
    exact (mul_eq_zero.mp h).resolve_left (by norm_num)
  have hqrec : ∀ k, q (k + 1) = c₅ * q k := by
    intro k
    rw [← hq, ← hq, pow_succ', ← mulVec_mulVec, dotProduct_mulVec, hu4C, smul_dotProduct,
      smul_eq_mul]
  have hqpow : ∀ k, q (k + 1) = c₅ ^ k * q 1 := by
    intro k
    induction k with
    | zero => simp
    | succ k ih => rw [hqrec, ih, pow_succ]; ring
  have hq1 : q 1 ≠ 0 := by
    intro h0
    have h2 : q 2 = 0 := by rw [hqpow 1, h0, mul_zero]
    rw [A41] at h2
    rcases mul_eq_zero.mp h2 with h | h
    · rcases mul_eq_zero.mp h with h' | h'
      · norm_num at h'
      · exact hα₄ h'
    · exact hs1 h
  -- scaling (TeX 719)
  have hk4 : c₅ / q 1 ≠ 0 := div_ne_zero hξ hq1
  have hsupp4 := open_supp_smul (c₅ / q 1) hu₄
  have hann4 := open_annih_smul (c₅ / q 1) hu₄F
  have hsupp3 := open_supp_smul (c₅ ^ 2 / (2 * s 1)) hu₃
  have hann3 := open_annih_smul (c₅ ^ 2 / (2 * s 1)) hu₃F
  have hk3 : c₅ ^ 2 / (2 * s 1) ≠ 0 :=
    div_ne_zero (pow_ne_zero 2 hξ) (mul_ne_zero two_ne_zero hs1)
  refine ⟨c₅, hξ, ?_, (c₅ / q 1) • u₄, (c₅ ^ 2 / (2 * s 1)) • u₃, hsupp4, hann4,
    fun u hu huF => hT.open_multiple 4 hsupp4 hann4 (smul_ne_zero hk4 hu₄0) hu huF,
    hsupp3, hann3,
    fun u hu huF => hT.open_multiple 3 hsupp3 hann3 (smul_ne_zero hk3 hu₃0) hu huF, ?_, ?_, ?_⟩
  · intro i hi
    rcases hi with h | h
    · rw [show i = ⟨3, by omega⟩ from Fin.ext h, hc₄, hc]
    · rw [show i = ⟨4, by omega⟩ from Fin.ext h, hc₅]
  · intro P hP0 hP4
    refine open_dot_aeval T _ (Polynomial.leval c₅) 4 (fun k hk1 hk4' => ?_) hP0 hP4
    obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
    rw [smul_dotProduct, hq, hqpow j, leval_apply, eval_X_pow, smul_eq_mul]
    field_simp
    ring
  · intro P hP0 hP3
    refine open_dot_aeval T _ ((Polynomial.leval c₅) ∘ₗ RK.polyJ) 3
      (fun k hk1 hk3' => ?_) hP0 hP3
    rw [smul_dotProduct, hs, LinearMap.comp_apply, RK.polyJ_X_pow, leval_apply, eval_mul,
      eval_C, eval_pow, eval_X, smul_eq_mul]
    interval_cases k
    · field_simp
      ring
    · have h2 : s 2 = 2 * c₅ * s 1 / 3 := by
        field_simp
        linear_combination f1
      rw [h2]
      field_simp
      ring
    · have h3 : s 3 = c₅ ^ 2 * s 1 / 2 := by
        field_simp
        linear_combination (1 / 2 : K) * f2 + (c₅ / 2) * f1
      rw [h3]
      field_simp
      ring
  · rw [smul_vecMul, hu4C, smul_comm]

end GTab

end RKShort

end
