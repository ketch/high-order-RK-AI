import RKShort.OneStep
import RKShort.TwoAlg
import RKShort.Algebra.Differentiation

/-!
# `lem:two` (TeX 1199–1316)

`writeup/proof/short_proofs.tex`, subsection "The dimension grows by at least two": for
`5 ≤ k ≤ p - 5`, `dim F_{k+1} ≥ dim F_k + 2`, for an arbitrary `S : Sit K n` (situations (i), (ii),
(iii) of TeX 1151–1168).

Notation of the proof. Suppose `dim F_{k+1} = dim F_k + 1` and put `m = dim F_k`,
`N = s0 + m` (0-based index of the TeX's stage `m + 1`, the first relevant stage after the first
`dim F_k`). `lem:onestep` gives `RestrictsIso s0 m F_k` and `RestrictsIso s0 (m+1) F_{k+1}`.

* Rows: `S.TwoSupp u t` says that `u` is a row on the relevant stages (zero before `s0`) that
  vanishes at the indices `≥ t`. The TeX's rows `r_1, …, r_4` end at the indices `N, …, N + 3`:
  `TwoSupp r_i (N + i)` and `r_i` nonzero at `N + i - 1`.
* A product `u A` on the relevant stages is `restrFrom s0 (u ᵥ* A)`; `u (D - χ)` is
  `u ᵥ* (diagonal d - χ • 1)` (no restriction needed, `D` is diagonal).
* Moments instead of `ν_j`: `S.twoMom r j = r D^j z` (`= j! ν_j(r)`), so no factorials appear.
  `eq:shift` reads `twoMom r (j+1) = (j+1) twoMom (r A) j`, and with `s_j = twoMom r_1 j` (`= j! a_j`)

Step 5 does not use the weighted pairing `⟨s²(1-s)² ·, ·⟩` on `ℙ₁` (Hankel nondegeneracy): the two
test polynomials `P = t²(t-ξ)²` and `t³(t-ξ)²` already give the two independent linear equations
`εξ + 2γ = 0` and `3εξ + 7γ = 0` (`two_step5_alg`).

Blueprint: `lean/notes/short/two_blueprint.md`. Helper lemmas carry the prefix `two_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-! ## Rows ending at a given index -/

/-- Rows of a space that restricts isomorphically: for `e ≥ s0 + m`, some row that is zero before
`s0` and after `e`, and nonzero at `e`, annihilates `V`. -/
theorem two_row_exists {s0 m : ℕ} {V : Submodule K (Fin n → K)} (h : RestrictsIso s0 m V)
    {e : ℕ} (he1 : s0 + m ≤ e) (he : e < n) :
    ∃ r : Fin n → K, (∃ i : Fin n, (i : ℕ) = e ∧ r i ≠ 0) ∧
      (∀ i : Fin n, (i : ℕ) < s0 → r i = 0) ∧ (∀ i : Fin n, e < (i : ℕ) → r i = 0) ∧
      Annihilates r V := by
  classical
  have hB : ∀ i : Fin n, ∃ y ∈ V, ∀ j : Fin n, s0 ≤ (j : ℕ) → (j : ℕ) < s0 + m →
      y j = (Pi.single i (1 : K) : Fin n → K) j := fun i => (h _).exists
  choose B hBV hBg using hB
  set W := Finset.univ.filter (fun i : Fin n => s0 ≤ (i : ℕ) ∧ (i : ℕ) < s0 + m) with hW
  obtain ⟨ie, hie⟩ : ∃ ie : Fin n, (ie : ℕ) = e := ⟨(⟨e, he⟩ : Fin n), rfl⟩
  have hdec : ∀ y ∈ V, y ie = ∑ i ∈ W, y i * B i ie := by
    intro y hy
    have hmem : (∑ i ∈ W, y i • B i) ∈ V := Submodule.sum_mem _ fun i _ =>
      Submodule.smul_mem _ (y i) (hBV i)
    have h0 := two_restrictsIso_eq_zero h (sub_mem hy hmem) (fun j h1 h2 => by
        rw [Pi.sub_apply, Finset.sum_apply, sub_eq_zero]
        simp only [Pi.smul_apply, smul_eq_mul, hBg _ j h1 h2]
        rw [Finset.sum_eq_single j]
        · simp
        · intro b _ hb
          rw [Pi.single_eq_of_ne (Ne.symm hb), mul_zero]
        · intro hj
          exact (hj (by rw [hW, Finset.mem_filter]; exact ⟨Finset.mem_univ _, h1, h2⟩)).elim)
    have := congrFun h0 ie
    rw [Pi.sub_apply, Finset.sum_apply, Pi.zero_apply, sub_eq_zero] at this
    simpa only [Pi.smul_apply, smul_eq_mul] using this
  have hnot : ∀ j : Fin n, j ∉ W →
      (∑ i ∈ W, B i ie • (Pi.single i (1 : K) : Fin n → K)) j = 0 := by
    intro j hj
    rw [Finset.sum_apply]
    refine Finset.sum_eq_zero fun i hi => ?_
    rw [Pi.smul_apply, Pi.single_eq_of_ne (fun h => hj (by rw [h]; exact hi)), smul_zero]
  have hmemW : ∀ j : Fin n, j ∈ W → s0 ≤ (j : ℕ) ∧ (j : ℕ) < s0 + m := fun j hj =>
    (Finset.mem_filter.mp hj).2
  refine ⟨Pi.single ie 1 - ∑ i ∈ W, B i ie • Pi.single i 1, ⟨ie, hie, ?_⟩, fun i hi => ?_,
    fun i hi => ?_, fun y hy => ?_⟩
  · rw [Pi.sub_apply, hnot ie (fun h => by have := hmemW ie h; omega), Pi.single_eq_same,
      sub_zero]
    exact one_ne_zero
  · rw [Pi.sub_apply, hnot i (fun h => by have := hmemW i h; omega),
      Pi.single_eq_of_ne (fun h => by rw [h] at hi; omega), sub_zero]
  · rw [Pi.sub_apply, hnot i (fun h => by have := hmemW i h; omega),
      Pi.single_eq_of_ne (fun h => by rw [h] at hi; omega), sub_zero]
  · rw [sub_dotProduct, single_dotProduct, one_mul, sum_dotProduct, hdec y hy,
      ← Finset.sum_sub_distrib]
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [smul_dotProduct, single_dotProduct, smul_eq_mul]
    ring

/-- The elements of `relAnn s0 V` are rows on the relevant stages that annihilate `V`. -/
theorem two_mem_relAnn {s0 : ℕ} {V : Submodule K (Fin n → K)} {u : Fin n → K}
    (hu : u ∈ relAnn s0 V) : (∀ i : Fin n, (i : ℕ) < s0 → u i = 0) ∧ Annihilates u V := by
  induction hu using Submodule.span_induction with
  | mem x hx => exact hx
  | zero => exact ⟨fun _ _ => rfl, fun x _ => zero_dotProduct x⟩
  | add x y _ _ hx hy =>
    exact ⟨fun i hi => by rw [Pi.add_apply, hx.1 i hi, hy.1 i hi, add_zero],
      fun v hv => by rw [add_dotProduct, hx.2 v hv, hy.2 v hv, add_zero]⟩
  | smul a x _ hx =>
    exact ⟨fun i hi => by rw [Pi.smul_apply, hx.1 i hi, smul_zero],
      fun v hv => by rw [smul_dotProduct, hx.2 v hv, smul_zero]⟩

/-- `restrFrom` commutes with scalars. -/
theorem two_restrFrom_smul (s0 : ℕ) (c : K) (v : Fin n → K) :
    restrFrom s0 (c • v) = c • restrFrom s0 v := by
  funext i
  simp only [restrFrom, Pi.smul_apply, smul_eq_mul]
  split_ifs <;> ring

namespace Sit

variable (S : Sit K n)

/-! ## Moments -/

/-- The moment `r D^j z` (`= j! ν_j(r)` in the TeX). -/
def twoMom (r : Fin n → K) (j : ℕ) : K := r ⬝ᵥ (diagonal S.d ^ j *ᵥ S.z)

theorem two_mom_smul (a : K) (r : Fin n → K) (j : ℕ) :
    S.twoMom (a • r) j = a * S.twoMom r j := by
  simp only [twoMom, smul_dotProduct, smul_eq_mul]

theorem two_mom_add (r r' : Fin n → K) (j : ℕ) :
    S.twoMom (r + r') j = S.twoMom r j + S.twoMom r' j := by
  simp only [twoMom, add_dotProduct]

theorem two_mom_succ (r : Fin n → K) (j : ℕ) :
    S.twoMom r (j + 1) = S.twoMom (r ᵥ* diagonal S.d) j := by
  simp only [twoMom]
  rw [pow_succ', ← mulVec_mulVec, dotProduct_mulVec]

/-- `eq:shift`, first identity (TeX 1236–1240): for a relevant row `r` orthogonal to `F_{k+1}` and
`1 ≤ j ≤ k`, `r D^(j+1) z = (j + 1) (r A) D^j z`. -/
theorem two_shift {k : ℕ} {r : Fin n → K}
    (hF : Annihilates r (S.F (k + 1))) {j : ℕ} (hj1 : 1 ≤ j) (hjk : j ≤ k) :
    S.twoMom r (j + 1) = ((j : K) + 1) * S.twoMom (restrFrom S.s0 (r ᵥ* S.A)) j := by
  have hres := hF _ (S.two_F_le (by omega : j + 1 ≤ k + 1) (S.resid j hj1))
  rw [dotProduct_sub, dotProduct_smul, ← mulVec_mulVec, dotProduct_mulVec r S.A, smul_eq_mul,
    sub_eq_zero] at hres
  simp only [twoMom]
  rw [two_restrFrom_dot _ (fun i hi => S.two_z_irrel hi hj1)]
  exact hres.symm

/-- `eq:shift`, second identity: `r (D - χ) D^j z = r D^(j+1) z - χ r D^j z`. -/
theorem two_mom_sub (r : Fin n → K) (χ : K) (j : ℕ) :
    S.twoMom (r ᵥ* (diagonal S.d - χ • (1 : Matrix (Fin n) (Fin n) K))) j =
      S.twoMom r (j + 1) - χ * S.twoMom r j := by
  rw [S.two_vecMul_D, sub_eq_add_neg, ← neg_smul, S.two_mom_add, S.two_mom_smul,
    S.two_mom_succ]
  ring

/-! ## Rows and the ladder -/

/-- Subtracting a multiple of a row `R` ending at `t` makes a row ending at `t` end earlier. -/
theorem two_peel {u R : Fin n → K} {t : ℕ} (hu : S.TwoSupp u (t + 1)) (hR : S.TwoSupp R (t + 1))
    (hRt : ∃ i : Fin n, (i : ℕ) = t ∧ R i ≠ 0) : ∃ a : K, S.TwoSupp (u - a • R) t := by
  obtain ⟨i0, hi0, hR0⟩ := hRt
  refine ⟨u i0 / R i0, fun i hi => by
    rw [Pi.sub_apply, Pi.smul_apply, smul_eq_mul, hu.1 i hi, hR.1 i hi, mul_zero, sub_zero],
    fun i hi => ?_⟩
  rw [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  by_cases h : (i : ℕ) = t
  · rw [show i = i0 from Fin.ext (by omega), div_mul_cancel₀ _ hR0, sub_self]
  · rw [hu.2 i (by omega), hR.2 i (by omega), mul_zero, sub_zero]

/-- A relevant row vanishing at the indices `≥ s0 + m` that annihilates `F_k` is zero, when `F_k`
restricts isomorphically to the first `m` relevant stages. -/
theorem two_zero_below {k m : ℕ} (hFk : RestrictsIso S.s0 m (S.F k)) {u : Fin n → K}
    (hu : S.TwoSupp u (S.s0 + m)) (huF : Annihilates u (S.F k)) : u = 0 := by
  classical
  funext i0
  by_cases hw : S.s0 ≤ (i0 : ℕ) ∧ (i0 : ℕ) < S.s0 + m
  · obtain ⟨y, hy, hyg⟩ := (hFk (Pi.single i0 1)).exists
    have h := huF y hy
    rw [dotProduct, Finset.sum_eq_single i0] at h
    · rw [hyg i0 hw.1 hw.2, Pi.single_eq_same, mul_one] at h
      exact h
    · intro b _ hb
      by_cases hb1 : (b : ℕ) < S.s0
      · rw [hu.1 b hb1, zero_mul]
      by_cases hb2 : S.s0 + m ≤ (b : ℕ)
      · rw [hu.2 b hb2, zero_mul]
      rw [hyg b (by omega) (by omega), Pi.single_eq_of_ne hb, mul_zero]
    · intro h'
      exact absurd (Finset.mem_univ _) h'
  · by_cases h : (i0 : ℕ) < S.s0
    · exact hu.1 i0 h
    · exact hu.2 i0 (by omega)

/-- The stages `N, …, N + 3` exist (TeX 1205–1206, from fact (d)). -/
theorem two_n_ge {k m : ℕ} (hk5 : 5 ≤ k) (hkp : k + 5 ≤ S.p)
    (hF : RestrictsIso S.s0 (m + 1) (S.F (k + 1))) : S.s0 + m + 4 ≤ n := by
  have h3 := S.annih k hk5 hkp
  by_contra hlt
  have h := two_finrank_le_of_inj (relAnn S.s0 (S.F (k + 1))) (a := S.s0 + m + 1) (b := n) le_rfl
    (fun u hu h0 => by
      obtain ⟨hrel, hF'⟩ := two_mem_relAnn hu
      exact S.two_zero_below hF ⟨hrel, fun i hi => h0 i (by omega) i.isLt⟩ hF')
  omega

/-- The end of Step 1 (TeX 1247–1248, "as in `lem:opening`"): `D x = y` and `D y = c A y` force
`y = 0` (at the first nonzero entry `j` of `y`, `d_j ≠ 0` but `(A y)_j = 0`). -/
theorem two_jordan {x y : Fin n → K} {c : K} (h1 : diagonal S.d *ᵥ x = y)
    (h2 : diagonal S.d *ᵥ y = c • (S.A *ᵥ y)) : y = 0 := by
  classical
  by_contra hne
  obtain ⟨i1, hi1⟩ := Function.ne_iff.mp hne
  let W := Finset.univ.filter (fun i : Fin n => y i ≠ 0)
  have hW : W.Nonempty := ⟨i1, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hi1⟩⟩
  have hj0 : y (W.min' hW) ≠ 0 := (Finset.mem_filter.mp (W.min'_mem hW)).2
  have hbefore : ∀ i : Fin n, (i : ℕ) < (W.min' hW : ℕ) → y i = 0 := fun i hi => by
    by_contra h
    have := W.min'_le i (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩)
    exact absurd (Fin.le_iff_val_le_val.mp this) (by omega)
  have hA := S.two_mulVec_A hbefore (W.min' hW) le_rfl
  have e1 := congrFun h1 (W.min' hW)
  have e2 := congrFun h2 (W.min' hW)
  rw [mulVec_diagonal] at e1 e2
  rw [Pi.smul_apply, hA, smul_zero] at e2
  rcases mul_eq_zero.mp e2 with h | h
  · rw [h, zero_mul] at e1
    exact hj0 e1.symm
  · exact hj0 h

/-! ## The steps of the proof -/

/-- **Step 1** (TeX 1242–1248): no two consecutive moments `s_l, s_{l+1}` (`1 ≤ l`, `l + 1 ≤ k`)
of a row `R` ending at `N` and orthogonal to `F_k` vanish. -/
theorem two_step1 {k m : ℕ} (hkp : k + 1 ≤ S.p) (hFk : RestrictsIso S.s0 m (S.F k))
    (hFk1 : RestrictsIso S.s0 (m + 1) (S.F (k + 1))) {R : Fin n → K}
    (hR : S.TwoSupp R (S.s0 + m + 1)) (hRF : Annihilates R (S.F k))
    (hRe : ∃ i : Fin n, (i : ℕ) = S.s0 + m ∧ R i ≠ 0) {l : ℕ} (hl : 1 ≤ l) (hlk : l + 1 ≤ k) :
    ¬ (S.twoMom R l = 0 ∧ S.twoMom R (l + 1) = 0) := by
  rintro ⟨hl0, hl1⟩
  obtain ⟨iN, hiN, hRN⟩ := hRe
  have hf : ∀ l : ℕ, ∃ f ∈ S.F k, ∀ i : Fin n, S.s0 ≤ (i : ℕ) → (i : ℕ) < S.s0 + m →
      f i = (diagonal S.d ^ l *ᵥ S.z) i := fun l => (hFk _).exists
  choose f hfF hfg using hf
  let y : ℕ → Fin n → K := fun l => diagonal S.d ^ l *ᵥ S.z - f l
  have hyv : ∀ l', 1 ≤ l' → ∀ i : Fin n, (i : ℕ) < S.s0 + m → y l' i = 0 := by
    intro l' hl' i hi
    simp only [y, Pi.sub_apply]
    by_cases h : (i : ℕ) < S.s0
    · rw [S.two_z_irrel h hl', S.F_irrel k _ (hfF l') i h, sub_zero]
    · rw [hfg l' i (by omega) hi, sub_self]
  have hRy : ∀ l', 1 ≤ l' → R ⬝ᵥ y l' = R iN * y l' iN := by
    intro l' hl'
    rw [dotProduct, Finset.sum_eq_single iN]
    · intro b _ hb
      by_cases hb1 : (b : ℕ) < S.s0 + m
      · rw [hyv l' hl' b hb1, mul_zero]
      · have : (b : ℕ) ≠ S.s0 + m := fun h => hb (Fin.ext (by omega))
        rw [hR.2 b (by omega), zero_mul]
    · intro h
      exact absurd (Finset.mem_univ _) h
  have hRy' : ∀ l', R ⬝ᵥ y l' = S.twoMom R l' := by
    intro l'
    simp only [y]
    rw [dotProduct_sub, hRF _ (hfF l'), sub_zero]
    rfl
  have hvan : ∀ l', 1 ≤ l' → S.twoMom R l' = 0 →
      ∀ i : Fin n, (i : ℕ) < S.s0 + m + 1 → y l' i = 0 := by
    intro l' hl' h0 i hi
    by_cases h : (i : ℕ) < S.s0 + m
    · exact hyv l' hl' i h
    · rw [show i = iN from Fin.ext (by omega)]
      have := (hRy l' hl').symm.trans ((hRy' l').trans h0)
      exact (mul_eq_zero.mp this).resolve_left hRN
  have v1 := hvan l hl hl0
  have v2 := hvan (l + 1) (by omega) hl1
  have hz : ∀ w ∈ S.F (k + 1), (∀ i : Fin n, (i : ℕ) < S.s0 + m + 1 → w i = 0) → w = 0 :=
    fun w hw h0 => two_restrictsIso_eq_zero hFk1 hw (fun i _ h2 => h0 i (by omega))
  have hw1 : diagonal S.d *ᵥ y l - y (l + 1) = 0 := by
    refine hz _ ?_ (fun i hi => by
      rw [Pi.sub_apply, mulVec_diagonal, v1 i hi, v2 i hi, mul_zero, sub_zero])
    have e : diagonal S.d *ᵥ y l - y (l + 1) = f (l + 1) - diagonal S.d *ᵥ f l := by
      simp only [y, mulVec_sub, mulVec_mulVec, ← pow_succ']
      abel
    rw [e]
    exact sub_mem (S.F_mono k (hfF _)) (S.D_mem k _ (hfF l))
  set c : K := ((l + 1 : ℕ) : K) + 1
  have hw2 : diagonal S.d *ᵥ y (l + 1) - c • (S.A *ᵥ y (l + 1)) = 0 := by
    refine hz _ ?_ (fun i hi => by
      rw [Pi.sub_apply, mulVec_diagonal, Pi.smul_apply,
        S.two_mulVec_A (fun j hj => v2 j (by omega)) i (by omega), v2 i hi, mul_zero, smul_zero,
        sub_zero])
    have e : diagonal S.d *ᵥ y (l + 1) - c • (S.A *ᵥ y (l + 1)) =
        -(c • ((S.A * diagonal S.d ^ (l + 1)) *ᵥ S.z) - diagonal S.d ^ (l + 1 + 1) *ᵥ S.z) -
          diagonal S.d *ᵥ f (l + 1) + c • (S.A *ᵥ f (l + 1)) := by
      simp only [y, mulVec_sub, smul_sub, mulVec_mulVec, ← pow_succ']
      abel
    rw [e]
    refine add_mem (sub_mem (neg_mem (S.two_F_le (by omega) (S.resid (l + 1) (by omega))))
      (S.D_mem k _ (hfF _))) (Submodule.smul_mem _ _ (S.A_mem k _ (hfF _)))
  have hy0 := S.two_jordan (sub_eq_zero.mp hw1) (sub_eq_zero.mp hw2)
  have hmem : diagonal S.d ^ (l + 1) *ᵥ S.z ∈ S.F k := by
    have h := sub_eq_zero.mp hy0
    rw [h]
    exact hfF _
  exact S.pow_notMem (l + 1) k hlk hkp hmem

/-- **Step 2** (TeX 1250–1254): for rows `r_1` (ending at `N`, orthogonal to `F_k`) and `r_2`
(ending at `N + 1`, orthogonal to `F_{k+1}`), with `ξ = d_{N+1}`: `R_1 = r_2 A` (the TeX's `r_1`
after scaling, `α = 1`) is nonzero at `N`, `ξ ≠ 0`, `r_2 (D - ξ) = θ R_1`, `eq:rec`, and the
nonvanishing consequences. -/
theorem two_step2 [CharZero K] {k m : ℕ} (hk5 : 5 ≤ k) (hkp : k + 1 ≤ S.p)
    (hFk : RestrictsIso S.s0 m (S.F k)) (hFk1 : RestrictsIso S.s0 (m + 1) (S.F (k + 1)))
    {r1 r2 R1 : Fin n → K} {ξ : K}
    (h1 : S.TwoSupp r1 (S.s0 + m + 1)) (h1F : Annihilates r1 (S.F k))
    (h1e : ∃ i : Fin n, (i : ℕ) = S.s0 + m ∧ r1 i ≠ 0)
    (h2 : S.TwoSupp r2 (S.s0 + m + 2)) (h2F : Annihilates r2 (S.F (k + 1)))
    (h2e : ∃ i : Fin n, (i : ℕ) = S.s0 + m + 1 ∧ r2 i ≠ 0)
    (hξ : ∀ i : Fin n, (i : ℕ) = S.s0 + m + 1 → S.d i = ξ)
    (hR1 : restrFrom S.s0 (r2 ᵥ* S.A) = R1) :
    (∃ i : Fin n, (i : ℕ) = S.s0 + m ∧ R1 i ≠ 0) ∧ ξ ≠ 0 ∧
    ∃ θ : K, r2 ᵥ* (diagonal S.d - ξ • (1 : Matrix (Fin n) (Fin n) K)) = θ • R1 ∧
      (∀ j : ℕ, 2 ≤ j → j ≤ k →
        ((j : K) + 1 - θ) * S.twoMom R1 j = ξ * j * S.twoMom R1 (j - 1)) ∧
      (∀ j : ℕ, 2 ≤ j → j ≤ k → S.twoMom R1 j ≠ 0) ∧
      (∀ j : ℕ, 3 ≤ j → j ≤ k → (j : K) + 1 - θ ≠ 0) := by
  subst hR1
  obtain ⟨i0, hi0, hr1i0⟩ := h1e
  obtain ⟨i1, hi1, hr2i1⟩ := h2e
  have ht : S.s0 + m + 1 < n := hi1 ▸ i1.isLt
  have hξ' : S.d ⟨S.s0 + m + 1, ht⟩ = ξ := hξ _ rfl
  have hR1s : S.TwoSupp (restrFrom S.s0 (r2 ᵥ* S.A)) (S.s0 + m + 1) :=
    S.two_supp_A (t := S.s0 + m + 1) h2
  have hR1F : Annihilates (restrFrom S.s0 (r2 ᵥ* S.A)) (S.F k) := S.two_annih_A h2F
  have hmult : ∀ u : Fin n → K, S.TwoSupp u (S.s0 + m + 1) → Annihilates u (S.F k) →
      ∃ a : K, u = a • r1 := by
    intro u hu huF
    obtain ⟨a, ha⟩ := S.two_peel (t := S.s0 + m) hu h1 ⟨i0, hi0, hr1i0⟩
    refine ⟨a, sub_eq_zero.mp (S.two_zero_below hFk ha ?_)⟩
    intro x hx
    rw [sub_dotProduct, smul_dotProduct, huF x hx, h1F x hx, smul_zero, sub_zero]
  obtain ⟨α, hα⟩ := hmult _ hR1s hR1F
  have hDs := S.two_supp_D (t := S.s0 + m + 1) h2 ht
  rw [hξ'] at hDs
  obtain ⟨θ', hθ'⟩ := hmult _ hDs (S.two_annih_D ξ h2F)
  have hshift : ∀ j : ℕ, 1 ≤ j → j ≤ k →
      S.twoMom r2 (j + 1) = ((j : K) + 1) * (α * S.twoMom r1 j) := by
    intro j hj1 hjk
    rw [S.two_shift h2F hj1 hjk, hα, two_mom_smul]
  have hsub : ∀ j : ℕ, S.twoMom r2 (j + 1) - ξ * S.twoMom r2 j = θ' * S.twoMom r1 j := by
    intro j
    rw [← S.two_mom_sub, hθ', two_mom_smul]
  have hα0 : α ≠ 0 := by
    intro hα0
    have hz : ∀ j : ℕ, 2 ≤ j → j ≤ k + 1 → S.twoMom r2 j = 0 := by
      intro j hj1 hj2
      obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
      rw [hshift i (by omega) (by omega), hα0, zero_mul, mul_zero]
    have e2 : S.twoMom r2 3 - ξ * S.twoMom r2 2 = θ' * S.twoMom r1 2 := hsub 2
    have e3 : S.twoMom r2 4 - ξ * S.twoMom r2 3 = θ' * S.twoMom r1 3 := hsub 3
    rw [hz 3 (by omega) (by omega), hz 2 le_rfl (by omega), mul_zero, sub_zero] at e2
    rw [hz 4 (by omega) (by omega), hz 3 (by omega) (by omega), mul_zero, sub_zero] at e3
    have hθ0 : θ' = 0 := by
      by_contra hθ0
      exact S.two_step1 hkp hFk hFk1 h1 h1F ⟨i0, hi0, hr1i0⟩ (l := 2) (by norm_num) (by omega)
        ⟨(mul_eq_zero.mp e2.symm).resolve_left hθ0, (mul_eq_zero.mp e3.symm).resolve_left hθ0⟩
    have hr2 : r2 = 0 := by
      refine S.row_eig r2 ξ h2.1 (fun x hx => h2F x (S.two_F_le (by omega) hx))
        (by rw [hα, hα0, zero_smul]) ?_
      rw [two_restrFrom_of (fun i hi => by rw [vecMul_diagonal, h2.1 i hi, zero_mul])]
      have h := hθ'
      rw [hθ0, zero_smul, S.two_vecMul_D] at h
      exact sub_eq_zero.mp h
    exact hr2i1 (by rw [hr2]; rfl)
  have hR1e : ∃ i : Fin n, (i : ℕ) = S.s0 + m ∧ restrFrom S.s0 (r2 ᵥ* S.A) i ≠ 0 :=
    ⟨i0, hi0, by rw [hα, Pi.smul_apply, smul_eq_mul]; exact mul_ne_zero hα0 hr1i0⟩
  have hθ : r2 ᵥ* (diagonal S.d - ξ • (1 : Matrix (Fin n) (Fin n) K)) =
      (θ' / α) • restrFrom S.s0 (r2 ᵥ* S.A) := by
    rw [hθ', hα, smul_smul, div_mul_cancel₀ _ hα0]
  have hshiftR : ∀ j : ℕ, 1 ≤ j → j ≤ k →
      S.twoMom r2 (j + 1) = ((j : K) + 1) * S.twoMom (restrFrom S.s0 (r2 ᵥ* S.A)) j :=
    fun j hj1 hj2 => S.two_shift h2F hj1 hj2
  have hsubR : ∀ j : ℕ, S.twoMom r2 (j + 1) - ξ * S.twoMom r2 j =
      (θ' / α) * S.twoMom (restrFrom S.s0 (r2 ᵥ* S.A)) j := by
    intro j
    rw [← S.two_mom_sub, hθ, two_mom_smul]
  have hrec : ∀ j : ℕ, 2 ≤ j → j ≤ k → ((j : K) + 1 - θ' / α) *
      S.twoMom (restrFrom S.s0 (r2 ᵥ* S.A)) j =
        ξ * j * S.twoMom (restrFrom S.s0 (r2 ᵥ* S.A)) (j - 1) := by
    intro j hj1 hj2
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
    have a1 := hshiftR (i + 1) (by omega) hj2
    have a2 := hshiftR i (by omega) (by omega)
    have a3 := hsubR (i + 1)
    rw [Nat.add_sub_cancel]
    push_cast at a1 a2 a3 ⊢
    linear_combination a3 - a1 + ξ * a2
  obtain ⟨hξ0, hs, hθj⟩ := two_rec_alg hk5 hrec
    (fun l hl hlk => S.two_step1 hkp hFk hFk1 hR1s hR1F hR1e hl hlk)
  exact ⟨hR1e, hξ0, θ' / α, hθ, hrec, hs, hθj⟩

/-- **Step 3** (TeX 1256–1282): for a row `r_3` ending at `N + 2` and orthogonal to `F_{k+1}`:
`θ = -1`, `d_{N+2} = ξ`, and some row `R_3` (the TeX's `r_3` after subtracting a multiple of `r_2`
and scaling, `λ = 1`) ending at `N + 2`, orthogonal to `F_{k+1}`, has `R_3 A = r_2` and
`R_3 D = ξ R_3`. -/
theorem two_step3 [CharZero K] {k m : ℕ} (hk5 : 5 ≤ k) (hFk : RestrictsIso S.s0 m (S.F k))
    {R1 r2 r3 : Fin n → K} {ξ θ : K}
    (h1 : S.TwoSupp R1 (S.s0 + m + 1)) (h1F : Annihilates R1 (S.F k))
    (h1e : ∃ i : Fin n, (i : ℕ) = S.s0 + m ∧ R1 i ≠ 0)
    (h2 : S.TwoSupp r2 (S.s0 + m + 2)) (h2F : Annihilates r2 (S.F (k + 1)))
    (h2e : ∃ i : Fin n, (i : ℕ) = S.s0 + m + 1 ∧ r2 i ≠ 0)
    (hξ : ∀ i : Fin n, (i : ℕ) = S.s0 + m + 1 → S.d i = ξ) (hξ0 : ξ ≠ 0)
    (hR1 : restrFrom S.s0 (r2 ᵥ* S.A) = R1)
    (hrec : ∀ j : ℕ, 2 ≤ j → j ≤ k →
      ((j : K) + 1 - θ) * S.twoMom R1 j = ξ * j * S.twoMom R1 (j - 1))
    (hs : ∀ j : ℕ, 2 ≤ j → j ≤ k → S.twoMom R1 j ≠ 0)
    (h3 : S.TwoSupp r3 (S.s0 + m + 3)) (h3F : Annihilates r3 (S.F (k + 1)))
    (h3e : ∃ i : Fin n, (i : ℕ) = S.s0 + m + 2 ∧ r3 i ≠ 0) :
    θ = -1 ∧ (∀ i : Fin n, (i : ℕ) = S.s0 + m + 2 → S.d i = ξ) ∧
    ∃ R3 : Fin n → K, S.TwoSupp R3 (S.s0 + m + 3) ∧ Annihilates R3 (S.F (k + 1)) ∧
      (∃ i : Fin n, (i : ℕ) = S.s0 + m + 2 ∧ R3 i ≠ 0) ∧
      restrFrom S.s0 (R3 ᵥ* S.A) = r2 ∧ R3 ᵥ* diagonal S.d = ξ • R3 := by
  obtain ⟨i0, hi0, hR1i0⟩ := h1e
  obtain ⟨i1, hi1, hr2i1⟩ := h2e
  obtain ⟨i2, hi2, hr3i2⟩ := h3e
  have ht2 : S.s0 + m + 2 < n := hi2 ▸ i2.isLt
  have hr2F : Annihilates r2 (S.F k) := fun x hx => h2F x (S.F_mono k hx)
  -- rows ending by `N + 1` and orthogonal to `F_k` are combinations of `r_2` and `R_1`
  have hspan : ∀ u : Fin n → K, S.TwoSupp u (S.s0 + m + 2) → Annihilates u (S.F k) →
      ∃ a b : K, u = a • r2 + b • R1 := by
    intro u hu huF
    obtain ⟨a, ha⟩ := S.two_peel (t := S.s0 + m + 1) hu h2 ⟨i1, hi1, hr2i1⟩
    obtain ⟨b, hb⟩ := S.two_peel (t := S.s0 + m) ha h1 ⟨i0, hi0, hR1i0⟩
    refine ⟨a, b, ?_⟩
    have h0 := S.two_zero_below hFk hb (fun x hx => by
      rw [sub_dotProduct, sub_dotProduct, smul_dotProduct, smul_dotProduct, huF x hx, hr2F x hx,
        h1F x hx, smul_zero, smul_zero, sub_zero, sub_zero])
    rw [sub_sub, sub_eq_zero] at h0
    exact h0
  obtain ⟨lam, μ, hr3A⟩ := hspan _ (S.two_supp_A (t := S.s0 + m + 2) h3) (S.two_annih_A h3F)
  set R3' := r3 - μ • r2 with hR3'
  have hR3'A : restrFrom S.s0 (R3' ᵥ* S.A) = lam • r2 := by
    rw [hR3', sub_vecMul, smul_vecMul, two_restrFrom_sub_smul, hr3A, hR1]
    abel
  have hR3's : S.TwoSupp R3' (S.s0 + m + 3) :=
    ⟨fun i hi => by rw [hR3', Pi.sub_apply, Pi.smul_apply, h3.1 i hi, h2.1 i hi, smul_zero,
        sub_zero],
      fun i hi => by rw [hR3', Pi.sub_apply, Pi.smul_apply, h3.2 i hi, h2.2 i (by omega),
        smul_zero, sub_zero]⟩
  have hR3'F : Annihilates R3' (S.F (k + 1)) := fun x hx => by
    rw [hR3', sub_dotProduct, smul_dotProduct, h3F x hx, h2F x hx, smul_zero, sub_zero]
  have hR3'e : R3' i2 = r3 i2 := by
    rw [hR3', Pi.sub_apply, Pi.smul_apply, h2.2 i2 (by omega), smul_zero, sub_zero]
  obtain ⟨β, γ, hR3'D⟩ := hspan _ (S.two_supp_D (t := S.s0 + m + 2) hR3's ht2)
    (S.two_annih_D _ hR3'F)
  set χ := S.d ⟨S.s0 + m + 2, ht2⟩ with hχdef
  -- moments
  have hm2 : ∀ i : ℕ, 1 ≤ i → i ≤ k → S.twoMom r2 (i + 1) = ((i : K) + 1) * S.twoMom R1 i :=
    fun i hi1 hi2 => by rw [S.two_shift h2F hi1 hi2, hR1]
  have hm3 : ∀ i : ℕ, 1 ≤ i → i ≤ k →
      S.twoMom R3' (i + 1) = ((i : K) + 1) * (lam * S.twoMom r2 i) :=
    fun i hi1 hi2 => by rw [S.two_shift hR3'F hi1 hi2, hR3'A, two_mom_smul]
  have hm3D : ∀ j : ℕ, S.twoMom R3' (j + 1) - χ * S.twoMom R3' j =
      β * S.twoMom r2 j + γ * S.twoMom R1 j := fun j => by
    rw [← S.two_mom_sub, hR3'D, two_mom_add, two_mom_smul, two_mom_smul]
  have heq : ∀ j : ℕ, 3 ≤ j → j ≤ 5 →
      ((j : K) + 1) * j * lam * S.twoMom R1 (j - 1) -
        χ * j * ((j : K) - 1) * lam * S.twoMom R1 (j - 2) =
        β * j * S.twoMom R1 (j - 1) + γ * S.twoMom R1 j := by
    intro j hj1 hj2
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 2 := ⟨j - 2, by omega⟩
    rw [show i + 2 - 1 = i + 1 by omega, show i + 2 - 2 = i by omega]
    have a1 := hm3 (i + 2) (by omega) (by omega)
    have a2 := hm3 (i + 1) (by omega) (by omega)
    have b1 := hm2 (i + 1) (by omega) (by omega)
    have b2 := hm2 i (by omega) (by omega)
    have c := hm3D (i + 2)
    push_cast at a1 a2 b1 b2 c ⊢
    linear_combination c - a1 + χ * a2 - (((i : K) + 3) * lam - β) * b1 +
      χ * ((i : K) + 2) * lam * b2
  have hq := two_quad_alg hξ0 (fun j hj1 hj2 => hrec j hj1 (by omega))
    (fun j hj1 hj2 => hs j hj1 (by omega)) heq
  have hlam : lam ≠ 0 := by
    intro hl
    obtain ⟨hβ, hγ⟩ := hq.1 hl
    have h0 : R3' = 0 := by
      refine S.row_eig R3' χ hR3's.1 (fun x hx => hR3'F x (S.two_F_le (by omega) hx))
        (by rw [hR3'A, hl, zero_smul]) ?_
      rw [two_restrFrom_of (fun i hi => by rw [vecMul_diagonal, hR3's.1 i hi, zero_mul])]
      have h := hR3'D
      rw [hβ, hγ, zero_smul, zero_smul, add_zero, S.two_vecMul_D] at h
      exact sub_eq_zero.mp h
    exact hr3i2 (by rw [← hR3'e, h0]; rfl)
  obtain ⟨hχ, hβ, hγ⟩ := hq.2 hlam
  have hb0 : β = 0 := by
    have h := congrFun hR3'D i1
    rw [S.two_vecMul_D_apply, hξ i1 hi1, hχ, sub_self, mul_zero, Pi.add_apply, Pi.smul_apply,
      Pi.smul_apply, smul_eq_mul, smul_eq_mul, hγ, zero_mul, add_zero] at h
    exact (mul_eq_zero.mp h.symm).resolve_right hr2i1
  have hθ1 : θ = -1 := by
    have h : lam * (1 + θ) = 0 := by rw [← hβ, hb0]
    have := (mul_eq_zero.mp h).resolve_left hlam
    linear_combination this
  have hD0 : R3' ᵥ* diagonal S.d = ξ • R3' := by
    have h := hR3'D
    rw [hb0, hγ, zero_smul, zero_smul, add_zero, S.two_vecMul_D, hχ] at h
    exact sub_eq_zero.mp h
  refine ⟨hθ1, fun i hi => by rw [show i = ⟨S.s0 + m + 2, ht2⟩ from Fin.ext hi]; exact hχ,
    lam⁻¹ • R3', ⟨fun i hi => by rw [Pi.smul_apply, hR3's.1 i hi, smul_zero],
      fun i hi => by rw [Pi.smul_apply, hR3's.2 i hi, smul_zero]⟩,
    fun x hx => by rw [smul_dotProduct, hR3'F x hx, smul_zero],
    ⟨i2, hi2, by rw [Pi.smul_apply, hR3'e, smul_eq_mul]; exact mul_ne_zero (inv_ne_zero hlam) hr3i2⟩,
    ?_, ?_⟩
  · rw [smul_vecMul, two_restrFrom_smul, hR3'A, smul_smul, inv_mul_cancel₀ hlam, one_smul]
  · rw [smul_vecMul, hD0, smul_comm]

/-- Linearity: a row whose moments `j = 2, 3, 4` are `f j` acts on `P(D) z`, `P ∈ t²ℙ₂`, as
`∑ P_j f j`. -/
theorem two_aeval_of_mom (u : Fin n → K) (f : ℕ → K)
    (h : ∀ j : ℕ, 2 ≤ j → j ≤ 4 → S.twoMom u j = f j) {P : K[X]} (hdeg : P.natDegree ≤ 4)
    (hdvd : X ^ 2 ∣ P) :
    u ⬝ᵥ (aeval (diagonal S.d) P *ᵥ S.z) = ∑ j ∈ Finset.range 5, P.coeff j * f j := by
  have h0 : P.coeff 0 = 0 := by
    obtain ⟨q, rfl⟩ := hdvd
    simp
  have h1 : P.coeff 1 = 0 := by
    obtain ⟨q, rfl⟩ := hdvd
    simp [coeff_X_pow_mul']
  have h' : ∀ j : ℕ, 2 ≤ j → j ≤ 4 → u ⬝ᵥ (diagonal S.d ^ j *ᵥ S.z) = f j := h
  rw [aeval_eq_sum_range' (show P.natDegree < 5 by omega)]
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, add_mulVec, smul_mulVec,
    dotProduct_add, dotProduct_smul, smul_eq_mul, h0, h1, zero_mul]
  rw [h' 2 le_rfl (by norm_num), h' 3 (by norm_num) (by norm_num), h' 4 (by norm_num) le_rfl]

/-- **Step 5** (TeX 1292–1315): with `r_1, r_2, r_3` as after Step 4 (`eq:three`, up to the
common factor `c ≠ 0`), a row `r_4` ending at `N + 3` and orthogonal to `F_{k+1}` cannot exist. -/
theorem two_step5 [CharZero K] {k m : ℕ} (hk5 : 5 ≤ k) (hFk : RestrictsIso S.s0 m (S.F k))
    {R1 r2 R3 r4 : Fin n → K} {ξ c : K} (hξ0 : ξ ≠ 0) (hc : c ≠ 0)
    (h1 : S.TwoSupp R1 (S.s0 + m + 1)) (h1F : Annihilates R1 (S.F k))
    (h1e : ∃ i : Fin n, (i : ℕ) = S.s0 + m ∧ R1 i ≠ 0)
    (h2 : S.TwoSupp r2 (S.s0 + m + 2)) (h2F : Annihilates r2 (S.F (k + 1)))
    (h2e : ∃ i : Fin n, (i : ℕ) = S.s0 + m + 1 ∧ r2 i ≠ 0)
    (h3 : S.TwoSupp R3 (S.s0 + m + 3)) (h3F : Annihilates R3 (S.F (k + 1)))
    (h3e : ∃ i : Fin n, (i : ℕ) = S.s0 + m + 2 ∧ R3 i ≠ 0)
    (hA2 : restrFrom S.s0 (r2 ᵥ* S.A) = R1) (hA3 : restrFrom S.s0 (R3 ᵥ* S.A) = r2)
    (hD3 : R3 ᵥ* diagonal S.d = ξ • R3)
    (hm : ∀ j : ℕ, 1 ≤ j → j ≤ k →
      S.twoMom R1 j = c * ξ ^ (j + 2) / (((j : K) + 1) * ((j : K) + 2)) ∧
      S.twoMom r2 j = c * ξ ^ (j + 1) / ((j : K) + 1) ∧ S.twoMom R3 j = c * ξ ^ j)
    (h4 : S.TwoSupp r4 (S.s0 + m + 4)) (h4F : Annihilates r4 (S.F (k + 1)))
    (h4e : ∃ i : Fin n, (i : ℕ) = S.s0 + m + 3 ∧ r4 i ≠ 0) : False := by
  obtain ⟨i0, hi0, hR1i0⟩ := h1e
  obtain ⟨i1, hi1, hr2i1⟩ := h2e
  obtain ⟨i2, hi2, hR3i2⟩ := h3e
  obtain ⟨i3, hi3, hr4i3⟩ := h4e
  have ht3 : S.s0 + m + 3 < n := hi3 ▸ i3.isLt
  have hr2F : Annihilates r2 (S.F k) := fun x hx => h2F x (S.F_mono k hx)
  have hR3F : Annihilates R3 (S.F k) := fun x hx => h3F x (S.F_mono k hx)
  have hspan : ∀ u : Fin n → K, S.TwoSupp u (S.s0 + m + 3) → Annihilates u (S.F k) →
      ∃ a b e : K, u = a • R3 + b • r2 + e • R1 := by
    intro u hu huF
    obtain ⟨a, ha⟩ := S.two_peel (t := S.s0 + m + 2) hu h3 ⟨i2, hi2, hR3i2⟩
    obtain ⟨b, hb⟩ := S.two_peel (t := S.s0 + m + 1) ha h2 ⟨i1, hi1, hr2i1⟩
    obtain ⟨e, he⟩ := S.two_peel (t := S.s0 + m) hb h1 ⟨i0, hi0, hR1i0⟩
    refine ⟨a, b, e, ?_⟩
    have h0 := S.two_zero_below hFk he (fun x hx => by
      rw [sub_dotProduct, sub_dotProduct, sub_dotProduct, smul_dotProduct, smul_dotProduct,
        smul_dotProduct, huF x hx, hR3F x hx, hr2F x hx, h1F x hx, smul_zero, smul_zero,
        smul_zero, sub_zero, sub_zero, sub_zero])
    rw [sub_sub, sub_sub, sub_eq_zero, ← add_assoc] at h0
    exact h0
  obtain ⟨lam, a2, a1, hr4A⟩ := hspan _ (S.two_supp_A (t := S.s0 + m + 3) h4) (S.two_annih_A h4F)
  set R4 := r4 - a2 • R3 - a1 • r2 with hR4
  have hR4A : restrFrom S.s0 (R4 ᵥ* S.A) = lam • R3 := by
    rw [hR4, sub_vecMul, sub_vecMul, smul_vecMul, smul_vecMul, two_restrFrom_sub_smul,
      two_restrFrom_sub_smul, hr4A, hA3, hA2]
    abel
  have hR4s : S.TwoSupp R4 (S.s0 + m + 4) :=
    ⟨fun i hi => by rw [hR4, Pi.sub_apply, Pi.sub_apply, Pi.smul_apply, Pi.smul_apply, h4.1 i hi,
        h3.1 i hi, h2.1 i hi, smul_zero, smul_zero, sub_zero, sub_zero],
      fun i hi => by rw [hR4, Pi.sub_apply, Pi.sub_apply, Pi.smul_apply, Pi.smul_apply,
        h4.2 i hi, h3.2 i (by omega), h2.2 i (by omega), smul_zero, smul_zero, sub_zero,
        sub_zero]⟩
  have hR4F : Annihilates R4 (S.F (k + 1)) := fun x hx => by
    rw [hR4, sub_dotProduct, sub_dotProduct, smul_dotProduct, smul_dotProduct, h4F x hx,
      h3F x hx, h2F x hx, smul_zero, smul_zero, sub_zero, sub_zero]
  have hR4e : R4 i3 = r4 i3 := by
    rw [hR4, Pi.sub_apply, Pi.sub_apply, Pi.smul_apply, Pi.smul_apply, h3.2 i3 (by omega),
      h2.2 i3 (by omega), smul_zero, smul_zero, sub_zero, sub_zero]
  obtain ⟨β, γ, ε, hR4D⟩ := hspan _ (S.two_supp_D (t := S.s0 + m + 3) hR4s ht3)
    (S.two_annih_D _ hR4F)
  set χ := S.d ⟨S.s0 + m + 3, ht3⟩ with hχdef
  -- moments of `R_4`
  have hm4 : ∀ i : ℕ, 1 ≤ i → i ≤ k →
      S.twoMom R4 (i + 1) = ((i : K) + 1) * lam * (c * ξ ^ i) := by
    intro i hi1 hi2
    rw [S.two_shift hR4F hi1 hi2, hR4A, two_mom_smul, (hm i hi1 hi2).2.2]
    ring
  have hm4D : ∀ j : ℕ, S.twoMom R4 (j + 1) - χ * S.twoMom R4 j =
      β * S.twoMom R3 j + γ * S.twoMom r2 j + ε * S.twoMom R1 j := fun j => by
    rw [← S.two_mom_sub, hR4D, two_mom_add, two_mom_add, two_mom_smul, two_mom_smul,
      two_mom_smul]
  have hE : ∀ j : ℕ, 2 ≤ j → j ≤ 5 →
      lam * c * (((j : K) + 1) * ξ ^ j - χ * j * ξ ^ (j - 1)) =
        β * (c * ξ ^ j) + γ * (c * ξ ^ (j + 1) / ((j : K) + 1)) +
          ε * (c * ξ ^ (j + 2) / (((j : K) + 1) * ((j : K) + 2))) := by
    intro j hj1 hj2
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
    have E := hm4D (i + 1)
    rw [(hm (i + 1) (by omega) (by omega)).1, (hm (i + 1) (by omega) (by omega)).2.1,
      (hm (i + 1) (by omega) (by omega)).2.2] at E
    have a := hm4 (i + 1) (by omega) (by omega)
    have b := hm4 i (by omega) (by omega)
    rw [Nat.add_sub_cancel]
    push_cast at E a b ⊢
    linear_combination E - a + χ * b
  obtain ⟨hγ, hε⟩ := two_step5_alg hξ0 hc hE
  have hR4D' : R4 ᵥ* (diagonal S.d - χ • (1 : Matrix (Fin n) (Fin n) K)) = β • R3 := by
    rw [hR4D, hγ, hε, zero_smul, zero_smul, add_zero, add_zero]
  -- `lem:differentiation` with `u = c⁻¹ R_3`, `v = c⁻¹ R_4`
  have hdiff := differentiation K n S.d S.z (c⁻¹ • R3) (c⁻¹ • R4) ξ lam χ β
    (by rw [smul_vecMul, hD3, smul_comm]) hξ0 (fun P hdeg hdvd => ⟨?_, ?_⟩)
    (by rw [smul_vecMul, hR4D', smul_comm])
  · obtain ⟨hl0, hβ0⟩ := hdiff
    have h0 : R4 = 0 := by
      refine S.row_eig R4 χ hR4s.1 (fun x hx => hR4F x (S.two_F_le (by omega) hx))
        (by rw [hR4A, hl0, zero_smul]) ?_
      rw [two_restrFrom_of (fun i hi => by rw [vecMul_diagonal, hR4s.1 i hi, zero_mul])]
      have h := hR4D'
      rw [hβ0, zero_smul, S.two_vecMul_D] at h
      exact sub_eq_zero.mp h
    exact hr4i3 (by rw [← hR4e, h0]; rfl)
  · rw [S.two_aeval_of_mom _ (fun j => ξ ^ j) (fun j hj1 hj2 => by
      rw [two_mom_smul, (hm j (by omega) (by omega)).2.2, ← mul_assoc, inv_mul_cancel₀ hc,
        one_mul]) hdeg hdvd, two_eval_sum hdeg]
  · rw [S.two_aeval_of_mom _ (fun j => lam * ((j : K) * ξ ^ (j - 1))) (fun j hj1 hj2 => by
      obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
      rw [two_mom_smul, hm4 i (by omega) (by omega), Nat.add_sub_cancel]
      field_simp
      push_cast
      ring) hdeg hdvd, two_deriv_sum hdeg, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    ring

/-! ## `lem:two` -/

/-- **`lem:two`** (TeX 1199–1201): for `5 ≤ k ≤ p - 5`, `dim F_{k+1} ≥ dim F_k + 2`. -/
def TwoStatement : Prop :=
  ∀ k : ℕ, 5 ≤ k → k + 5 ≤ S.p → finrank K (S.F k) + 2 ≤ finrank K (S.F (k + 1))

/-- **`lem:two`** (TeX 1199–1316), in each of the situations (i), (ii), (iii). -/
theorem two [CharZero K] : S.TwoStatement := by
  intro k hk5 hkp
  have hlt : finrank K (S.F k) < finrank K (S.F (k + 1)) :=
    Submodule.finrank_lt_finrank_of_lt
      (lt_of_le_of_ne (S.F_mono k) (S.growth k (by omega) (by omega)))
  by_contra hcon
  have hdim : finrank K (S.F (k + 1)) = finrank K (S.F k) + 1 := by omega
  obtain ⟨hFk, hFk1, -⟩ := S.onestep k (by omega) (by omega) hdim
  set m := finrank K (S.F k) with hm
  have hn := S.two_n_ge hk5 hkp hFk1
  have row : ∀ {V : Submodule K (Fin n → K)} {mm : ℕ}, RestrictsIso S.s0 mm V →
      ∀ e : ℕ, S.s0 + mm ≤ e → e < n →
      ∃ r : Fin n → K, S.TwoSupp r (e + 1) ∧ (∃ i : Fin n, (i : ℕ) = e ∧ r i ≠ 0) ∧
        Annihilates r V := by
    intro V mm h e he1 he
    obtain ⟨r, hre, hr1, hr2, hrV⟩ := two_row_exists h he1 he
    exact ⟨r, ⟨hr1, fun i hi => hr2 i (by omega)⟩, hre, hrV⟩
  obtain ⟨r1, h1, h1e, h1F⟩ := row hFk (S.s0 + m) le_rfl (by omega)
  obtain ⟨r2, h2, h2e, h2F⟩ := row hFk1 (S.s0 + m + 1) (by omega) (by omega)
  obtain ⟨r3, h3, h3e, h3F⟩ := row hFk1 (S.s0 + m + 2) (by omega) (by omega)
  obtain ⟨r4, h4, h4e, h4F⟩ := row hFk1 (S.s0 + m + 3) (by omega) (by omega)
  have hξ : ∀ i : Fin n, (i : ℕ) = S.s0 + m + 1 → S.d i = S.d ⟨S.s0 + m + 1, by omega⟩ :=
    fun i hi => by rw [show i = ⟨S.s0 + m + 1, by omega⟩ from Fin.ext hi]
  obtain ⟨hR1e, hξ0, θ, hθ, hrec, hs, hθj⟩ :=
    S.two_step2 hk5 (by omega) hFk hFk1 h1 h1F h1e h2 h2F h2e hξ rfl
  have hR1s : S.TwoSupp (restrFrom S.s0 (r2 ᵥ* S.A)) (S.s0 + m + 1) :=
    S.two_supp_A (t := S.s0 + m + 1) h2
  have hR1F : Annihilates (restrFrom S.s0 (r2 ᵥ* S.A)) (S.F k) := S.two_annih_A h2F
  obtain ⟨hθ1, -, R3, h3', h3F', h3e', hA3, hD3⟩ :=
    S.two_step3 hk5 hFk hR1s hR1F hR1e h2 h2F h2e hξ hξ0 rfl hrec hs h3 h3F h3e
  obtain ⟨c, hc, hmom⟩ := two_three_alg (k := k) (by omega)
    (s := S.twoMom (restrFrom S.s0 (r2 ᵥ* S.A))) (t2 := S.twoMom r2) (t3 := S.twoMom R3)
    hξ0 (hs 2 le_rfl (by omega))
    (fun j hj1 hj2 => by
      have h := hrec j hj1 hj2
      rw [hθ1] at h
      linear_combination h)
    (fun j hj1 hj2 => S.two_shift h2F hj1 hj2)
    (fun j => by rw [← S.two_mom_sub, hθ, two_mom_smul, hθ1]; ring)
    (fun j hj1 hj2 => by rw [S.two_shift h3F' hj1 hj2, hA3])
    (fun j => by rw [two_mom_succ, hD3, two_mom_smul])
  exact S.two_step5 hk5 hFk hξ0 hc hR1s hR1F hR1e h2 h2F h2e h3' h3F' h3e' rfl hA3 hD3 hmom
    h4 h4F h4e

end Sit

end RKShort

end
