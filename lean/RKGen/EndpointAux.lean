import RKGen.Dense
import RKShort.Reflect
import RKShort.Opening
import RKShort.Triangular

/-!
# Helper lemmas for the endpoint (PROOF.md step 5; part endpt)

Lemmas that do not mention the data of the endpoint construction (`RKGen/Endpoint.lean`):

* `gE_orth_zero`: a polynomial `u` of degree `≤ m + 1` with `u(0) = 0` that is orthogonal to `P_m` under
  `⟨·⟩ = ∫₀¹` is zero (blueprint E6, Route A: `V = J^(m+1) u` is divisible by `t^(m+1) (t - 1)^(m+1)`).
* `gE_exists_avoid`, `gE_decomp`: the two facts behind the generic choices of E5.
* `gE_wpolyL`: `u(J, t)` as a linear map; `gE_coeff_sum_ang`: expanding a polynomial multiplier.
* `gE_linL_smul`: `h f'(Y)` is linear.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RKGen

open RK (RTree Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-! ## Iterated integrals and the orthogonality lemma (E6) -/

theorem gE_natDegree_iterJ (u : K[X]) : ∀ k, ((⇑RK.polyJ)^[k] u).natDegree ≤ u.natDegree + k
  | 0 => by simp
  | k + 1 => by
    rw [Function.iterate_succ_apply']
    exact (gR_natDegree_polyJ_le _).trans (by have := gE_natDegree_iterJ u k; omega)

theorem gE_coeff_iterJ (u : K[X]) : ∀ k, ∀ d < k, ((⇑RK.polyJ)^[k] u).coeff d = 0
  | 0 => fun d hd => absurd hd (Nat.not_lt_zero _)
  | k + 1 => fun d hd => by
    rw [Function.iterate_succ_apply']
    rcases d with _ | d
    · exact RKShort.refl_coeff_polyJ_zero _
    · rw [RKShort.refl_coeff_polyJ_succ, gE_coeff_iterJ u k d (by omega), mul_zero]

theorem gE_deriv_iterJ [CharZero K] (u : K[X]) : ∀ i k, i ≤ k →
    derivative^[i] ((⇑RK.polyJ)^[k] u) = (⇑RK.polyJ)^[k - i] u
  | 0, k, _ => by simp
  | i + 1, k, h => by
    obtain ⟨k', rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
    rw [show k' + 1 - (i + 1) = k' - i by omega, Function.iterate_succ_apply,
      Function.iterate_succ_apply', RKShort.refl_derivative_polyJ]
    exact gE_deriv_iterJ u i k' (by omega)

theorem gE_ang_iterJ [CharZero K] (u : K[X]) : ∀ j i : ℕ,
    RKShort.ang (RKShort.Jstar^[i] 1 * (⇑RK.polyJ)^[j] u) = RKShort.ang (RKShort.Jstar^[i + j] 1 * u)
  | 0, i => by simp
  | j + 1, i => by
    rw [Function.iterate_succ_apply', RKShort.ang_mul_polyJ, ← Function.iterate_succ_apply' RKShort.Jstar,
      gE_ang_iterJ u j (i + 1), show i + (j + 1) = i + 1 + j by omega]

theorem gE_natDegree_iterJstar : ∀ i : ℕ, (RKShort.Jstar^[i] (1 : K[X])).natDegree ≤ i
  | 0 => by simp
  | i + 1 => by
    rw [Function.iterate_succ_apply']
    have h : (RKShort.Jstar^[i] (1 : K[X])).natDegree ≤ i := gE_natDegree_iterJstar i
    exact (RKShort.pair_natDegree_Jstar_le _).trans (by omega)

/-- **E6, Route A.** A polynomial `u` of degree `≤ m + 1` with `u(0) = 0` and `⟨a u⟩ = 0` for all `a ∈ P_m` is
zero. -/
theorem gE_orth_zero [CharZero K] {m : ℕ} {u : K[X]} (hdeg : u.natDegree ≤ m + 1) (h0 : u.eval 0 = 0)
    (horth : ∀ a : K[X], a.natDegree ≤ m → RKShort.ang (a * u) = 0) : u = 0 := by
  set V := (⇑RK.polyJ)^[m + 1] u with hV
  have hu : u = derivative^[m + 1] V := by
    rw [hV, gE_deriv_iterJ u (m + 1) (m + 1) le_rfl, Nat.sub_self, Function.iterate_zero_apply]
  by_cases hV0 : V = 0
  · rw [hu, hV0, iterate_derivative_zero]
  have hroot : ∀ i ≤ m, (derivative^[i] V).IsRoot 1 := by
    intro i hi
    rw [hV, gE_deriv_iterJ u i (m + 1) (by omega)]
    obtain ⟨j, hj⟩ : ∃ j, m + 1 - i = j + 1 := ⟨m - i, by omega⟩
    rw [hj, IsRoot.def, Function.iterate_succ_apply', RKShort.refl_eval_one_polyJ]
    have h := gE_ang_iterJ u j 0
    rw [Function.iterate_zero_apply, one_mul, zero_add] at h
    rw [h]
    exact horth _ ((gE_natDegree_iterJstar j).trans (by omega))
  have h1 : (X - C (1 : K)) ^ (m + 1) ∣ V :=
    (pow_dvd_pow _ ((lt_rootMultiplicity_iff_isRoot_iterate_derivative hV0).2 hroot)).trans
      (pow_rootMultiplicity_dvd V 1)
  have h2 : (X : K[X]) ^ (m + 1) ∣ V := X_pow_dvd_iff.2 (gE_coeff_iterJ u (m + 1))
  have hcop : IsCoprime ((X : K[X]) ^ (m + 1)) ((X - C 1) ^ (m + 1)) := by
    apply IsCoprime.pow
    exact ⟨1, -1, by rw [C_1]; ring⟩
  obtain ⟨q, hq⟩ := hcop.mul_dvd h2 h1
  have hPm : ((X : K[X]) ^ (m + 1) * (X - C 1) ^ (m + 1)).Monic :=
    (monic_X_pow _).mul ((monic_X_sub_C 1).pow _)
  have hPdeg : ((X : K[X]) ^ (m + 1) * (X - C 1) ^ (m + 1)).natDegree = 2 * m + 2 := by
    rw [(monic_X_pow _).natDegree_mul ((monic_X_sub_C 1).pow _), natDegree_X_pow, natDegree_pow,
      natDegree_X_sub_C]
    ring
  have hq0 : q ≠ 0 := by
    rintro rfl
    rw [mul_zero] at hq
    exact hV0 hq
  have hVdeg : V.natDegree ≤ 2 * m + 2 := (gE_natDegree_iterJ u (m + 1)).trans (by omega)
  have hqdeg : q.natDegree = 0 := by
    have h := congrArg natDegree hq
    rw [hPm.natDegree_mul' hq0, hPdeg] at h
    omega
  obtain ⟨c, rfl⟩ := natDegree_eq_zero.1 hqdeg
  have hcoef : u.eval 0 = ((m + 1).factorial : K) * V.coeff (m + 1) := by
    rw [hu, ← coeff_zero_eq_eval_zero, coeff_iterate_derivative, zero_add, Nat.descFactorial_self,
      nsmul_eq_mul]
  have hVc : V.coeff (m + 1) = c * (-1) ^ (m + 1) := by
    have h := coeff_mul_X_pow ((X - C (1 : K)) ^ (m + 1)) (m + 1) 0
    rw [zero_add] at h
    rw [hq, mul_comm (X ^ (m + 1)), mul_comm, coeff_C_mul, h, coeff_zero_eq_eval_zero]
    simp
  rw [hcoef, hVc] at h0
  have hf : ((m + 1).factorial : K) ≠ 0 := Nat.cast_ne_zero.2 (Nat.factorial_ne_zero _)
  have hc : c = 0 := by
    rcases mul_eq_zero.1 h0 with h | h
    · exact absurd h hf
    · rcases mul_eq_zero.1 h with h | h
      · exact h
      · exact absurd h (pow_ne_zero _ (neg_ne_zero.2 one_ne_zero))
  exact absurd (by rw [hq, hc, C_0, mul_zero]) hV0

/-! ## Generic choices (E5) -/

/-- Finitely many affine functions `θ ↦ α_v + θ β_v`, none identically zero, have a common non-zero. -/
theorem gE_exists_avoid [Infinite K] (s : Finset ℕ) (α β : ℕ → K) (h : ∀ v ∈ s, α v ≠ 0 ∨ β v ≠ 0) :
    ∃ θ : K, ∀ v ∈ s, α v + θ * β v ≠ 0 := by
  classical
  obtain ⟨θ, hθ⟩ := Infinite.exists_notMem_finset (s.image fun v => -α v / β v)
  refine ⟨θ, fun v hv hzero => hθ (Finset.mem_image.2 ⟨v, hv, ?_⟩)⟩
  by_cases hb : β v = 0
  · exfalso
    rw [hb, mul_zero, add_zero] at hzero
    exact (h v hv).elim (· hzero) (· hb)
  · rw [div_eq_iff hb]
    linear_combination -hzero

/-- `P_{k+1} = (t - x) P_k + (t - x') P_k` for `x ≠ x'`. -/
theorem gE_decomp {x x' : K} (hxx : x ≠ x') {k : ℕ} {a : K[X]} (ha : a.natDegree ≤ k + 1) :
    ∃ q₁ q₂ : K[X], q₁.natDegree ≤ k ∧ q₂.natDegree ≤ k ∧ a = (X - C x) * q₁ + (X - C x') * q₂ := by
  set c := a.eval x / (x - x') with hc
  have hcx : c * (x - x') = a.eval x := div_mul_cancel₀ _ (sub_ne_zero.2 hxx)
  refine ⟨a /ₘ (X - C x) - C c, C c, ?_, by rw [natDegree_C]; omega, ?_⟩
  · refine (natDegree_sub_le _ _).trans (max_le ?_ (by rw [natDegree_C]; omega))
    rw [natDegree_divByMonic _ (monic_X_sub_C x), natDegree_X_sub_C]
    omega
  · have h := modByMonic_add_div a (X - C x)
    rw [modByMonic_X_sub_C_eq_C_eval] at h
    calc a = C (a.eval x) + (X - C x) * (a /ₘ (X - C x)) := h.symm
      _ = _ := by rw [← hcx, C_mul, C_sub]; ring

/-! ## Words acting on polynomials, as linear maps -/

/-- `f ↦ u(J, t) f` as a linear map. -/
def gE_wpolyL : Word → (K[X] →ₗ[K] K[X])
  | [] => LinearMap.id
  | Letter.A :: w => RK.polyJ ∘ₗ gE_wpolyL w
  | Letter.C :: w => LinearMap.mulLeft K X ∘ₗ gE_wpolyL w

theorem gE_wpolyL_apply (w : Word) (f : K[X]) : gE_wpolyL w f = RK.wpoly w f := by
  induction w with
  | nil => rfl
  | cons Z w ih =>
    cases Z
    · simp only [gE_wpolyL, LinearMap.comp_apply, ih, RK.wpoly]
    · simp only [gE_wpolyL, LinearMap.comp_apply, LinearMap.mulLeft_apply, ih, RK.wpoly]

theorem gE_wpoly_add (w : Word) (f g : K[X]) : RK.wpoly w (f + g) = RK.wpoly w f + RK.wpoly w g := by
  simp only [← gE_wpolyL_apply, map_add]

theorem gE_wpoly_zero (w : Word) : RK.wpoly w (0 : K[X]) = 0 := by
  rw [← gE_wpolyL_apply, map_zero]

theorem gE_wpoly_Cpow (l : ℕ) (f : K[X]) : RK.wpoly (List.replicate l Letter.C) f = X ^ l * f := by
  induction l with
  | zero => simp [RK.wpoly]
  | succ l ih => rw [List.replicate_succ, RK.wpoly, ih, pow_succ]; ring

/-- `∑_l P_l ⟨v C^l f⟩ = ⟨v (P f)⟩` for `deg P < N`. -/
theorem gE_coeff_sum_ang (v : Word) (P f : K[X]) (N : ℕ) (hN : P.natDegree < N) :
    ∑ l ∈ range N, P.coeff l * RKShort.ang (RK.wpoly (v ++ List.replicate l Letter.C) f) =
      RKShort.ang (RK.wpoly v (P * f)) := by
  conv_rhs => rw [P.as_sum_range' N hN, Finset.sum_mul, ← gE_wpolyL_apply, map_sum, map_sum]
  refine sum_congr rfl fun l _ => ?_
  rw [RK.wpoly_append, gE_wpoly_Cpow, ← C_mul_X_pow_eq_monomial, mul_assoc, ← smul_eq_C_mul, map_smul,
    map_smul, gE_wpolyL_apply, smul_eq_mul]

/-! ## `h f'(Y)` is linear -/

theorem gE_linL_smul {R : Type*} [CommRing R] (Y Z : RTree → R) (c : R) :
    ∀ ts : List RTree, linL Y (fun t => c * Z t) ts = c * linL Y Z ts
  | [] => by simp [linL]
  | t :: ts => by simp only [linL, gE_linL_smul Y Z c ts]; ring

theorem gE_hfLin_smul {R : Type*} [CommRing R] (Y Z : RTree → R) (c : R) (t : RTree) :
    hfLin Y (fun t => c * Z t) t = c * hfLin Y Z t := by
  cases t with
  | node ts => exact gE_linL_smul Y Z c ts

theorem gE_order_pos (t : RTree) : 1 ≤ t.order := by
  cases t with
  | node ts => show 1 ≤ 1 + RK.RTree.orderL ts; omega

end RKGen

end
