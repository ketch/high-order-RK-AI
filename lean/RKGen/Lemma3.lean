import RKGen.Rows

/-!
# Lemma 3 of LOWER: the layer functionals span, for one explicit functional `ν` (part bpL)

Source: LOWER = `realization/quadratic/lower/NOTES.md`, Lemma 3 (lines 71–76); used in PROOF step 3, "Claim for n"
(`realization/nonlinear/PROOF.md`, line 50). Blueprint: `lean/notes/gen/linear_blueprint.md`, Section 3.

**Route (shorter than LOWER's Laplace expansion).** Instead of "generic `ν`" we fix one functional,
`ν(t^x) = x! 2^{x²}` (`gL_nu`). For it the statement holds at every front of every pipeline (and `ψ_1(t) ≠ 0`, the
other condition on `ν` in PROOF step 3), so no genericity argument in `ν` is needed at all.
Dual form (`gL_l3_dual`): if `F ∈ P_i`, `F(0) = 0` and `ν(J^{m+l}(t^b F)) = 0` for all `l + b ≤ H`, then `F = 0`
whenever `i ≤ T(H+1)`. Proof: with `Q = Σ_d F_d d! 2^{d²} t^d` (`gL_twist`) and `s = l + b`,
`ν(J^{m+l}(t^b F)) = 2^{(m+s)²} (D^b (t^b Q))(4^{m+s})` (`gL_nu_eval`), so `Q^{(k)}(4^{m+s}) = 0` for `k ≤ s`
(`gL_iterDeriv_roots`): `Q` has a root of multiplicity `≥ s+1` at each of the distinct nonzero numbers `4^{m+s}`,
`s = 0..H`, and a root at 0; `1 + T(H+1) > i ≥ deg Q` forces `Q = 0` (`gL_roots_bound`).
Then `gL_span_of_dual` (finite-dimensional duality) gives the span form `gL_lemma3`.
-/

open Polynomial Finset

noncomputable section

namespace RKGen

variable {K : Type*} [Field K]

/-- The functional `ν` of the pipeline: `ν(t^x) = x! 2^{x²}`. -/
def gL_nu : Fnl K := RK.pair (fun x => (x.factorial : K) * 2 ^ (x ^ 2))

/-- `Q = Σ_d F_d d! 2^{d²} t^d`. -/
def gL_twist (F : K[X]) : K[X] :=
  ∑ d ∈ range (F.natDegree + 1), C (F.coeff d * (d.factorial : K) * 2 ^ (d ^ 2)) * X ^ d

/-- The functionals of Lemma 3: `f(0)` and `f ↦ ν(J^{m+l}(t^b f))` for `l + b ≤ H` (0 for `l + b > H`). -/
def gL_l3Fam (m H : ℕ) : Option (Fin (H + 1) × Fin (H + 1)) → Fnl K
  | none => gL_evalFn 0
  | some lb =>
    if (lb.1 : ℕ) + lb.2 ≤ H then
      gL_nu.comp ((RK.polyJ ^ (m + (lb.1 : ℕ))).comp (LinearMap.mulLeft K (X ^ (lb.2 : ℕ))))
    else 0

theorem gL_polyJ_pow_X_pow [CharZero K] (L k : ℕ) :
    (RK.polyJ ^ L) (X ^ k : K[X]) = C ((k.factorial : K) / ((k + L).factorial : K)) * X ^ (k + L) := by
  induction L with
  | zero =>
    have h : ((k.factorial : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.2 (Nat.factorial_ne_zero k)
    simp [h]
  | succ L ih =>
    rw [pow_succ']
    show RK.polyJ ((RK.polyJ ^ L) (X ^ k : K[X])) = _
    rw [ih, ← smul_eq_C_mul, map_smul, RK.polyJ_X_pow, smul_eq_C_mul, ← mul_assoc, ← C_mul,
      show k + (L + 1) = k + L + 1 by omega]
    congr 2
    have h1 : (((k + L).factorial : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.2 (Nat.factorial_ne_zero _)
    have h2 : ((k + L : ℕ) : K) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (k + L)
    rw [Nat.factorial_succ]
    push_cast
    field_simp

theorem gL_nu_polyJ_pow_X_pow [CharZero K] (L k : ℕ) :
    gL_nu ((RK.polyJ ^ L) (X ^ k : K[X])) = (k.factorial : K) * 2 ^ ((k + L) ^ 2) := by
  rw [gL_polyJ_pow_X_pow, ← smul_eq_C_mul, map_smul, gL_nu, RK.pair_X_pow, smul_eq_mul]
  have h : (((k + L).factorial : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.2 (Nat.factorial_ne_zero _)
  rw [← mul_assoc, div_mul_cancel₀ _ h]

theorem gR_twist_coeff (F : K[X]) (n : ℕ) :
    (gL_twist F).coeff n = F.coeff n * (n.factorial : K) * 2 ^ (n ^ 2) := by
  rw [gL_twist, finsetSum_coeff]
  simp only [coeff_C_mul_X_pow, Finset.sum_ite_eq, mem_range]
  split_ifs with h
  · rfl
  · rw [coeff_eq_zero_of_natDegree_lt (by omega), zero_mul, zero_mul]

theorem gL_natDegree_twist_le (F : K[X]) : (gL_twist F).natDegree ≤ F.natDegree := by
  refine natDegree_sum_le_of_forall_le _ _ fun d hd => ?_
  exact (natDegree_C_mul_X_pow_le _ _).trans (Nat.lt_succ_iff.1 (mem_range.1 hd))

theorem gL_twist_eval_zero (F : K[X]) : (gL_twist F).eval 0 = F.eval 0 := by
  rw [← coeff_zero_eq_eval_zero, ← coeff_zero_eq_eval_zero, gR_twist_coeff]
  simp

theorem gL_eq_zero_of_twist_eq_zero [CharZero K] {F : K[X]} (h : gL_twist F = 0) : F = 0 := by
  ext n
  have := congrArg (fun p => p.coeff n) h
  simp only [gR_twist_coeff, coeff_zero] at this
  rw [coeff_zero]
  have h1 : (n.factorial : K) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero n
  have h2 : (2 : K) ^ (n ^ 2) ≠ 0 := pow_ne_zero _ two_ne_zero
  exact (mul_eq_zero.1 ((mul_eq_zero.1 this).resolve_right h2)).resolve_right h1

/-- `ν(J^L(t^b F)) = 2^{(b+L)²} (D^b(t^b Q))(4^{b+L})`, `Q = gL_twist F`. -/
theorem gL_nu_eval [CharZero K] (L b : ℕ) (F : K[X]) :
    gL_nu ((RK.polyJ ^ L) (X ^ b * F)) =
      2 ^ ((b + L) ^ 2) * (derivative^[b] (X ^ b * gL_twist F)).eval (4 ^ (b + L)) := by
  have hl : ∀ (c : K) (d : ℕ), gL_nu ((RK.polyJ ^ L) (X ^ b * (C c * X ^ d))) =
      c * (((d + b).factorial : K) * 2 ^ ((d + b + L) ^ 2)) := by
    intro c d
    rw [show (X ^ b * (C c * X ^ d) : K[X]) = c • X ^ (d + b) by rw [smul_eq_C_mul]; ring,
      map_smul, map_smul, gL_nu_polyJ_pow_X_pow, smul_eq_mul]
  have hr : ∀ (e : K) (d : ℕ), (derivative^[b] (X ^ b * (C e * X ^ d))).eval (4 ^ (b + L) : K) =
      e * ((d + b).descFactorial b : K) * (4 ^ (b + L)) ^ d := by
    intro e d
    rw [show (X ^ b * (C e * X ^ d) : K[X]) = C e * X ^ (d + b) by ring, iterate_derivative_C_mul,
      iterate_derivative_X_pow_eq_smul, Nat.add_sub_cancel, eval_mul, eval_C, eval_smul, eval_pow, eval_X,
      smul_eq_mul]
    ring
  conv_lhs => rw [F.as_sum_range_C_mul_X_pow]
  rw [Finset.mul_sum, map_sum, map_sum]
  simp only [hl]
  rw [gL_twist, Finset.mul_sum, iterate_derivative_sum, eval_finsetSum, Finset.mul_sum]
  simp only [hr]
  refine Finset.sum_congr rfl fun d _ => ?_
  have hfac : ((d + b).factorial : K) = (d.factorial : K) * ((d + b).descFactorial b : K) := by
    have := Nat.factorial_mul_descFactorial (show b ≤ d + b by omega)
    rw [Nat.add_sub_cancel] at this
    exact_mod_cast this.symm
  have hpow : (2 : K) ^ ((d + b + L) ^ 2) = 2 ^ ((b + L) ^ 2) * 2 ^ (d ^ 2) * (4 ^ (b + L)) ^ d := by
    have e1 : (d + b + L) ^ 2 = (b + L) ^ 2 + d ^ 2 + 2 * (b + L) * d := by ring
    rw [e1, pow_add, pow_add, pow_mul, pow_mul]
    norm_num
  rw [hfac, hpow]
  ring

/-- From `(D^b(t^b Q))(β) = 0` for `b ≤ s` and `β ≠ 0`: `Q^{(k)}(β) = 0` for `k ≤ s` (Leibniz, induction on `b`). -/
theorem gL_iterDeriv_roots [CharZero K] {Q : K[X]} {β : K} (hβ : β ≠ 0) (s : ℕ)
    (h : ∀ b ≤ s, (derivative^[b] (X ^ b * Q)).eval β = 0) : ∀ k ≤ s, (derivative^[k] Q).IsRoot β := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk
    have hb := h k hk
    rw [iterate_derivative_mul, eval_finsetSum, Finset.sum_range_succ, Finset.sum_eq_zero, zero_add] at hb
    · simp only [Nat.choose_self, Nat.sub_self, Function.iterate_zero, id, one_smul, eval_mul, eval_pow,
        eval_X] at hb
      exact (mul_eq_zero.1 hb).resolve_left (pow_ne_zero _ hβ)
    · intro k' hk'
      rw [mem_range] at hk'
      have := (ih k' hk' (by omega)).eq_zero
      simp [this]

/-- The numbers `4^{m+s}` are distinct and nonzero. -/
theorem gL_four_pow_injective [CharZero K] (m : ℕ) : Function.Injective (fun s : ℕ => (4 : K) ^ (m + s)) := by
  intro s t hst
  have h : ((4 ^ (m + s) : ℕ) : K) = ((4 ^ (m + t) : ℕ) : K) := by
    push_cast
    exact hst
  have h2 := Nat.pow_right_injective (by norm_num : 2 ≤ 4) (Nat.cast_injective h)
  omega

theorem gR_sum_fin_succ (H : ℕ) : ∑ t : Fin (H + 1), ((t : ℕ) + 1) = tri (H + 1) := by
  rw [Fin.sum_univ_eq_sum_range (fun i => i + 1)]
  have h := Finset.sum_range_succ' (fun i => i) (H + 1)
  simp only [add_zero] at h
  rw [← h, Finset.sum_range_id, tri, show H + 1 + 1 - 1 = H + 1 by omega, Nat.mul_comm]

/-- Root count: a nonzero `Q` with `Q(0) = 0` and roots of multiplicity `> s` at `4^{m+s}`, `s ≤ H`, has degree
`≥ T(H+1) + 1`. -/
theorem gL_roots_bound [CharZero K] {Q : K[X]} (hQ : Q ≠ 0) (m H : ℕ) (h0 : Q.eval 0 = 0)
    (hr : ∀ s ≤ H, s < Q.rootMultiplicity ((4 : K) ^ (m + s))) : tri (H + 1) + 1 ≤ Q.natDegree := by
  classical
  let β : Option (Fin (H + 1)) → K := fun o => o.elim 0 fun t => (4 : K) ^ (m + (t : ℕ))
  let e : Option (Fin (H + 1)) → ℕ := fun o => o.elim 1 fun t => (t : ℕ) + 1
  have h4 : ∀ t : ℕ, (4 : K) ^ (m + t) ≠ 0 := fun t => pow_ne_zero _ (by norm_num)
  have hβ : Function.Injective β := by
    intro o o' hoo
    rcases o with _ | t <;> rcases o' with _ | t'
    · rfl
    · exact absurd hoo.symm (h4 _)
    · exact absurd hoo (h4 _)
    · have := gL_four_pow_injective (K := K) m hoo
      rw [Fin.val_inj.1 this]
  have hcop : Pairwise (Function.onFun IsCoprime fun o => (X - C (β o)) ^ e o) := by
    intro o o' hoo
    show IsCoprime ((X - C (β o)) ^ e o) ((X - C (β o')) ^ e o')
    exact IsCoprime.pow (pairwise_coprime_X_sub_C hβ hoo)
  have hdvd : ∀ o, (X - C (β o)) ^ e o ∣ Q := by
    intro o
    rw [← le_rootMultiplicity_iff hQ]
    rcases o with _ | t
    · exact Nat.one_le_iff_ne_zero.2 (Nat.pos_iff_ne_zero.1 ((rootMultiplicity_pos hQ).2 h0))
    · exact hr t (Nat.lt_succ_iff.1 t.2)
  have hle := natDegree_le_of_dvd (Fintype.prod_dvd_of_coprime hcop hdvd) hQ
  rw [natDegree_prod_of_monic _ _ fun o _ => (monic_X_sub_C _).pow _] at hle
  simp only [natDegree_pow, natDegree_X_sub_C, mul_one, Fintype.sum_option] at hle
  have hs := gR_sum_fin_succ H
  simp only [e, Option.elim] at hle
  omega

/-- **Lemma 3, dual form.** -/
theorem gL_l3_dual [CharZero K] (m H i : ℕ) (hi : i ≤ tri (H + 1)) (F : K[X]) (hF : F.natDegree ≤ i)
    (h0 : F.eval 0 = 0) (h : ∀ l b, l + b ≤ H → gL_nu ((RK.polyJ ^ (m + l)) (X ^ b * F)) = 0) : F = 0 := by
  by_contra hF0
  have hQ : gL_twist F ≠ 0 := fun hQ => hF0 (gL_eq_zero_of_twist_eq_zero hQ)
  have hr : ∀ s ≤ H, s < (gL_twist F).rootMultiplicity ((4 : K) ^ (m + s)) := by
    intro s hs
    refine lt_rootMultiplicity_of_isRoot_iterate_derivative hQ ?_
    refine gL_iterDeriv_roots (pow_ne_zero _ (by norm_num)) s ?_
    intro b hb
    have e := h (s - b) b (by omega)
    rw [gL_nu_eval] at e
    have hpt : b + (m + (s - b)) = m + s := by omega
    rw [hpt] at e
    exact (mul_eq_zero.1 e).resolve_left (pow_ne_zero _ two_ne_zero)
  have h0' : (gL_twist F).eval 0 = 0 := by rw [gL_twist_eval_zero, h0]
  have h1 := gL_roots_bound hQ m H h0' hr
  have h2 := gL_natDegree_twist_le F
  omega

/-- Finite-dimensional duality on `P_i`: functionals with no common nonzero zero in `P_i` span `P_i^*`. -/
theorem gL_span_of_dual {ι : Type*} [Fintype ι] (φ : ι → Fnl K) (i : ℕ)
    (h : ∀ F : K[X], F.natDegree ≤ i → (∀ k, φ k F = 0) → F = 0) (χ : Fnl K) :
    ∃ c : ι → K, ∀ F : K[X], F.natDegree ≤ i → χ F = ∑ k, c k * φ k F := by
  let V := Polynomial.degreeLE K (i : WithBot ℕ)
  have hdeg : ∀ F : V, (F : K[X]).natDegree ≤ i :=
    fun F => natDegree_le_iff_degree_le.2 (mem_degreeLE.1 F.2)
  have hmem : χ.comp V.subtype ∈ Submodule.span K (Set.range fun k => (φ k).comp V.subtype) := by
    refine mem_span_of_iInf_ker_le_ker fun F hF => ?_
    rw [Submodule.mem_iInf] at hF
    have h0 : (F : K[X]) = 0 := h F (hdeg F) fun k => by
      have := hF k
      rw [LinearMap.mem_ker] at this
      exact this
    rw [LinearMap.mem_ker, LinearMap.comp_apply, Submodule.subtype_apply, h0, map_zero]
  obtain ⟨c, hc⟩ := (Submodule.mem_span_range_iff_exists_fun K).1 hmem
  refine ⟨c, fun F hF => ?_⟩
  have hFV : F ∈ V := mem_degreeLE.2 (natDegree_le_iff_degree_le.1 hF)
  have := LinearMap.congr_fun hc ⟨F, hFV⟩
  simp only [LinearMap.sum_apply, LinearMap.smul_apply, LinearMap.comp_apply,
    Submodule.subtype_apply, smul_eq_mul] at this
  exact this.symm

/-- **Lemma 3 of LOWER** (span form, for the explicit `ν`): if `i ≤ T(H+1)`, every functional agrees on `P_i` with a
combination of `f(0)` and the functionals `f ↦ ν(J^{m+l}(t^b f))`, `l + b ≤ H`. -/
theorem gL_lemma3 [CharZero K] (m H i : ℕ) (hi : i ≤ tri (H + 1)) (χ : Fnl K) :
    ∃ c : Option (Fin (H + 1) × Fin (H + 1)) → K, ∀ F : K[X], F.natDegree ≤ i →
      χ F = ∑ k, c k * gL_l3Fam m H k F := by
  refine gL_span_of_dual (gL_l3Fam m H) i ?_ χ
  intro F hF hk
  have h0 : F.eval 0 = 0 := hk none
  refine gL_l3_dual m H i hi F hF h0 fun l b hlb => ?_
  have := hk (some (⟨l, by omega⟩, ⟨b, by omega⟩))
  simp only [gL_l3Fam, hlb, ↓reduceIte] at this
  exact this

end RKGen

end
