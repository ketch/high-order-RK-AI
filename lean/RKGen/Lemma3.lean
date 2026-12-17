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
  sorry

theorem gL_nu_polyJ_pow_X_pow [CharZero K] (L k : ℕ) :
    gL_nu ((RK.polyJ ^ L) (X ^ k : K[X])) = (k.factorial : K) * 2 ^ ((k + L) ^ 2) := by
  sorry

theorem gL_natDegree_twist_le (F : K[X]) : (gL_twist F).natDegree ≤ F.natDegree := by
  sorry

theorem gL_twist_eval_zero (F : K[X]) : (gL_twist F).eval 0 = F.eval 0 := by
  sorry

theorem gL_eq_zero_of_twist_eq_zero [CharZero K] {F : K[X]} (h : gL_twist F = 0) : F = 0 := by
  sorry

/-- `ν(J^L(t^b F)) = 2^{(b+L)²} (D^b(t^b Q))(4^{b+L})`, `Q = gL_twist F`. -/
theorem gL_nu_eval [CharZero K] (L b : ℕ) (F : K[X]) :
    gL_nu ((RK.polyJ ^ L) (X ^ b * F)) =
      2 ^ ((b + L) ^ 2) * (derivative^[b] (X ^ b * gL_twist F)).eval (4 ^ (b + L)) := by
  sorry

/-- From `(D^b(t^b Q))(β) = 0` for `b ≤ s` and `β ≠ 0`: `Q^{(k)}(β) = 0` for `k ≤ s` (Leibniz, induction on `b`). -/
theorem gL_iterDeriv_roots [CharZero K] {Q : K[X]} {β : K} (hβ : β ≠ 0) (s : ℕ)
    (h : ∀ b ≤ s, (derivative^[b] (X ^ b * Q)).eval β = 0) : ∀ k ≤ s, (derivative^[k] Q).IsRoot β := by
  sorry

/-- The numbers `4^{m+s}` are distinct and nonzero. -/
theorem gL_four_pow_injective [CharZero K] (m : ℕ) : Function.Injective (fun s : ℕ => (4 : K) ^ (m + s)) := by
  sorry

/-- Root count: a nonzero `Q` with `Q(0) = 0` and roots of multiplicity `> s` at `4^{m+s}`, `s ≤ H`, has degree
`≥ T(H+1) + 1`. -/
theorem gL_roots_bound [CharZero K] {Q : K[X]} (hQ : Q ≠ 0) (m H : ℕ) (h0 : Q.eval 0 = 0)
    (hr : ∀ s ≤ H, s < Q.rootMultiplicity ((4 : K) ^ (m + s))) : tri (H + 1) + 1 ≤ Q.natDegree := by
  sorry

/-- **Lemma 3, dual form.** -/
theorem gL_l3_dual [CharZero K] (m H i : ℕ) (hi : i ≤ tri (H + 1)) (F : K[X]) (hF : F.natDegree ≤ i)
    (h0 : F.eval 0 = 0) (h : ∀ l b, l + b ≤ H → gL_nu ((RK.polyJ ^ (m + l)) (X ^ b * F)) = 0) : F = 0 := by
  sorry

/-- Finite-dimensional duality on `P_i`: functionals with no common nonzero zero in `P_i` span `P_i^*`. -/
theorem gL_span_of_dual {ι : Type*} [Fintype ι] (φ : ι → Fnl K) (i : ℕ)
    (h : ∀ F : K[X], F.natDegree ≤ i → (∀ k, φ k F = 0) → F = 0) (χ : Fnl K) :
    ∃ c : ι → K, ∀ F : K[X], F.natDegree ≤ i → χ F = ∑ k, c k * φ k F := by
  sorry

/-- **Lemma 3 of LOWER** (span form, for the explicit `ν`): if `i ≤ T(H+1)`, every functional agrees on `P_i` with a
combination of `f(0)` and the functionals `f ↦ ν(J^{m+l}(t^b f))`, `l + b ≤ H`. -/
theorem gL_lemma3 [CharZero K] (m H i : ℕ) (hi : i ≤ tri (H + 1)) (χ : Fnl K) :
    ∃ c : Option (Fin (H + 1) × Fin (H + 1)) → K, ∀ F : K[X], F.natDegree ≤ i →
      χ F = ∑ k, c k * gL_l3Fam m H k F := by
  sorry

end RKGen

end
