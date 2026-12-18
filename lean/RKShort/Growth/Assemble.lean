import RKShort.Growth.Tail
import RKShort.Growth.Seven
import RKShort.Growth.L4i

/-!
# Growth bounds: bookkeeping for the proof of [G10] Theorem 1

Blueprint: `lean/notes/growth/blueprint.md`, Section 5.5. Helper lemmas (prefix `gr_`, new names) for
`GSit.growth_five`: the dimension identity `x(s) + dim R_k(s) = k + dim X(s)`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-- `dim V_j = j`. -/
theorem gr_finrank_grV (j : ℕ) : finrank K (grV (K := K) j) = j := by
  have := grA_degreeLE_fd (K := K) j
  have h := Sit.grD_finrank_ker (W := Polynomial.degreeLE K (j : WithBot ℕ)) (Polynomial.lcoeff K 0)
    (g := 1) (by rw [mem_degreeLE]; exact (degree_one_le).trans (by exact_mod_cast Nat.zero_le j))
    (by simp)
  rw [grA_finrank_degreeLE] at h
  have : finrank K (grV (K := K) j) + 1 = j + 1 := h
  omega

namespace Sit

variable (S : Sit K n)

/-- The dimension identity: `dim U_j(s) + dim R_j(s) = j + dim X_j(s)` (rank-nullity for the action of
`R_j(s)` on `V_j`, and duality on `V_j`). -/
theorem gr_dim_identity (j s : ℕ) :
    finrank K (S.grU j s) + finrank K (S.grRows j s) = j + finrank K (S.grX j s) := by
  have : FiniteDimensional K (grV (K := K) j) := grA_W_fd (k := j) le_rfl
  have hV := gr_finrank_grV (K := K) j
  set V := grV (K := K) j
  set R := S.grRows j s
  let ψ : R →ₗ[K] Module.Dual K V := (S.grC_actMap j).comp R.subtype
  have hrn := LinearMap.finrank_range_add_finrank_ker ψ
  have hco := Subspace.finrank_add_finrank_dualCoannihilator_eq (LinearMap.range ψ)
  -- the kernel of `ψ` is `X`
  have hker : (LinearMap.ker ψ).map R.subtype = S.grX j s := by
    ext u
    constructor
    · rintro ⟨u', hu', rfl⟩
      refine ⟨u'.2, fun f hf => ?_⟩
      have := LinearMap.congr_fun (LinearMap.mem_ker.1 hu') ⟨f, hf⟩
      simpa [ψ, grC_actMap] using this
    · intro hu
      refine ⟨⟨u, hu.1⟩, LinearMap.mem_ker.2 ?_, rfl⟩
      ext f
      simpa [ψ, grC_actMap] using hu.2 f.1 f.2
  -- the coannihilator of the range is `U`
  have hU : (LinearMap.range ψ).dualCoannihilator.map V.subtype = S.grU j s := by
    ext f
    constructor
    · rintro ⟨f', hf', rfl⟩
      refine ⟨f'.2, fun u hu => ?_⟩
      have := (Submodule.mem_dualCoannihilator f').1 hf' (ψ ⟨u, hu⟩) ⟨⟨u, hu⟩, rfl⟩
      simpa [ψ, grC_actMap] using this
    · intro hf
      refine ⟨⟨f, hf.1⟩, (Submodule.mem_dualCoannihilator _).2 ?_, rfl⟩
      rintro φ ⟨u, rfl⟩
      simpa [ψ, grC_actMap] using hf.2 u.1 u.2
  have e1 := (Submodule.equivMapOfInjective _ R.injective_subtype (LinearMap.ker ψ)).finrank_eq
  have e2 := (Submodule.equivMapOfInjective _ V.injective_subtype
    (LinearMap.range ψ).dualCoannihilator).finrank_eq
  rw [hker] at e1
  rw [hU] at e2
  omega

/-- With `X(s) = 0`: `x(s) + dim R_j(s) = j`. -/
theorem gr_dim_identity_X (j s : ℕ) (hX : S.grX j s = ⊥) :
    finrank K (S.grU j s) + finrank K (S.grRows j s) = j := by
  have h := S.gr_dim_identity j s
  rw [hX, finrank_bot] at h
  omega

end Sit

end RKShort

end
