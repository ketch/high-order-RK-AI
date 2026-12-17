import RKShort.Superlinear.Block
import RKShort.Superlinear.Combin

/-!
# Superlinear bound: Theorem 1 for the abstract data

Blueprint: `lean/notes/superlinear/blueprint.md`, Section 5. Source: `realization/superlinear/PROOF.md`,
Theorem 1: `j + 1 ≤ δ² + 3δ + 1`, `δ = d_{j+2} - d_j`.
-/

open Module

noncomputable section

namespace RKShort

namespace SLData

variable {K : Type*} [Field K] {n j : ℕ}

/-- **Theorem 1** (PROOF.md) for the abstract data: if `dim F_{j+2} = dim F_j + δ`, then
`j + 1 ≤ δ² + 3δ + 1`. -/
theorem thm1 [CharZero K] (D : SLData K n j) {δ : ℕ}
    (hδ : finrank K (D.F (j + 2)) = finrank K (D.F j) + δ) : j + 1 ≤ δ ^ 2 + 3 * δ + 1 := by
  have hEle : D.E j ≤ D.E (j + 2) :=
    (D.E_mono j le_rfl (by omega)).trans (D.E_mono (j + 1) (by omega) (by omega))
  have hFle : D.F j ≤ D.F (j + 2) :=
    (D.F_mono le_rfl (by omega)).trans (D.F_mono (i := j + 1) (by omega) (by omega))
  have hEj := D.finrank_E (i := j) le_rfl (by omega)
  have hEj2 := D.finrank_E (i := j + 2) (by omega) le_rfl
  have hc := sl_count (n := n) (δ := δ) (slDim (D.E j)) (slDim (D.E (j + 2))) (slDim (D.F j))
    (slDim (D.F (j + 2)))
    (fun k _ => ⟨sl_dim_antitone _ (Nat.le_succ k), sl_dim_antitone _ (Nat.le_succ k),
      sl_dim_antitone _ (Nat.le_succ k), sl_dim_antitone _ (Nat.le_succ k)⟩)
    (fun k _ => ⟨sl_dim_step_mono hEle k, sl_dim_succ_le _ k⟩)
    (fun k _ => ⟨sl_dim_step_mono hFle k, sl_dim_succ_le _ k⟩)
    (fun s _ => sl_dim_mono (D.F_le j le_rfl (by omega)) s)
    (fun s _ => sl_dim_mono (D.F_le (j + 2) (by omega) le_rfl) s)
    (fun s _ => by
      have h1 := D.aDim_eq (i := j) le_rfl (by omega) s
      have h2 := D.aDim_eq (i := j + 2) (by omega) le_rfl s
      have h3 : finrank K ↥((D.E j ⊓ slM n s).map D.φ) ≤ finrank K ↥((D.E (j + 2) ⊓ slM n s).map D.φ) :=
        Submodule.finrank_mono (Submodule.map_mono (inf_le_inf_right _ hEle))
      unfold aDim at h1 h2
      omega)
    ⟨sl_dim_ge _ le_rfl, sl_dim_ge _ le_rfl, sl_dim_ge _ le_rfl, sl_dim_ge _ le_rfl⟩
    (fun s s' hss _ hE hF hpos => D.block hss hE hF hpos)
    (by rw [sl_dim_zero, sl_dim_zero]; omega)
    (by rw [sl_dim_zero, sl_dim_zero]; omega)
  rw [sl_dim_zero, sl_dim_zero] at hc
  omega

end SLData

end RKShort

end
