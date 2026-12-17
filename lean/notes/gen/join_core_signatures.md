# Signatures of the shared joining construction (part joinA, `lean/RKGen/JoinCore.lean`), as announced 2026-12-17

Namespace `RKGen`, `{K} [Field K]`. Proofs of `gJ_core` and one scaling lemma were still being filled when announced;
the statements are fixed for part joinB.

```lean
def gJ_phi (B : ℕ → ℕ →₀ K) (N1 e : ℕ) (x : Fin N1 → K) : K[X] :=
  ∑ d ∈ range (e + 1), C (∑ v : Fin N1, B d v * x v) * X ^ d
def gJ_y (Bt : ℕ → ℕ →₀ K) (N2 e' : ℕ) (q : K[X]) (σ : ℕ) : K :=
  ∑ d ∈ range (e' + 1), RKShort.ang ((1 - X) ^ d * q) * Bt d (N2 - 1 - σ)
-- gJ_phiL B N1 e : (Fin N1 → K) →ₗ[K] K[X];  gJ_yL Bt N2 e' : K[X] →ₗ[K] (Fin N2 → K)  (with _apply lemmas, rfl)
-- gJ_phi_add, gJ_phi_smul (= C c * φ x), gJ_y_add, gJ_y_smul (= c * y q σ)
theorem gJ_phi_single (v : Fin N1) : gJ_phi B N1 e (Pi.single v 1) = ∑ d ∈ range (e + 1), C (B d v) * X ^ d

theorem gJ_core [CharZero K] {N1 N2 e e' : ℕ} {b1 b2 : Tab K} {B Bt : ℕ → ℕ →₀ K}
  (hBS : ∀ d ≤ e, (B d).support ⊆ range N1)
  (hB : ∀ d ≤ e, gL_LinRow b1 (B d) e (Polynomial.lcoeff K d))
  (hBtS : ∀ d ≤ e', (Bt d).support ⊆ range N2)
  (hBt : ∀ d ≤ e', gL_LinRow b2 (Bt d) e' (Polynomial.lcoeff K d))
  (hnode : ∀ v < N1, ∀ σ < N2, RK.nodes b1 v ≠ 1 - RK.nodes b2 (N2 - 1 - σ)) :
  ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧
    (∀ v : Fin N1, T.η (Fin.castAdd N2 v) = 1) ∧
    ∀ σ : Fin N2, T.η (Fin.natAdd N1 σ) =
      ∑ v : Fin N1, gJ_y Bt N2 e' ((X - C (RK.nodes b1 v)) * gJ_phi B N1 e (Pi.single v 1)) σ /
        (1 - RK.nodes b2 (N2 - 1 - σ) - RK.nodes b1 v)

-- scaling
def gJ_smulTab (h : K) (a : Tab K) : Tab K := fun i j => h * a i j
-- gJ_nodes_smulTab : RK.nodes (gJ_smulTab h a) i = h * RK.nodes a i
-- gJ_act_smulTab : RK.act (gJ_smulTab h a) w u i = h ^ w.length * RK.act a w u i
-- def gJ_dil (h : K) : K[X] →ₗ[K] K[X]  (f ↦ f.comp (C h * X), gJ_dil_apply)
-- gJ_linRow_smulTab [CharZero K] (h) (hr : gL_LinRow a r j ν) : gL_LinRow (gJ_smulTab h a) r j (ν ∘ₗ gJ_dil h)
-- gJ_coeffRow_smulTab [CharZero K] (hh : h ≠ 0) (hr : gL_LinRow a r j (lcoeff K d)) :
--   gL_LinRow (gJ_smulTab h a) ((h ^ d)⁻¹ • r) j (lcoeff K d)
```
`Join.lean` gets `import RKGen.JoinCore` (no cycle: `JoinCore` does not import `Join`).
