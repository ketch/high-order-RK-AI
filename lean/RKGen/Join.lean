import RKGen.Pipeline
import RKShort.Bridge
import RKShort.Poly

/-!
# The linear milestone: weights, joining, rescaling (part bpL)

Sources: LOWER (`realization/quadratic/lower/NOTES.md`), Section 4 "Weights" (line 83); CONSTRUCT
(`realization/quadratic/construct/NOTES.md`), Theorem 2 (lines 71–82); ORDINARY
(`realization/quadratic/construct/ORDINARY.md`), "Joining" (line 23) and its check
(`realization/checks/quadratic_construct/CHECK.md`, lines 56–58). Blueprint: `lean/notes/gen/linear_blueprint.md`,
Section 5.

Two milestone statements are proposed (the supervisor freezes one or both):
* `gL_linear_single` (pipeline only, on the critical path of PROOF): caterpillar order `k + 1` with
  `1 + Δ(0,k) + τ(0,k)` stages, about `0.943 k^{3/2}`;
* `gL_linear_joined` (CONSTRUCT Theorem 2 + ORDINARY): caterpillar order `e + e' + 2` with
  `(1 + Δ(0,e) + τ(0,e)) + (1 + Δ(0,e') + e')` stages, about `(2/3) p^{3/2}`. Not needed for PROOF's theorem.
-/

open Polynomial Finset Matrix

noncomputable section

namespace RKGen

variable {K : Type*} [Field K]

/-! ## Exact values and the matrix bridge -/

/-- `∫₀¹ w(J,t)1 = 1/γ(τ_w)`. -/
theorem gL_ang_wpoly [CharZero K] (w : RK.Word) :
    RKShort.ang (RK.wpoly w (1 : K[X])) = 1 / ((RKShort.tau w).gamma : K) := by
  sorry

/-- The word columns of the normalized tableau `a` and of its matrix `RK.ofTab N a` agree. -/
theorem gL_mEw_ofTab (a : RK.Tab K) (N : ℕ) (w : RK.Word) (i : Fin N) :
    RK.mEw (RK.ofTab N a) (RKShort.tau w) i = RK.act a w (fun _ => 1) i := by
  sorry

/-- Rows `B_d` of order `e` for the coefficients of `t^d`, `d ≤ e` (from (a)); they define the map
`φ(v) = Σ_d (B_d v) t^d` with `φ(w(A,C)𝟙) = w(J,t)1` for `|w| ≤ e` (CONSTRUCT line 73). -/
theorem gL_coeffRows {a : RK.Tab K} {S : Finset ℕ} {e : ℕ} (hA : FrontA gL_linNotion a S e) :
    ∃ B : ℕ → ℕ →₀ K, (∀ d, (B d).support ⊆ S) ∧
      ∀ w : RK.Word, w.length ≤ e →
        ∑ d ∈ range (e + 1), C (gL_pair (B d) (RK.act a w (fun _ => 1))) * X ^ d = RK.wpoly w 1 := by
  sorry

/-! ## One system: weights (LOWER Section 4, "Weights") -/

/-- **Linear milestone, one system.** Caterpillar order `k + 1` with `1 + Δ(0, k) + τ(0, k)` stages: the pipeline
(PROOF step 3', linear sense, from one stage) and the weights `b` = the row of order `k` with functional `∫₀¹`. -/
theorem gL_linear_single [CharZero K] (k : ℕ) :
    ∃ (M : Matrix (Fin (1 + (Delta 0 k + tauCnt 0 k))) (Fin (1 + (Delta 0 k + tauCnt 0 k))) K)
      (b : Fin (1 + (Delta 0 k + tauCnt 0 k)) → K),
      RK.StrictLower M ∧ RK.MCaterpillarOrder M b (k + 1) := by
  sorry

/-! ## Rescaling (LOWER line 32; ORDINARY) -/

/-- A generalized tableau with all `η_s ≠ 0` gives a classical method with `c = M𝟙` and the same order:
`M = D A D⁻¹`, `b' = b D⁻¹`, `D = diag(1/η)`. -/
theorem gL_rescale {n : ℕ} (T : RKShort.GTab K n) (hη : ∀ s, T.η s ≠ 0) (p : ℕ) (hT : T.HasOrder p) :
    ∃ (M : Matrix (Fin n) (Fin n) K) (b : Fin n → K), RK.StrictLower M ∧ RK.MCaterpillarOrder M b p := by
  sorry

/-! ## Joining (CONSTRUCT Theorem 2) -/

/-- **CONSTRUCT Theorem 2.** Two systems admissible at `e` and `e'` (in the form (a) of the linear sense on all their
stages) give a generalized tableau of order `e + e' + 2` with `N1 + N2` stages: the first system scaled by `h1`, the
reflection of the second scaled by `h2`, joined by `L'(x,s) = (L1 x, y(L^ φ(x) - φ(L1 x)) + L2 s)` and made diagonal
by the Sylvester change of coordinates. -/
theorem gL_join [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : RK.Tab K} (hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) := by
  sorry

/-- **Joining with all `η_s ≠ 0`** (ORDINARY line 23; the limit `h1 → 0` of CHECK.md lines 56–58): if the second
system also has (b) at `e'`, generic scales give `η_s ≠ 0` at every stage. -/
theorem gL_join_ordinary [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : RK.Tab K} (hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e')
    (hB2 : FrontB gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧ ∀ s, T.η s ≠ 0 := by
  sorry

/-- **Linear milestone, joined.** Caterpillar order `e + e' + 2` with `(1 + Δ(0,e) + τ(0,e)) + (1 + Δ(0,e') + e')`
stages. -/
theorem gL_linear_joined [CharZero K] (e e' : ℕ) (he : 1 ≤ e) (he' : 1 ≤ e') :
    ∃ (M : Matrix (Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e'))))
        (Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e')))) K)
      (b : Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e'))) → K),
      RK.StrictLower M ∧ RK.MCaterpillarOrder M b (e + e' + 2) := by
  sorry

end RKGen

end
