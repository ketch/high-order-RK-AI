import RKBound.P2.Reductions

/-!
# Phase II, part a: irreducibility (proof.tex def. "irreducible", `lem:irr`)

Blueprint: `p2a_tools_blueprint.md` D5, nodes 37–46 (file `P2/Irred.lean`); interface fixes 1, 2, 6.
* `projP s : Vec K →ₗ (Fin (s-1) → K)` is proof.tex's `P` (drop stage 1, keep stages 2..s);
  `(projP s v) i = v (i+1)`.
* `Irred a s` (dual form, D5): every `x ∈ K^{s-1}` orthogonal to all `P(w c)` is zero.
  `irred_iff_span` (fix 2) gives the span form `Mspan a s = ⊤` used by parts c, d.
* `Vk a s k = span{P(w c) : |w| ≤ k}` (proof.tex `V_k`, p2d's `V r k`); `Vk_finrank` is lem:irr(a)
  in the strong form "strict increase until stabilization" (fix 6), `Vk_eq_top_of_stable` p2d's chain form.
* `hatA`, `hatC`, `hatAT` are `Â`, `Ĉ`, `Â^T` on `K^{s-1}` (stages 2..s).

`Irred.mono` (lem:irr(b)) needs no hypothesis `1 ≤ r` (for `r ≤ 1` the space is `K^0`); `irr_c`
(lem:irr(c)) holds for every `r` (for `r ≤ 1` the conclusion is vacuous), which settles the
`r = s - j = 1` imprecision of lem:rank(b).
-/

open Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- proof.tex `P`: `(projP s v) i = v (i+1)` (stages 2..s). -/
def projP (s : ℕ) : Vec K →ₗ[K] (Fin (s - 1) → K) :=
  LinearMap.pi fun i => LinearMap.proj (i.1 + 1)

/-- Irreducibility, dual form: `x ⟂ P(w c)` for all words `w` implies `x = 0`. -/
def Irred (a : Tab K) (s : ℕ) : Prop :=
  ∀ x : Fin (s - 1) → K, (∀ w : Word, ∑ i : Fin (s - 1), x i * wvec a w (i.1 + 1) = 0) → x = 0

/-- `Â` on stages 2..s: `(Â y)_i = ∑_{j < i} a_{i+1,j+1} y_j` (0-based in `Fin (s-1)`). -/
def hatA (a : Tab K) (s : ℕ) : (Fin (s - 1) → K) →ₗ[K] (Fin (s - 1) → K) :=
  LinearMap.pi fun i => ∑ j ∈ Finset.univ.filter (fun j : Fin (s - 1) => j < i),
    a (i.1 + 1) (j.1 + 1) • LinearMap.proj j

/-- `Ĉ` on stages 2..s: `(Ĉ y)_i = c_{i+1} y_i`. -/
def hatC (a : Tab K) (s : ℕ) : (Fin (s - 1) → K) →ₗ[K] (Fin (s - 1) → K) :=
  LinearMap.pi fun i => nodes a (i.1 + 1) • LinearMap.proj i

/-- `Â^T` on stages 2..s: `(Â^T y)_j = ∑_{j < i} a_{i+1,j+1} y_i`. -/
def hatAT (a : Tab K) (s : ℕ) : (Fin (s - 1) → K) →ₗ[K] (Fin (s - 1) → K) :=
  LinearMap.pi fun j => ∑ i ∈ Finset.univ.filter (fun i : Fin (s - 1) => j < i),
    a (i.1 + 1) (j.1 + 1) • LinearMap.proj i

/-- proof.tex `V_k = span{P(w c) : |w| ≤ k}`. -/
def Vk (a : Tab K) (s k : ℕ) : Submodule K (Fin (s - 1) → K) :=
  Submodule.span K {y | ∃ w : Word, w.length ≤ k ∧ y = projP s (wvec a w)}

/-- proof.tex `M(A) = span{P(w c)}` over all words. -/
def Mspan (a : Tab K) (s : ℕ) : Submodule K (Fin (s - 1) → K) :=
  Submodule.span K (Set.range fun w : Word => projP s (wvec a w))

theorem projP_apply (s : ℕ) (v : Vec K) (i : Fin (s - 1)) : projP s v i = v (i.1 + 1) := rfl

/-- `dot s u v` through `P` when `v` vanishes at stage 1. -/
theorem dot_eq_sum_projP {s : ℕ} (u v : Vec K) (hv : v 0 = 0) :
    dot s u v = ∑ i : Fin (s - 1), projP s u i * projP s v i := by
  sorry

theorem projP_mulA (a : Tab K) (s : ℕ) {v : Vec K} (hv : v 0 = 0) :
    projP s (mulA a v) = hatA a s (projP s v) := by
  sorry

theorem projP_mulC (a : Tab K) (s : ℕ) (v : Vec K) : projP s (mulC a v) = hatC a s (projP s v) := by
  funext i; simp [projP, hatC, mulC]

theorem projP_mulCv (a : Tab K) (s : ℕ) (v : Vec K) :
    projP s (mulCv (nodes a) v) = hatC a s (projP s v) := by
  funext i; simp [projP, hatC, mulCv]

theorem projP_peelB (a : Tab K) (s : ℕ) (x : Vec K) : projP s (peelB a s x) = hatAT a s (projP s x) := by
  sorry

/-! ## lem:irr (b), (c), (d) -/

/-- lem:irr (b): leading blocks of irreducible tableaux are irreducible. -/
theorem Irred.mono {a : Tab K} {r s : ℕ} (h : Irred a s) (hrs : r ≤ s) : Irred a r := by
  sorry

/-- lem:irr (c): if `u ⟂ w c` for all `|w| ≤ r - 2` on an irreducible `r`-stage block, then `Pu = 0`. -/
theorem irr_c {a : Tab K} {r : ℕ} (h : Irred a r) {u : Vec K}
    (hu : ∀ w : Word, w.length + 2 ≤ r → dot r u (wvec a w) = 0) : ∀ i, 1 ≤ i → i < r → u i = 0 := by
  sorry

/-- lem:irr (d): `c_2 ≠ 0`. -/
theorem irr_d {a : Tab K} {s : ℕ} (h : Irred a s) (hs : 2 ≤ s) : nodes a 1 ≠ 0 := by
  sorry

/-! ## lem:irr (a): the chain `V_0 ⊆ V_1 ⊆ ⋯` -/

theorem Vk_mono (a : Tab K) (s : ℕ) {k k' : ℕ} (hk : k ≤ k') : Vk a s k ≤ Vk a s k' := by
  refine Submodule.span_mono ?_
  rintro y ⟨w, hw, rfl⟩
  exact ⟨w, hw.trans hk, rfl⟩

theorem Vk_le_Mspan (a : Tab K) (s k : ℕ) : Vk a s k ≤ Mspan a s := by
  refine Submodule.span_mono ?_
  rintro y ⟨w, -, rfl⟩
  exact ⟨w, rfl⟩

/-- The recursion `V_{k+1} = span{Pc} + Â V_k + Ĉ V_k`. -/
theorem Vk_succ (a : Tab K) (s k : ℕ) :
    Vk a s (k + 1) = Submodule.span K {projP s (nodes a)} ⊔ (Vk a s k).map (hatA a s)
      ⊔ (Vk a s k).map (hatC a s) := by
  sorry

/-- Once the chain stops growing it is constant. -/
theorem Vk_stable (a : Tab K) (s k : ℕ) (h : Vk a s (k + 1) = Vk a s k) :
    ∀ j, k ≤ j → Vk a s j = Vk a s k := by
  sorry

theorem Vk_eq_Mspan_of_stable (a : Tab K) (s k : ℕ) (h : Vk a s (k + 1) = Vk a s k) :
    Vk a s k = Mspan a s := by
  sorry

/-- lem:irr (a), strong form (node 41, fix 6): `dim V_k ≥ min(dim V_{k₀} + (k - k₀), dim M)`. -/
theorem Vk_finrank (a : Tab K) (s : ℕ) {k₀ k : ℕ} (hk : k₀ ≤ k) :
    min (Module.finrank K (Vk a s k₀) + (k - k₀)) (Module.finrank K (Mspan a s))
      ≤ Module.finrank K (Vk a s k) := by
  sorry

/-- lem:irr (a): `V_{s-2} = M(A)`. -/
theorem Vk_eq_Mspan (a : Tab K) {s : ℕ} (hs : 2 ≤ s) : Vk a s (s - 2) = Mspan a s := by
  sorry

/-- The span form of irreducibility (interface fix 2). -/
theorem irred_iff_span (a : Tab K) (s : ℕ) : Irred a s ↔ Mspan a s = ⊤ := by
  sorry

/-- p2d's chain form of lem:irr (a): for irreducible `A`, a stable `V_k` is everything. -/
theorem Vk_eq_top_of_stable {a : Tab K} {s : ℕ} (h : Irred a s) {k : ℕ}
    (hk : Vk a s (k + 1) = Vk a s k) : Vk a s k = ⊤ := by
  rw [Vk_eq_Mspan_of_stable a s k hk]; exact (irred_iff_span a s).1 h

theorem Vk_eq_top {a : Tab K} {s : ℕ} (h : Irred a s) (hs : 2 ≤ s) : Vk a s (s - 2) = ⊤ := by
  rw [Vk_eq_Mspan a hs]; exact (irred_iff_span a s).1 h

end RK

end
