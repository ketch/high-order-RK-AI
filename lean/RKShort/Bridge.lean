import RKShort.Defs

/-!
# Bridge to the matrix interface of `RKBound` (TeX 162–175, 326)

`RK.MCaterpillarOrder M b p` (`RKBound/Matrix.lean`) asks `b Φ(t) = 1/γ(t)` for every rooted
caterpillar `t` with at most `p` vertices, where `Φ = RK.mEw M` are the stage elementary weights of
the classical method with strictly lower triangular `M` and `c = M 𝟙`. The word columns of
`classicalTab M hM b` are the elementary weights of the caterpillars `tau w`
(`classicalTab_word_mulVec_one`), and every rooted caterpillar is, up to the order of children,
some `tau w` (from `RK.RTree.IsCat.exists_word`). Hence caterpillar order `p` is equivalent to
`HasOrder p` of the classical generalized tableau (`hasOrder_classicalTab_iff`).
-/

open Matrix

noncomputable section

universe u

namespace RKShort

open RK (Word Letter RTree)

/-- `tau w` is a rooted caterpillar. -/
theorem tau_isCat (w : Word) : (tau w).IsCat := by
  induction w with
  | nil => exact RK.RTree.isCat_leaf
  | cons Z w ih =>
    cases Z with
    | A => exact ih.addRoot
    | C => exact ih.addLeaf

/-- `RK.spine w` (the tree of the column `w c`) is `τ_{wA}`. -/
theorem spine_eq_tau (w : Word) : RK.spine w = tau (w ++ [Letter.A]) := by
  induction w with
  | nil => rfl
  | cons Z w ih =>
    cases Z with
    | A => simp only [RK.spine, List.cons_append, tau, ih]
    | C => simp only [RK.spine, List.cons_append, tau, ih]

variable {K : Type u} [Field K] {s : ℕ}

theorem base_mEw_node_single (M : Matrix (Fin s) (Fin s) K) (t : RTree) :
    RK.mEw M (RTree.node [t]) = M *ᵥ RK.mEw M t := by
  funext i; simp [RK.mEw, RK.mEwL]

theorem base_mEw_addLeaf (M : Matrix (Fin s) (Fin s) K) (t : RTree) (i : Fin s) :
    RK.mEw M (RK.addLeaf t) i = (M *ᵥ fun _ => 1) i * RK.mEw M t i := by
  cases t with
  | node ts => simp [RK.addLeaf, RK.mEw, RK.mEwL, RK.leaf]

/-- The word column `w 𝟙` of the classical tableau is the vector of stage elementary weights of
`τ_w` (TeX 162). -/
theorem classicalTab_word_mulVec_one (M : Matrix (Fin s) (Fin s) K) (hM : RK.StrictLower M)
    (b : Fin s → K) (w : Word) :
    (classicalTab M hM b).word w *ᵥ (fun _ => 1) = RK.mEw M (tau w) := by
  induction w with
  | nil => funext i; simp [tau, RK.leaf, RK.mEw, RK.mEwL]
  | cons Z w ih =>
    rw [GTab.word_cons, ← mulVec_mulVec, ih]
    cases Z with
    | A => rw [GTab.letter_A, tau, base_mEw_node_single]; rfl
    | C =>
      funext i
      rw [GTab.letter_C, GTab.C_mulVec, tau, base_mEw_addLeaf]
      rfl

/-- **Bridge.** Caterpillar order `p` of the classical method `(M, b)` (`RK.MCaterpillarOrder`)
is equivalent to the order conditions (eq. `eq:cat`) of its generalized tableau. -/
theorem hasOrder_classicalTab_iff (M : Matrix (Fin s) (Fin s) K) (hM : RK.StrictLower M)
    (b : Fin s → K) (p : ℕ) :
    (classicalTab M hM b).HasOrder p ↔ RK.MCaterpillarOrder M b p := by
  constructor
  · intro h t hc ht
    by_cases hl : t = RK.leaf
    · subst hl
      have := h [] (by rw [RK.order_leaf] at ht; simpa using ht)
      rw [show RK.leaf = tau [] from rfl, ← classicalTab_word_mulVec_one M hM b]
      exact this
    · obtain ⟨w, hw⟩ := RK.RTree.IsCat.exists_word.{u} t.order t le_rfl hc hl
      have hE : RK.mEw M t = RK.mEw M (RK.spine w) := by
        funext i
        rw [RK.mEw_eq' hM, RK.mEw_eq' hM, hw.2.2 K (RK.toTab M)]
      rw [hE, ← hw.2.1, spine_eq_tau, ← classicalTab_word_mulVec_one M hM b]
      refine h (w ++ [Letter.A]) ?_
      have h1 := hw.1
      rw [RK.order_spine] at h1
      simp only [List.length_append, List.length_cons, List.length_nil]
      omega
  · intro h w hw
    show b ⬝ᵥ ((classicalTab M hM b).word w *ᵥ (fun _ => 1)) = _
    rw [classicalTab_word_mulVec_one]
    exact h (tau w) (tau_isCat w) (by rw [order_tau]; exact hw)

end RKShort

end
