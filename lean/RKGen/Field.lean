import RKGen.Count

/-!
# From rational coefficients to every field of characteristic 0 (part arith)

A rational method of order `p` is a method of order `p` over every field `K` of characteristic 0:
map the coefficients along `Rat.castHom K`, which preserves strict lower triangularity, the elementary
weights and the values `1/γ(t)`. Hence `GeneralExactStatement` gives `GeneralExactFieldStatement`, and with
`Ngen_le` also `GeneralBoundFieldStatement`.
-/

namespace RKGen

open RK

variable {K : Type*} [Field K]

mutual
theorem ga_mEw_map {s : ℕ} (f : ℚ →+* K) (M : Matrix (Fin s) (Fin s) ℚ) :
    ∀ t : RTree, mEw (M.map f) t = fun i => f (mEw M t i)
  | .node ts => by
    simp only [mEw]
    exact ga_mEwL_map f M ts
theorem ga_mEwL_map {s : ℕ} (f : ℚ →+* K) (M : Matrix (Fin s) (Fin s) ℚ) :
    ∀ ts : List RTree, mEwL (M.map f) ts = fun i => f (mEwL M ts i)
  | [] => by
    funext i
    simp [mEwL]
  | t :: ts => by
    funext i
    simp only [mEwL]
    rw [ga_mEw_map f M t, ga_mEwL_map f M ts, map_mul, RingHom.map_mulVec]
    rfl
end

/-- Mapping the coefficients of a rational method of order `p` gives a method of order `p` over `K`. -/
theorem ga_stages_of_rat [CharZero K] {s p : ℕ} (h : s ∈ RatStages p) : s ∈ Stages K p := by
  obtain ⟨M, b, hM, hb⟩ := h
  refine ⟨M.map (Rat.castHom K), fun i => Rat.castHom K (b i), fun i j hij => ?_, fun t ht => ?_⟩
  · simp [Matrix.map_apply, hM i j hij]
  · rw [ga_mEw_map]
    have := congrArg (Rat.castHom K) (hb t ht)
    rw [RingHom.map_dotProduct] at this
    exact this.trans (by simp)

/-- The construction over every field of characteristic 0, from the rational one. -/
theorem generalExactField_of_exact (h : GeneralExactStatement) : GeneralExactFieldStatement :=
  fun _ _ _ p hp => ga_stages_of_rat (h p hp)

/-- The bound over every field of characteristic 0, from the rational construction and `Ngen_le`. -/
theorem generalBoundField_of_exact (h : GeneralExactStatement) : GeneralBoundFieldStatement :=
  fun _ _ _ p hp => ⟨Ngen p, ga_stages_of_rat (h p hp), Nat.le_floor (Ngen_le p hp)⟩

end RKGen
