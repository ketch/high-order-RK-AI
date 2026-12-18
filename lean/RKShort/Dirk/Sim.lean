import RKShort.Dirk.Delete

/-!
# Similar DIRK tableaux (for the normalization, TeX 123–125)

Blueprint: `lean/notes/dirk/blueprint.md`, step C. `DTab.Sim T' T`: `T' = (P A Q, P C Q, P η, b Q)`
with `P Q = Q P = 1`. Similar tableaux have the same products `b w η`, the same dimensions of
`F_k`, the same `ι`, and their reflections are similar (so the same `F̂_k` dimensions and `ι̂`).
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace DTab

variable {n : ℕ}

/-- `T'` is obtained from `T` by the change of coordinates `P` (inverse `Q`). -/
structure Sim (T' T : DTab K n) where
  P : Matrix (Fin n) (Fin n) K
  Q : Matrix (Fin n) (Fin n) K
  hPQ : P * Q = 1
  hQP : Q * P = 1
  hA : T'.A = P * T.A * Q
  hC : T'.C = P * T.C * Q
  hη : T'.η = P *ᵥ T.η
  hb : T'.b = T.b ᵥ* Q

namespace Sim

variable {T' T : DTab K n} (S : Sim T' T)
include S

theorem letter (Z : Letter) : T'.letter Z = S.P * T.letter Z * S.Q := by
  cases Z
  · exact S.hA
  · exact S.hC

theorem word (w : Word) : T'.word w = S.P * T.word w * S.Q := by
  induction w with
  | nil => simp [S.hPQ]
  | cons Z w ih =>
    rw [word_cons, word_cons, ih, S.letter]
    calc S.P * T.letter Z * S.Q * (S.P * T.word w * S.Q)
        = S.P * T.letter Z * (S.Q * S.P) * T.word w * S.Q := by simp only [Matrix.mul_assoc]
      _ = S.P * (T.letter Z * T.word w) * S.Q := by rw [S.hQP]; simp only [Matrix.mul_one,
          Matrix.mul_assoc]

theorem word_mulVec (w : Word) : T'.word w *ᵥ T'.η = S.P *ᵥ (T.word w *ᵥ T.η) := by
  rw [S.word, S.hη, mulVec_mulVec, Matrix.mul_assoc, S.hQP, Matrix.mul_one, mulVec_mulVec]

theorem dot (w : Word) : T'.b ⬝ᵥ (T'.word w *ᵥ T'.η) = T.b ⬝ᵥ (T.word w *ᵥ T.η) := by
  rw [S.word_mulVec, S.hb, ← dotProduct_mulVec, mulVec_mulVec, S.hQP, one_mulVec]

theorem hasOrder_iff {p : ℕ} : T'.HasOrder p ↔ T.HasOrder p := by
  constructor
  · intro h w hw; rw [← S.dot]; exact h w hw
  · intro h w hw; rw [S.dot]; exact h w hw

theorem isMinimal_iff {p : ℕ} : T'.IsMinimal p ↔ T.IsMinimal p := by
  unfold IsMinimal
  rw [S.hasOrder_iff]

theorem col (y : Word →₀ K) : T'.col y = S.P *ᵥ T.col y := by
  induction y using Finsupp.induction_linear with
  | zero => simp
  | add y y' h h' => rw [map_add, map_add, h, h', mulVec_add]
  | single w a => rw [col_single, col_single, S.word_mulVec, mulVec_smul]

theorem P_inj : Function.Injective (Matrix.toLin' S.P) := by
  intro x y h
  have := congrArg (fun v => S.Q *ᵥ v) h
  simpa [Matrix.toLin'_apply, mulVec_mulVec, S.hQP] using this

theorem F_eq (k : ℕ) : T'.F k = (T.F k).map (Matrix.toLin' S.P) := by
  ext x
  rw [mem_F_iff, Submodule.mem_map]
  constructor
  · rintro ⟨y, hy, hy0, rfl⟩
    exact ⟨T.col y, (T.mem_F_iff).2 ⟨y, hy, hy0, rfl⟩, by rw [Matrix.toLin'_apply, S.col]⟩
  · rintro ⟨x', hx', rfl⟩
    obtain ⟨y, hy, hy0, rfl⟩ := (T.mem_F_iff).1 hx'
    exact ⟨y, hy, hy0, by rw [Matrix.toLin'_apply, S.col]⟩

theorem finrank_F (k : ℕ) : finrank K (T'.F k) = finrank K (T.F k) := by
  rw [S.F_eq]
  exact (LinearEquiv.finrank_eq (Submodule.equivMapOfInjective _ S.P_inj (T.F k))).symm

theorem hasFirstRow_iff : T'.HasFirstRow ↔ T.HasFirstRow := by
  have hA' : T.A = S.Q * T'.A * S.P := by
    rw [S.hA]; simp only [← Matrix.mul_assoc, S.hQP, Matrix.one_mul]
    rw [Matrix.mul_assoc, S.hQP, Matrix.mul_one]
  have hC' : T.C = S.Q * T'.C * S.P := by
    rw [S.hC]; simp only [← Matrix.mul_assoc, S.hQP, Matrix.one_mul]
    rw [Matrix.mul_assoc, S.hQP, Matrix.mul_one]
  constructor
  · rintro ⟨u, hu0, huA, huC⟩
    refine ⟨u ᵥ* S.P, fun h => hu0 ?_, ?_, ?_⟩
    · have := congrArg (· ᵥ* S.Q) h
      simpa [vecMul_vecMul, S.hPQ] using this
    · rw [hA', vecMul_vecMul, ← Matrix.mul_assoc, ← Matrix.mul_assoc, S.hPQ, Matrix.one_mul,
        ← vecMul_vecMul, huA, zero_vecMul]
    · rw [hC', vecMul_vecMul, ← Matrix.mul_assoc, ← Matrix.mul_assoc, S.hPQ, Matrix.one_mul,
        ← vecMul_vecMul, huC, zero_vecMul]
  · rintro ⟨u, hu0, huA, huC⟩
    refine ⟨u ᵥ* S.Q, fun h => hu0 ?_, ?_, ?_⟩
    · have := congrArg (· ᵥ* S.P) h
      simpa [vecMul_vecMul, S.hQP] using this
    · rw [S.hA, vecMul_vecMul, ← Matrix.mul_assoc, ← Matrix.mul_assoc, S.hQP, Matrix.one_mul,
        ← vecMul_vecMul, huA, zero_vecMul]
    · rw [S.hC, vecMul_vecMul, ← Matrix.mul_assoc, ← Matrix.mul_assoc, S.hQP, Matrix.one_mul,
        ← vecMul_vecMul, huC, zero_vecMul]

theorem iota_eq : T'.iota = T.iota := by
  have h := S.hasFirstRow_iff
  unfold iota
  split_ifs with h1 h2 h2 <;> tauto

end Sim

theorem dk_refl_C (T : DTab K n) : T.refl.C = 1 - refl_tr T.C := by
  ext i j
  by_cases h : i = j
  · subst h
    simp [refl_tr_apply, DTab.C, DTab.refl]
  · have h' : j.rev ≠ i.rev := fun e => h (Fin.rev_injective e).symm
    simp [refl_tr_apply, DTab.C, DTab.refl, h, h', Matrix.one_apply_ne h]

/-- The reflections of similar tableaux are similar. -/
def Sim.refl {T' T : DTab K n} (S : Sim T' T) : Sim T'.refl T.refl where
  P := refl_tr S.Q
  Q := refl_tr S.P
  hPQ := by rw [← refl_tr_mul, S.hPQ, refl_tr_one]
  hQP := by rw [← refl_tr_mul, S.hQP, refl_tr_one]
  hA := by
    show refl_tr T'.A = refl_tr S.Q * refl_tr T.A * refl_tr S.P
    rw [S.hA, refl_tr_mul, refl_tr_mul, Matrix.mul_assoc]
  hC := by
    have e : refl_tr (S.P * T.C * S.Q) = refl_tr S.Q * refl_tr T.C * refl_tr S.P := by
      rw [refl_tr_mul, refl_tr_mul, Matrix.mul_assoc]
    have e1 : refl_tr S.Q * refl_tr S.P = 1 := by rw [← refl_tr_mul, S.hPQ, refl_tr_one]
    rw [dk_refl_C, dk_refl_C, S.hC, e, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, e1]
  hη := by
    show reflVec n T'.b = refl_tr S.Q *ᵥ reflVec n T.b
    rw [S.hb, refl_tr_mulVec]
  hb := by
    show reflVec n T'.η = reflVec n T.η ᵥ* refl_tr S.P
    rw [S.hη, refl_vecMul_tr]

theorem Sim.finrank_Fhat {T' T : DTab K n} (S : Sim T' T) (k : ℕ) :
    finrank K (T'.Fhat k) = finrank K (T.Fhat k) := by
  rw [RKShort.DTab.finrank_Fhat T', RKShort.DTab.finrank_Fhat T, S.refl.finrank_F]

theorem Sim.refl_iota {T' T : DTab K n} (S : Sim T' T) : T'.refl.iota = T.refl.iota :=
  S.refl.iota_eq

end DTab

end RKShort

end
