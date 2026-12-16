import RKShort.Defs

/-!
# Order-one normalization (TeX 177–182)

For a classical method (`η = 𝟙`, `c = A 𝟙`) every nonempty word column `w 𝟙` has first entry `0`,
so adding `1 - b 𝟙` to `b₁` enforces the order-one condition `b 𝟙 = 1` and leaves every product
`b w 𝟙` with `w ≠ []` unchanged. Hence the order-one condition may be imposed without loss of
generality in a stage lower bound (`classicalTab_normB_hasOrder`).
-/

open Matrix

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K] {s : ℕ}

theorem base_strictLower_mulVec_first {M : Matrix (Fin s) (Fin s) K} (hM : RK.StrictLower M)
    (x : Fin s → K) (hs : 0 < s) : (M *ᵥ x) ⟨0, hs⟩ = 0 := by
  simp only [mulVec, dotProduct]
  exact Finset.sum_eq_zero (fun j _ => by
    rw [hM ⟨0, hs⟩ j (Fin.le_def.mpr (Nat.zero_le _)), zero_mul])

/-- The word matrices of `classicalTab M hM b` do not depend on `b`. -/
theorem base_classicalTab_word (M : Matrix (Fin s) (Fin s) K) (hM : RK.StrictLower M)
    (b b' : Fin s → K) (w : Word) : (classicalTab M hM b').word w = (classicalTab M hM b).word w := by
  induction w with
  | nil => rfl
  | cons Z w ih => rw [GTab.word_cons, GTab.word_cons, ih]; cases Z <;> rfl

/-- Every nonempty word column of a classical method has first entry `0` (TeX 179–181). -/
theorem classicalTab_word_first (M : Matrix (Fin s) (Fin s) K) (hM : RK.StrictLower M)
    (b : Fin s → K) (w : Word) (hw : w ≠ []) (hs : 0 < s) :
    ((classicalTab M hM b).word w *ᵥ (classicalTab M hM b).η) ⟨0, hs⟩ = 0 := by
  obtain ⟨Z, w', rfl⟩ := List.exists_cons_of_ne_nil hw
  rw [GTab.word_cons, ← mulVec_mulVec]
  cases Z with
  | A => exact base_strictLower_mulVec_first hM _ hs
  | C =>
    rw [GTab.letter_C, GTab.C_mulVec,
      show (classicalTab M hM b).c = M *ᵥ (fun _ => 1) from rfl,
      base_strictLower_mulVec_first hM _ hs, zero_mul]

/-- The normalized row: `b₁` replaced by `b₁ + (1 - b 𝟙)` (TeX 181). -/
def normB (b : Fin s → K) (hs : 0 < s) : Fin s → K :=
  Function.update b ⟨0, hs⟩ (b ⟨0, hs⟩ + (1 - b ⬝ᵥ fun _ => 1))

/-- The normalized row satisfies the order-one condition `b 𝟙 = 1` (TeX 181). -/
theorem base_normB_eq (b : Fin s → K) (hs : 0 < s) :
    normB b hs = b + Pi.single ⟨0, hs⟩ (1 - b ⬝ᵥ fun _ => 1) := by
  funext i
  by_cases h : i = ⟨0, hs⟩
  · subst h; simp [normB]
  · simp [normB, h]

theorem normB_dot_one (b : Fin s → K) (hs : 0 < s) : normB b hs ⬝ᵥ (fun _ => 1) = 1 := by
  rw [base_normB_eq, add_dotProduct, single_dotProduct]
  ring

/-- Normalization preserves `b w 𝟙` for every nonempty word (TeX 181–182). The word matrices of
`classicalTab M hM b` do not depend on `b`. -/
theorem normB_dot_word (M : Matrix (Fin s) (Fin s) K) (hM : RK.StrictLower M) (b : Fin s → K)
    (hs : 0 < s) (w : Word) (hw : w ≠ []) :
    normB b hs ⬝ᵥ ((classicalTab M hM b).word w *ᵥ (fun _ => 1)) =
      b ⬝ᵥ ((classicalTab M hM b).word w *ᵥ (fun _ => 1)) := by
  rw [base_normB_eq, add_dotProduct, single_dotProduct]
  have h0 := classicalTab_word_first M hM b w hw hs
  simp only [classicalTab] at h0 ⊢
  rw [h0, mul_zero, add_zero]

/-- **Order-one normalization** (TeX 177–182). If a classical method satisfies the caterpillar
conditions (eq. `eq:cat`) for all nonempty words with `|w| ≤ p - 1`, then the method with the
normalized row satisfies all of them, including the order-one condition. -/
theorem classicalTab_normB_hasOrder (M : Matrix (Fin s) (Fin s) K) (hM : RK.StrictLower M)
    (b : Fin s → K) (hs : 0 < s) (p : ℕ)
    (h : ∀ w : Word, w ≠ [] → w.length + 1 ≤ p →
      b ⬝ᵥ ((classicalTab M hM b).word w *ᵥ (fun _ => 1)) = 1 / ((tau w).gamma : K)) :
    (classicalTab M hM (normB b hs)).HasOrder p := by
  intro w hw
  rw [base_classicalTab_word M hM b (normB b hs) w]
  show normB b hs ⬝ᵥ ((classicalTab M hM b).word w *ᵥ (fun _ => 1)) = _
  rcases eq_or_ne w [] with rfl | hne
  · rw [GTab.word_nil, one_mulVec, normB_dot_one]
    simp [tau, RK.gamma_leaf]
  · rw [normB_dot_word M hM b hs w hne]
    exact h w hne hw

end RKShort

end
