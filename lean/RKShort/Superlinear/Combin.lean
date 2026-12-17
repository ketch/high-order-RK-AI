import Mathlib

/-!
# Superlinear bound: the counting of Step 6 (pure arithmetic)

Blueprint: `lean/notes/superlinear/blueprint.md`, Section 4. Source: `realization/superlinear/PROOF.md`,
Proof of Theorem 1, Step 6.

The sum over blocks of PROOF.md is replaced by a downward induction over the stages with the potential
`slPsi2 u d z` (twice the potential), where, after a stage `s`, `u` counts the new pivots of `F` only, `d` those of `E` only and
`z` those of both; then `f(s) = a_{j+2}(s) - a_j(s) = d - u`.
-/

namespace RKShort

/-- Twice the potential of the counting argument: twice the largest possible sum of the
contributions of the remaining stages, `2u + 2u(d-u) + u(u-1) + 2z(d-1) + (d-1)(d-2)`
(natural subtraction). -/
def slPsi2 (u d z : ℕ) : ℕ := 2 * u + 2 * u * (d - u) + u * (u - 1) + 2 * z * (d - 1) + (d - 1) * (d - 2)

/-- A new pivot of `F` only (`f` grows by one; the stage may be in `D_j`). -/
theorem sl_psi_up {u d z : ℕ} (hu : 1 ≤ u) (hdu : u ≤ d) :
    2 * (1 + (d - u)) + slPsi2 (u - 1) d z ≤ slPsi2 u d z := by
  obtain ⟨a, rfl⟩ : ∃ a, u = a + 1 := ⟨u - 1, by omega⟩
  obtain ⟨f, rfl⟩ : ∃ f, d = a + 1 + f := ⟨d - (a + 1), by omega⟩
  have e1 : a + 1 + f - (a + 1) = f := by omega
  have e2 : a + 1 - 1 = a := by omega
  have e3 : a + 1 + f - a = f + 1 := by omega
  have h4 : a * (a - 1) + a = a * a := by
    rcases a with _ | a
    · simp
    · simp; ring
  unfold slPsi2
  rw [e1, e2, e3]
  nlinarith [h4]

/-- A new pivot of `E` only (`f` drops by one; the stage is not in `D_j`). -/
theorem sl_psi_down {u d z : ℕ} (h : u + 1 ≤ d) :
    2 * (d - u - 2) + slPsi2 u (d - 1) z ≤ slPsi2 u d z := by
  obtain ⟨f, rfl⟩ : ∃ f, d = u + 1 + f := ⟨d - (u + 1), by omega⟩
  unfold slPsi2
  rcases Nat.eq_zero_or_pos (u + f) with h0 | h0
  · obtain ⟨rfl, rfl⟩ : u = 0 ∧ f = 0 := by omega
    simp
  · obtain ⟨g, hg⟩ : ∃ g, u + f = g + 1 := ⟨u + f - 1, by omega⟩
    have e1 : u + 1 + f - 1 = g + 1 := by omega
    have e2 : g + 1 - u = f := by omega
    have e3 : u + 1 + f - u = f + 1 := by omega
    have e4 : g + 1 - 1 = g := by omega
    have e5 : u + 1 + f - 2 = g := by omega
    have e6 : g + 1 - 2 = g - 1 := by omega
    have e7 : u + 1 + f - u - 2 = f - 1 := by omega
    have h4 : g * (g - 1) + g = g * g := by
      rcases g with _ | g
      · simp
      · simp; ring
    have h5 : f - 1 + 1 ≥ f := by omega
    have h6 : f ≤ g + 1 := by omega
    rw [e7, e3, e5, e1, e2, e4, e6]
    have h7 : f - 1 ≤ g := by omega
    nlinarith [h4, h7, Nat.zero_le (u * f), Nat.zero_le z, Nat.zero_le (f - 1)]

/-- A new pivot of both `E` and `F` (`f` does not change; the stage is not in `D_j`). -/
theorem sl_psi_both {u d z : ℕ} (hz : 1 ≤ z) :
    2 * (d - u - 1) + slPsi2 u d (z - 1) ≤ slPsi2 u d z := by
  obtain ⟨y, rfl⟩ : ∃ y, z = y + 1 := ⟨z - 1, by omega⟩
  unfold slPsi2
  have e1 : y + 1 - 1 = y := by omega
  have h2 : d - u - 1 ≤ d - 1 := by omega
  rw [e1]
  nlinarith [h2]

/-- The start: `2 + 2Ψ(a, a+2, c) = 2(a + (a+1)(δ+1)) ≤ 2(δ² + 3δ + 1)`, `δ = a + c`. -/
theorem sl_psi_final (a c : ℕ) : 2 + slPsi2 a (a + 2) c ≤ 2 * ((a + c) ^ 2 + 3 * (a + c) + 1) := by
  unfold slPsi2
  have e1 : a + 2 - a = 2 := by omega
  have e2 : a + 2 - 1 = a + 1 := by omega
  have e3 : a + 2 - 2 = a := by omega
  have h4 : a * (a - 1) + a = a * a := by
    rcases a with _ | a
    · simp
    · simp; ring
  rw [e1, e2, e3]
  nlinarith [h4, Nat.zero_le (a * c), Nat.zero_le (c * c)]

/-- The number of `k ∈ [s, n)` with `P k`. -/
def slCnt (n : ℕ) (P : ℕ → Prop) [DecidablePred P] (s : ℕ) : ℕ :=
  ∑ k ∈ Finset.Ico s n, if P k then 1 else 0

theorem slCnt_of_ge {n s : ℕ} (P : ℕ → Prop) [DecidablePred P] (h : n ≤ s) : slCnt n P s = 0 := by
  simp [slCnt, Finset.Ico_eq_empty_of_le h]

theorem slCnt_succ {n s : ℕ} (P : ℕ → Prop) [DecidablePred P] (h : s < n) :
    slCnt n P s = (if P s then 1 else 0) + slCnt n P (s + 1) := by
  unfold slCnt
  rw [Finset.sum_eq_sum_Ico_succ_bot h]

theorem slCnt_eq_of_none {n s s' : ℕ} (P : ℕ → Prop) [DecidablePred P] (hss : s ≤ s') (hs' : s' ≤ n)
    (h : ∀ k, s ≤ k → k < s' → ¬ P k) : slCnt n P s = slCnt n P s' := by
  obtain ⟨t, rfl⟩ : ∃ t, s' = s + t := ⟨s' - s, by omega⟩
  induction t generalizing s with
  | zero => simp
  | succ t ih =>
    rw [slCnt_succ P (by omega), if_neg (h s le_rfl (by omega)), zero_add,
      show s + (t + 1) = (s + 1) + t by omega]
    exact ih (by omega) (by omega) (fun k hk1 hk2 => h k (by omega) (by omega))

/-- Stage `k` is a new pivot of `Y` relative to `X`: `X` does not drop at `k`, `Y` does. -/
def slNew (X Y : ℕ → ℕ) (k : ℕ) : Prop := X k - X (k + 1) < Y k - Y (k + 1)

instance (X Y : ℕ → ℕ) : DecidablePred (slNew X Y) := fun k => Nat.decLt _ _

/-- **Step 6 of Theorem 1 (counting).** `eJ, eJ2, fJ, fJ2` are the functions `s ↦ dim (U ⊓ M_s)` for
`U = E_j, E_{j+2}, F_j, F_{j+2}`; `aJ = eJ - fJ`, `aJ2 = eJ2 - fJ2` are `dim A_s(j)`, `dim A_s(j+2)`.
`hblock` is Step 5 (the block lemma). Conclusion: `j + 1 = aJ 0 ≤ δ² + 3δ + 1`. -/
theorem sl_count {n δ : ℕ} (eJ eJ2 fJ fJ2 : ℕ → ℕ)
    (hanti : ∀ k < n, eJ (k + 1) ≤ eJ k ∧ eJ2 (k + 1) ≤ eJ2 k ∧ fJ (k + 1) ≤ fJ k ∧ fJ2 (k + 1) ≤ fJ2 k)
    (hE : ∀ k < n, eJ k - eJ (k + 1) ≤ eJ2 k - eJ2 (k + 1) ∧ eJ2 k ≤ eJ2 (k + 1) + 1)
    (hF : ∀ k < n, fJ k - fJ (k + 1) ≤ fJ2 k - fJ2 (k + 1) ∧ fJ2 k ≤ fJ2 (k + 1) + 1)
    (hfe : ∀ s ≤ n, fJ s ≤ eJ s) (hfe2 : ∀ s ≤ n, fJ2 s ≤ eJ2 s)
    (haa : ∀ s ≤ n, eJ s - fJ s ≤ eJ2 s - fJ2 s)
    (hend : eJ n = 0 ∧ eJ2 n = 0 ∧ fJ n = 0 ∧ fJ2 n = 0)
    (hblock : ∀ s s', s ≤ s' → s' ≤ n →
      eJ s - eJ s' = eJ2 s - eJ2 s' → fJ s - fJ s' = fJ2 s - fJ2 s' → 0 < eJ s - fJ s →
      (eJ s - fJ s) - (eJ s' - fJ s') + 1 ≤ (eJ2 s - fJ2 s) - (eJ s - fJ s))
    (hE0 : eJ2 0 = eJ 0 + δ + 2) (hF0 : fJ2 0 = fJ 0 + δ) :
    eJ 0 - fJ 0 ≤ δ ^ 2 + 3 * δ + 1 := by
  classical
  -- the three kinds of new pivots, counted after stage `s`
  let U := slCnt n (fun k => slNew fJ fJ2 k ∧ ¬ slNew eJ eJ2 k)
  let Dn := slCnt n (fun k => slNew eJ eJ2 k ∧ ¬ slNew fJ fJ2 k)
  let Z := slCnt n (fun k => slNew eJ eJ2 k ∧ slNew fJ fJ2 k)
  have hU : ∀ s, s < n → U s = (if slNew fJ fJ2 s ∧ ¬ slNew eJ eJ2 s then 1 else 0) + U (s + 1) :=
    fun s hs => slCnt_succ _ hs
  have hD : ∀ s, s < n → Dn s = (if slNew eJ eJ2 s ∧ ¬ slNew fJ fJ2 s then 1 else 0) + Dn (s + 1) :=
    fun s hs => slCnt_succ _ hs
  have hZ : ∀ s, s < n → Z s = (if slNew eJ eJ2 s ∧ slNew fJ fJ2 s then 1 else 0) + Z (s + 1) :=
    fun s hs => slCnt_succ _ hs
  have hU0 : U n = 0 := slCnt_of_ge _ le_rfl
  have hD0 : Dn n = 0 := slCnt_of_ge _ le_rfl
  have hZ0 : Z n = 0 := slCnt_of_ge _ le_rfl
  -- count identities: `e_{j+2} - e_j = Dn + Z`, `f_{j+2} - f_j = U + Z` after each stage
  have hcount : ∀ t s, n - s = t → s ≤ n →
      eJ2 s = eJ s + Dn s + Z s ∧ fJ2 s = fJ s + U s + Z s := by
    intro t
    induction t with
    | zero =>
      intro s h1 h2
      obtain rfl : s = n := by omega
      rw [hU0, hD0, hZ0, hend.1, hend.2.1, hend.2.2.1, hend.2.2.2]
      simp
    | succ t ih =>
      intro s h1 h2
      have hs : s < n := by omega
      obtain ⟨ih1, ih2⟩ := ih (s + 1) (by omega) (by omega)
      rw [hU s hs, hD s hs, hZ s hs]
      have a1 := hanti s hs
      have a2 := hE s hs
      have a3 := hF s hs
      by_cases a : slNew eJ eJ2 s <;> by_cases b : slNew fJ fJ2 s <;>
        simp only [a, b, not_true, not_false_eq_true, and_true, and_false, true_and, false_and,
          if_true, if_false] <;> unfold slNew at a b <;> omega
  -- the main induction: `2 a_j(s) ≤ 2 (f(s) - 1) + Ψ₂(U s, Dn s, Z s)`
  have hmain : ∀ t s, n - s = t → s ≤ n →
      2 * (eJ s - fJ s) ≤ 2 * ((eJ2 s - fJ2 s) - (eJ s - fJ s) - 1) + slPsi2 (U s) (Dn s) (Z s) := by
    intro t
    induction t using Nat.strong_induction_on with
    | _ t ih =>
      intro s h1 h2
      rcases Nat.eq_zero_or_pos (eJ s - fJ s) with h0 | hpos
      · rw [h0]; exact Nat.zero_le _
      have hsn : s < n := by
        rcases Nat.lt_or_ge s n with h | h
        · exact h
        · obtain rfl : s = n := by omega
          rw [hend.1, hend.2.2.1] at hpos; simp at hpos
      -- the next new pivot at or after `s`
      have hex : ∃ t', n ≤ s + t' ∨ slNew eJ eJ2 (s + t') ∨ slNew fJ fJ2 (s + t') :=
        ⟨n - s, Or.inl (by omega)⟩
      set t0 := Nat.find hex with ht0
      have hspec := Nat.find_spec hex
      have hmin : ∀ t', t' < t0 → ¬ (n ≤ s + t' ∨ slNew eJ eJ2 (s + t') ∨ slNew fJ fJ2 (s + t')) :=
        fun t' ht' => Nat.find_min hex ht'
      have hs'n : s + t0 ≤ n := by
        by_contra hc
        have h1' : 0 < t0 := by omega
        exact hmin (t0 - 1) (by omega) (Or.inl (by omega))
      have hnone : ∀ k, s ≤ k → k < s + t0 → ¬ slNew eJ eJ2 k ∧ ¬ slNew fJ fJ2 k ∧ k < n := by
        intro k hk1 hk2
        have := hmin (k - s) (by omega)
        rw [show s + (k - s) = k by omega] at this
        exact ⟨fun h => this (Or.inr (Or.inl h)), fun h => this (Or.inr (Or.inr h)), by omega⟩
      -- the block `[s, s + t0)`
      have hcs := hcount (n - s) s rfl (by omega)
      have hcs' := hcount (n - (s + t0)) (s + t0) rfl hs'n
      have hUeq : U s = U (s + t0) :=
        slCnt_eq_of_none _ (by omega) hs'n (fun k hk1 hk2 h => (hnone k hk1 hk2).2.1 h.1)
      have hDeq : Dn s = Dn (s + t0) :=
        slCnt_eq_of_none _ (by omega) hs'n (fun k hk1 hk2 h => (hnone k hk1 hk2).1 h.1)
      have hZeq : Z s = Z (s + t0) :=
        slCnt_eq_of_none _ (by omega) hs'n (fun k hk1 hk2 h => (hnone k hk1 hk2).1 h.1)
      have hantis : ∀ X : ℕ → ℕ, (∀ k < n, X (k + 1) ≤ X k) → X (s + t0) ≤ X s := by
        intro X hX
        have : ∀ m, m ≤ t0 → X (s + m) ≤ X s := by
          intro m
          induction m with
          | zero => intro _; simp
          | succ m ihm =>
            intro hm
            exact (hX (s + m) (by omega)).trans (ihm (by omega))
        exact this t0 le_rfl
      have aE := hantis eJ (fun k hk => (hanti k hk).1)
      have aE2 := hantis eJ2 (fun k hk => (hanti k hk).2.1)
      have aF := hantis fJ (fun k hk => (hanti k hk).2.2.1)
      have aF2 := hantis fJ2 (fun k hk => (hanti k hk).2.2.2)
      have hfe0 := hfe s (by omega)
      have hfe1 := hfe (s + t0) hs'n
      have hfe20 := hfe2 s (by omega)
      have hfe21 := hfe2 (s + t0) hs'n
      have hblk := hblock s (s + t0) (by omega) hs'n (by omega) (by omega) hpos
      have haa0 := haa s (by omega)
      -- bound over the block
      have hstep1 : eJ s - fJ s ≤ (eJ2 s - fJ2 s) - (eJ s - fJ s) - 1 + (eJ (s + t0) - fJ (s + t0)) := by
        omega
      rcases Nat.lt_or_ge (s + t0) n with hlt | hge
      · -- a new pivot at `s' = s + t0`
        have hnew : slNew eJ eJ2 (s + t0) ∨ slNew fJ fJ2 (s + t0) := by
          rcases hspec with h | h
          · omega
          · exact h
        set s' := s + t0 with hs'
        have ihs := ih (n - (s' + 1)) (by omega) (s' + 1) rfl (by omega)
        have hc1 := hcount (n - (s' + 1)) (s' + 1) rfl (by omega)
        have a1 := hanti s' hlt
        have a2 := hE s' hlt
        have a3 := hF s' hlt
        have hfe3 := hfe (s' + 1) (by omega)
        have hfe4 := hfe2 (s' + 1) (by omega)
        have haa1 := haa (s' + 1) (by omega)
        have haa2 := haa s' (by omega)
        rw [hUeq, hDeq, hZeq, hU s' hlt, hD s' hlt, hZ s' hlt]
        rw [hU s' hlt, hD s' hlt, hZ s' hlt] at hcs'
        by_cases a : slNew eJ eJ2 s' <;> by_cases b : slNew fJ fJ2 s' <;>
          simp only [a, b, not_true, not_false_eq_true, and_true, and_false, true_and, false_and,
            if_true, if_false, zero_add] at hcs' ⊢ <;> unfold slNew at a b
        · -- both
          have hp := sl_psi_both (u := U (s' + 1)) (d := Dn (s' + 1)) (z := 1 + Z (s' + 1)) (by omega)
          rw [show 1 + Z (s' + 1) - 1 = Z (s' + 1) by omega] at hp
          omega
        · -- down
          have hp := sl_psi_down (u := U (s' + 1)) (d := 1 + Dn (s' + 1)) (z := Z (s' + 1)) (by omega)
          rw [show 1 + Dn (s' + 1) - 1 = Dn (s' + 1) by omega] at hp
          omega
        · -- up
          have hp := sl_psi_up (u := 1 + U (s' + 1)) (d := Dn (s' + 1)) (z := Z (s' + 1)) (by omega)
            (by omega)
          rw [show 1 + U (s' + 1) - 1 = U (s' + 1) by omega] at hp
          omega
        · exact absurd hnew (by unfold slNew; omega)
      · -- no new pivot after `s`: the block reaches `n`
        have hn' : s + t0 = n := by omega
        rw [hUeq, hDeq, hZeq, hn', hU0, hD0, hZ0]
        rw [hn', hend.1, hend.2.2.1] at hstep1
        simp only [slPsi2]
        omega
  have h0 := hmain n 0 (by omega) (Nat.zero_le _)
  have hc0 := hcount n 0 (by omega) (Nat.zero_le _)
  have hfin := sl_psi_final (U 0) (Z 0)
  have hD0' : Dn 0 = U 0 + 2 := by omega
  have hδ : δ = U 0 + Z 0 := by omega
  rw [hD0'] at h0
  have h2 : (eJ2 0 - fJ2 0) - (eJ 0 - fJ 0) - 1 = 1 := by
    have := hfe 0 (Nat.zero_le _)
    have := hfe2 0 (Nat.zero_le _)
    omega
  rw [h2] at h0
  rw [hδ]
  omega

end RKShort
