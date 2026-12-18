import RKShort.Dirk.Two
import RKShort.Dirk.Step
import RKShort.Dirk.Step1z

/-!
# Small degrees (TeX 447–568) and `lem:dims` (TeX 187–189, 500–568)

Blueprint: `lean/notes/dirk/blueprint.md`, steps K–M. Helper prefix `dk_`.

* `IsMinimal.notthrice_a`, `IsMinimal.notthrice_b` (`lem:notthrice`, TeX 481–498).
* `IsMinimal.not_12356` (TeX 503–568): if `ι = 1` and `p ≥ 14`, the dimensions
  `(d₃, …, d₇) = (1, 2, 3, 5, 6)` do not occur.
* `IsMinimal.dims`, `IsMinimal.dims5` (`lem:dims`).
-/

open Matrix Module

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

variable {K : Type*} [Field K]

namespace DTab

variable {n p : ℕ}

/-- **`lem:notthrice` (a)** (TeX 483, 488): `d_{ι+6} ≥ d_{ι+4} + 3` (`p ≥ 12`). -/
theorem IsMinimal.notthrice_a [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp : 12 ≤ p) :
    finrank K (T.F (T.iota + 4)) + 3 ≤ finrank K (T.F (T.iota + 6)) := by
  sorry

/-- **`lem:notthrice` (b)** (TeX 484, 490–497): if `ι = 1`, then `d₆ ≥ d₃ + 4` (`p ≥ 12`). -/
theorem IsMinimal.notthrice_b [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp : 12 ≤ p)
    (hι : T.iota = 1) : finrank K (T.F 3) + 4 ≤ finrank K (T.F 6) := by
  sorry

/-- **The case `(1,2,3,5,6)`** (TeX 503–568): if `ι = 1` and `p ≥ 14`, the dimensions
`(d₃, d₄, d₅, d₆, d₇) = (1, 2, 3, 5, 6)` do not occur. -/
theorem IsMinimal.not_12356 [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp : 14 ≤ p)
    (hι : T.iota = 1) :
    ¬ (finrank K (T.F 3) = 1 ∧ finrank K (T.F 4) = 2 ∧ finrank K (T.F 5) = 3 ∧
      finrank K (T.F 6) = 5 ∧ finrank K (T.F 7) = 6) := by
  sorry

/-- **`lem:dims`, `k ≥ 6`** (TeX 187–189, 500–506): for `p ≥ 12` and `6 ≤ k ≤ p/2`,
`d_k ≥ 2k - 6 - ι`. -/
theorem IsMinimal.dims [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp : 12 ≤ p) {k : ℕ}
    (hk : 6 ≤ k) (hkp : 2 * k ≤ p) : 2 * k ≤ finrank K (T.F k) + 6 + T.iota := by
  have hι := T.iota_le_one
  have hsucc : ∀ j, j + 1 ≤ p → 1 ≤ finrank K (T.F j) →
      finrank K (T.F j) + 1 ≤ finrank K (T.F (j + 1)) := fun j hj h1 =>
    hT.F_succ hj (fun h => by rw [h, finrank_bot] at h1; omega)
  -- the base case at `k₀ = 6 + ι`
  have hbase : 2 * (6 + T.iota) ≤ p → 2 * (6 + T.iota) ≤ finrank K (T.F (6 + T.iota)) + 6 + T.iota := by
    intro hp'
    rcases Nat.eq_zero_or_pos T.iota with h0 | h1
    · have h4 := hT.F_ge (by omega) (k := 4) (by omega) (by omega)
      have h6 : finrank K (T.F 4) + 3 ≤ finrank K (T.F 6) := by
        have := hT.notthrice_a hp
        rw [h0] at this
        simpa using this
      rw [h0] at h4 ⊢
      simp only [Nat.add_zero]
      omega
    · have h1' : T.iota = 1 := by omega
      rw [h1']
      have h3 := hT.F_ge (by omega) (k := 3) (by omega) (by omega)
      have h5 := hT.F_ge (by omega) (k := 5) (by omega) (by omega)
      have h6 := hT.notthrice_b hp h1'
      have h7a : finrank K (T.F 5) + 3 ≤ finrank K (T.F 7) := by
        have := hT.notthrice_a hp
        rw [h1'] at this
        simpa using this
      rw [h1'] at h3 h5
      show 2 * 7 ≤ finrank K (T.F 7) + 6 + 1
      have h34 : finrank K (T.F 3) + 1 ≤ finrank K (T.F 4) := hsucc 3 (by omega) (by omega)
      have h45 : finrank K (T.F 4) + 1 ≤ finrank K (T.F 5) := hsucc 4 (by omega) (by omega)
      have h56 : finrank K (T.F 5) + 1 ≤ finrank K (T.F 6) := hsucc 5 (by omega) (by omega)
      have h67 : finrank K (T.F 6) + 1 ≤ finrank K (T.F 7) := hsucc 6 (by omega) (by omega)
      by_contra hlt
      exact hT.not_12356 (by omega) h1' ⟨by omega, by omega, by omega, by omega, by omega⟩
  -- the step: `lem:two`
  have key : ∀ j, 6 + T.iota ≤ j → 2 * j ≤ p → 2 * j ≤ finrank K (T.F j) + 6 + T.iota := by
    intro j hj hjp
    induction j, hj using Nat.le_induction with
    | base => exact hbase hjp
    | succ j hj ih =>
      have := hT.two hp (k := j) (by omega) (by omega)
      have := ih (by omega)
      omega
  rcases Nat.lt_or_ge k (6 + T.iota) with hk' | hk'
  · -- `ι = 1`, `k = 6`
    have h1' : T.iota = 1 := by omega
    have hk6 : k = 6 := by omega
    subst hk6
    have h3 := hT.F_ge (by omega) (k := 3) (by omega) (by omega)
    have h6 := hT.notthrice_b hp h1'
    rw [h1'] at h3 ⊢
    omega
  · exact key k hk' hkp

/-- **`lem:dims`, `k = 5`** (TeX 188, 501–503): for `p ≥ 12`, `d₅ ≥ 4 - ι`. -/
theorem IsMinimal.dims5 [CharZero K] {T : DTab K n} (hT : T.IsMinimal p) (hp : 12 ≤ p) :
    4 ≤ finrank K (T.F 5) + T.iota := by
  have := hT.F_ge (by omega) (k := 5) (by have := T.iota_le_one; omega) (by omega)
  omega

end DTab

end RKShort

end
