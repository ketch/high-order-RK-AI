import Mathlib
import RKBound.Matrix

/-!
# The general construction of `realization/nonlinear/PROOF.md`: statements (part arith)

Source: `realization/nonlinear/PROOF.md` (cited below as PROOF, with its step numbers); plan
`lean/notes/gen/GENERAL_PLAN.md`, Section 1.

* `Stages K p`, `RatStages p`: stage numbers of explicit methods (strictly lower triangular `M`) with
  coefficients in `K` (in `ℚ`) of order (at least) `p` on all rooted trees (`RK.MHasOrder`).
* The counting functions of PROOF: `tri` (T), `rnum` (r_i), `Fsum` (F), `Ucnt` (U), `tauCnt` (τ),
  `Delta` (Δ), `nj` (n_j), `Jidx` (J), and `Ngen` (N(p) of step 7). All are computable by structural
  recursion or finite sums, so that the kernel can evaluate them (`NgenTable.lean`).
* Targets: `GeneralExactStatement` (the construction), `NgenLeStatement` (steps 4 and 6),
  `GeneralBoundStatement` and its `Nat.floor` form (the theorem of PROOF), and the same over every
  field of characteristic 0 (`GeneralExactFieldStatement`, `GeneralBoundFieldStatement`).
-/

namespace RKGen

/-! ## Stage numbers -/

/-- Stage numbers of explicit methods with coefficients in `K` of order (at least) `p`, all rooted
trees. -/
def Stages (K : Type*) [Field K] (p : ℕ) : Set ℕ :=
  {s | ∃ (M : Matrix (Fin s) (Fin s) K) (b : Fin s → K), RK.StrictLower M ∧ RK.MHasOrder M b p}

/-- Stage numbers of explicit rational methods of order (at least) `p`, all rooted trees. -/
def RatStages (p : ℕ) : Set ℕ :=
  {s | ∃ (M : Matrix (Fin s) (Fin s) ℚ) (b : Fin s → ℚ), RK.StrictLower M ∧ RK.MHasOrder M b p}

theorem ratStages_eq_stages (p : ℕ) : RatStages p = Stages ℚ p := rfl

/-! ## The counting functions of PROOF -/

/-- `T(m) = m(m+1)/2` (PROOF, notation paragraph before "Proof"). -/
def tri (m : ℕ) : ℕ := m * (m + 1) / 2

/-- `r_i`: the least integer `m` with `T(m) ≥ i` (PROOF, notation paragraph). Computed by
`r_0 = 0` and `r_{i+1} = r_i` if `T(r_i) ≥ i+1`, else `r_i + 1` (as `T(r_i) ≥ i` and `T(r_i + 1) ≥ i + 1`);
`Count.lean` proves that this is the least such `m`. -/
def rnum : ℕ → ℕ
  | 0 => 0
  | i + 1 => if i + 1 ≤ tri (rnum i) then rnum i else rnum i + 1

/-- `F(m) = r_1 + ... + r_m` (PROOF, step 4, "where F(m) = r_1 + ... + r_m"). -/
def Fsum : ℕ → ℕ
  | 0 => 0
  | m + 1 => Fsum m + rnum (m + 1)

/-- `U(m) = T(r_m - 1)` (PROOF, step 4; `U(0) = 0` since `r_0 = 0`). -/
def Ucnt (m : ℕ) : ℕ := tri (rnum m - 1)

/-- `τ(q, k)`: the number of triangular numbers `f` with `q < f < k` (PROOF, step 3'). A number `f` is
triangular if `f = T(m)` for some `m`, and then `m < f + 1` (as `T(m) ≥ m`). -/
def tauCnt (q k : ℕ) : ℕ :=
  ((Finset.Ioo q k).filter (fun f => ∃ m < f + 1, tri m = f)).card

/-- `Δ(q, K') = Σ_{i=q+1}^{K'} r_i + T(r_{K'} - 1)` (PROOF, notation paragraph), written as
`F(K') - F(q) + U(K')`, which is the same for `q ≤ K'` (`F` is monotone; `Count.lean`). -/
def Delta (q k : ℕ) : ℕ := (Fsum k - Fsum q) + Ucnt k

/-- `n_j = ⌊(n+1)/2^j⌋ - 1` (PROOF, step 7; truncated subtraction, only used where `n_j ≥ 0`). -/
def nj (n j : ℕ) : ℕ := (n + 1) / 2 ^ j - 1

/-- `J`: the first `j` with `n_j ≤ 2` (PROOF, step 7; `J = 0` if `n ≤ 2`). The search runs over
`j = 0, ..., n`, which contains such a `j` (`n_n ≤ 2`). -/
def Jidx (n : ℕ) : ℕ := ((List.range (n + 1)).find? (fun j => decide (nj n j ≤ 2))).getD 0

/-- `N(p)`, the number of stages of the construction (PROOF, step 7): with `n = ⌊(p-1)/2⌋`,
`e = p - n - 2`,
`N(p) = n_J + Σ_{j<J} [n_{j+1} + 1 + F(n_j - 1) - F(n_{j+1}) + U(n_j - 1) + τ(n_{j+1}, n_j - 1)]
        + n + 1 + F(e) + U(e) + e`,
where `F(e) + U(e) + e` is dropped for `e = 0` (that is, `p = 3`). Meant for `p ≥ 3`. It equals
`construction(p)` of `figures/stage_bounds.py` for `3 ≤ p ≤ 200` (`NgenTable.lean`). -/
def Ngen (p : ℕ) : ℕ :=
  let n := (p - 1) / 2
  let e := p - n - 2
  let J := Jidx n
  nj n J
    + (∑ j ∈ Finset.range J,
        (nj n (j + 1) + 1 + (Fsum (nj n j - 1) - Fsum (nj n (j + 1))) + Ucnt (nj n j - 1)
          + tauCnt (nj n (j + 1)) (nj n j - 1)))
    + (n + 1) + (if e = 0 then 0 else Fsum e + Ucnt e + e)

/-! ## Statements -/

/-- The construction (PROOF, steps 3', 4, 5, 7): for every `p ≥ 3` there is an explicit rational
method of order `p` (all rooted trees) with exactly `N(p)` stages. -/
def GeneralExactStatement : Prop := ∀ p : ℕ, 3 ≤ p → Ngen p ∈ RatStages p

/-- The estimate of the count (PROOF, steps 4 and 6): `N(p) ≤ (2/3) p^{3/2} + 3p` for `p ≥ 3`. -/
def NgenLeStatement : Prop :=
  ∀ p : ℕ, 3 ≤ p → (Ngen p : ℝ) ≤ 2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) + 3 * p

/-- The theorem of PROOF: for `p ≥ 3` there is an explicit rational method of order `p` with at most
`(2/3) p^{3/2} + 3p` stages. -/
def GeneralBoundStatement : Prop :=
  ∀ p : ℕ, 3 ≤ p → ∃ s ∈ RatStages p, (s : ℝ) ≤ 2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) + 3 * p

/-- The theorem of PROOF as written there: `a(p) ≤ ⌊(2/3) p^{3/2} + 3p⌋` for `p ≥ 3`. -/
def GeneralBoundFloorStatement : Prop :=
  ∀ p : ℕ, 3 ≤ p → ∃ s ∈ RatStages p, s ≤ ⌊2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) + 3 * p⌋₊

/-- `GeneralExactStatement` over every field of characteristic 0. -/
def GeneralExactFieldStatement : Prop :=
  ∀ (K : Type) [Field K] [CharZero K], ∀ p : ℕ, 3 ≤ p → Ngen p ∈ Stages K p

/-- `GeneralBoundFloorStatement` over every field of characteristic 0. -/
def GeneralBoundFieldStatement : Prop :=
  ∀ (K : Type) [Field K] [CharZero K], ∀ p : ℕ, 3 ≤ p →
    ∃ s ∈ Stages K p, s ≤ ⌊2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) + 3 * p⌋₊

end RKGen
