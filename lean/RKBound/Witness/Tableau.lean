import RKBound.Order
import RKBound.Witness.Arith

/-!
# Witness: the evaluated tableau and its matrix action (blueprint Section 4.2)

For certificate data `D` and a point `(t, y)`, `aR D t y` and `bR D t y` are the tableau and the
weights in `K`. Entries with `j ≥ i` or `i ≥ 13` evaluate `ZERO` and are `0`. The concrete data
(`D13`, generated) are in `RKBound/Witness/Data/Tables.lean`; nothing here depends on them.
-/

open Finset BigOperators

set_option linter.unusedSectionVars false

namespace RK.Witness

variable {K : Type*} [Field K] [CharZero K]

/-- The tableau `a i j = ev (A[i][j])` (natural indices, 0-based). -/
def aR (D : Data) (t y : K) : Tab K := fun i j => ev t y ((D.A.getD i []).getD j ZERO)

/-- The weights `b i = ev (b[i])`. -/
def bR (D : Data) (t y : K) : Vec K := fun i => evV t y D.b i

/-- Shape of `A` in the form used by the proofs. -/
theorem A_shape {D : Data} (h : D.A.map List.length = List.range 13) :
    D.A.length = 13 ∧ ∀ i < 13, (D.A.getD i []).length = i := by
  have hlen : D.A.length = 13 := by
    have := congrArg List.length h
    simpa using this
  refine ⟨hlen, fun i hi => ?_⟩
  have hiA : i < D.A.length := hlen ▸ hi
  have hm : i < (D.A.map List.length).length := by simpa using hiA
  have := List.getElem_of_eq h hm
  simp only [List.getElem_map, List.getElem_range] at this
  rw [List.getD_eq_getElem _ _ hiA, this]

/-- `matvec` evaluates to `mulA` (rows of length `i`, vectors of length 13). -/
theorem matvec_ev {D : Data} {t y : K} (hp : IsPoint D.T t y)
    (hA : D.A.map List.length = List.range 13) {v : List E} (hv : v.length = 13) {i : ℕ}
    (hi : i < 13) : evV t y (matvec D.T D.A v) i = mulA (aR D t y) (evV t y v) i := by
  obtain ⟨hlen, hrow⟩ := A_shape hA
  have hiA : i < D.A.length := hlen ▸ hi
  have h1 : (matvec D.T D.A v).getD i ZERO = rowDot D.T (D.A.getD i []) v := by
    have hiM : i < (matvec D.T D.A v).length := by simpa [matvec] using hiA
    rw [List.getD_eq_getElem _ _ hiM, List.getD_eq_getElem _ _ hiA]
    simp [matvec]
  show ev t y ((matvec D.T D.A v).getD i ZERO) = _
  rw [h1, rowDot, ev_sumE_zipWith D.T hp, hrow i hi, hv, Nat.min_eq_left hi.le]
  rfl

theorem dot_bR {D : Data} {t y : K} (u : Vec K) :
    dot 13 (bR D t y) u = ∑ i ∈ range 13, evV t y D.b i * u i := rfl

end RK.Witness
