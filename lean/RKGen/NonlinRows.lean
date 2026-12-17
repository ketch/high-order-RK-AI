import RKGen.Series
import RKGen.Rows

/-!
# Rows in the nonlinear sense and adding a stage (PROOF.md steps 1 and 2; part bpN)

Blueprint: `lean/notes/gen/nonlinear_blueprint.md`, Sections 2 and 3.
Source: `realization/nonlinear/PROOF.md` lines 32–41.

Conventions of bpL's interface (`RKGen/Rows.lean`): 0-based stages (PROOF's stage 1 is `0`), a system is a
tableau `a : RK.Tab K` with `c = A 1 = RK.nodes a`, a row is `r : ℕ →₀ K`, `r v` is `gL_pair r v`, and a
functional is `ν : Fnl K = K[X] →ₗ[K] K` of which only the values on `P_j` matter.

**Row of order `j` in the nonlinear sense** (`gN_IsRowN`, PROOF line 34), with `e_s = serr a s`:
* (R1) `r C^d 1 = ν(t^d)` for `d ≤ j`;
* (R2) `r C^l e = 0 mod h^(j+1-l)`, i.e. `∑_s r_s c_s^l e_s(t) = 0` whenever `l + |t| ≤ j`;
* (R3) `2 v_s ≥ j + 1` on the support of `r`, i.e. `e_s(t) = 0` whenever `2|t| ≤ j`.

The instance `gN_nlNotion : RowNotion K` has `Acc a s L := (v_s ≥ L + 1)` and `Fits j L := (j ≤ 2L + 1)`
(PROOF line 44).
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RKGen

open RK (RTree Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-! ## Rows in the nonlinear sense (PROOF line 34) -/

/-- `r` is a row of order `j` with functional `ν` in the nonlinear sense (PROOF line 34: (R1), (R2), (R3)). -/
structure gN_IsRowN (a : Tab K) (r : ℕ →₀ K) (j : ℕ) (ν : Fnl K) : Prop where
  R1 : ∀ d ≤ j, gL_pair r (fun s => RK.nodes a s ^ d) = ν (X ^ d)
  R2 : ∀ (l : ℕ) (t : RTree), l + t.order ≤ j →
    gL_pair r (fun s => RK.nodes a s ^ l * serr a s t) = 0
  R3 : ∀ s ∈ r.support, ∀ t : RTree, 2 * t.order ≤ j → serr a s t = 0

/-- Accuracy at level `L`: `v_s ≥ L + 1`. -/
def gN_Acc (a : Tab K) (s L : ℕ) : Prop := VanBelow (L + 1) (serr a s)

variable {a : Tab K} {j : ℕ} {r r' : ℕ →₀ K} {ν ν' : Fnl K}

/-! ### Statement (1) (PROOF lines 36–37) -/

/-- **(1)**: `r k = ν(y') mod h^(j+2)`. Proof (PROOF line 37): `k_s = hf(y(c_s) + e_s)` (`kser_eq_hf`,
`user_eq`); for `s` in the support, `e_s = O(h^v)` with `2v ≥ j + 1` (R3), so `hf_add_eq` applies on trees with
`|t| ≤ j + 1`: the zeroth-order term `c_s^(|t|-1) |t|/γ(t)` is handled by (R1) with `d = |t| - 1`, the
first-order term `∑_i e_s(t_i) ∏_{k≠i} c_s^|t_k|/γ(t_k)` by (R2) with `l = |t| - 1 - |t_i|`. -/
theorem gN_kdot [CharZero K] (h : gN_IsRowN a r j ν) (t : RTree) (ht : t.order ≤ j + 1) :
    gL_pair r (fun s => kser a s t) = ν (derivative (ysol t)) := by
  sorry

/-- `r U = ν(y) mod h^(j+1)`: (R1) for `r y(c)` and (R2) with `l = 0` for `r e`. -/
theorem gN_udot (h : gN_IsRowN a r j ν) (t : RTree) (ht : t.order ≤ j) :
    gL_pair r (fun s => user a s t) = ν (ysol t) := by
  sorry

/-! ### The fields of the interface (PROOF line 38) -/

theorem gN_nl_zero (a : Tab K) (j : ℕ) : gN_IsRowN a 0 j 0 := by
  sorry

theorem gN_nl_add (h : gN_IsRowN a r j ν) (h' : gN_IsRowN a r' j ν') :
    gN_IsRowN a (r + r') j (ν + ν') := by
  sorry

theorem gN_nl_smul (c : K) (h : gN_IsRowN a r j ν) : gN_IsRowN a (c • r) j (c • ν) := by
  sorry

theorem gN_nl_mono {j' : ℕ} (hj : j' ≤ j) (h : gN_IsRowN a r j ν) : gN_IsRowN a r j' ν := by
  sorry

theorem gN_nl_congr_fn (hν : ∀ f : K[X], f.natDegree ≤ j → ν f = ν' f) (h : gN_IsRowN a r j ν) :
    gN_IsRowN a r j ν' := by
  sorry

/-- `δ_1` (stage `0`: `U = y₀`, `c = 0`, no error) has every order, with the functional `f(0)`. -/
theorem gN_nl_delta (a : Tab K) (j : ℕ) : gN_IsRowN a (Finsupp.single 0 1) j (gL_evalFn 0) := by
  sorry

theorem gN_nl_pair_one (h : gN_IsRowN a r j ν) : gL_pair r (fun _ => 1) = ν 1 := by
  sorry

/-- Stage errors of the stages `< N` depend only on the rows `< N` of the tableau (`ew_congr`). -/
theorem gN_serr_congr {a' : Tab K} {N : ℕ} (ha : ∀ i k, k < i → i < N → a' i k = a i k) {s : ℕ}
    (hs : s < N) : serr a' s = serr a s := by
  sorry

theorem gN_nl_congr_tab {a' : Tab K} {N : ℕ} (ha : ∀ i k, k < i → i < N → a' i k = a i k)
    (hr : ∀ i ∈ r.support, i < N) (h : gN_IsRowN a r j ν) : gN_IsRowN a' r j ν := by
  sorry

theorem gN_nl_acc_congr {a' : Tab K} {N i L : ℕ} (ha : ∀ i k, k < i → i < N → a' i k = a i k)
    (hi : i < N) (h : gN_Acc a i L) : gN_Acc a' i L := by
  sorry

/-! ## Adding a stage, nonlinear sense (PROOF lines 40–41) -/

/-- **Step 2, nonlinear sense** (PROOF lines 40–41). Let `j ≥ 1`, `g` and `m'` rows of order `j - 1` on the
stages `< N` with the functionals `ν(J ·)` and `-ν((t - x) ·)`, `x` different from the nodes on the support of
`m'`, and `2 v_s ≥ j + 1` on the support of `m'`. With `m = m'(C - x)^{-1}` and `z = ν(1) + m 1 ≠ 0`, the new
stage `N` (row `(g + m A)/z`) has node `x` (bpL's `gL_nodes_stepTab`), the row `z δ_N - m` has order `j` and
functional `ν`, and `v_N ≥ min(j + 1, v_i on supp m')`.

Proof steps (blueprint Section 3): `r(C - x) = -m'`; (R1) by induction on `d`; `z U_N - m U = ν(1) y₀ + g k`
and (1) for `g` give `r e = 0 mod h^(j+1)`; (R2) for `l ≥ 1` from `r C^l e = x r C^(l-1) e - m' C^(l-1) e`;
`z e_N = m e + r e` gives the valuation. -/
theorem gN_nl_add_stage_val [CharZero K] {N : ℕ} {x : K} {g m' : ℕ →₀ K} (hj : 1 ≤ j)
    (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (hv : ∀ i ∈ m'.support, ∀ t : RTree, 2 * t.order ≤ j → serr a i t = 0)
    (hgr : gN_IsRowN a g (j - 1) (gL_jFn ν)) (hmr : gN_IsRowN a m' (j - 1) (gL_shiftFn ν x))
    (hz : gL_stepZ a ν m' x ≠ 0) :
    gN_IsRowN (gL_stepTab a N ν g m' x) (gL_stepRow a N ν m' x) j ν ∧
      ∀ v : ℕ, (∀ i ∈ m'.support, VanBelow v (serr a i)) →
        VanBelow (min (j + 1) v) (serr (gL_stepTab a N ν g m' x) N) := by
  sorry

/-- The `add_stage` field: with `v_s ≥ L + 1` on the support of `m'`, `L ≤ j ≤ 2L + 1`, the side condition
`2 v_s ≥ j + 1` holds and the new stage again has `v ≥ L + 1` (PROOF line 44). -/
theorem gN_nl_add_stage [CharZero K] {N L : ℕ} {x : K} {g m' : ℕ →₀ K} (hj : 1 ≤ j) (hLj : L ≤ j)
    (hfit : j ≤ 2 * L + 1) (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x) (hacc : ∀ i ∈ m'.support, gN_Acc a i L)
    (hgr : gN_IsRowN a g (j - 1) (gL_jFn ν)) (hmr : gN_IsRowN a m' (j - 1) (gL_shiftFn ν x))
    (hz : gL_stepZ a ν m' x ≠ 0) :
    gN_IsRowN (gL_stepTab a N ν g m' x) (gL_stepRow a N ν m' x) j ν ∧
      gN_Acc (gL_stepTab a N ν g m' x) N L := by
  sorry

/-! ## The nonlinear row notion -/

/-- **The nonlinear sense as a `RowNotion`** (PROOF steps 1, 2): `Acc a s L` is `v_s ≥ L + 1`, `Fits j L` is
`j ≤ 2L + 1`. Requires characteristic 0 (statement (1) divides by `|t|`). -/
def gN_nlNotion [CharZero K] : RowNotion K where
  IsRow := gN_IsRowN
  Acc := gN_Acc
  Fits := fun j L => j ≤ 2 * L + 1
  fits_mono := fun hj hf => le_trans hj hf
  zero := gN_nl_zero
  add := gN_nl_add
  smul := gN_nl_smul
  mono := gN_nl_mono
  congr_fn := gN_nl_congr_fn
  delta := gN_nl_delta
  pair_one := gN_nl_pair_one
  congr_tab := gN_nl_congr_tab
  acc_congr := gN_nl_acc_congr
  add_stage := fun hj hLj hfit hg hm hx hacc hgr hmr hz =>
    gN_nl_add_stage hj hLj hfit hg hm hx hacc hgr hmr hz

end RKGen

end
