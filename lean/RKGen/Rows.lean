import RKBound.P2.Calc
import RKGen.Spec

/-!
# Rows with an order, the row interface, and the linear sense (part bpL)

Source: `realization/nonlinear/PROOF.md` (PROOF), steps 1 and 2; LOWER = `realization/quadratic/lower/NOTES.md`,
Section 1 and Lemma 1. Blueprint: `lean/notes/gen/linear_blueprint.md`, Sections 1 and 2.

Conventions.

* Stages are natural numbers, 0-based: PROOF's stage 1 (`U_1 = y0`, node 0) is stage `0`. A system is a tableau
  `a : RK.Tab K` (only `a i j` with `j < i` is used) together with a stage count `N` (the stages `0, …, N-1`);
  the nodes are `RK.nodes a = A 𝟙`. Both senses of PROOF step 1 use such normalized systems (PROOF step 2 scales
  every new row of `A` by `1/z`, so `c = A 𝟙` throughout; LOWER's systems `(A, C, z)` are not needed).
* A row is a finitely supported vector `r : ℕ →₀ K`; `gL_pair r v = Σ_i r_i v_i`.
* A functional is a linear map `ν : K[X] →ₗ[K] K` on all polynomials. "`r` has order `j` and functional `ν`" only
  depends on `ν` on `P_j` (polynomials of degree `≤ j`): the interface field `congr_fn`.
* `RK.polyJ` is `J` (integral from 0) and `RK.wpoly w 1` is `w(J,t)1` (`RKBound/P2/Calc.lean`).

Main definitions.

* `gL_stepTab`, `gL_stepRow`, `gL_stepZ`: the new stage of PROOF step 2 (row `(g + mA)/z` of `A`, row
  `r = z δ_s - m`, `z = ν(1) + m𝟙`, `m = m'(C - x)⁻¹`), as explicit formulas.
* `RowNotion K`: the interface "rows with an order and a functional", with the adding-a-stage lemma as a field
  (`add_stage`). The pipeline (`RKGen/Pipeline.lean`) is proved once for any `RowNotion`; it is instantiated in the
  linear sense here (`gL_linNotion`) and in the nonlinear sense by part bpN.
* `gL_LinRow`: rows in the linear sense, `r w(A,C)𝟙 = ν(w(J,t)1)` for `|w| ≤ j`.
-/

open Polynomial Finset

noncomputable section

namespace RKGen

variable {K : Type*} [Field K]

/-! ## Functionals, rows, and the operations of PROOF step 2 -/

/-- Functionals on polynomials. `P_j^*` is represented by functionals on all of `K[X]`, of which only the values on
`P_j` matter. -/
abbrev Fnl (K : Type*) [Field K] := K[X] →ₗ[K] K

/-- The functional `f ↦ ψ(p f)` (PROOF writes `ψ p`). -/
def gL_mulFn (ψ : Fnl K) (p : K[X]) : Fnl K := ψ.comp (LinearMap.mulLeft K p)

/-- The functional `f ↦ ψ(J f)` (PROOF writes `ψ J`). -/
def gL_jFn (ψ : Fnl K) : Fnl K := ψ.comp RK.polyJ

/-- `f ↦ f(x)`. -/
def gL_evalFn (x : K) : Fnl K := Polynomial.leval x

/-- The pairing `r v = Σ_i r_i v_i` of a row with a column. -/
def gL_pair (r : ℕ →₀ K) (v : ℕ → K) : K := r.sum fun i c => c * v i

/-- The row `r diag(w)`: `(gL_scale r w)_i = r_i w_i`. -/
def gL_scale (r : ℕ →₀ K) (w : ℕ → K) : ℕ →₀ K :=
  Finsupp.onFinset r.support (fun i => r i * w i) (by
    intro i hi
    rw [Finsupp.mem_support_iff]
    intro h0
    exact hi (by rw [h0, zero_mul]))

/-- Row `i` of the tableau, `(a i j)_{j < i}`. -/
def gL_tabRow (a : RK.Tab K) (i : ℕ) : ℕ →₀ K := ∑ j ∈ range i, Finsupp.single j (a i j)

/-- The row `r A`. -/
def gL_rowA (a : RK.Tab K) (r : ℕ →₀ K) : ℕ →₀ K := r.sum fun i c => c • gL_tabRow a i

/-- The tableau with row `N` replaced by `row` (the new stage `N`). -/
def gL_extend (a : RK.Tab K) (N : ℕ) (row : ℕ →₀ K) : RK.Tab K :=
  fun i j => if i = N then row j else a i j

/-- `m = m'(C - x)⁻¹` (PROOF step 2), with `C = diag(A 𝟙)`. -/
def gL_resolv (a : RK.Tab K) (m' : ℕ →₀ K) (x : K) : ℕ →₀ K :=
  gL_scale m' (fun i => (RK.nodes a i - x)⁻¹)

/-- `z = ν(1) + m 𝟙` (PROOF step 2). -/
def gL_stepZ (a : RK.Tab K) (ν : Fnl K) (m' : ℕ →₀ K) (x : K) : K :=
  ν 1 + gL_pair (gL_resolv a m' x) (fun _ => 1)

/-- The tableau after adding stage `N` with node `x` (PROOF step 2): row `N` of `A` is `(g + mA)/z`. -/
def gL_stepTab (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K) : RK.Tab K :=
  gL_extend a N ((gL_stepZ a ν m' x)⁻¹ • (g + gL_rowA a (gL_resolv a m' x)))

/-- The row `r = z δ_N - m` of the new stage (PROOF step 2). -/
def gL_stepRow (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (m' : ℕ →₀ K) (x : K) : ℕ →₀ K :=
  gL_stepZ a ν m' x • Finsupp.single N 1 - gL_resolv a m' x

/-- The functional `f ↦ -ν((t - x) f)` required of `m'` in PROOF step 2. -/
def gL_shiftFn (ν : Fnl K) (x : K) : Fnl K := -gL_mulFn ν (X - C x)

/-! ## The row interface -/

/-- **Rows with an order** (PROOF step 1), abstracted so that the pipeline (PROOF steps 3, 3') is proved once and used
in both senses.

* `IsRow a r j ν`: in the system with tableau `a`, the row `r` has order `j` and functional `ν`.
* `Acc a s L`: stage `s` is accurate at level `L` (nonlinear sense: `v_s ≥ L + 1`; linear sense: always).
* `Fits j L`: rows of order `j` may use stages of level `L` (nonlinear sense: `j ≤ 2L + 1`, so that
  `2 v_s ≥ j + 1`, (R3); linear sense: always).

`add_stage` is PROOF step 2 (LOWER Lemma 1 in the linear sense). The row `g` and `m'` must be supported on the
existing stages `< N`; the new stage is `N`. -/
structure RowNotion (K : Type*) [Field K] where
  /-- `r` has order `j` and functional `ν` in the system with tableau `a`. -/
  IsRow : RK.Tab K → (ℕ →₀ K) → ℕ → Fnl K → Prop
  /-- Stage `s` is accurate at level `L`. -/
  Acc : RK.Tab K → ℕ → ℕ → Prop
  /-- Rows of order `j` may use stages of level `L`. -/
  Fits : ℕ → ℕ → Prop
  fits_mono : ∀ {j j' L : ℕ}, j' ≤ j → Fits j L → Fits j' L
  /-- The zero row has every order, with the functional 0. -/
  zero : ∀ (a : RK.Tab K) (j : ℕ), IsRow a 0 j 0
  /-- Sums (PROOF step 1, last line). -/
  add : ∀ {a : RK.Tab K} {r r' : ℕ →₀ K} {j : ℕ} {ν ν' : Fnl K},
    IsRow a r j ν → IsRow a r' j ν' → IsRow a (r + r') j (ν + ν')
  /-- Multiples. -/
  smul : ∀ {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K} (c : K),
    IsRow a r j ν → IsRow a (c • r) j (c • ν)
  /-- Restriction to lower order. -/
  mono : ∀ {a : RK.Tab K} {r : ℕ →₀ K} {j j' : ℕ} {ν : Fnl K}, j' ≤ j → IsRow a r j ν → IsRow a r j' ν
  /-- Only the values of the functional on `P_j` matter. -/
  congr_fn : ∀ {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν ν' : Fnl K},
    (∀ f : K[X], f.natDegree ≤ j → ν f = ν' f) → IsRow a r j ν → IsRow a r j ν'
  /-- The unit row of stage 0 has every order, with the functional `f(0)` (PROOF step 1, last line). -/
  delta : ∀ (a : RK.Tab K) (j : ℕ), IsRow a (Finsupp.single 0 1) j (gL_evalFn 0)
  /-- The order-0 condition `r 𝟙 = ν(1)` ((R1) with `d = 0`; the empty word). -/
  pair_one : ∀ {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K},
    IsRow a r j ν → gL_pair r (fun _ => 1) = ν 1
  /-- A row on the stages `< N` keeps its order and functional when rows `≥ N` of the tableau change. -/
  congr_tab : ∀ {a a' : RK.Tab K} {N : ℕ} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K},
    (∀ i k, k < i → i < N → a' i k = a i k) → (∀ i ∈ r.support, i < N) → IsRow a r j ν → IsRow a' r j ν
  /-- Accuracy of a stage `< N` does not depend on the rows `≥ N` of the tableau. -/
  acc_congr : ∀ {a a' : RK.Tab K} {N i L : ℕ},
    (∀ i k, k < i → i < N → a' i k = a i k) → i < N → Acc a i L → Acc a' i L
  /-- **Adding a stage** (PROOF step 2; LOWER Lemma 1 in the linear sense). -/
  add_stage : ∀ {a : RK.Tab K} {N j L : ℕ} {ν : Fnl K} {x : K} {g m' : ℕ →₀ K},
    1 ≤ j → L ≤ j → Fits j L →
    (∀ i ∈ g.support, i < N) → (∀ i ∈ m'.support, i < N) →
    (∀ i ∈ m'.support, RK.nodes a i ≠ x) → (∀ i ∈ m'.support, Acc a i L) →
    IsRow a g (j - 1) (gL_jFn ν) → IsRow a m' (j - 1) (gL_shiftFn ν x) →
    gL_stepZ a ν m' x ≠ 0 →
    IsRow (gL_stepTab a N ν g m' x) (gL_stepRow a N ν m' x) j ν ∧ Acc (gL_stepTab a N ν g m' x) N L

/-! ## Generic consequences of the interface -/

section Generic

variable (R : RowNotion K)

/-- Finite sums of rows. -/
theorem gL_row_sum {ι : Type*} (s : Finset ι) {a : RK.Tab K} {j : ℕ} (r : ι → ℕ →₀ K) (ν : ι → Fnl K)
    (h : ∀ k ∈ s, R.IsRow a (r k) j (ν k)) : R.IsRow a (∑ k ∈ s, r k) j (∑ k ∈ s, ν k) := by
  sorry

/-- The node of the new stage is `x` (PROOF step 2: `g𝟙 + mc = ν(t) + x m𝟙 + m'𝟙 = xz`). -/
theorem gL_nodes_stepTab {a : RK.Tab K} {N j : ℕ} {ν : Fnl K} {x : K} {g m' : ℕ →₀ K}
    (hj : 1 ≤ j) (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (hgr : R.IsRow a g (j - 1) (gL_jFn ν)) (hmr : R.IsRow a m' (j - 1) (gL_shiftFn ν x))
    (hz : gL_stepZ a ν m' x ≠ 0) :
    RK.nodes (gL_stepTab a N ν g m' x) N = x := by
  sorry

/-- The new tableau agrees with the old one on the rows `< N`. -/
theorem gL_stepTab_agree (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K) :
    ∀ i k, k < i → i < N → gL_stepTab a N ν g m' x i k = a i k := by
  sorry

/-- The nodes of the old stages do not change. -/
theorem gL_nodes_stepTab_old (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K) {i : ℕ} (hi : i < N) :
    RK.nodes (gL_stepTab a N ν g m' x) i = RK.nodes a i := by
  sorry

/-- The row of the new stage: entry `z` at `N`, entries `-m'_i/(c_i - x)` at the old stages. -/
theorem gL_stepRow_apply (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (m' : ℕ →₀ K) (x : K) (hm : ∀ i ∈ m'.support, i < N)
    (i : ℕ) :
    gL_stepRow a N ν m' x i =
      if i = N then gL_stepZ a ν m' x else -(m' i * (RK.nodes a i - x)⁻¹) := by
  sorry

end Generic

/-! ## The linear sense (PROOF step 1, first bullet; LOWER Section 1 with `z = 𝟙`) -/

/-- `r` has order `j` and functional `ν` in the linear sense: `r w(A,C)𝟙 = ν(w(J,t)1)` for all words `|w| ≤ j`. -/
def gL_LinRow (a : RK.Tab K) (r : ℕ →₀ K) (j : ℕ) (ν : Fnl K) : Prop :=
  ∀ w : RK.Word, w.length ≤ j → gL_pair r (RK.act a w (fun _ => 1)) = ν (RK.wpoly w 1)

theorem gL_lin_zero (a : RK.Tab K) (j : ℕ) : gL_LinRow a 0 j 0 := by
  sorry

theorem gL_lin_add {a : RK.Tab K} {r r' : ℕ →₀ K} {j : ℕ} {ν ν' : Fnl K}
    (h : gL_LinRow a r j ν) (h' : gL_LinRow a r' j ν') : gL_LinRow a (r + r') j (ν + ν') := by
  sorry

theorem gL_lin_smul {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K} (c : K)
    (h : gL_LinRow a r j ν) : gL_LinRow a (c • r) j (c • ν) := by
  sorry

theorem gL_lin_mono {a : RK.Tab K} {r : ℕ →₀ K} {j j' : ℕ} {ν : Fnl K} (hj : j' ≤ j)
    (h : gL_LinRow a r j ν) : gL_LinRow a r j' ν := by
  sorry

/-- `w(J,t)1` has degree `≤ |w|`. -/
theorem gL_natDegree_wpoly_le (w : RK.Word) : (RK.wpoly w (1 : K[X])).natDegree ≤ w.length := by
  sorry

theorem gL_lin_congr_fn {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν ν' : Fnl K}
    (hν : ∀ f : K[X], f.natDegree ≤ j → ν f = ν' f) (h : gL_LinRow a r j ν) : gL_LinRow a r j ν' := by
  sorry

theorem gL_lin_delta (a : RK.Tab K) (j : ℕ) : gL_LinRow a (Finsupp.single 0 1) j (gL_evalFn 0) := by
  sorry

theorem gL_lin_pair_one {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K} (h : gL_LinRow a r j ν) :
    gL_pair r (fun _ => 1) = ν 1 := by
  sorry

theorem gL_lin_congr_tab {a a' : RK.Tab K} {N : ℕ} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K}
    (ha : ∀ i k, k < i → i < N → a' i k = a i k) (hr : ∀ i ∈ r.support, i < N)
    (h : gL_LinRow a r j ν) : gL_LinRow a' r j ν := by
  sorry

/-- LOWER Lemma 1, scaled to `z = 1` (PROOF step 2, linear sense). -/
theorem gL_lin_add_stage {a : RK.Tab K} {N j : ℕ} {ν : Fnl K} {x : K} {g m' : ℕ →₀ K}
    (hj : 1 ≤ j) (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (hgr : gL_LinRow a g (j - 1) (gL_jFn ν)) (hmr : gL_LinRow a m' (j - 1) (gL_shiftFn ν x))
    (hz : gL_stepZ a ν m' x ≠ 0) :
    gL_LinRow (gL_stepTab a N ν g m' x) (gL_stepRow a N ν m' x) j ν := by
  sorry

/-- The linear sense as a `RowNotion` (accuracy and fit are trivial). -/
def gL_linNotion : RowNotion K where
  IsRow := gL_LinRow
  Acc := fun _ _ _ => True
  Fits := fun _ _ => True
  fits_mono := fun _ _ => trivial
  zero := gL_lin_zero
  add := gL_lin_add
  smul := gL_lin_smul
  mono := gL_lin_mono
  congr_fn := gL_lin_congr_fn
  delta := gL_lin_delta
  pair_one := gL_lin_pair_one
  congr_tab := gL_lin_congr_tab
  acc_congr := fun _ _ _ => trivial
  add_stage := fun hj _ _ hg hm hx _ hgr hmr hz => ⟨gL_lin_add_stage hj hg hm hx hgr hmr hz, trivial⟩

end RKGen

end
