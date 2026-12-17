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

/-! ## Pairing API (part rows) -/

section PairAPI

theorem gR_pair_eq_lc (r : ℕ →₀ K) (v : ℕ → K) : gL_pair r v = Finsupp.linearCombination K v r := by
  simp only [gL_pair, Finsupp.linearCombination_apply, smul_eq_mul]

@[simp] theorem gR_pair_zero (v : ℕ → K) : gL_pair 0 v = 0 := by
  simp [gL_pair]

theorem gR_pair_add (r r' : ℕ →₀ K) (v : ℕ → K) : gL_pair (r + r') v = gL_pair r v + gL_pair r' v := by
  simp only [gR_pair_eq_lc, map_add]

theorem gR_pair_sub (r r' : ℕ →₀ K) (v : ℕ → K) : gL_pair (r - r') v = gL_pair r v - gL_pair r' v := by
  simp only [gR_pair_eq_lc, map_sub]

theorem gR_pair_neg (r : ℕ →₀ K) (v : ℕ → K) : gL_pair (-r) v = -gL_pair r v := by
  simp only [gR_pair_eq_lc, map_neg]

theorem gR_pair_smul (c : K) (r : ℕ →₀ K) (v : ℕ → K) : gL_pair (c • r) v = c * gL_pair r v := by
  simp only [gR_pair_eq_lc, map_smul, smul_eq_mul]

theorem gR_pair_single (i : ℕ) (c : K) (v : ℕ → K) : gL_pair (Finsupp.single i c) v = c * v i := by
  simp only [gR_pair_eq_lc, Finsupp.linearCombination_single, smul_eq_mul]

theorem gR_pair_sum {ι : Type*} (s : Finset ι) (r : ι → ℕ →₀ K) (v : ℕ → K) :
    gL_pair (∑ k ∈ s, r k) v = ∑ k ∈ s, gL_pair (r k) v := by
  simp only [gR_pair_eq_lc, map_sum]

theorem gR_pair_eq_sum {r : ℕ →₀ K} {S : Finset ℕ} (h : r.support ⊆ S) (v : ℕ → K) :
    gL_pair r v = ∑ i ∈ S, r i * v i := by
  unfold gL_pair
  exact Finsupp.sum_of_support_subset r h _ (fun i _ => zero_mul _)

theorem gR_pair_congr {r : ℕ →₀ K} {v v' : ℕ → K} (h : ∀ i ∈ r.support, v i = v' i) :
    gL_pair r v = gL_pair r v' := by
  unfold gL_pair
  exact Finsupp.sum_congr (fun i hi => by rw [h i hi])

theorem gR_pair_add_right (r : ℕ →₀ K) (v v' : ℕ → K) :
    gL_pair r (fun i => v i + v' i) = gL_pair r v + gL_pair r v' := by
  rw [gR_pair_eq_sum (subset_refl _), gR_pair_eq_sum (subset_refl _), gR_pair_eq_sum (subset_refl _),
    ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => mul_add _ _ _

theorem gR_pair_smul_right (r : ℕ →₀ K) (c : K) (v : ℕ → K) :
    gL_pair r (fun i => c * v i) = c * gL_pair r v := by
  rw [gR_pair_eq_sum (subset_refl _), gR_pair_eq_sum (subset_refl _), Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by ring

@[simp] theorem gR_scale_apply (r : ℕ →₀ K) (w : ℕ → K) (i : ℕ) : gL_scale r w i = r i * w i := by
  simp only [gL_scale, Finsupp.onFinset_apply]

theorem gR_scale_support (r : ℕ →₀ K) (w : ℕ → K) : (gL_scale r w).support ⊆ r.support :=
  Finsupp.support_onFinset_subset

theorem gR_pair_scale (r : ℕ →₀ K) (w v : ℕ → K) :
    gL_pair (gL_scale r w) v = gL_pair r (fun i => w i * v i) := by
  rw [gR_pair_eq_sum (gR_scale_support r w), gR_pair_eq_sum (subset_refl _)]
  exact Finset.sum_congr rfl fun i _ => by rw [gR_scale_apply, mul_assoc]

theorem gR_tabRow_apply (a : RK.Tab K) (i j : ℕ) : gL_tabRow a i j = if j < i then a i j else 0 := by
  simp [gL_tabRow, Finsupp.finsetSum_apply, Finsupp.single_apply]

theorem gR_pair_tabRow (a : RK.Tab K) (i : ℕ) (v : ℕ → K) : gL_pair (gL_tabRow a i) v = RK.mulA a v i := by
  rw [gL_tabRow, gR_pair_sum]
  simp only [gR_pair_single, RK.mulA]

/-- `(rA) v = r (A v)`. -/
theorem gR_pair_rowA (a : RK.Tab K) (r : ℕ →₀ K) (v : ℕ → K) :
    gL_pair (gL_rowA a r) v = gL_pair r (RK.mulA a v) := by
  unfold gL_rowA
  rw [gR_pair_eq_lc, map_finsuppSum]
  simp only [map_smul, smul_eq_mul, ← gR_pair_eq_lc, gR_pair_tabRow]
  rfl

/-- A row vanishing at all `k ≥ N` is supported below `N`. -/
theorem gR_supp_lt {f : ℕ →₀ K} {N : ℕ} (h : ∀ k, N ≤ k → f k = 0) : ∀ i ∈ f.support, i < N := by
  intro i hi
  by_contra hc
  exact (Finsupp.mem_support_iff.1 hi) (h i (not_lt.1 hc))

theorem gR_rowA_apply (a : RK.Tab K) (r : ℕ →₀ K) (k : ℕ) :
    gL_rowA a r k = gL_pair r (fun i => if k < i then a i k else 0) := by
  unfold gL_rowA gL_pair
  rw [Finsupp.sum_apply]
  refine Finsupp.sum_congr fun i _ => ?_
  rw [Finsupp.smul_apply, gR_tabRow_apply, smul_eq_mul]

/-- `rA` is supported below `N` if `r` is. -/
theorem gR_rowA_supp (a : RK.Tab K) {r : ℕ →₀ K} {N : ℕ} (hr : ∀ i ∈ r.support, i < N) :
    ∀ i ∈ (gL_rowA a r).support, i < N := by
  refine gR_supp_lt fun k hk => ?_
  rw [gR_rowA_apply]
  rw [gR_pair_congr (v' := fun _ => (0 : K)) (fun i hi => by
    have := hr i hi
    simp only [ite_eq_right_iff]
    intro h
    omega)]
  rw [gR_pair_eq_sum (subset_refl _)]
  simp

theorem gR_resolv_apply (a : RK.Tab K) (m' : ℕ →₀ K) (x : K) (i : ℕ) :
    gL_resolv a m' x i = m' i * (RK.nodes a i - x)⁻¹ := gR_scale_apply _ _ _

theorem gR_resolv_supp (a : RK.Tab K) {m' : ℕ →₀ K} (x : K) {N : ℕ} (hm : ∀ i ∈ m'.support, i < N) :
    ∀ i ∈ (gL_resolv a m' x).support, i < N :=
  fun i hi => hm i (gR_scale_support _ _ hi)

/-- `m (c v) = m' v + x · m v` for `m = m'(C - x)⁻¹`, if `x ≠ c_i` on the support of `m'`. -/
theorem gR_pair_resolv_mulC (a : RK.Tab K) (m' : ℕ →₀ K) (x : K) (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (v : ℕ → K) :
    gL_pair (gL_resolv a m' x) (fun i => RK.nodes a i * v i) =
      gL_pair m' v + x * gL_pair (gL_resolv a m' x) v := by
  unfold gL_resolv
  rw [gR_pair_scale, gR_pair_scale, ← gR_pair_smul_right, ← gR_pair_add_right]
  refine gR_pair_congr fun i hi => ?_
  have h : RK.nodes a i - x ≠ 0 := sub_ne_zero.2 (hx i hi)
  field_simp
  ring

/-- Column `A v` at the new stage: `z⁻¹ (g v + m (A v))`. -/
theorem gR_mulA_stepTab_new (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K)
    (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N) (v : ℕ → K) :
    RK.mulA (gL_stepTab a N ν g m' x) v N =
      (gL_stepZ a ν m' x)⁻¹ * (gL_pair g v + gL_pair (gL_resolv a m' x) (RK.mulA a v)) := by
  have hsupp : (((gL_stepZ a ν m' x)⁻¹ • (g + gL_rowA a (gL_resolv a m' x))) : ℕ →₀ K).support ⊆ range N := by
    intro i hi
    rw [mem_range]
    refine gR_supp_lt (f := ((gL_stepZ a ν m' x)⁻¹ • (g + gL_rowA a (gL_resolv a m' x)))) (fun k hk => ?_) i hi
    have h1 : g k = 0 := by
      by_contra h
      exact absurd (hg k (Finsupp.mem_support_iff.2 h)) (not_lt.2 hk)
    have h2 : gL_rowA a (gL_resolv a m' x) k = 0 := by
      by_contra h
      exact absurd (gR_rowA_supp a (gR_resolv_supp a x hm) k (Finsupp.mem_support_iff.2 h)) (not_lt.2 hk)
    simp [h1, h2]
  have hrow : ∀ k, gL_stepTab a N ν g m' x N k =
      ((gL_stepZ a ν m' x)⁻¹ • (g + gL_rowA a (gL_resolv a m' x)) : ℕ →₀ K) k := fun k => by simp [gL_stepTab, gL_extend]
  simp only [RK.mulA, hrow]
  rw [← gR_pair_eq_sum hsupp, gR_pair_smul, gR_pair_add, gR_pair_rowA]

theorem gR_polyJ_one : RK.polyJ (1 : K[X]) = X := by
  simpa using RK.polyJ_X_pow (K := K) 0

/-- `gL_nodes_stepTab` from the two order-0 conditions only. -/
theorem gR_nodes_stepTab {a : RK.Tab K} {N : ℕ} {ν : Fnl K} {x : K} {g m' : ℕ →₀ K}
    (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (hgr : gL_pair g (fun _ => 1) = gL_jFn ν 1) (hmr : gL_pair m' (fun _ => 1) = gL_shiftFn ν x 1)
    (hz : gL_stepZ a ν m' x ≠ 0) :
    RK.nodes (gL_stepTab a N ν g m' x) N = x := by
  have h1 : RK.nodes (gL_stepTab a N ν g m' x) N = (gL_stepZ a ν m' x)⁻¹ *
      (gL_pair g (fun _ => 1) + gL_pair (gL_resolv a m' x) (RK.nodes a)) :=
    gR_mulA_stepTab_new a N ν g m' x hg hm _
  have h2 : gL_pair (gL_resolv a m' x) (RK.nodes a) =
      gL_pair m' (fun _ => 1) + x * gL_pair (gL_resolv a m' x) (fun _ => 1) := by
    rw [← gR_pair_resolv_mulC a m' x hx]
    exact gR_pair_congr fun i _ => (mul_one _).symm
  have hg1 : gL_pair g (fun _ => 1) = ν X := by
    rw [hgr]
    simp only [gL_jFn, LinearMap.comp_apply, gR_polyJ_one]
  have hm1 : gL_pair m' (fun _ => 1) = -ν X + x * ν 1 := by
    rw [hmr]
    simp only [gL_shiftFn, gL_mulFn, LinearMap.neg_apply, LinearMap.comp_apply, LinearMap.mulLeft_apply,
      mul_one, map_sub]
    rw [← mul_one (C x), ← smul_eq_C_mul, map_smul, smul_eq_mul]
    ring
  have key : gL_pair g (fun _ => 1) + gL_pair (gL_resolv a m' x) (RK.nodes a) = x * gL_stepZ a ν m' x := by
    rw [h2, hg1, hm1, gL_stepZ]
    ring
  rw [h1, key, mul_comm x, ← mul_assoc, inv_mul_cancel₀ hz, one_mul]

end PairAPI

/-! ## Generic consequences of the interface -/

section Generic

variable (R : RowNotion K)

/-- Finite sums of rows. -/
theorem gL_row_sum {ι : Type*} (s : Finset ι) {a : RK.Tab K} {j : ℕ} (r : ι → ℕ →₀ K) (ν : ι → Fnl K)
    (h : ∀ k ∈ s, R.IsRow a (r k) j (ν k)) : R.IsRow a (∑ k ∈ s, r k) j (∑ k ∈ s, ν k) := by
  classical
  revert h
  refine Finset.induction_on s (fun _ => by simpa using R.zero a j) ?_
  intro k s hk ih h
  rw [Finset.sum_insert hk, Finset.sum_insert hk]
  exact R.add (h k (Finset.mem_insert_self k s)) (ih fun k' hk' => h k' (Finset.mem_insert_of_mem hk'))

/-- The node of the new stage is `x` (PROOF step 2: `g𝟙 + mc = ν(t) + x m𝟙 + m'𝟙 = xz`). -/
theorem gL_nodes_stepTab {a : RK.Tab K} {N j : ℕ} {ν : Fnl K} {x : K} {g m' : ℕ →₀ K}
    (hj : 1 ≤ j) (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (hgr : R.IsRow a g (j - 1) (gL_jFn ν)) (hmr : R.IsRow a m' (j - 1) (gL_shiftFn ν x))
    (hz : gL_stepZ a ν m' x ≠ 0) :
    RK.nodes (gL_stepTab a N ν g m' x) N = x :=
  gR_nodes_stepTab hg hm hx (R.pair_one hgr) (R.pair_one hmr) hz

/-- The new tableau agrees with the old one on the rows `< N`. -/
theorem gL_stepTab_agree (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K) :
    ∀ i k, k < i → i < N → gL_stepTab a N ν g m' x i k = a i k := by
  intro i k _ hi
  simp [gL_stepTab, gL_extend, hi.ne]

/-- The nodes of the old stages do not change. -/
theorem gL_nodes_stepTab_old (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K) {i : ℕ} (hi : i < N) :
    RK.nodes (gL_stepTab a N ν g m' x) i = RK.nodes a i := by
  simp [RK.nodes, RK.mulA, gL_stepTab, gL_extend, hi.ne]

/-- The row of the new stage: entry `z` at `N`, entries `-m'_i/(c_i - x)` at the old stages. -/
theorem gL_stepRow_apply (a : RK.Tab K) (N : ℕ) (ν : Fnl K) (m' : ℕ →₀ K) (x : K) (hm : ∀ i ∈ m'.support, i < N)
    (i : ℕ) :
    gL_stepRow a N ν m' x i =
      if i = N then gL_stepZ a ν m' x else -(m' i * (RK.nodes a i - x)⁻¹) := by
  have hN : m' N = 0 := by
    by_contra h
    exact lt_irrefl N (hm N (Finsupp.mem_support_iff.2 h))
  by_cases h : i = N
  · subst h
    simp [gL_stepRow, gR_resolv_apply, hN]
  · simp [gL_stepRow, gR_resolv_apply, h]

end Generic

/-! ## The linear sense (PROOF step 1, first bullet; LOWER Section 1 with `z = 𝟙`) -/

/-- `r` has order `j` and functional `ν` in the linear sense: `r w(A,C)𝟙 = ν(w(J,t)1)` for all words `|w| ≤ j`. -/
def gL_LinRow (a : RK.Tab K) (r : ℕ →₀ K) (j : ℕ) (ν : Fnl K) : Prop :=
  ∀ w : RK.Word, w.length ≤ j → gL_pair r (RK.act a w (fun _ => 1)) = ν (RK.wpoly w 1)

theorem gL_lin_zero (a : RK.Tab K) (j : ℕ) : gL_LinRow a 0 j 0 := by
  intro w _
  simp

theorem gL_lin_add {a : RK.Tab K} {r r' : ℕ →₀ K} {j : ℕ} {ν ν' : Fnl K}
    (h : gL_LinRow a r j ν) (h' : gL_LinRow a r' j ν') : gL_LinRow a (r + r') j (ν + ν') := by
  intro w hw
  rw [gR_pair_add, h w hw, h' w hw, LinearMap.add_apply]

theorem gL_lin_smul {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K} (c : K)
    (h : gL_LinRow a r j ν) : gL_LinRow a (c • r) j (c • ν) := by
  intro w hw
  rw [gR_pair_smul, h w hw, LinearMap.smul_apply, smul_eq_mul]

theorem gL_lin_mono {a : RK.Tab K} {r : ℕ →₀ K} {j j' : ℕ} {ν : Fnl K} (hj : j' ≤ j)
    (h : gL_LinRow a r j ν) : gL_LinRow a r j' ν :=
  fun w hw => h w (hw.trans hj)

theorem gR_natDegree_polyJ_le (f : K[X]) : (RK.polyJ f).natDegree ≤ f.natDegree + 1 := by
  conv_lhs => rw [f.as_sum_range_C_mul_X_pow]
  rw [map_sum]
  refine Polynomial.natDegree_sum_le_of_forall_le _ _ fun i hi => ?_
  have hi' : i ≤ f.natDegree := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
  rw [← smul_eq_C_mul, map_smul, RK.polyJ_X_pow]
  exact (natDegree_smul_le _ _).trans ((natDegree_C_mul_X_pow_le _ _).trans (by omega))

theorem gR_polyJ_eval_zero (f : K[X]) : (RK.polyJ f).eval 0 = 0 := by
  induction f using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, eval_add, hp, hq, add_zero]
  | monomial k c => rw [RK.polyJ_monomial, eval_monomial, zero_pow (Nat.succ_ne_zero k), mul_zero]

/-- `w(J,t)1` has degree `≤ |w|`. -/
theorem gL_natDegree_wpoly_le (w : RK.Word) : (RK.wpoly w (1 : K[X])).natDegree ≤ w.length := by
  induction w with
  | nil => simp [RK.wpoly]
  | cons l w ih =>
    cases l with
    | A =>
      show (RK.polyJ (RK.wpoly w 1)).natDegree ≤ w.length + 1
      exact (gR_natDegree_polyJ_le _).trans (by omega)
    | C =>
      show (X * RK.wpoly w 1).natDegree ≤ w.length + 1
      have hX : (X : K[X]).natDegree ≤ 1 := natDegree_X_le
      exact natDegree_mul_le.trans (by omega)

theorem gL_lin_congr_fn {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν ν' : Fnl K}
    (hν : ∀ f : K[X], f.natDegree ≤ j → ν f = ν' f) (h : gL_LinRow a r j ν) : gL_LinRow a r j ν' := by
  intro w hw
  rw [h w hw, hν _ ((gL_natDegree_wpoly_le w).trans hw)]

theorem gL_lin_delta (a : RK.Tab K) (j : ℕ) : gL_LinRow a (Finsupp.single 0 1) j (gL_evalFn 0) := by
  intro w _
  rw [gR_pair_single, one_mul]
  cases w with
  | nil => simp [RK.act, RK.wpoly, gL_evalFn]
  | cons l w =>
    cases l with
    | A =>
      show RK.mulA a _ 0 = Polynomial.leval 0 (RK.polyJ (RK.wpoly w 1))
      simp [RK.mulA, gR_polyJ_eval_zero]
    | C =>
      show RK.nodes a 0 * _ = Polynomial.leval 0 (X * RK.wpoly w 1)
      simp [RK.nodes, RK.mulA]

theorem gL_lin_pair_one {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K} (h : gL_LinRow a r j ν) :
    gL_pair r (fun _ => 1) = ν 1 :=
  h [] (Nat.zero_le _)

theorem gL_lin_congr_tab {a a' : RK.Tab K} {N : ℕ} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K}
    (ha : ∀ i k, k < i → i < N → a' i k = a i k) (hr : ∀ i ∈ r.support, i < N)
    (h : gL_LinRow a r j ν) : gL_LinRow a' r j ν := by
  intro w hw
  rw [← h w hw]
  exact gR_pair_congr fun i hi =>
    RK.act_congr (s := N) (fun i k hk hi => ha i k hk hi) w (fun _ _ => rfl) i (hr i hi)

/-- LOWER Lemma 1, scaled to `z = 1` (PROOF step 2, linear sense). -/
theorem gL_lin_add_stage {a : RK.Tab K} {N j : ℕ} {ν : Fnl K} {x : K} {g m' : ℕ →₀ K}
    (hj : 1 ≤ j) (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (hgr : gL_LinRow a g (j - 1) (gL_jFn ν)) (hmr : gL_LinRow a m' (j - 1) (gL_shiftFn ν x))
    (hz : gL_stepZ a ν m' x ≠ 0) :
    gL_LinRow (gL_stepTab a N ν g m' x) (gL_stepRow a N ν m' x) j ν := by
  have hagree := gL_stepTab_agree a N ν g m' x
  have hmsupp : ∀ i ∈ (gL_resolv a m' x).support, i < N := gR_resolv_supp a x hm
  have hold : ∀ (w : RK.Word) (i : ℕ), i < N →
      RK.act (gL_stepTab a N ν g m' x) w (fun _ => 1) i = RK.act a w (fun _ => 1) i :=
    fun w i hi => RK.act_congr (fun i k hk hi => hagree i k hk hi) w (fun _ _ => rfl) i hi
  have hpr : ∀ v : ℕ → K, gL_pair (gL_stepRow a N ν m' x) v =
      gL_stepZ a ν m' x * v N - gL_pair (gL_resolv a m' x) v := by
    intro v
    simp only [gL_stepRow, gR_pair_sub, gR_pair_smul, gR_pair_single, one_mul]
  have hnode : RK.nodes (gL_stepTab a N ν g m' x) N = x :=
    gR_nodes_stepTab hg hm hx (gL_lin_pair_one hgr) (gL_lin_pair_one hmr) hz
  intro w
  induction w with
  | nil =>
    intro _
    rw [hpr]
    show gL_stepZ a ν m' x * 1 - gL_pair (gL_resolv a m' x) (fun _ => 1) = ν 1
    simp only [gL_stepZ]
    ring
  | cons l w ih =>
    intro hw
    simp only [List.length_cons] at hw
    cases l with
    | A =>
      show gL_pair _ (RK.mulA (gL_stepTab a N ν g m' x) (RK.act (gL_stepTab a N ν g m' x) w fun _ => 1)) =
        ν (RK.polyJ (RK.wpoly w 1))
      rw [hpr, gR_mulA_stepTab_new a N ν g m' x hg hm]
      have e1 : gL_pair (gL_resolv a m' x)
          (RK.mulA (gL_stepTab a N ν g m' x) (RK.act (gL_stepTab a N ν g m' x) w fun _ => 1)) =
          gL_pair (gL_resolv a m' x) (RK.mulA a (RK.act (gL_stepTab a N ν g m' x) w fun _ => 1)) :=
        gR_pair_congr fun i hi =>
          RK.mulA_congr (s := N) (fun i k hk hi => hagree i k hk hi) (fun _ _ => rfl) (hmsupp i hi)
      have e2 : gL_pair g (RK.act (gL_stepTab a N ν g m' x) w fun _ => 1) =
          gL_pair g (RK.act a w fun _ => 1) :=
        gR_pair_congr fun i hi => hold w i (hg i hi)
      rw [e1, e2, hgr w (by omega)]
      simp only [gL_jFn, LinearMap.comp_apply]
      rw [← mul_assoc, mul_inv_cancel₀ hz, one_mul]
      ring
    | C =>
      show gL_pair _ (fun i => RK.nodes (gL_stepTab a N ν g m' x) i *
          RK.act (gL_stepTab a N ν g m' x) w (fun _ => 1) i) = ν (X * RK.wpoly w 1)
      rw [hpr, hnode]
      have e1 : gL_pair (gL_resolv a m' x) (fun i => RK.nodes (gL_stepTab a N ν g m' x) i *
            RK.act (gL_stepTab a N ν g m' x) w (fun _ => 1) i) =
          gL_pair (gL_resolv a m' x) (fun i => RK.nodes a i *
            RK.act (gL_stepTab a N ν g m' x) w (fun _ => 1) i) :=
        gR_pair_congr fun i hi => by rw [gL_nodes_stepTab_old a N ν g m' x (hmsupp i hi)]
      rw [e1, gR_pair_resolv_mulC a m' x hx]
      have e2 : gL_pair m' (RK.act (gL_stepTab a N ν g m' x) w fun _ => 1) =
          gL_pair m' (RK.act a w fun _ => 1) :=
        gR_pair_congr fun i hi => hold w i (hm i hi)
      rw [e2, hmr w (by omega)]
      have ih' := ih (by omega)
      rw [hpr] at ih'
      have hs : gL_shiftFn ν x (RK.wpoly w 1) = -ν (X * RK.wpoly w 1) + x * ν (RK.wpoly w 1) := by
        simp only [gL_shiftFn, gL_mulFn, LinearMap.neg_apply, LinearMap.comp_apply, LinearMap.mulLeft_apply,
          sub_mul, map_sub]
        rw [← smul_eq_C_mul, map_smul, smul_eq_mul]
        ring
      rw [hs, ← ih']
      ring

/-- **R1, first lemma** (requested by part bpN): if `r` has order `j + 1` and functional `ν`, then `rA` has order
`j` and functional `ν ∘ J` (word `A :: w`). -/
theorem gL_LinRow_mulA {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K} (h : gL_LinRow a r (j + 1) ν) :
    gL_LinRow a (gL_rowA a r) j (gL_jFn ν) := by
  intro w hw
  rw [gR_pair_rowA]
  exact h (RK.Letter.A :: w) (by simp only [List.length_cons]; omega)

/-- **R1, second lemma** (requested by part bpN): if `r` has order `j + 1` and functional `ν`, then `r(I - C)` has
order `j` and functional `f ↦ ν((1 - t) f)` (words `w` and `C :: w`). -/
theorem gL_LinRow_mulIC {a : RK.Tab K} {r : ℕ →₀ K} {j : ℕ} {ν : Fnl K} (h : gL_LinRow a r (j + 1) ν) :
    gL_LinRow a (gL_scale r (fun i => 1 - RK.nodes a i)) j (gL_mulFn ν (1 - X)) := by
  intro w hw
  rw [gR_pair_scale]
  have h1 := h w (by omega)
  have h2 := h (RK.Letter.C :: w) (by simp only [List.length_cons]; omega)
  have e : (fun i => (1 - RK.nodes a i) * RK.act a w (fun _ => 1) i) =
      fun i => RK.act a w (fun _ => 1) i + (-1) * RK.act a (RK.Letter.C :: w) (fun _ => 1) i := by
    funext i
    simp only [RK.act, RK.mulC]
    ring
  rw [e, gR_pair_add_right, gR_pair_smul_right, h1, h2]
  simp only [gL_mulFn, LinearMap.comp_apply, LinearMap.mulLeft_apply, RK.wpoly, sub_mul, one_mul, map_sub]
  ring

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
