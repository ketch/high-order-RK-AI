import RKGen.Lemma3
import RKGen.PipeIndex

/-!
# One layer, one free stage, the surplus null row (part bpL)

Source: `realization/nonlinear/PROOF.md` (PROOF), step 3 (lines 43–59) and step 3' (line 62); ORDINARY =
`realization/quadratic/construct/ORDINARY.md` (free stages, lines 10–19). Blueprint:
`lean/notes/gen/linear_blueprint.md`, Sections 4.2–4.6.

* `FrontA`, `FrontB`, `FrontC`: hypotheses (a), (b), (c) of PROOF step 3 on a stage set `S`.
* `gL_layerRec`: the rows `r_u` and numbers `z_u` of a layer as functions of the start row `ρ` (PROOF line 55);
  `gL_layer_slope`: `z_u(ρ + θ ε) = z_u(ρ) - θ φ(x_u)/∏_{v<u}(x_u - x_v)`.
* `gL_layer`: adding one layer (stages `f+1..n` with functionals `ψ p_i`), with all `z_u ≠ 0`.
* `gL_free_stage`: a free stage of order `f` (PROOF line 52; ORDINARY "Free stages").
* `gL_surplus`: a null row from more than `f + 1` triangular rows (PROOF step 3').
-/

open Polynomial Finset

noncomputable section

namespace RKGen

variable {K : Type*} [Field K]

/-! ## Hypotheses (a), (b), (c) of PROOF step 3 -/

/-- (a): every functional on `P_q` belongs to a row of order `q` on `S`. -/
def FrontA (R : RowNotion K) (a : RK.Tab K) (S : Finset ℕ) (q : ℕ) : Prop :=
  ∀ ν : Fnl K, ∃ r : ℕ →₀ K, r.support ⊆ S ∧ R.IsRow a r q ν

/-- (b): for every stage `v ∈ S` some row of order `q` on `S` is nonzero at `v`. -/
def FrontB (R : RowNotion K) (a : RK.Tab K) (S : Finset ℕ) (q : ℕ) : Prop :=
  ∀ v ∈ S, ∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ S ∧ R.IsRow a r q ν ∧ r v ≠ 0

/-- (c): there is a row `ε ≠ 0` of order `q` on `S` with functional 0 (a null row). -/
def FrontC (R : RowNotion K) (a : RK.Tab K) (S : Finset ℕ) (q : ℕ) : Prop :=
  ∃ ε : ℕ →₀ K, ε ≠ 0 ∧ ε.support ⊆ S ∧ R.IsRow a ε q 0

/-! ## Polynomial and linear-algebra tools -/

/-- `p_i = ∏_{i < u ≤ n} (t - x_u)` (PROOF line 46). -/
def gL_layerPoly (x : ℕ → K) (i n : ℕ) : K[X] := ∏ u ∈ Ioc i n, (X - C (x u))

theorem gL_layerPoly_monic (x : ℕ → K) (i n : ℕ) : (gL_layerPoly x i n).Monic := by
  sorry

theorem gL_layerPoly_natDegree (x : ℕ → K) (i n : ℕ) : (gL_layerPoly x i n).natDegree = n - i := by
  sorry

/-- `p_{i-1} = p_i (t - x_i)` for `i ≤ n`. -/
theorem gL_layerPoly_pred (x : ℕ → K) {i n : ℕ} (hi : 1 ≤ i) (hin : i ≤ n) :
    gL_layerPoly x (i - 1) n = gL_layerPoly x i n * (X - C (x i)) := by
  sorry

/-- `p J = Σ_{u ≥ 0} J^{1+u} p^{(u)}` as operators (PROOF line 49; LOWER line 58). -/
theorem gL_mul_polyJ [CharZero K] (p f : K[X]) :
    p * RK.polyJ f = ∑ u ∈ range (p.natDegree + 1), (RK.polyJ ^ (u + 1)) (derivative^[u] p * f) := by
  sorry

/-- Monic polynomials of each degree `0..D` span `P_D`. -/
theorem gL_monic_combo (P : ℕ → K[X]) (D : ℕ) (hP : ∀ d ≤ D, (P d).Monic ∧ (P d).natDegree = d)
    (a : K[X]) (ha : a.natDegree ≤ D) : ∃ c : ℕ → K, a = ∑ d ∈ range (D + 1), C (c d) * P d := by
  sorry

/-- Rows with "top" stages: distinct tops, nonzero at the top, zero above it ⇒ linearly independent. -/
theorem gL_linIndep_of_top {ι : Type*} (v : ι → ℕ →₀ K) (t : ι → ℕ) (ht : Function.Injective t)
    (hne : ∀ k, v k (t k) ≠ 0) (hle : ∀ k, ∀ i ∈ (v k).support, i ≤ t k) : LinearIndependent K v := by
  sorry

/-- `φ(y) = ε (C - y)⁻¹ 𝟙 = Σ_i ε_i/(c_i - y)` (PROOF line 55). -/
def gL_phi (c : ℕ → K) (ε : ℕ →₀ K) (y : K) : K := gL_pair (gL_scale ε (fun i => (c i - y)⁻¹)) (fun _ => 1)

/-- `φ` is not the zero function when `ε ≠ 0` and the nodes on its support are distinct: it vanishes at only
finitely many points. -/
theorem gL_phi_ne_zero_cofinite (c : ℕ → K) (ε : ℕ →₀ K) (hε : ε ≠ 0) (hinj : Set.InjOn c ↑ε.support) :
    ∃ B : Finset K, ∀ y ∉ B, gL_phi c ε y ≠ 0 := by
  sorry

/-- In an infinite field, an affine function with nonzero slope has one zero: all `θ` outside a finite set make
finitely many such functions nonzero at once. -/
theorem gL_exists_avoid_affine [Infinite K] (s : Finset ℕ) (z0 z1 : ℕ → K) (h1 : ∀ u ∈ s, z1 u ≠ 0)
    (B : Finset K) : ∃ θ : K, θ ∉ B ∧ ∀ u ∈ s, z0 u + θ * z1 u ≠ 0 := by
  sorry

/-- A generic combination `Σ_k θ^k R_k` of rows that cover a finite set of stages is nonzero on all of it. -/
theorem gL_exists_generic_combo [Infinite K] {ι : Type*} (s : Finset ι) (R : ι → ℕ →₀ K) (T : Finset ℕ)
    (hcov : ∀ v ∈ T, ∃ k ∈ s, R k v ≠ 0) :
    ∃ c : ι → K, ∀ v ∈ T, (∑ k ∈ s, c k • R k) v ≠ 0 := by
  sorry

/-! ## The rows of a layer as functions of the start row -/

/-- PROOF line 55: `r_0 = ρ`, `z_{u+1} = P_{u+1} - r_u (C - x_{u+1})⁻¹ 𝟙`,
`r_{u+1} = z_{u+1} δ_{s0+u} + r_u (C - x_{u+1})⁻¹`. Relative labels `u = 1, …` (PROOF's `f_{n-1} + u`); stage
`s0 + u - 1`; `P u = ψ_n(p_u)`; `c` the nodes (with `c (s0 + u - 1) = x u`). Returns `(r_u, z_u)`. -/
def gL_layerRec (c : ℕ → K) (P x : ℕ → K) (s0 : ℕ) (ρ : ℕ →₀ K) : ℕ → (ℕ →₀ K) × K
  | 0 => (ρ, 0)
  | u + 1 =>
    let rr := gL_scale (gL_layerRec c P x s0 ρ u).1 (fun i => (c i - x (u + 1))⁻¹)
    let z := P (u + 1) - gL_pair rr (fun _ => 1)
    (z • Finsupp.single (s0 + u) 1 + rr, z)

/-- **The θ-slope** (PROOF line 55–56): `z_u(ρ + θ ε) = z_u(ρ) - θ φ(x_u)/∏_{1 ≤ v < u}(x_u - x_v)`. -/
theorem gL_layer_slope (c : ℕ → K) (P x : ℕ → K) (s0 k : ℕ) (ρ ε : ℕ →₀ K) (θ : K)
    (hc : ∀ v < k, c (s0 + v) = x (v + 1)) (hε : ∀ i ∈ ε.support, i < s0)
    (hxε : ∀ u, 1 ≤ u → u ≤ k → ∀ i ∈ ε.support, c i ≠ x u)
    (hxx : ∀ u v, 1 ≤ u → u ≤ k → 1 ≤ v → v ≤ k → x u = x v → u = v)
    (u : ℕ) (hu1 : 1 ≤ u) (huk : u ≤ k) :
    (gL_layerRec c P x s0 (ρ + θ • ε) u).2 =
      (gL_layerRec c P x s0 ρ u).2 - θ * (gL_phi c ε (x u) / ∏ v ∈ Ico 1 u, (x u - x v)) := by
  sorry

/-! ## Adding a layer (PROOF step 3, "For n = q+1, …, h' add layer n", and "z ≠ 0 in layer n") -/

/-- **One layer.** On a system whose front is `f` on `S` (FrontA), with a null row at `f` if `f ≥ 1` (FrontC) and
`ψ(t) ≠ 0` if `f = 0` (then the start row is `ψ(t - x_1) δ_0`, so `0 ∈ S` is needed), add the stages `f+1, …, n` (global stages `M, …, M + n - f - 1`) with new distinct nodes
`x_u` outside `Avoid`, orders `min(u, K')` and functionals `ψ p_u`, `p_u = ∏_{u < v ≤ n}(t - x_v)`. The rows `g`
for the functionals `ψ p_i J`, `i ≥ f + 2`, are supplied by `hg` (from the earlier layers, PROOF line 49). -/
theorem gL_layer [CharZero K] (R : RowNotion K) {a : RK.Tab K} {M f n K' L : ℕ} {S : Finset ℕ}
    (ψ : Fnl K) (Avoid : Finset K)
    (hS0 : 0 ∈ S) (hSM : ∀ i ∈ S, i < M) (hinj : Set.InjOn (RK.nodes a) ↑S) (hacc : ∀ i ∈ S, R.Acc a i L)
    (hfn : f < n) (hfK : f < K') (hLf : L ≤ f) (hfit : R.Fits K' L)
    (hA : FrontA R a S f) (hC : 1 ≤ f → FrontC R a S f) (h0 : f = 0 → n = 1 ∧ ψ X ≠ 0)
    (hg : ∀ x : ℕ → K, ∀ i, f + 1 < i → i ≤ n → ∃ g : ℕ →₀ K, g.support ⊆ S ∧
      R.IsRow a g (min i K' - 1) (gL_jFn (gL_mulFn ψ (gL_layerPoly x i n)))) :
    ∃ (a' : RK.Tab K) (x : ℕ → K) (r : ℕ → ℕ →₀ K),
      (∀ i k, k < i → i < M → a' i k = a i k) ∧
      (∀ u, f < u → u ≤ n → RK.nodes a' (M + (u - f - 1)) = x u) ∧
      Set.InjOn (RK.nodes a') ↑(S ∪ Ico M (M + (n - f))) ∧
      (∀ u, f < u → u ≤ n → x u ∉ Avoid) ∧
      (∀ i ∈ Ico M (M + (n - f)), R.Acc a' i L) ∧
      (∀ u, f < u → u ≤ n →
        (r u).support ⊆ S ∪ Ico M (M + (u - f)) ∧
        R.IsRow a' (r u) (min u K') (gL_mulFn ψ (gL_layerPoly x u n)) ∧
        (∀ i ∈ Ico M (M + (u - f)), r u i ≠ 0)) := by
  sorry

/-! ## A free stage (PROOF line 52; ORDINARY lines 10–16) -/

/-- **Free stage of order `f`.** Given any row `m'` of order `f - 1` on `S` (for (b): a generic one; for step 3':
`m' = 0`), add one stage `M` with a new node outside `Avoid`. Its row `r` has order `f`, is nonzero at `M` and
exactly where `m'` is on `S`, and the difference with an older row of the same functional is a null row (c). -/
theorem gL_free_stage (R : RowNotion K) [Infinite K] {a : RK.Tab K} {M f L : ℕ} {S : Finset ℕ} (Avoid : Finset K)
    (hSM : ∀ i ∈ S, i < M) (hinj : Set.InjOn (RK.nodes a) ↑S) (hacc : ∀ i ∈ S, R.Acc a i L)
    (hf : 1 ≤ f) (hLf : L ≤ f) (hfit : R.Fits f L) (hA : FrontA R a S f)
    (m' : ℕ →₀ K) (μ : Fnl K) (hm' : m'.support ⊆ S) (hm'r : R.IsRow a m' (f - 1) μ) :
    ∃ a' : RK.Tab K,
      (∀ i k, k < i → i < M → a' i k = a i k) ∧
      RK.nodes a' M ∉ Avoid ∧ (∀ i ∈ S, RK.nodes a' M ≠ RK.nodes a i) ∧ R.Acc a' M L ∧
      (∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ insert M S ∧ R.IsRow a' r f ν ∧ r M ≠ 0 ∧
        ∀ i ∈ S, (r i ≠ 0 ↔ m' i ≠ 0)) ∧
      FrontC R a' (insert M S) f := by
  sorry

/-! ## The surplus null row (PROOF step 3') -/

/-- **Surplus.** If `δ_0` and `f + 1` further rows of order `f` on `S` have distinct "top" stages `≥ 1` (nonzero
there, zero above), some nonzero combination of them has functional 0 on `P_f`: (c) at `f`. -/
theorem gL_surplus (R : RowNotion K) {a : RK.Tab K} {S : Finset ℕ} {f : ℕ} {ι : Type*} [Fintype ι]
    (rows : ι → ℕ →₀ K) (fns : ι → Fnl K) (top : ι → ℕ) (hcard : f + 1 ≤ Fintype.card ι)
    (h0 : 0 ∈ S) (hrow : ∀ k, R.IsRow a (rows k) f (fns k)) (hsupp : ∀ k, (rows k).support ⊆ S)
    (htop : Function.Injective top) (htop1 : ∀ k, 1 ≤ top k) (hne : ∀ k, rows k (top k) ≠ 0)
    (hle : ∀ k, ∀ i ∈ (rows k).support, i ≤ top k) :
    FrontC R a S f := by
  sorry

end RKGen

end
