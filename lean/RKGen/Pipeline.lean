import RKGen.Layer

/-!
# The pipeline: PROOF steps 3 and 3', for any row notion (part bpL)

Source: `realization/nonlinear/PROOF.md` (PROOF), step 3 (lines 43–59) and step 3' (line 62); CONSTRUCT =
`realization/quadratic/construct/NOTES.md`, Theorem 1 (lines 43–52); ORDINARY (free stages, (N), (U), z ≠ 0).
Blueprint: `lean/notes/gen/linear_blueprint.md`, Section 4.

The two versions of PROOF are one theorem with a predicate `free` on the fronts: a free stage is added after the
layer at which the front reaches `f`, for every `q < f ≤ K'` with `free f`. The theorem needs a free stage at every
triangular front `q < f < K'` (`hfree`); at the other fronts `q < f < K'` the null row comes from the surplus.
* step 3' (`gL_pipeline_tri`): `free f := f < K' ∧ f triangular`, `Δ(q,K') + τ(q,K')` stages, conclusion (a);
* step 3 (`gL_pipeline_all`): `free f := True`, `Δ(q,K') + K' - q` stages, conclusions (a), (b), (c).

The functional is the explicit `gL_nu` of `RKGen/Lemma3.lean`; `ψ_n = ν J^{h'-n}`.
-/

open Polynomial Finset

noncomputable section

namespace RKGen

variable {K : Type*} [Field K]

/-- `ψ_n = ν J^{h'-n}` (PROOF line 45). -/
def gL_psi (h' n : ℕ) : Fnl K := gL_nu.comp (RK.polyJ ^ (h' - n))

/-- The number of stages the pipeline adds: `Δ(q, K')` in the layers, one per free front. -/
def gL_pipeCount (free : ℕ → Prop) [DecidablePred free] (q K' : ℕ) : ℕ :=
  Delta q K' + ((Ioc q K').filter free).card

/-- The number of stages added up to (and including) layer `n` and the free stage after it, if any. -/
def gL_countAfter (free : ℕ → Prop) [DecidablePred free] (q n : ℕ) : ℕ :=
  ∑ n' ∈ Ioc q n, (n' - gL_front q (n' - 1)) + ((Ioc q (gL_front q n)).filter free).card

/-- The global stage of label `k` of layer `n'`: layer `n'` starts after the stages counted up to layer `n' - 1`. -/
def gL_stageOf (free : ℕ → Prop) [DecidablePred free] (q N n' k : ℕ) : ℕ :=
  N + gL_countAfter free q (n' - 1) + (k - gL_front q (n' - 1) - 1)

theorem gL_countAfter_self (free : ℕ → Prop) [DecidablePred free] (q : ℕ) : gL_countAfter free q q = 0 := by
  sorry

theorem gL_countAfter_top (free : ℕ → Prop) [DecidablePred free] {q K' : ℕ} (hq : q < K') :
    gL_countAfter free q (gL_top K') = gL_pipeCount free q K' := by
  sorry

/-! ## The invariant after layer `n` -/

/-- The state after layer `n` (and the free stage after it, if any), starting from the tableau `a0` with stages
`< N`, the stage set `S` and the front `q`. The stages added are `N, …, N + gL_countAfter free q n - 1`.
`layers` is PROOF's bookkeeping (lines 49–50): layer `n'` provides the functionals `ψ_{n'} a`,
`deg a ≤ n' - k`, at order `min(k, K')`, for its labels `k`. -/
structure gL_Inv (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] (q K' L : ℕ) (Avoid : Finset K)
    (a0 : RK.Tab K) (N : ℕ) (S : Finset ℕ) (n : ℕ) (a : RK.Tab K) : Prop where
  agree : ∀ i k, k < i → i < N → a i k = a0 i k
  inj : Set.InjOn (RK.nodes a) ↑(S ∪ Ico N (N + gL_countAfter free q n))
  avoid : ∀ i ∈ Ico N (N + gL_countAfter free q n), RK.nodes a i ∉ Avoid
  acc : ∀ i ∈ S ∪ Ico N (N + gL_countAfter free q n), R.Acc a i L
  frontA : FrontA R a (S ∪ Ico N (N + gL_countAfter free q n)) (gL_front q n)
  layers : ∀ n' ∈ Ioc q n, ∀ k, gL_front q (n' - 1) < k → k ≤ n' → ∀ p : K[X], p.natDegree ≤ n' - k →
    ∃ r : ℕ →₀ K, r.support ⊆ S ∪ Ico N (N + gL_countAfter free q n) ∧
      R.IsRow a r (min k K') (gL_mulFn (gL_psi (gL_top K') n') p)
  /-- The rows of the stages of the layers, with their "top" stages (used by the surplus of step 3'): label `k` of
  layer `n'` is the stage `gL_stageOf free q N n' k`, and some row of order `min(k, K')` is nonzero there and zero
  above it. -/
  tops : ∀ n' ∈ Ioc q n, ∀ k, gL_front q (n' - 1) < k → k ≤ n' →
    ∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ S ∪ Ico N (N + gL_countAfter free q n) ∧
      R.IsRow a r (min k K') ν ∧ r (gL_stageOf free q N n' k) ≠ 0 ∧
      ∀ i ∈ r.support, i ≤ gL_stageOf free q N n' k
  frontC : 1 ≤ gL_front q n → (gL_front q n < K' ∨ free (gL_front q n)) →
    FrontC R a (S ∪ Ico N (N + gL_countAfter free q n)) (gL_front q n)
  frontB : (∀ f, q < f → f ≤ K' → free f) → FrontB R a0 S q →
    FrontB R a (S ∪ Ico N (N + gL_countAfter free q n)) (gL_front q n)

/-! ## Pieces of the step -/

/-- `ψ_{n-l} t^b` is `f ↦ ν(J^{h'-n+l}(t^b f))` (`ψ_n J^l = ψ_{n-l}`). -/
theorem gL_psi_X_pow [CharZero K] {h' n l : ℕ} (b : ℕ) (hl : l ≤ n) (hn : n ≤ h') (f : K[X]) :
    gL_mulFn (gL_psi h' (n - l)) (X ^ b) f = gL_nu ((RK.polyJ ^ ((h' - n) + l)) (X ^ b * f)) := by
  sorry

/-- `ψ_1(t) ≠ 0` (the case `q = 0`, layer 1, PROOF line 55). -/
theorem gL_psi_one_X [CharZero K] {h' : ℕ} (hh : 1 ≤ h') : gL_psi h' 1 (X : K[X]) ≠ 0 := by
  sorry

/-- **Claim for n** (PROOF line 50): if the front moves to `i` at layer `n`, the layers give rows of order `i` for
`ψ_n J^l t^b`, `l + b ≤ n - i`, and with `δ_0` they span `P_i^*` (Lemma 3, `gL_lemma3`). -/
theorem gL_claim_front [CharZero K] (R : RowNotion K) {a : RK.Tab K} {S : Finset ℕ} {h' n i : ℕ}
    (hS0 : 0 ∈ S) (hnh : n ≤ h') (hin : i ≤ n) (hT : i ≤ tri (n - i + 1))
    (hlay : ∀ l b, l + b ≤ n - i → ∃ r : ℕ →₀ K, r.support ⊆ S ∧
      R.IsRow a r i (gL_mulFn (gL_psi h' (n - l)) (X ^ b))) :
    FrontA R a S i := by
  sorry

/-- **The rows g** (PROOF line 49): for a label `i ≥ f_{n-1} + 2` of layer `n`, the functional `ψ_n p_i J` belongs to
a row of order `min(i, K') - 1` built from the layers `n' = n-1-u` (`p_i J = Σ_u J^{1+u} p_i^{(u)}`). -/
theorem gL_g_from_layers [CharZero K] (R : RowNotion K) {a : RK.Tab K} {S : Finset ℕ} {q K' n i : ℕ}
    (x : ℕ → K) (hqn : q < n) (hnh : n ≤ gL_top K') (hi : gL_front q (n - 1) + 1 < i) (hin : i ≤ n)
    (hlay : ∀ n' ∈ Ioc q (n - 1), ∀ k, gL_front q (n' - 1) < k → k ≤ n' → ∀ p : K[X], p.natDegree ≤ n' - k →
      ∃ r : ℕ →₀ K, r.support ⊆ S ∧ R.IsRow a r (min k K') (gL_mulFn (gL_psi (gL_top K') n') p)) :
    ∃ g : ℕ →₀ K, g.support ⊆ S ∧
      R.IsRow a g (min i K' - 1) (gL_jFn (gL_mulFn (gL_psi (gL_top K') n) (gL_layerPoly x i n))) := by
  sorry

/-- The rows of a new layer give the `layers` entry for it (monic `p_u` of every degree, `gL_monic_combo`). -/
theorem gL_layer_span (R : RowNotion K) {a : RK.Tab K} {S : Finset ℕ} {f n K' : ℕ} (ψ : Fnl K) (x : ℕ → K)
    (r : ℕ → ℕ →₀ K) (hr : ∀ u, f < u → u ≤ n → (r u).support ⊆ S ∧
      R.IsRow a (r u) (min u K') (gL_mulFn ψ (gL_layerPoly x u n))) :
    ∀ k, f < k → k ≤ n → ∀ p : K[X], p.natDegree ≤ n - k →
      ∃ r' : ℕ →₀ K, r'.support ⊆ S ∧ R.IsRow a r' (min k K') (gL_mulFn ψ p) := by
  sorry

/-- The invariant at the start (`n = q`, no stage added). -/
theorem gL_inv_base (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] {q K' L : ℕ} (Avoid : Finset K)
    {a0 : RK.Tab K} {N : ℕ} {S : Finset ℕ}
    (hinj : Set.InjOn (RK.nodes a0) ↑S) (hacc : ∀ i ∈ S, R.Acc a0 i L)
    (hA : FrontA R a0 S q) (hC : 1 ≤ q → FrontC R a0 S q) :
    gL_Inv R free q K' L Avoid a0 N S q a0 := by
  sorry

/-- **One step of the induction**: layer `n` (`gL_layer`), the claim for `n` (`gL_claim_front`), the free stage
(`gL_free_stage`) or the surplus null row (`gL_surplus`). -/
theorem gL_inv_step [CharZero K] (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] {q K' L : ℕ}
    (Avoid : Finset K) {a0 : RK.Tab K} {N : ℕ} {S : Finset ℕ}
    (hqK : q < K') (hfree : ∀ f, q < f → f < K' → gL_IsTri f → free f)
    (hS0 : 0 ∈ S) (hSN : ∀ i ∈ S, i < N) (hLq : L ≤ q) (hfit : R.Fits K' L)
    {n : ℕ} (hn : q < n) (hnh : n ≤ gL_top K') {a : RK.Tab K}
    (hI : gL_Inv R free q K' L Avoid a0 N S (n - 1) a) :
    ∃ a' : RK.Tab K, gL_Inv R free q K' L Avoid a0 N S n a' := by
  sorry

/-! ## The pipeline -/

/-- **Pipeline** (PROOF steps 3 and 3' in one statement). From the front `q` on `S` (hypotheses (a), and (c) if
`q ≥ 1`), with all stages of `S` accurate at level `L ≤ q` and rows of order `K'` fitting level `L`, add
`Δ(q, K') + #{q < f ≤ K' : free f}` stages `N, N+1, …` with distinct new nodes outside `Avoid`, such that (a) holds
with `K'`; (c) holds with `K'` if `free K'`; (b) holds with `K'` if every front is free and (b) holds with `q`. -/
theorem gL_pipeline [CharZero K] (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free]
    {a : RK.Tab K} {N q K' L : ℕ} {S : Finset ℕ} (Avoid : Finset K)
    (hqK : q < K') (hfree : ∀ f, q < f → f < K' → gL_IsTri f → free f)
    (hS0 : 0 ∈ S) (hSN : ∀ i ∈ S, i < N) (hinj : Set.InjOn (RK.nodes a) ↑S)
    (hacc : ∀ i ∈ S, R.Acc a i L) (hLq : L ≤ q) (hfit : R.Fits K' L)
    (hA : FrontA R a S q) (hC : 1 ≤ q → FrontC R a S q) :
    ∃ a' : RK.Tab K,
      (∀ i k, k < i → i < N → a' i k = a i k) ∧
      Set.InjOn (RK.nodes a') ↑(S ∪ Ico N (N + gL_pipeCount free q K')) ∧
      (∀ i ∈ Ico N (N + gL_pipeCount free q K'), RK.nodes a' i ∉ Avoid) ∧
      (∀ i ∈ S ∪ Ico N (N + gL_pipeCount free q K'), R.Acc a' i L) ∧
      FrontA R a' (S ∪ Ico N (N + gL_pipeCount free q K')) K' ∧
      (free K' → FrontC R a' (S ∪ Ico N (N + gL_pipeCount free q K')) K') ∧
      ((∀ f, q < f → f ≤ K' → free f) → FrontB R a S q →
        FrontB R a' (S ∪ Ico N (N + gL_pipeCount free q K')) K') := by
  sorry

/-- **PROOF step 3'** (refined pipeline): `Δ(q, K') + τ(q, K')` stages, (a) with `K'`. -/
theorem gL_pipeline_tri [CharZero K] (R : RowNotion K) {a : RK.Tab K} {N q K' L : ℕ} {S : Finset ℕ}
    (Avoid : Finset K) (hqK : q < K')
    (hS0 : 0 ∈ S) (hSN : ∀ i ∈ S, i < N) (hinj : Set.InjOn (RK.nodes a) ↑S)
    (hacc : ∀ i ∈ S, R.Acc a i L) (hLq : L ≤ q) (hfit : R.Fits K' L)
    (hA : FrontA R a S q) (hC : 1 ≤ q → FrontC R a S q) :
    ∃ a' : RK.Tab K,
      (∀ i k, k < i → i < N → a' i k = a i k) ∧
      Set.InjOn (RK.nodes a') ↑(S ∪ Ico N (N + (Delta q K' + tauCnt q K'))) ∧
      (∀ i ∈ Ico N (N + (Delta q K' + tauCnt q K')), RK.nodes a' i ∉ Avoid) ∧
      FrontA R a' (S ∪ Ico N (N + (Delta q K' + tauCnt q K'))) K' := by
  sorry

/-- **PROOF step 3** (a free stage at every front): `Δ(q, K') + K' - q` stages, (a), (b), (c) with `K'`. -/
theorem gL_pipeline_all [CharZero K] (R : RowNotion K) {a : RK.Tab K} {N q K' L : ℕ} {S : Finset ℕ}
    (Avoid : Finset K) (hqK : q < K')
    (hS0 : 0 ∈ S) (hSN : ∀ i ∈ S, i < N) (hinj : Set.InjOn (RK.nodes a) ↑S)
    (hacc : ∀ i ∈ S, R.Acc a i L) (hLq : L ≤ q) (hfit : R.Fits K' L)
    (hA : FrontA R a S q) (hB : FrontB R a S q) (hC : 1 ≤ q → FrontC R a S q) :
    ∃ a' : RK.Tab K,
      (∀ i k, k < i → i < N → a' i k = a i k) ∧
      Set.InjOn (RK.nodes a') ↑(S ∪ Ico N (N + (Delta q K' + (K' - q)))) ∧
      (∀ i ∈ Ico N (N + (Delta q K' + (K' - q))), RK.nodes a' i ∉ Avoid) ∧
      FrontA R a' (S ∪ Ico N (N + (Delta q K' + (K' - q)))) K' ∧
      FrontB R a' (S ∪ Ico N (N + (Delta q K' + (K' - q)))) K' ∧
      FrontC R a' (S ∪ Ico N (N + (Delta q K' + (K' - q)))) K' := by
  sorry

/-! ## The linear system from one stage (the second system of PROOF step 5; CONSTRUCT Theorem 1 + ORDINARY) -/

/-- At the start (one stage, `S = {0}`) the front is 0: `ν(1) δ_0` has order 0 and functional `ν` on `P_0`. -/
theorem gL_start_frontA (R : RowNotion K) (a : RK.Tab K) : FrontA R a {0} 0 := by
  sorry

theorem gL_start_frontB (R : RowNotion K) (a : RK.Tab K) : FrontB R a {0} 0 := by
  sorry

/-- **The linear pipeline from one stage** (PROOF step 5, "Second system"): for `e ≥ 1`, a normalized tableau with
`1 + Δ(0, e) + e` stages, distinct nodes outside `Avoid` except stage 0 (node 0), and (a), (b), (c) at `e` in the
linear sense on all stages. -/
theorem gL_linear_system [CharZero K] (e : ℕ) (he : 1 ≤ e) (Avoid : Finset K) :
    ∃ a : RK.Tab K,
      Set.InjOn (RK.nodes a) ↑(range (1 + (Delta 0 e + e))) ∧
      (∀ i ∈ Ico 1 (1 + (Delta 0 e + e)), RK.nodes a i ∉ Avoid) ∧
      FrontA gL_linNotion a (range (1 + (Delta 0 e + e))) e ∧
      FrontB gL_linNotion a (range (1 + (Delta 0 e + e))) e ∧
      FrontC gL_linNotion a (range (1 + (Delta 0 e + e))) e := by
  sorry

end RKGen

end
