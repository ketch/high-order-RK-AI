import RKGen.Layer
import RKGen.Count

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

Proof structure (part pipe2, helper prefix `gQ_`): `gQ_St` is the invariant with the front `f` and the number `E`
of added stages as free parameters; `gQ_post` adds layer `n` (`gL_layer`); then either the front stays
(`gL_inv_step`, first case), or it moves to `i = f + 1` and (a) at `i` comes from `gL_claim_front`, and (c) at `i`
from a free stage (`gQ_st_free`, which also gives (b) when every front is free) or from the surplus
(`gQ_surplus_front`, using the `tops` rows of the layers `i, …, i + r_i - 1`).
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
  simp [gL_countAfter, gL_front_self]

theorem gL_countAfter_top (free : ℕ → Prop) [DecidablePred free] {q K' : ℕ} (hq : q < K') :
    gL_countAfter free q (gL_top K') = gL_pipeCount free q K' := by
  unfold gL_countAfter gL_pipeCount
  rw [gL_layers_count hq, gL_front_top hq]

/-! ## Counting lemmas (part pipe2) -/

/-- The count after layer `m + 1` in terms of the count after layer `m`. -/
theorem gQ_count_succ (free : ℕ → Prop) [DecidablePred free] {q m : ℕ} (hq : q ≤ m) :
    gL_countAfter free q (m + 1) + ((Ioc q (gL_front q m)).filter free).card =
      gL_countAfter free q m + (m + 1 - gL_front q m) + ((Ioc q (gL_front q (m + 1))).filter free).card := by
  unfold gL_countAfter
  rw [Finset.sum_Ioc_succ_top hq]
  simp only [Nat.add_sub_cancel]
  omega

theorem gQ_count_step_le (free : ℕ → Prop) [DecidablePred free] {q m : ℕ} (hq : q ≤ m) :
    gL_countAfter free q m + (m + 1 - gL_front q m) ≤ gL_countAfter free q (m + 1) := by
  have h := gQ_count_succ free hq
  have h2 : ((Ioc q (gL_front q m)).filter free).card ≤ ((Ioc q (gL_front q (m + 1))).filter free).card :=
    card_le_card (filter_subset_filter _ (Ioc_subset_Ioc_right (gL_front_mono q (Nat.le_succ m))))
  omega

theorem gQ_count_mono (free : ℕ → Prop) [DecidablePred free] {q m m' : ℕ} (hq : q ≤ m) (h : m ≤ m') :
    gL_countAfter free q m ≤ gL_countAfter free q m' := by
  induction m', h using Nat.le_induction with
  | base => exact le_rfl
  | succ m' hmm' ih =>
    have := gQ_count_step_le free (q := q) (m := m') (by omega)
    omega

theorem gQ_fil_succ (free : ℕ → Prop) [DecidablePred free] {q f : ℕ} (hq : q ≤ f) :
    ((Ioc q (f + 1)).filter free).card = ((Ioc q f).filter free).card + if free (f + 1) then 1 else 0 := by
  rw [Finset.card_filter, Finset.card_filter, Finset.sum_Ioc_succ_top hq]

theorem gQ_stageOf_lt_next (free : ℕ → Prop) [DecidablePred free] {q N n' k : ℕ} (hq : q < n')
    (hk : gL_front q (n' - 1) < k) (hkn : k ≤ n') :
    gL_stageOf free q N n' k < N + gL_countAfter free q n' := by
  have h := gQ_count_step_le free (q := q) (m := n' - 1) (by omega)
  rw [show n' - 1 + 1 = n' by omega] at h
  unfold gL_stageOf
  omega

theorem gQ_stageOf_ge (free : ℕ → Prop) [DecidablePred free] (q N n' k : ℕ) :
    N + gL_countAfter free q (n' - 1) ≤ gL_stageOf free q N n' k := by
  unfold gL_stageOf
  omega

/-- Distinct labels of the layers have distinct stages. -/
theorem gQ_stageOf_inj (free : ℕ → Prop) [DecidablePred free] {q N n1 k1 n2 k2 : ℕ}
    (hq1 : q < n1) (hk1 : gL_front q (n1 - 1) < k1) (hkn1 : k1 ≤ n1)
    (hq2 : q < n2) (hk2 : gL_front q (n2 - 1) < k2) (hkn2 : k2 ≤ n2)
    (h : gL_stageOf free q N n1 k1 = gL_stageOf free q N n2 k2) : n1 = n2 ∧ k1 = k2 := by
  have key : ∀ {m1 j1 m2 j2 : ℕ}, q < m1 → gL_front q (m1 - 1) < j1 → j1 ≤ m1 → m1 < m2 →
      gL_stageOf free q N m1 j1 < gL_stageOf free q N m2 j2 := by
    intro m1 j1 m2 j2 hm1 hj1 hjm1 hlt
    have h1 := gQ_stageOf_lt_next free (N := N) hm1 hj1 hjm1
    have h2 := gQ_count_mono free (q := q) (m := m1) (m' := m2 - 1) hm1.le (by omega)
    have h3 := gQ_stageOf_ge free q N m2 j2
    omega
  rcases lt_trichotomy n1 n2 with hlt | heq | hgt
  · exact absurd h (key hq1 hk1 hkn1 hlt).ne
  · subst heq
    refine ⟨rfl, ?_⟩
    unfold gL_stageOf at h
    omega
  · exact absurd h (key hq2 hk2 hkn2 hgt).ne'

theorem gQ_sum_succ_tri (m : ℕ) : ∑ d ∈ range m, (d + 1) = tri m := by
  induction m with
  | zero => simp [tri]
  | succ m ih => rw [Finset.sum_range_succ, ih, ga_tri_succ]

/-- The front is `< K'` before the last layer. -/
theorem gQ_front_lt_K {q K' m : ℕ} (hqK : q < K') (hm : m < gL_top K') : gL_front q m < K' := by
  have h1 : gL_front q (K' + rnum K' - 2) = K' - 1 := (gL_front_first hqK).2
  have h2 : gL_front q m ≤ gL_front q (K' + rnum K' - 2) := gL_front_mono q (by unfold gL_top at hm; omega)
  omega

/-- If the front moves from `f` to `f + 1` at layer `n`, then `n = f + 1 + r_{f+1} - 1`. -/
theorem gQ_move_first {q n f : ℕ} (hf : gL_front q (n - 1) = f)
    (hmv : gL_front q n = f + 1) : n = f + 1 + rnum (f + 1) - 1 := by
  have hq := gL_le_front q (n - 1)
  have h12 : gL_front q (f + 1 + rnum (f + 1) - 1) = f + 1 ∧
      gL_front q (f + 1 + rnum (f + 1) - 2) = f + 1 - 1 := gL_front_first (by omega)
  have hr := ga_one_le_rnum (show 1 ≤ f + 1 by omega)
  rcases lt_trichotomy n (f + 1 + rnum (f + 1) - 1) with h | h | h
  · have := gL_front_mono q (show n ≤ f + 1 + rnum (f + 1) - 2 by omega)
    omega
  · exact h
  · have := gL_front_mono q (show f + 1 + rnum (f + 1) - 1 ≤ n - 1 by omega)
    omega

/-! ## Stage sets and transfer to a larger tableau (part pipe2) -/

theorem gQ_lt_of_mem {S : Finset ℕ} {N c i : ℕ} (hSN : ∀ i ∈ S, i < N) (hi : i ∈ S ∪ Ico N (N + c)) :
    i < N + c := by
  rcases mem_union.1 hi with h | h
  · have := hSN i h
    omega
  · rw [mem_Ico] at h
    omega

theorem gQ_U_split (S : Finset ℕ) (N c d : ℕ) :
    S ∪ Ico N (N + (c + d)) = (S ∪ Ico N (N + c)) ∪ Ico (N + c) (N + c + d) := by
  ext i
  by_cases hS : i ∈ S
  · simp [hS]
  · simp [hS]
    omega

theorem gQ_U_insert (S : Finset ℕ) (N E : ℕ) :
    S ∪ Ico N (N + (E + 1)) = insert (N + E) (S ∪ Ico N (N + E)) := by
  ext i
  by_cases hS : i ∈ S
  · simp [hS]
  · simp [hS]
    omega

/-- Agreement of the rows `< M` keeps the nodes `< M`. -/
theorem gQ_nodes_eq {a a' : RK.Tab K} {M i : ℕ} (hag : ∀ i k, k < i → i < M → a' i k = a i k) (hi : i < M) :
    RK.nodes a' i = RK.nodes a i := by
  unfold RK.nodes RK.mulA
  exact Finset.sum_congr rfl (fun j hj => by rw [hag i j (mem_range.1 hj) hi])

theorem gQ_row_transfer (R : RowNotion K) {a a' : RK.Tab K} {M : ℕ} {T T' : Finset ℕ} {r : ℕ →₀ K}
    {j : ℕ} {ν : Fnl K} (hag : ∀ i k, k < i → i < M → a' i k = a i k) (hT : ∀ i ∈ T, i < M)
    (hTT : T ⊆ T') (hr : r.support ⊆ T) (h : R.IsRow a r j ν) : r.support ⊆ T' ∧ R.IsRow a' r j ν :=
  ⟨hr.trans hTT, R.congr_tab hag (fun i hi => hT i (hr hi)) h⟩

theorem gQ_frontA_transfer (R : RowNotion K) {a a' : RK.Tab K} {M : ℕ} {T T' : Finset ℕ} {f : ℕ}
    (hag : ∀ i k, k < i → i < M → a' i k = a i k) (hT : ∀ i ∈ T, i < M) (hTT : T ⊆ T')
    (h : FrontA R a T f) : FrontA R a' T' f := fun ν => by
  obtain ⟨r, hr, hrow⟩ := h ν
  exact ⟨r, gQ_row_transfer R hag hT hTT hr hrow⟩

theorem gQ_frontC_transfer (R : RowNotion K) {a a' : RK.Tab K} {M : ℕ} {T T' : Finset ℕ} {f : ℕ}
    (hag : ∀ i k, k < i → i < M → a' i k = a i k) (hT : ∀ i ∈ T, i < M) (hTT : T ⊆ T')
    (h : FrontC R a T f) : FrontC R a' T' f := by
  obtain ⟨ε, hne, hε, hrow⟩ := h
  obtain ⟨h1, h2⟩ := gQ_row_transfer R hag hT hTT hε hrow
  exact ⟨ε, hne, h1, h2⟩

/-- A constant functional on `P_0`: `ν(C c) = c ν(1)`. -/
theorem gQ_fn_C (ν : Fnl K) (c : K) : ν (C c) = c * ν 1 := by
  rw [← mul_one (C c), C_mul', map_smul, smul_eq_mul]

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

/-- `gL_Inv` with the front `f` and the number `E` of added stages as parameters (part pipe2). -/
structure gQ_St (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] (q K' L : ℕ) (Avoid : Finset K)
    (a0 : RK.Tab K) (N : ℕ) (S : Finset ℕ) (n f E : ℕ) (a : RK.Tab K) : Prop where
  agree : ∀ i k, k < i → i < N → a i k = a0 i k
  inj : Set.InjOn (RK.nodes a) ↑(S ∪ Ico N (N + E))
  avoid : ∀ i ∈ Ico N (N + E), RK.nodes a i ∉ Avoid
  acc : ∀ i ∈ S ∪ Ico N (N + E), R.Acc a i L
  frontA : FrontA R a (S ∪ Ico N (N + E)) f
  layers : ∀ n' ∈ Ioc q n, ∀ k, gL_front q (n' - 1) < k → k ≤ n' → ∀ p : K[X], p.natDegree ≤ n' - k →
    ∃ r : ℕ →₀ K, r.support ⊆ S ∪ Ico N (N + E) ∧
      R.IsRow a r (min k K') (gL_mulFn (gL_psi (gL_top K') n') p)
  tops : ∀ n' ∈ Ioc q n, ∀ k, gL_front q (n' - 1) < k → k ≤ n' →
    ∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ S ∪ Ico N (N + E) ∧
      R.IsRow a r (min k K') ν ∧ r (gL_stageOf free q N n' k) ≠ 0 ∧
      ∀ i ∈ r.support, i ≤ gL_stageOf free q N n' k
  frontC : 1 ≤ f → (f < K' ∨ free f) → FrontC R a (S ∪ Ico N (N + E)) f
  frontB : (∀ g, q < g → g ≤ K' → free g) → FrontB R a0 S q → FrontB R a (S ∪ Ico N (N + E)) f

section St

variable {R : RowNotion K} {free : ℕ → Prop} [DecidablePred free] {q K' L : ℕ} {Avoid : Finset K}
  {a0 : RK.Tab K} {N : ℕ} {S : Finset ℕ}

theorem gQ_st_of_inv {n : ℕ} {a : RK.Tab K} (h : gL_Inv R free q K' L Avoid a0 N S n a) :
    gQ_St R free q K' L Avoid a0 N S n (gL_front q n) (gL_countAfter free q n) a :=
  ⟨h.agree, h.inj, h.avoid, h.acc, h.frontA, h.layers, h.tops, h.frontC, h.frontB⟩

theorem gQ_inv_of_st {n : ℕ} {a : RK.Tab K}
    (h : gQ_St R free q K' L Avoid a0 N S n (gL_front q n) (gL_countAfter free q n) a) :
    gL_Inv R free q K' L Avoid a0 N S n a :=
  ⟨h.agree, h.inj, h.avoid, h.acc, h.frontA, h.layers, h.tops, h.frontC, h.frontB⟩

/-- Replace the front of the state (same tableau, same stages). -/
theorem gQ_st_front {n f f' E : ℕ} {a : RK.Tab K} (h : gQ_St R free q K' L Avoid a0 N S n f E a)
    (hA : FrontA R a (S ∪ Ico N (N + E)) f')
    (hC : 1 ≤ f' → (f' < K' ∨ free f') → FrontC R a (S ∪ Ico N (N + E)) f')
    (hB : (∀ g, q < g → g ≤ K' → free g) → FrontB R a0 S q → FrontB R a (S ∪ Ico N (N + E)) f') :
    gQ_St R free q K' L Avoid a0 N S n f' E a :=
  ⟨h.agree, h.inj, h.avoid, h.acc, hA, h.layers, h.tops, hC, hB⟩

end St

/-! ## Pieces of the step -/

/-- `ψ_{n-l} t^b` is `f ↦ ν(J^{h'-n+l}(t^b f))` (`ψ_n J^l = ψ_{n-l}`). -/
theorem gL_psi_X_pow [CharZero K] {h' n l : ℕ} (b : ℕ) (hl : l ≤ n) (hn : n ≤ h') (f : K[X]) :
    gL_mulFn (gL_psi h' (n - l)) (X ^ b) f = gL_nu ((RK.polyJ ^ ((h' - n) + l)) (X ^ b * f)) := by
  have e : h' - (n - l) = (h' - n) + l := by omega
  simp only [gL_mulFn, gL_psi, LinearMap.comp_apply, LinearMap.mulLeft_apply, e]

/-- `ψ_1(t) ≠ 0` (the case `q = 0`, layer 1, PROOF line 55). -/
theorem gL_psi_one_X [CharZero K] {h' : ℕ} (hh : 1 ≤ h') : gL_psi h' 1 (X : K[X]) ≠ 0 := by
  have h := gL_nu_polyJ_pow_X_pow (K := K) (h' - 1) 1
  simp only [gL_psi, LinearMap.comp_apply]
  rw [← pow_one (X : K[X]), h]
  simp

/-- **Claim for n** (PROOF line 50): if the front moves to `i` at layer `n`, the layers give rows of order `i` for
`ψ_n J^l t^b`, `l + b ≤ n - i`, and with `δ_0` they span `P_i^*` (Lemma 3, `gL_lemma3`). -/
theorem gL_claim_front [CharZero K] (R : RowNotion K) {a : RK.Tab K} {S : Finset ℕ} {h' n i : ℕ}
    (hS0 : 0 ∈ S) (hnh : n ≤ h') (hin : i ≤ n) (hT : i ≤ tri (n - i + 1))
    (hlay : ∀ l b, l + b ≤ n - i → ∃ r : ℕ →₀ K, r.support ⊆ S ∧
      R.IsRow a r i (gL_mulFn (gL_psi h' (n - l)) (X ^ b))) :
    FrontA R a S i := by
  intro χ
  obtain ⟨c, hc⟩ := gL_lemma3 (K := K) (h' - n) (n - i) i hT χ
  have hrow : ∀ k : Option (Fin (n - i + 1) × Fin (n - i + 1)), ∃ r : ℕ →₀ K, r.support ⊆ S ∧
      R.IsRow a r i (gL_l3Fam (h' - n) (n - i) k) := by
    intro k
    rcases k with _ | ⟨l, b⟩
    · exact ⟨Finsupp.single 0 1, Finsupp.support_single_subset.trans (singleton_subset_iff.2 hS0),
        R.delta a i⟩
    · by_cases hlb : (l : ℕ) + b ≤ n - i
      · obtain ⟨r, hrS, hr⟩ := hlay l b hlb
        refine ⟨r, hrS, R.congr_fn (fun F _ => ?_) hr⟩
        rw [gL_psi_X_pow (b : ℕ) (by omega) hnh]
        simp [gL_l3Fam, hlb]
      · refine ⟨0, by simp, R.congr_fn (fun F _ => ?_) (R.zero a i)⟩
        simp [gL_l3Fam, hlb]
  choose r hrS hr using hrow
  refine ⟨∑ k, c k • r k, ?_, ?_⟩
  · intro j hj
    obtain ⟨k, -, hjk⟩ := Finset.mem_biUnion.1 (Finsupp.support_finsetSum hj)
    exact hrS k (Finsupp.support_smul hjk)
  · refine R.congr_fn (fun F hF => ?_)
      (gL_row_sum R univ (fun k => c k • r k) (fun k => c k • gL_l3Fam (h' - n) (n - i) k)
        (fun k _ => R.smul (c k) (hr k)))
    rw [hc F hF]
    simp [LinearMap.sum_apply, LinearMap.smul_apply, smul_eq_mul]

/-- **The rows g** (PROOF line 49): for a label `i ≥ f_{n-1} + 2` of layer `n`, the functional `ψ_n p_i J` belongs to
a row of order `min(i, K') - 1` built from the layers `n' = n-1-u` (`p_i J = Σ_u J^{1+u} p_i^{(u)}`). -/
theorem gL_g_from_layers [CharZero K] (R : RowNotion K) {a : RK.Tab K} {S : Finset ℕ} {q K' n i : ℕ}
    (x : ℕ → K) (hqn : q < n) (hnh : n ≤ gL_top K') (hi : gL_front q (n - 1) + 1 < i) (hin : i ≤ n)
    (hlay : ∀ n' ∈ Ioc q (n - 1), ∀ k, gL_front q (n' - 1) < k → k ≤ n' → ∀ p : K[X], p.natDegree ≤ n' - k →
      ∃ r : ℕ →₀ K, r.support ⊆ S ∧ R.IsRow a r (min k K') (gL_mulFn (gL_psi (gL_top K') n') p)) :
    ∃ g : ℕ →₀ K, g.support ⊆ S ∧
      R.IsRow a g (min i K' - 1) (gL_jFn (gL_mulFn (gL_psi (gL_top K') n) (gL_layerPoly x i n))) := by
  have hpd : (gL_layerPoly x i n).natDegree = n - i := gL_layerPoly_natDegree x i n
  have hq := gL_le_front q (n - 1)
  have hrow : ∀ u : ℕ, ∃ r : ℕ →₀ K, r.support ⊆ S ∧ (u ≤ n - i →
      R.IsRow a r (min i K' - 1)
        (gL_mulFn (gL_psi (gL_top K') (n - 1 - u)) (derivative^[u] (gL_layerPoly x i n)))) := by
    intro u
    by_cases hu : u ≤ n - i
    · have hf1 : gL_front q (n - 1 - u - 1) ≤ gL_front q (n - 1) := gL_front_mono q (by omega)
      obtain ⟨r, hrS, hr⟩ := hlay (n - 1 - u) (by rw [mem_Ioc]; omega) (i - 1) (by omega) (by omega)
        (derivative^[u] (gL_layerPoly x i n))
        (by have := natDegree_iterate_derivative (gL_layerPoly x i n) u; omega)
      exact ⟨r, hrS, fun _ => R.mono (by omega) hr⟩
    · exact ⟨0, by simp, fun h => absurd h hu⟩
  choose r hrS hr using hrow
  refine ⟨∑ u ∈ range (n - i + 1), r u, ?_, R.congr_fn (fun F _ => ?_)
    (gL_row_sum R _ r _ (fun u hu => hr u (by rw [mem_range] at hu; omega)))⟩
  · intro j hj
    obtain ⟨u, -, hju⟩ := Finset.mem_biUnion.1 (Finsupp.support_finsetSum hj)
    exact hrS u hju
  · simp only [gL_jFn, gL_mulFn, LinearMap.comp_apply, LinearMap.mulLeft_apply, gL_psi, LinearMap.sum_apply]
    rw [gL_mul_polyJ, hpd, map_sum, map_sum]
    refine Finset.sum_congr rfl (fun u hu => ?_)
    rw [mem_range] at hu
    rw [← mul_apply_eq_comp, ← pow_add, show gL_top K' - n + (u + 1) = gL_top K' - (n - 1 - u) by omega]

/-- The rows of a new layer give the `layers` entry for it (monic `p_u` of every degree, `gL_monic_combo`). -/
theorem gL_layer_span (R : RowNotion K) {a : RK.Tab K} {S : Finset ℕ} {f n K' : ℕ} (ψ : Fnl K) (x : ℕ → K)
    (r : ℕ → ℕ →₀ K) (hr : ∀ u, f < u → u ≤ n → (r u).support ⊆ S ∧
      R.IsRow a (r u) (min u K') (gL_mulFn ψ (gL_layerPoly x u n))) :
    ∀ k, f < k → k ≤ n → ∀ p : K[X], p.natDegree ≤ n - k →
      ∃ r' : ℕ →₀ K, r'.support ⊆ S ∧ R.IsRow a r' (min k K') (gL_mulFn ψ p) := by
  intro k hfk hkn p hp
  obtain ⟨c, hc⟩ := gL_monic_combo (fun d => gL_layerPoly x (n - d) n) (n - k)
    (fun d hd => ⟨gL_layerPoly_monic x _ n, by rw [gL_layerPoly_natDegree]; omega⟩) p hp
  refine ⟨∑ d ∈ range (n - k + 1), c d • r (n - d), ?_, ?_⟩
  · intro j hj
    obtain ⟨d, hd, hjd⟩ := Finset.mem_biUnion.1 (Finsupp.support_finsetSum hj)
    rw [mem_range] at hd
    exact (hr (n - d) (by omega) (by omega)).1 (Finsupp.support_smul hjd)
  · have hsum := gL_row_sum R (range (n - k + 1)) (j := min k K') (fun d => c d • r (n - d))
      (fun d => c d • gL_mulFn ψ (gL_layerPoly x (n - d) n)) (fun d hd => by
        rw [mem_range] at hd
        exact R.smul (c d) (R.mono (by omega) (hr (n - d) (by omega) (by omega)).2))
    refine R.congr_fn (fun F _ => ?_) hsum
    rw [hc]
    simp only [gL_mulFn, LinearMap.sum_apply, LinearMap.smul_apply, LinearMap.comp_apply,
      LinearMap.mulLeft_apply, Finset.sum_mul, map_sum, C_mul', smul_mul_assoc, map_smul, smul_eq_mul]

/-- The invariant at the start (`n = q`, no stage added). -/
theorem gL_inv_base (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] {q K' L : ℕ} (Avoid : Finset K)
    {a0 : RK.Tab K} {N : ℕ} {S : Finset ℕ}
    (hinj : Set.InjOn (RK.nodes a0) ↑S) (hacc : ∀ i ∈ S, R.Acc a0 i L)
    (hA : FrontA R a0 S q) (hC : 1 ≤ q → FrontC R a0 S q) :
    gL_Inv R free q K' L Avoid a0 N S q a0 := by
  have hc : gL_countAfter free q q = 0 := gL_countAfter_self free q
  have hf : gL_front q q = q := gL_front_self q
  have hS : S ∪ Ico N (N + 0) = S := by simp
  refine ⟨fun _ _ _ _ => rfl, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [hc, hS]; exact hinj
  · rw [hc]; intro i hi; rw [mem_Ico] at hi; omega
  · rw [hc, hS]; exact hacc
  · rw [hc, hS, hf]; exact hA
  · intro n' hn'; exact absurd hn' (by simp)
  · intro n' hn'; exact absurd hn' (by simp)
  · rw [hc, hS, hf]; intro h1 _; exact hC h1
  · rw [hc, hS, hf]; intro _ h; exact h

/-! ## The step: layer `n`, then the front (part pipe2) -/

/-- Adding layer `n` to the state after layer `n - 1` (front `f`, `c` stages added). -/
theorem gQ_post [CharZero K] (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] {q K' L : ℕ}
    (Avoid : Finset K) {a0 : RK.Tab K} {N : ℕ} {S : Finset ℕ}
    (hqK : q < K') (hS0 : 0 ∈ S) (hSN : ∀ i ∈ S, i < N) (hLq : L ≤ q) (hfit : R.Fits K' L)
    {n f c : ℕ} (hn : q < n) (hnh : n ≤ gL_top K') (hf : gL_front q (n - 1) = f)
    (hc : gL_countAfter free q (n - 1) = c) {a : RK.Tab K}
    (hI : gQ_St R free q K' L Avoid a0 N S (n - 1) f c a) :
    ∃ a' : RK.Tab K, gQ_St R free q K' L Avoid a0 N S n f (c + (n - f)) a' := by
  have hqf : q ≤ f := hf ▸ gL_le_front q (n - 1)
  have hfn : f < n := by
    have := gL_front_le_self (q := q) (n := n - 1) (by omega)
    omega
  have hfK : f < K' := hf ▸ gQ_front_lt_K hqK (by omega)
  have hU : ∀ i ∈ S ∪ Ico N (N + c), i < N + c := fun i hi => gQ_lt_of_mem hSN hi
  obtain ⟨a', x, r, hag, hnode, hinj, havoid, hacc, hrow⟩ :=
    gL_layer R (gL_psi (gL_top K') n) Avoid (M := N + c) (f := f) (n := n) (K' := K') (L := L)
      (S := S ∪ Ico N (N + c)) (a := a)
      (mem_union_left _ hS0) hU hI.inj hI.acc hfn hfK (hLq.trans hqf) hfit hI.frontA
      (fun h1 => hI.frontC h1 (Or.inl hfK))
      (fun h0 => by
        obtain ⟨-, hn1⟩ := gL_front_zero hn (hf.trans h0)
        refine ⟨hn1, ?_⟩
        rw [hn1]
        exact gL_psi_one_X (by omega))
      (fun x i hi hin => gL_g_from_layers R x hn hnh (by rw [hf]; exact hi) hin hI.layers)
  have hsplit := gQ_U_split S N c (n - f)
  have hsub : S ∪ Ico N (N + c) ⊆ S ∪ Ico N (N + (c + (n - f))) := by
    rw [hsplit]; exact subset_union_left
  have hrsub : ∀ u, f < u → u ≤ n → (r u).support ⊆ S ∪ Ico N (N + (c + (n - f))) := by
    intro u hu1 hu2 i hi
    have := (hrow u hu1 hu2).1 hi
    rw [hsplit]
    rcases mem_union.1 this with h | h
    · exact mem_union_left _ h
    · exact mem_union_right _ (by rw [mem_Ico] at h ⊢; omega)
  refine ⟨a', ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩⟩
  · intro i k hki hiN
    rw [hag i k hki (by omega)]
    exact hI.agree i k hki hiN
  · rw [hsplit]; exact hinj
  · intro i hi
    rw [mem_Ico] at hi
    by_cases hiM : i < N + c
    · rw [gQ_nodes_eq hag hiM]; exact hI.avoid i (mem_Ico.2 ⟨hi.1, hiM⟩)
    · have hx := hnode (i - (N + c) + f + 1) (by omega) (by omega)
      rw [show N + c + (i - (N + c) + f + 1 - f - 1) = i by omega] at hx
      rw [hx]; exact havoid _ (by omega) (by omega)
  · intro i hi
    rw [hsplit] at hi
    rcases mem_union.1 hi with h | h
    · exact R.acc_congr hag (hU i h) (hI.acc i h)
    · exact hacc i h
  · exact gQ_frontA_transfer R hag hU hsub hI.frontA
  · intro n' hn' k hk hkn p hp
    rcases eq_or_ne n' n with h | hne
    · rw [h] at hk hkn hp ⊢
      rw [hf] at hk
      exact gL_layer_span R (gL_psi (gL_top K') n) x r
        (fun u hu1 hu2 => ⟨hrsub u hu1 hu2, (hrow u hu1 hu2).2.1⟩) k hk hkn p hp
    · have hn'' : n' ∈ Ioc q (n - 1) := by rw [mem_Ioc] at hn' ⊢; omega
      obtain ⟨r0, hr0, hrow0⟩ := hI.layers n' hn'' k hk hkn p hp
      exact ⟨r0, gQ_row_transfer R hag hU hsub hr0 hrow0⟩
  · intro n' hn' k hk hkn
    rcases eq_or_ne n' n with h | hne
    · rw [h] at hk hkn ⊢
      have hst : gL_stageOf free q N n k = N + c + (k - f - 1) := by
        unfold gL_stageOf; rw [hc, hf]
      rw [hf] at hk
      refine ⟨r k, _, hrsub k hk hkn, (hrow k hk hkn).2.1, ?_, ?_⟩
      · rw [hst]; exact (hrow k hk hkn).2.2 _ (by rw [mem_Ico]; omega)
      · intro i hi
        rw [hst]
        rcases mem_union.1 ((hrow k hk hkn).1 hi) with h' | h'
        · have := hU i h'; omega
        · rw [mem_Ico] at h'; omega
    · have hn'' : n' ∈ Ioc q (n - 1) := by rw [mem_Ioc] at hn' ⊢; omega
      obtain ⟨r0, ν0, hr0, hrow0, hne0, hle0⟩ := hI.tops n' hn'' k hk hkn
      obtain ⟨h1, h2⟩ := gQ_row_transfer R hag hU hsub hr0 hrow0
      exact ⟨r0, ν0, h1, h2, hne0, hle0⟩
  · intro h1 _
    exact gQ_frontC_transfer R hag hU hsub (hI.frontC h1 (Or.inl hfK))
  · intro hall hB0 v hv
    have hv' := hv
    rw [hsplit] at hv'
    rcases mem_union.1 hv' with h | h
    · obtain ⟨r0, ν0, hr0, hrow0, hne0⟩ := hI.frontB hall hB0 v h
      obtain ⟨h1, h2⟩ := gQ_row_transfer R hag hU hsub hr0 hrow0
      exact ⟨r0, ν0, h1, h2, hne0⟩
    · exact ⟨r n, _, hrsub n hfn le_rfl, R.mono (by omega) (hrow n hfn le_rfl).2.1,
        (hrow n hfn le_rfl).2.2 v (by rw [mem_Ico] at h ⊢; omega)⟩

/-- A free stage after the front has moved to `f + 1` (PROOF line 52; ORDINARY): (c) at `f + 1`, and (b) at
`f + 1` when every front is free and (b) held at `q` (with a generic row `m'` of order `f`). -/
theorem gQ_st_free [CharZero K] (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] {q K' L : ℕ}
    {Avoid : Finset K} {a0 : RK.Tab K} {N : ℕ} {S : Finset ℕ} {n f E : ℕ} {a : RK.Tab K}
    (hSN : ∀ i ∈ S, i < N) (hLf : L ≤ f + 1) (hfit : R.Fits (f + 1) L)
    (hst : gQ_St R free q K' L Avoid a0 N S n f E a)
    (hA : FrontA R a (S ∪ Ico N (N + E)) (f + 1)) :
    ∃ a' : RK.Tab K, gQ_St R free q K' L Avoid a0 N S n (f + 1) (E + 1) a' := by
  have hU : ∀ i ∈ S ∪ Ico N (N + E), i < N + E := fun i hi => gQ_lt_of_mem hSN hi
  obtain ⟨m', μ, hm'S, hm'r, hm'nz⟩ : ∃ (m' : ℕ →₀ K) (μ : Fnl K), m'.support ⊆ S ∪ Ico N (N + E) ∧
      R.IsRow a m' f μ ∧ ((∀ g, q < g → g ≤ K' → free g) → FrontB R a0 S q →
        ∀ v ∈ S ∪ Ico N (N + E), m' v ≠ 0) := by
    by_cases H : (∀ g, q < g → g ≤ K' → free g) ∧ FrontB R a0 S q
    · have hB := hst.frontB H.1 H.2
      have hpick : ∀ v : ℕ, ∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ S ∪ Ico N (N + E) ∧
          R.IsRow a r f ν ∧ (v ∈ S ∪ Ico N (N + E) → r v ≠ 0) := by
        intro v
        by_cases hv : v ∈ S ∪ Ico N (N + E)
        · obtain ⟨r, ν, h1, h2, h3⟩ := hB v hv
          exact ⟨r, ν, h1, h2, fun _ => h3⟩
        · exact ⟨0, 0, by simp, R.zero a f, fun h => absurd h hv⟩
      choose Rv νv hRvS hRv hRvnz using hpick
      obtain ⟨cf, hcf⟩ := gL_exists_generic_combo (S ∪ Ico N (N + E)) Rv (S ∪ Ico N (N + E))
        (fun v hv => ⟨v, hv, hRvnz v hv⟩)
      refine ⟨∑ k ∈ S ∪ Ico N (N + E), cf k • Rv k, ∑ k ∈ S ∪ Ico N (N + E), cf k • νv k, ?_,
        gL_row_sum R _ _ _ (fun k _ => R.smul (cf k) (hRv k)), fun _ _ v hv => hcf v hv⟩
      intro i hi
      obtain ⟨k, -, hik⟩ := Finset.mem_biUnion.1 (Finsupp.support_finsetSum hi)
      exact hRvS k (Finsupp.support_smul hik)
    · exact ⟨0, 0, by simp, R.zero a f, fun h1 h2 => absurd ⟨h1, h2⟩ H⟩
  have hm'r' : R.IsRow a m' (f + 1 - 1) μ := by rwa [Nat.add_sub_cancel]
  obtain ⟨a', hag, hav, hdist, haccM, ⟨r, ν, hrS, hr, hrM, hriff⟩, hC⟩ :=
    gL_free_stage R Avoid (M := N + E) (f := f + 1) (L := L) (S := S ∪ Ico N (N + E)) hU hst.inj hst.acc
      (by omega) hLf hfit hA m' μ hm'S hm'r'
  have hins : S ∪ Ico N (N + (E + 1)) = insert (N + E) (S ∪ Ico N (N + E)) := gQ_U_insert S N E
  have hnot : N + E ∉ S ∪ Ico N (N + E) := fun h => by have := hU _ h; omega
  have hsub : S ∪ Ico N (N + E) ⊆ S ∪ Ico N (N + (E + 1)) := by rw [hins]; exact subset_insert _ _
  refine ⟨a', ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩⟩
  · intro i k hki hiN
    rw [hag i k hki (by omega)]
    exact hst.agree i k hki hiN
  · rw [hins, Finset.coe_insert, Set.injOn_insert (fun h => hnot (Finset.mem_coe.1 h))]
    refine ⟨hst.inj.congr (fun i hi => (gQ_nodes_eq hag (hU i hi)).symm), ?_⟩
    rintro ⟨y, hy, hxy⟩
    exact hdist y hy (hxy.symm.trans (gQ_nodes_eq hag (hU y hy)))
  · intro i hi
    rw [mem_Ico] at hi
    by_cases hiE : i < N + E
    · rw [gQ_nodes_eq hag hiE]; exact hst.avoid i (mem_Ico.2 ⟨hi.1, hiE⟩)
    · rw [show i = N + E by omega]; exact hav
  · intro i hi
    rw [hins, mem_insert] at hi
    rcases hi with rfl | h
    · exact haccM
    · exact R.acc_congr hag (hU i h) (hst.acc i h)
  · exact gQ_frontA_transfer R hag hU hsub hA
  · intro n' hn' k hk hkn p hp
    obtain ⟨r0, hr0, hrow0⟩ := hst.layers n' hn' k hk hkn p hp
    exact ⟨r0, gQ_row_transfer R hag hU hsub hr0 hrow0⟩
  · intro n' hn' k hk hkn
    obtain ⟨r0, ν0, hr0, hrow0, hne0, hle0⟩ := hst.tops n' hn' k hk hkn
    obtain ⟨h1, h2⟩ := gQ_row_transfer R hag hU hsub hr0 hrow0
    exact ⟨r0, ν0, h1, h2, hne0, hle0⟩
  · intro _ _
    rw [hins]; exact hC
  · intro hall hB0
    rw [hins]
    intro v hv
    refine ⟨r, ν, hrS, hr, ?_⟩
    rcases mem_insert.1 hv with rfl | h
    · exact hrM
    · exact (hriff v h).2 (hm'nz hall hB0 v h)

/-- The surplus null row at the front `f + 1` (PROOF step 3'): the `T(r_{f+1}) ≥ f + 2` rows of the labels
`≥ f + 1` of the layers `f + 1, …, f + r_{f+1}` (their `tops`), with `δ_0`. -/
theorem gQ_surplus_front (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] {q K' L : ℕ}
    {Avoid : Finset K} {a0 : RK.Tab K} {N : ℕ} {S : Finset ℕ} {n f E : ℕ} {a : RK.Tab K}
    (hst : gQ_St R free q K' L Avoid a0 N S n f E a)
    (hS0 : 0 ∈ S) (hSN : ∀ i ∈ S, i < N) (hqf : q ≤ f) (hfK : f + 1 ≤ K')
    (hnf : n = f + 1 + rnum (f + 1) - 1) (hfront : ∀ m, m ≤ n - 1 → gL_front q m ≤ f)
    (hntri : ¬ gL_IsTri (f + 1)) :
    FrontC R a (S ∪ Ico N (N + E)) (f + 1) := by
  obtain ⟨P, hP⟩ : ∃ P : Finset (Σ _ : ℕ, ℕ), P = (range (rnum (f + 1))).sigma (fun d => range (d + 1)) :=
    ⟨_, rfl⟩
  have hmem : ∀ x : P, x.1.1 < rnum (f + 1) ∧ x.1.2 ≤ x.1.1 := by
    intro x
    have hx : x.1 ∈ (range (rnum (f + 1))).sigma (fun d => range (d + 1)) := hP ▸ x.2
    rw [Finset.mem_sigma, mem_range, mem_range] at hx
    omega
  have hval : ∀ x : P, q < f + 1 + x.1.1 ∧ f + 1 + x.1.1 ≤ n ∧
      gL_front q (f + 1 + x.1.1 - 1) < f + 1 + x.1.2 ∧ f + 1 + x.1.2 ≤ f + 1 + x.1.1 := by
    intro x
    obtain ⟨h1, h2⟩ := hmem x
    have := hfront (f + 1 + x.1.1 - 1) (by omega)
    omega
  have hpick : ∀ x : P, ∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ S ∪ Ico N (N + E) ∧
      R.IsRow a r (min (f + 1 + x.1.2) K') ν ∧
      r (gL_stageOf free q N (f + 1 + x.1.1) (f + 1 + x.1.2)) ≠ 0 ∧
      ∀ i ∈ r.support, i ≤ gL_stageOf free q N (f + 1 + x.1.1) (f + 1 + x.1.2) := fun x =>
    hst.tops _ (by rw [mem_Ioc]; exact ⟨(hval x).1, (hval x).2.1⟩) _ (hval x).2.2.1 (hval x).2.2.2
  choose rows fns hS hrow hne hle using hpick
  have hN1 : 1 ≤ N := by have := hSN 0 hS0; omega
  refine gL_surplus R rows fns (fun x => gL_stageOf free q N (f + 1 + x.1.1) (f + 1 + x.1.2)) ?_
    (mem_union_left _ hS0) (fun x => R.mono (by omega) (hrow x)) hS ?_ ?_ hne hle
  · rw [Fintype.card_coe, hP, Finset.card_sigma]
    simp only [card_range]
    rw [gQ_sum_succ_tri]
    exact gL_tri_rnum_of_not_tri hntri
  · intro x y hxy
    have hx := hval x
    have hy := hval y
    obtain ⟨h1, h2⟩ := gQ_stageOf_inj free hx.1 hx.2.2.1 hx.2.2.2 hy.1 hy.2.2.1 hy.2.2.2 hxy
    apply Subtype.ext
    exact Sigma.ext (by omega) (heq_of_eq (by omega))
  · intro x
    have := gQ_stageOf_ge free q N (f + 1 + x.1.1) (f + 1 + x.1.2)
    omega

/-- **One step of the induction**: layer `n` (`gL_layer`), the claim for `n` (`gL_claim_front`), the free stage
(`gL_free_stage`) or the surplus null row (`gL_surplus`). -/
theorem gL_inv_step [CharZero K] (R : RowNotion K) (free : ℕ → Prop) [DecidablePred free] {q K' L : ℕ}
    (Avoid : Finset K) {a0 : RK.Tab K} {N : ℕ} {S : Finset ℕ}
    (hqK : q < K') (hfree : ∀ f, q < f → f < K' → gL_IsTri f → free f)
    (hS0 : 0 ∈ S) (hSN : ∀ i ∈ S, i < N) (hLq : L ≤ q) (hfit : R.Fits K' L)
    {n : ℕ} (hn : q < n) (hnh : n ≤ gL_top K') {a : RK.Tab K}
    (hI : gL_Inv R free q K' L Avoid a0 N S (n - 1) a) :
    ∃ a' : RK.Tab K, gL_Inv R free q K' L Avoid a0 N S n a' := by
  obtain ⟨a', hpost⟩ := gQ_post R free Avoid hqK hS0 hSN hLq hfit hn hnh rfl rfl (gQ_st_of_inv hI)
  have hqf : q ≤ gL_front q (n - 1) := gL_le_front q (n - 1)
  have hstep := gQ_count_succ free (q := q) (m := n - 1) (by omega)
  rw [show n - 1 + 1 = n by omega] at hstep
  have hmono : gL_front q (n - 1) ≤ gL_front q n := gL_front_mono q (by omega)
  have hsucc : gL_front q n ≤ gL_front q (n - 1) + 1 := by
    have := gL_front_succ_le q (n - 1)
    rwa [show n - 1 + 1 = n by omega] at this
  have hfK : gL_front q n ≤ K' := gL_front_le_K hqK.le hnh
  have hin : gL_front q n ≤ n := gL_front_le_self hn.le
  rcases (show gL_front q n = gL_front q (n - 1) ∨ gL_front q n = gL_front q (n - 1) + 1 by omega)
    with hmv | hmv
  · -- the front stays
    have hc : gL_countAfter free q n = gL_countAfter free q (n - 1) + (n - gL_front q (n - 1)) := by
      rw [hmv] at hstep; omega
    refine ⟨a', gQ_inv_of_st ?_⟩
    rw [hc, hmv]; exact hpost
  · -- the front moves to `i = f + 1`: (a) at `i` by the claim
    have hlay : ∀ l b, l + b ≤ n - gL_front q n → ∃ r : ℕ →₀ K,
        r.support ⊆ S ∪ Ico N (N + (gL_countAfter free q (n - 1) + (n - gL_front q (n - 1)))) ∧
        R.IsRow a' r (gL_front q n) (gL_mulFn (gL_psi (gL_top K') (n - l)) (X ^ b)) := by
      intro l b hlb
      have hf' := gL_front_mono q (show n - l - 1 ≤ n - 1 by omega)
      obtain ⟨r, hr, hrow⟩ := hpost.layers (n - l) (by rw [mem_Ioc]; omega) (gL_front q n) (by omega)
        (by omega) (X ^ b) (by rw [natDegree_X_pow]; omega)
      refine ⟨r, hr, ?_⟩
      rwa [min_eq_left hfK] at hrow
    have hA := gL_claim_front R (mem_union_left _ hS0) hnh hin (gL_front_move hn hmv) hlay
    have hfil := gQ_fil_succ free hqf
    rw [← hmv] at hfil
    by_cases hfr : free (gL_front q n)
    · -- a free stage
      simp only [hfr, ↓reduceIte] at hfil
      have hc : gL_countAfter free q n =
          (gL_countAfter free q (n - 1) + (n - gL_front q (n - 1))) + 1 := by omega
      have hA' : FrontA R a' (S ∪ Ico N (N + (gL_countAfter free q (n - 1) + (n - gL_front q (n - 1)))))
          (gL_front q (n - 1) + 1) := by rw [← hmv]; exact hA
      obtain ⟨a'', h''⟩ := gQ_st_free R free hSN (by omega) (R.fits_mono (by omega) hfit) hpost hA'
      refine ⟨a'', gQ_inv_of_st ?_⟩
      rw [hc, hmv]; exact h''
    · -- no free stage: the null row from the surplus (if `i < K'`)
      simp only [hfr, ↓reduceIte] at hfil
      have hc : gL_countAfter free q n = gL_countAfter free q (n - 1) + (n - gL_front q (n - 1)) := by
        omega
      refine ⟨a', gQ_inv_of_st ?_⟩
      rw [hc]
      refine gQ_st_front hpost hA ?_ ?_
      · intro _ hor
        rcases hor with hlt | hfr'
        · have hnt : ¬ gL_IsTri (gL_front q (n - 1) + 1) := by
            rw [← hmv]; exact fun ht => hfr (hfree _ (by omega) hlt ht)
          have hC := gQ_surplus_front R free hpost hS0 hSN hqf (by omega)
            (gQ_move_first rfl hmv)
            (fun m hm => gL_front_mono q hm) hnt
          rw [hmv]; exact hC
        · exact absurd hfr' hfr
      · intro hall _
        exact absurd (hall _ (by omega) hfK) hfr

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
  have hind : ∀ d, q + d ≤ gL_top K' → ∃ a' : RK.Tab K, gL_Inv R free q K' L Avoid a N S (q + d) a' := by
    intro d
    induction d with
    | zero => intro _; exact ⟨a, gL_inv_base R free Avoid hinj hacc hA hC⟩
    | succ d ih =>
      intro hd
      obtain ⟨a1, h1⟩ := ih (by omega)
      exact gL_inv_step R free Avoid hqK hfree hS0 hSN hLq hfit (n := q + (d + 1)) (by omega) hd
        (by rw [show q + (d + 1) - 1 = q + d by omega]; exact h1)
  have hqh : q ≤ gL_top K' := by
    have := ga_one_le_rnum (show 1 ≤ K' by omega)
    unfold gL_top; omega
  obtain ⟨a', h⟩ := hind (gL_top K' - q) (by omega)
  rw [show q + (gL_top K' - q) = gL_top K' by omega] at h
  have hc := gL_countAfter_top free hqK
  have hf := gL_front_top (q := q) hqK
  have h2 := h.inj
  have h3 := h.avoid
  have h4 := h.acc
  have h5 := h.frontA
  have h6 := h.frontC
  have h7 := h.frontB
  rw [hc] at h2 h3 h4
  rw [hc, hf] at h5 h6 h7
  refine ⟨a', h.agree, h2, h3, h4, h5, fun hK => h6 (by omega) (Or.inr hK), h7⟩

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
  obtain ⟨a', h1, h2, h3, -, h5, -, -⟩ := gL_pipeline R (fun f => f < K' ∧ gL_IsTri f) Avoid hqK
    (fun f _ hf ht => ⟨hf, ht⟩) hS0 hSN hinj hacc hLq hfit hA hC
  have e : gL_pipeCount (fun f => f < K' ∧ gL_IsTri f) q K' = Delta q K' + tauCnt q K' := by
    unfold gL_pipeCount; rw [gL_free_count_tri]
  rw [e] at h2 h3 h5
  exact ⟨a', h1, h2, h3, h5⟩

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
  obtain ⟨a', h1, h2, h3, -, h5, h6, h7⟩ := gL_pipeline R (fun _ => True) Avoid hqK
    (fun _ _ _ _ => trivial) hS0 hSN hinj hacc hLq hfit hA hC
  have e : gL_pipeCount (fun _ => True) q K' = Delta q K' + (K' - q) := by
    unfold gL_pipeCount; rw [gL_free_count_all]
  rw [e] at h2 h3 h5 h6 h7
  exact ⟨a', h1, h2, h3, h5, h7 (fun _ _ _ => trivial) hB, h6 trivial⟩

/-! ## The linear system from one stage (the second system of PROOF step 5; CONSTRUCT Theorem 1 + ORDINARY) -/

/-- At the start (one stage, `S = {0}`) the front is 0: `ν(1) δ_0` has order 0 and functional `ν` on `P_0`. -/
theorem gL_start_frontA (R : RowNotion K) (a : RK.Tab K) : FrontA R a {0} 0 := by
  intro ν
  refine ⟨ν 1 • Finsupp.single 0 1, Finsupp.support_smul.trans Finsupp.support_single_subset, ?_⟩
  refine R.congr_fn (fun f hf => ?_) (R.smul (ν 1) (R.delta a 0))
  rw [Polynomial.eq_C_of_natDegree_le_zero hf]
  simp only [LinearMap.smul_apply, gL_evalFn, Polynomial.leval_apply, eval_one, smul_eq_mul, gQ_fn_C]
  ring

theorem gL_start_frontB (R : RowNotion K) (a : RK.Tab K) : FrontB R a {0} 0 := by
  intro v hv
  rw [mem_singleton] at hv
  subst hv
  exact ⟨Finsupp.single 0 1, gL_evalFn 0, Finsupp.support_single_subset, R.delta a 0, by simp⟩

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
  obtain ⟨a', -, h2, h3, h4, h5, h6⟩ := gL_pipeline_all (gL_linNotion (K := K)) (a := fun _ _ => 0)
    (N := 1) (q := 0) (K' := e) (L := 0) (S := {0}) Avoid (by omega) (mem_singleton_self 0) (by simp)
    (by simp) (fun _ _ => trivial) le_rfl trivial (gL_start_frontA _ _) (gL_start_frontB _ _)
    (fun h => absurd h (by omega))
  have hs : ({0} : Finset ℕ) ∪ Ico 1 (1 + (Delta 0 e + (e - 0))) = range (1 + (Delta 0 e + e)) := by
    ext i; simp only [mem_union, mem_singleton, mem_Ico, mem_range]; omega
  rw [hs] at h2 h4 h5 h6
  simp only [Nat.sub_zero] at h3
  exact ⟨a', h2, h3, h4, h5, h6⟩

end RKGen

end
