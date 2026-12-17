import Mathlib
import RKShort.Attain.Model

/-!
# Soundness of the certificate checker (part attB)

Steps 4–6 of "Proof plan for `check_sound`" (`lean/notes/short/att_blueprint.md`); the span-closure lemma of
`realization/checks/tools/spancheck/NOTES.md`, Section 1 (D. K. Zhang's idea).

* Tree vectors. For a list of trees `ts` (the children of `node ts`), `attB_JL M ts = (Φ(node ts), e x^g)` with
  grade `g = orderL ts = |node ts| - 1` and `e = 1 / gammaL ts = |node ts| / γ(node ts)`.
  (J0) `attB_JL M [] = leafK`; (J1) `attB_JL M [node us] = EK M p (attB_JL M us)`;
  (J2) `attB_JL M (t :: ts) = MK p (attB_JL M [t]) (attB_JL M ts)` (no reordering of children).
* Closure. `attB_S g` is the span of the evaluated basis vectors of grade `≤ g`; `EK` maps `attB_S g` into
  `attB_S (g + 1)` and `MK` maps `attB_S g₁ × attB_S g₂` into `attB_S (g₁ + g₂)` (the checker's tests); by
  induction on the order, `attB_JL M ts ∈ attB_S (orderL ts)`.
* Conclusion. `lK` vanishes on every `attB_S g` (the `lval` tests), and `lK (attB_JL M ts) = b ⬝ Φ - 1/γ`.
-/

open Matrix

namespace RKShort.Attain

open RK

variable {R : Type} {ar : Arith R} {K : Type*} [Field K] {s : ℕ}

/-! ## Equations of the tree functions -/

theorem attB_order_node (us : List RTree) : (RTree.node us).order = RTree.orderL us + 1 := by
  simp [RTree.order, Nat.add_comm]

theorem attB_orderL_nil : RTree.orderL [] = 0 := by simp [RTree.orderL]

theorem attB_orderL_cons (t : RTree) (ts : List RTree) :
    RTree.orderL (t :: ts) = t.order + RTree.orderL ts := by simp [RTree.orderL]

theorem attB_gamma_node (us : List RTree) :
    (RTree.node us).gamma = (RTree.orderL us + 1) * RTree.gammaL us := by
  simp [RTree.gamma, attB_order_node]

theorem attB_gammaL_nil : RTree.gammaL [] = 1 := by simp [RTree.gammaL]

theorem attB_gammaL_cons (t : RTree) (ts : List RTree) :
    RTree.gammaL (t :: ts) = t.gamma * RTree.gammaL ts := by simp [RTree.gammaL]

theorem attB_mEw_node (M : Matrix (Fin s) (Fin s) K) (us : List RTree) :
    mEw M (RTree.node us) = mEwL M us := by simp [mEw]

theorem attB_mEwL_nil (M : Matrix (Fin s) (Fin s) K) : mEwL M [] = fun _ => 1 := by simp [mEwL]

theorem attB_mEwL_cons (M : Matrix (Fin s) (Fin s) K) (t : RTree) (ts : List RTree) :
    mEwL M (t :: ts) = fun i => (M *ᵥ mEw M t) i * mEwL M ts i := by simp [mEwL]

/-- Induction on lists of children: `[]`, a single child `node us`, or at least two children split as the first
child and the rest. -/
theorem attB_ind (P : List RTree → Prop) (h0 : P [])
    (h1 : ∀ us, P us → P [RTree.node us])
    (h2 : ∀ t t' rest, P [t] → P (t' :: rest) → P (t :: t' :: rest)) : ∀ ts, P ts := by
  suffices H : ∀ n, ∀ ts, RTree.orderL ts < n → P ts from fun ts => H _ ts (Nat.lt_succ_self _)
  intro n
  induction n with
  | zero => intro ts h; omega
  | succ n ih =>
    intro ts hts
    rcases ts with _ | ⟨⟨us⟩, _ | ⟨t', rest⟩⟩
    · exact h0
    · apply h1; apply ih
      rw [attB_orderL_cons, attB_orderL_nil, attB_order_node] at hts; omega
    · have h1t := RTree.order_pos (RTree.node us)
      have h1t' := RTree.order_pos t'
      rw [attB_orderL_cons, attB_orderL_cons] at hts
      apply h2
      · apply ih; rw [attB_orderL_cons, attB_orderL_nil]; omega
      · apply ih; rw [attB_orderL_cons]; omega

theorem attB_gammaL_pos : ∀ ts : List RTree, 0 < RTree.gammaL ts := by
  refine attB_ind _ (by rw [attB_gammaL_nil]; omega) (fun us h => ?_) (fun t t' rest h h' => ?_)
  · rw [attB_gammaL_cons, attB_gammaL_nil, attB_gamma_node]
    exact Nat.mul_pos (Nat.mul_pos (Nat.succ_pos _) h) Nat.one_pos
  · rw [attB_gammaL_cons, attB_gammaL_nil, Nat.mul_one] at h
    rw [attB_gammaL_cons]
    exact Nat.mul_pos h h'

/-! ## Tree vectors (step 4) -/

/-- The joint vector of `node ts`: `(Φ(node ts), x ↦ x^g / gammaL ts)` with `g = orderL ts`. -/
def attB_JL (M : Matrix (Fin s) (Fin s) K) (ts : List RTree) : MSpace K s :=
  (mEwL M ts, fun k => if k = RTree.orderL ts then ((RTree.gammaL ts : ℕ) : K)⁻¹ else 0)

/-- (J0) The leaf. -/
theorem attB_JL_nil (M : Matrix (Fin s) (Fin s) K) : attB_JL M [] = (leafK : MSpace K s) := by
  refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
  · simp [attB_JL, leafK, attB_mEwL_nil]
  · simp [attB_JL, leafK, attB_orderL_nil, attB_gammaL_nil]

/-- (J1) Extension. -/
theorem attB_JL_ext [CharZero K] (M : Matrix (Fin s) (Fin s) K) (p : ℕ) (us : List RTree)
    (hp : RTree.orderL us + 1 < p) :
    attB_JL M [RTree.node us] = EK M p (attB_JL M us) := by
  rw [EK_apply]
  refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
  · simp only [attB_JL, attB_mEwL_cons, attB_mEwL_nil, attB_mEw_node, mul_one]
  · simp only [attB_JL, attB_orderL_cons, attB_orderL_nil, attB_order_node, attB_gammaL_cons,
      attB_gammaL_nil, attB_gamma_node, add_zero, mul_one]
    have hg : ((RTree.gammaL us : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (attB_gammaL_pos us).ne'
    split_ifs with h1 h2 h3 h3
    · subst h1
      rw [Nat.cast_mul, mul_inv, div_eq_mul_inv, mul_comm]
    · exfalso; omega
    · exfalso; omega
    · exfalso; omega
    · rw [zero_div]
    · rfl

/-- (J2) Product: the first child against the others. -/
theorem attB_JL_mul (M : Matrix (Fin s) (Fin s) K) (p : ℕ) (t : RTree) (ts : List RTree)
    (hp : RTree.orderL (t :: ts) < p) :
    attB_JL M (t :: ts) = MK p (attB_JL M [t]) (attB_JL M ts) := by
  rw [MK_apply]
  refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
  · simp only [attB_JL, attB_mEwL_cons, attB_mEwL_nil, mul_one, Pi.mul_apply]
  · simp only [attB_JL, attB_orderL_cons, attB_orderL_nil, attB_gammaL_cons, attB_gammaL_nil, add_zero,
      mul_one] at hp ⊢
    simp only [ite_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_range]
    split_ifs <;> first | rfl | (exfalso; omega) | (rw [mul_zero]) | (rw [Nat.cast_mul, mul_inv])

/-! ## Closure (step 5) -/

/-- The span of the evaluated basis vectors of grade `≤ g`. -/
def attB_S (ev : ar.Eval K) (c : Cert R) (g : ℕ) : Submodule K (MSpace K c.s) :=
  Submodule.span K ((fun e : BVec R => evJ ev c.s c.p e.v) '' {e | e ∈ basis ar c ∧ e.grade ≤ g})

theorem attB_S_mono (ev : ar.Eval K) (c : Cert R) {g g' : ℕ} (h : g ≤ g') :
    attB_S ev c g ≤ attB_S ev c g' :=
  Submodule.span_mono (Set.image_mono fun _ he => ⟨he.1, he.2.trans h⟩)

theorem attB_mem_S (ev : ar.Eval K) (c : Cert R) {e : BVec R} (he : e ∈ basis ar c) {g : ℕ}
    (hg : e.grade ≤ g) : evJ ev c.s c.p e.v ∈ attB_S ev c g :=
  Submodule.subset_span ⟨e, ⟨he, hg⟩, rfl⟩

/-- `EK` maps `S_g` into `S_{g+1}` (the extension tests). -/
theorem attB_S_ext [CharZero K] (ev : ar.Eval K) (c : Cert R) (F : CheckFacts ar c) {g : ℕ}
    (hg : g + 2 ≤ c.p) : ∀ x ∈ attB_S ev c g, EK (c.mat ev) c.p x ∈ attB_S ev c (g + 1) := by
  intro x hx
  have key : attB_S ev c g ≤ (attB_S ev c (g + 1)).comap (EK (c.mat ev) c.p) := by
    rw [attB_S, Submodule.span_le]
    rintro _ ⟨e, ⟨he, heg⟩, rfl⟩
    have hlen := F.len_basis e he
    have h1 := F.ext_ok e he (by omega)
    have hext := extJ_len (ar := ar) c.A e.v hlen.2 F.one_le_p
    rw [F.len_A] at hext
    have h2 := evJ_mem_span_of_inSpan ev F.len_basis hext h1
    rw [evJ_extJ ev F.len_A F.len_rows hlen] at h2
    rw [Cert.mat_eq]
    exact attB_S_mono ev c (by omega) h2
  exact key hx

/-- `MK` maps `S_{g₁} × S_{g₂}` into `S_{g₁+g₂}` (the product tests, the leaf as identity). -/
theorem attB_S_mul (ev : ar.Eval K) (c : Cert R) (F : CheckFacts ar c) {g1 g2 : ℕ}
    (hg : g1 + g2 + 1 ≤ c.p) :
    ∀ x ∈ attB_S ev c g1, ∀ y ∈ attB_S ev c g2, MK c.p x y ∈ attB_S ev c (g1 + g2) := by
  have gen : ∀ e ∈ basis ar c, e.grade ≤ g1 → ∀ f ∈ basis ar c, f.grade ≤ g2 →
      MK c.p (evJ ev c.s c.p e.v) (evJ ev c.s c.p f.v) ∈ attB_S ev c (g1 + g2) := by
    intro e he heg f hf hfg
    rcases (mem_basis c e).1 he with rfl | heB
    · rw [evJ_leafB ev F.one_le_p, MK_leafK _ _ (evJ_trunc ev _ _ _)]
      exact attB_mem_S ev c hf (by omega)
    rcases (mem_basis c f).1 hf with rfl | hfB
    · rw [evJ_leafB ev F.one_le_p, MK_comm, MK_leafK _ _ (evJ_trunc ev _ _ _)]
      exact attB_mem_S ev c he (by omega)
    have hle := F.len_basis e he
    have hlf := F.len_basis f hf
    rcases F.mul_ok e heB f hfB (by omega) with h | h
    · have hm := evJ_mem_span_of_inSpan ev F.len_basis (mulJ_len _ _ hle hlf) h
      rw [evJ_mulJ ev hle hlf] at hm
      exact attB_S_mono ev c (by omega) hm
    · have hm := evJ_mem_span_of_inSpan ev F.len_basis (mulJ_len _ _ hlf hle) h
      rw [evJ_mulJ ev hlf hle, MK_comm] at hm
      exact attB_S_mono ev c (by omega) hm
  intro x hx y hy
  rw [attB_S] at hx hy
  induction hx using Submodule.span_induction with
  | mem x hx' =>
    obtain ⟨e, ⟨he, heg⟩, rfl⟩ := hx'
    induction hy using Submodule.span_induction with
    | mem y hy' =>
      obtain ⟨f, ⟨hf, hfg⟩, rfl⟩ := hy'
      exact gen e he heg f hf hfg
    | zero => simp
    | add y y' _ _ h1 h2 => rw [map_add]; exact add_mem h1 h2
    | smul a y _ h1 => rw [map_smul]; exact Submodule.smul_mem _ a h1
  | zero => simp
  | add x x' _ _ h1 h2 => rw [map_add, LinearMap.add_apply]; exact add_mem h1 h2
  | smul a x _ h1 => rw [map_smul, LinearMap.smul_apply]; exact Submodule.smul_mem _ a h1

/-- **Closure** (Lemma 1 of the spancheck notes): `J(node ts) ∈ S_{|node ts| - 1}`. -/
theorem attB_closure [CharZero K] (ev : ar.Eval K) (c : Cert R) (F : CheckFacts ar c) :
    ∀ ts : List RTree, RTree.orderL ts < c.p →
      attB_JL (c.mat ev) ts ∈ attB_S ev c (RTree.orderL ts) := by
  refine attB_ind _ ?_ ?_ ?_
  · intro _
    rw [attB_JL_nil, attB_orderL_nil, ← evJ_leafB ev F.one_le_p]
    exact attB_mem_S ev c ((mem_basis c _).2 (Or.inl rfl)) le_rfl
  · intro us ih hp
    have ho : RTree.orderL [RTree.node us] = RTree.orderL us + 1 := by
      rw [attB_orderL_cons, attB_orderL_nil, attB_order_node]
    rw [ho] at hp ⊢
    rw [attB_JL_ext _ _ us hp]
    exact attB_S_ext ev c F (by omega) _ (ih (by omega))
  · intro t t' rest ih1 ih2 hp
    have h1t' := RTree.order_pos t'
    have e1 : RTree.orderL (t :: t' :: rest) = t.order + (t'.order + RTree.orderL rest) := by
      rw [attB_orderL_cons, attB_orderL_cons]
    have e2 : RTree.orderL [t] = t.order := by rw [attB_orderL_cons, attB_orderL_nil, Nat.add_zero]
    have e3 : RTree.orderL (t' :: rest) = t'.order + RTree.orderL rest := attB_orderL_cons _ _
    have ho : RTree.orderL (t :: t' :: rest) = RTree.orderL [t] + RTree.orderL (t' :: rest) := by
      omega
    have hp1 : RTree.orderL [t] < c.p := by omega
    have hp2 : RTree.orderL (t' :: rest) < c.p := by omega
    rw [attB_JL_mul _ _ t _ hp, ho]
    rw [ho] at hp
    exact attB_S_mul ev c F (by omega) _ (ih1 hp1) _ (ih2 hp2)

/-! ## Conclusion (step 6) -/

/-- `lK` vanishes on every `S_g` (the `lval` tests). -/
theorem attB_lK_S [CharZero K] (ev : ar.Eval K) (c : Cert R) (F : CheckFacts ar c) (g : ℕ) :
    ∀ x ∈ attB_S ev c g, lK (c.wts ev) c.p x = 0 := by
  intro x hx
  have key : attB_S ev c g ≤ LinearMap.ker (lK (c.wts ev) c.p) := by
    rw [attB_S, Submodule.span_le]
    rintro _ ⟨e, ⟨he, _⟩, rfl⟩
    show lK (c.wts ev) c.p (evJ ev c.s c.p e.v) = 0
    rw [Cert.wts_eq, ← psi_lval ev F.len_b (F.len_basis e he)]
    exact ev.map_isZero _ (F.lval_zero e he)
  exact key hx

/-- **Soundness of the checker** (span-closure lemma): if `check ar c = true`, the evaluated tableau satisfies
every rooted-tree order condition through order `c.p`, over any field of characteristic 0. -/
theorem check_sound [CharZero K] (ev : ar.Eval K) (c : Cert R) (h : check ar c = true) :
    RK.MHasOrder (c.mat ev) (c.wts ev) c.p := by
  have F := checkFacts c h
  intro t ht
  obtain ⟨ts⟩ := t
  have hts : RTree.orderL ts < c.p := by rw [attB_order_node] at ht; omega
  have h0 := attB_lK_S ev c F _ _ (attB_closure ev c F ts hts)
  rw [lK_apply] at h0
  simp only [attB_JL, ite_div, zero_div, Finset.sum_ite_eq', Finset.mem_range, hts, ↓reduceIte] at h0
  rw [sub_eq_zero] at h0
  rw [attB_mEw_node, h0, attB_gamma_node]
  have hg : ((RTree.gammaL ts : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (attB_gammaL_pos ts).ne'
  have hn : ((RTree.orderL ts : ℕ) : K) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (RTree.orderL ts)
  push_cast
  field_simp

end RKShort.Attain
