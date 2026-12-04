import RKBound.Witness.Tableau

/-!
# Witness: coverage of all rooted trees by the closed value tables (blueprint Section 4.3)

Strong induction on the order of a list of trees (`orderL`): the head of a list `t₁ :: rest`
is covered through T1 (`A Φ(t₁)` and the density `k * g`, `k = order t₁`, by the definition of
`atvD`), the rest by induction, and their product by the closure condition T2. No sibling
permutation and no canonical enumeration of trees is used: every *ordered* list of children is
covered. Everything here holds over any field `K` of characteristic 0 and any certificate data
`D` with `CertOK D`.
-/

open Finset BigOperators RK.RTree

set_option linter.unusedSectionVars false

namespace RK.Witness

variable {K : Type*} [Field K] [CharZero K]

theorem wit_orderL_cons (t : RTree) (ts : List RTree) :
    orderL (t :: ts) = t.order + orderL ts := rfl

theorem wit_gammaL_cons (t : RTree) (ts : List RTree) :
    gammaL (t :: ts) = t.gamma * gammaL ts := rfl

theorem wit_order_node (ts : List RTree) : (RTree.node ts).order = 1 + orderL ts := rfl

theorem wit_gamma_node (ts : List RTree) :
    (RTree.node ts).gamma = (1 + orderL ts) * gammaL ts := rfl

theorem wit_ew_node (a : Tab K) (ts : List RTree) : ew a (RTree.node ts) = ewL a ts := rfl

theorem wit_ewL_cons (a : Tab K) (t : RTree) (ts : List RTree) (i : ℕ) :
    ewL a (t :: ts) i = mulA a (ew a t) i * ewL a ts i := rfl

mutual
theorem cv_gamma_pos : ∀ t : RTree, 0 < t.gamma
  | .node ts => by
      rw [wit_gamma_node]
      exact Nat.mul_pos (by omega) (cv_gammaL_pos ts)
theorem cv_gammaL_pos : ∀ ts : List RTree, 0 < gammaL ts
  | [] => by simp [gammaL]
  | t :: ts => by
      rw [wit_gammaL_cons]
      exact Nat.mul_pos (cv_gamma_pos t) (cv_gammaL_pos ts)
end

theorem wit_gamma_pos (t : RTree) : 0 < t.gamma := by
  exact cv_gamma_pos t

theorem wit_gammaL_pos (ts : List RTree) : 0 < gammaL ts := by
  exact cv_gammaL_pos ts

theorem wit_mem_atvD {D : Data} {i : ℕ} {e : TV} (he : e ∈ D.tab i) :
    (e.aphi, (i + 1) * e.g) ∈ atvD D (i + 1) := by
  unfold atvD
  rw [Nat.add_sub_cancel]
  exact List.mem_map.mpr ⟨e, he, rfl⟩

theorem wit_mem_fvD {D : Data} {n : ℕ} {e : TV} (he : e ∈ D.tab n) : (e.phi, e.g) ∈ fvD D n := by
  exact List.mem_map.mpr ⟨e, he, rfl⟩

theorem wit_exists_of_mem_fvD {D : Data} {n : ℕ} {x : List E × ℕ} (hx : x ∈ fvD D n) :
    ∃ e ∈ D.tab n, e.phi = x.1 ∧ e.g = x.2 := by
  obtain ⟨e, he, rfl⟩ := List.mem_map.mp hx
  exact ⟨e, he, rfl, rfl⟩

/-- The head step: a tree `node cs` (children covered by `e1`) followed by a list `rest`
(covered by `e2`) has the stage values of `had (A φ₁) φ₂`. -/
theorem cv_head {D : Data} (hc : CertOK D) {t y : K} (hp : IsPoint D.T t y)
    {cs rest : List RTree} {e1 e2 : TV} (hm : orderL cs ≤ 7) (he1 : e1 ∈ D.tab (orderL cs))
    (hv1 : ∀ i < 13, ewL (aR D t y) cs i = evV t y e1.phi i) (hl1 : e1.phi.length = 13)
    (hv2 : ∀ i < 13, ewL (aR D t y) rest i = evV t y e2.phi i) (hl2 : e2.phi.length = 13) :
    (∀ i < 13, ewL (aR D t y) (RTree.node cs :: rest) i =
        evV t y (had D.T e1.aphi e2.phi) i) ∧
      (had D.T e1.aphi e2.phi).length = 13 := by
  have hA := hc.t1 _ hm e1 he1
  have hlA : e1.aphi.length = 13 := by
    rw [← hA, length_matvec, (A_shape hc.rowsA).1]
  refine ⟨fun i hi => ?_, by rw [length_had, hlA, hl2]; rfl⟩
  rw [wit_ewL_cons, wit_ew_node, evV_had D.T hp _ _ (by rw [hlA, hl2]; simpa using hi),
    hv2 i hi, ← hA, matvec_ev hp hc.rowsA hl1 hi]
  congr 1
  simp only [mulA]
  exact Finset.sum_congr rfl fun j hj => by rw [hv1 j (lt_trans (Finset.mem_range.mp hj) hi)]

/-- Every list of trees of total order `n ≤ 7` has its value in the table `D.tab n`. -/
theorem cover_forest {D : Data} (hc : CertOK D) {t y : K} (hp : IsPoint D.T t y) :
    ∀ n ≤ 7, ∀ ts : List RTree, orderL ts = n →
      ∃ e ∈ D.tab n, (∀ i < 13, ewL (aR D t y) ts i = evV t y e.phi i) ∧
        e.g = gammaL ts ∧ e.phi.length = 13 := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
  intro hn ts hts
  cases ts with
  | nil =>
    have h0 : n = 0 := by rw [← hts]; rfl
    subst h0
    obtain ⟨e, he, h1, h2⟩ := wit_exists_of_mem_fvD hc.t0
    change e.phi = List.replicate 13 ONE at h1
    change e.g = 1 at h2
    refine ⟨e, he, fun i hi => ?_, ?_, ?_⟩
    · rw [h1, evV_replicate_ONE t y hi]; rfl
    · rw [h2]; rfl
    · rw [h1, List.length_replicate]
  | cons c rest =>
    cases c with
    | node cs =>
    have hn' : n = 1 + orderL cs + orderL rest := by
      rw [← hts, wit_orderL_cons, wit_order_node]
    obtain ⟨e1, he1, hv1, hg1, hl1⟩ := ih (orderL cs) (by omega) (by omega) cs rfl
    obtain ⟨e2, he2, hv2, hg2, hl2⟩ := ih (orderL rest) (by omega) (by omega) rest rfl
    obtain ⟨hv, hl⟩ := cv_head hc hp (by omega) he1 hv1 hl1 hv2 hl2
    have h3 := hc.t2 (orderL cs) (orderL rest) (by omega) _ (wit_mem_atvD he1) _
      (wit_mem_fvD he2)
    obtain ⟨e3, he3, hphi, hg3⟩ := wit_exists_of_mem_fvD h3
    change e3.phi = had D.T e1.aphi e2.phi at hphi
    change e3.g = (orderL cs + 1) * e1.g * e2.g at hg3
    rw [show orderL cs + orderL rest + 1 = n by omega] at he3
    refine ⟨e3, he3, fun i hi => ?_, ?_, ?_⟩
    · rw [hphi]; exact hv i hi
    · rw [hg3, hg1, hg2, wit_gammaL_cons, wit_gamma_node]; ring
    · rw [hphi]; exact hl

/-- Every tree of order `≤ 8` is covered by the table of its children's order. -/
theorem cover_tree {D : Data} (hc : CertOK D) {t y : K} (hp : IsPoint D.T t y) (tr : RTree)
    (h : tr.order ≤ 8) :
    ∃ e ∈ D.tab (tr.order - 1), (∀ i < 13, ew (aR D t y) tr i = evV t y e.phi i) ∧
      tr.gamma = tr.order * e.g ∧ e.phi.length = 13 := by
  cases tr with
  | node cs =>
  rw [wit_order_node] at h ⊢
  obtain ⟨e, he, hv, hg, hl⟩ := cover_forest hc hp (orderL cs) (by omega) cs rfl
  rw [Nat.add_sub_cancel_left]
  refine ⟨e, he, fun i hi => ?_, ?_, hl⟩
  · rw [wit_ew_node]; exact hv i hi
  · rw [wit_gamma_node, hg]

/-- The certificate gives order 9 with 13 stages at every point of the tower, over every field
of characteristic 0. -/
theorem hasOrder_of_cert {D : Data} (hc : CertOK D) {t y : K} (hp : IsPoint D.T t y) :
    HasOrder (aR D t y) (bR D t y) 13 9 := by
  intro tr htr
  have hγ : ((tr.gamma : ℕ) : K) ≠ 0 := by exact_mod_cast (wit_gamma_pos tr).ne'
  rw [dot_bR]
  cases tr with
  | node cs =>
  rw [wit_order_node] at htr
  rcases Nat.lt_or_ge (orderL cs) 8 with h8 | h9
  · obtain ⟨e, he, hv, hg, hl⟩ := cover_tree hc hp (RTree.node cs) (by rw [wit_order_node]; omega)
    rw [wit_order_node, Nat.add_sub_cancel_left] at he
    rw [wit_order_node] at hg
    have hr := hc.t3 (orderL cs) (by omega) _ (wit_mem_fvD he)
    change resOK D.T D.b e.phi ((orderL cs + 1) * e.g) = true at hr
    rw [show (orderL cs + 1) * e.g = (RTree.node cs).gamma by rw [hg]; ring] at hr
    have hs : ∑ i ∈ range 13, evV t y D.b i * ew (aR D t y) (RTree.node cs) i =
        ∑ i ∈ range 13, evV t y D.b i * evV t y e.phi i :=
      Finset.sum_congr rfl fun i hi => by rw [hv i (Finset.mem_range.mp hi)]
    rw [hs]
    exact resOK_sound D.T hp D.b e.phi _ 13 hc.shapeb hl hγ hr
  · have h8 : orderL cs = 8 := by omega
    cases cs with
    | nil => exact absurd h8 (by decide)
    | cons c rest =>
    cases c with
    | node cc =>
    have hsplit : orderL (RTree.node cc :: rest) = 1 + orderL cc + orderL rest := by
      rw [wit_orderL_cons, wit_order_node]
    obtain ⟨e1, he1, hv1, hg1, hl1⟩ := cover_forest hc hp (orderL cc) (by omega) cc rfl
    obtain ⟨e2, he2, hv2, hg2, hl2⟩ := cover_forest hc hp (orderL rest) (by omega) rest rfl
    obtain ⟨hv, hl⟩ := cv_head hc hp (by omega) he1 hv1 hl1 hv2 hl2
    rw [show orderL rest = 7 - orderL cc by omega] at he2
    have hr := hc.t4 (orderL cc) (by omega) _ (wit_mem_atvD he1) _ (wit_mem_fvD he2)
    change resOK D.T D.b (had D.T e1.aphi e2.phi) (9 * ((orderL cc + 1) * e1.g * e2.g)) = true
      at hr
    rw [show 9 * ((orderL cc + 1) * e1.g * e2.g) = (RTree.node (RTree.node cc :: rest)).gamma by
      rw [wit_gamma_node, h8, wit_gammaL_cons, wit_gamma_node, ← hg1, ← hg2]; ring] at hr
    have hs : ∑ i ∈ range 13, evV t y D.b i * ew (aR D t y) (RTree.node (RTree.node cc :: rest)) i =
        ∑ i ∈ range 13, evV t y D.b i * evV t y (had D.T e1.aphi e2.phi) i :=
      Finset.sum_congr rfl fun i hi => by rw [wit_ew_node, hv i (Finset.mem_range.mp hi)]
    rw [hs]
    exact resOK_sound D.T hp D.b _ _ 13 hc.shapeb hl hγ hr

end RK.Witness
