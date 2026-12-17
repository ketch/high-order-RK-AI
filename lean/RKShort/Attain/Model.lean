import Mathlib
import RKShort.Attain.Cert
import RKShort.Attain.ListEval

/-!
# Model space for the soundness proof of the certificate checker (part att, interface)

Interface between the list computations of `Cert.lean` (steps 2–3 of `att_blueprint.md`, part att) and the
tree argument (steps 4–6, part attB, `Sound.lean`).

* `MSpace K s = (Fin s → K) × (ℕ → K)`: stage part and polynomial coefficients (coefficient `k` of `x^k`; the
  vectors used vanish at `k ≥ p`).
* `EK M p` (extension), `MK p` (truncated product, bilinear), `lK b p` (the functional): linear maps over `K`.
  `leafK = (𝟙, 1)`.
* `evMat`, `evVec`, `evJ`: evaluation of the lists of a certificate by `ψ` (entries outside a list are `ψ 0`;
  polynomial coefficients at `k ≥ p` are `0`).
* Bridge lemmas: `evJ_leafB`, `evJ_extJ`, `evJ_mulJ`, `psi_lval`, `evJ_mem_span_of_inSpan`; length lemmas
  `extJ_len`, `mulJ_len`; model facts `MK_comm`, `MK_leafK`, `evJ_trunc`; the unpacked checker `checkFacts`.
-/

open Matrix

namespace RKShort.Attain

variable {R : Type} {ar : Arith R} {K : Type*} [Field K] {s : ℕ}

/-! ## Model space and operations -/

/-- Model space: stage part and polynomial coefficients. -/
abbrev MSpace (K : Type*) [Field K] (s : ℕ) := (Fin s → K) × (ℕ → K)

/-- Extension `E(v, f) = (M v, ∫₀ f)`, truncated: coefficient `k` is `f (k - 1) / k` for `1 ≤ k < p`, else `0`. -/
def EK (M : Matrix (Fin s) (Fin s) K) (p : ℕ) : MSpace K s →ₗ[K] MSpace K s where
  toFun x := (M *ᵥ x.1, fun k => if 1 ≤ k ∧ k < p then x.2 (k - 1) / (k : K) else 0)
  map_add' x y := by
    refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
    · simp [Matrix.mulVec_add]
    · by_cases hk : 1 ≤ k ∧ k < p <;> simp [hk, add_div]
  map_smul' c x := by
    refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
    · simp [Matrix.mulVec_smul]
    · by_cases hk : 1 ≤ k ∧ k < p <;> simp [hk, mul_div_assoc]

/-- The truncated product, as a function. -/
def att_mkFun (p : ℕ) (x y : MSpace K s) : MSpace K s :=
  (x.1 * y.1, fun k => if k < p then ∑ i ∈ Finset.range (k + 1), x.2 i * y.2 (k - i) else 0)

/-- Product `M((v, f), (w, h)) = (v ∘ w, f h mod x^p)`, bilinear. -/
def MK (p : ℕ) : MSpace K s →ₗ[K] MSpace K s →ₗ[K] MSpace K s :=
  LinearMap.mk₂ K (att_mkFun p)
    (fun x x' y => by
      refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
      · simp [att_mkFun, add_mul]
      · by_cases hk : k < p <;> simp [att_mkFun, hk, add_mul, Finset.sum_add_distrib])
    (fun c x y => by
      refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
      · simp [att_mkFun, mul_assoc]
      · by_cases hk : k < p <;> simp [att_mkFun, hk, Finset.mul_sum, mul_assoc])
    (fun x y y' => by
      refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
      · simp [att_mkFun, mul_add]
      · by_cases hk : k < p <;> simp [att_mkFun, hk, mul_add, Finset.sum_add_distrib])
    (fun c x y => by
      refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
      · simp [att_mkFun]
      · by_cases hk : k < p <;> simp [att_mkFun, hk, Finset.mul_sum]
        exact Finset.sum_congr rfl fun i _ => by ring)

/-- The functional `l(v, f) = b ⬝ v - ∑_{k < p} f k / (k + 1)`. -/
def lK (b : Fin s → K) (p : ℕ) : MSpace K s →ₗ[K] K where
  toFun x := b ⬝ᵥ x.1 - ∑ k ∈ Finset.range p, x.2 k / ((k : K) + 1)
  map_add' x y := by
    simp only [Prod.fst_add, Prod.snd_add, Pi.add_apply, dotProduct_add, add_div, Finset.sum_add_distrib]
    ring
  map_smul' c x := by
    simp only [Prod.smul_fst, Prod.smul_snd, Pi.smul_apply, smul_eq_mul, dotProduct_smul, RingHom.id_apply,
      mul_div_assoc, ← Finset.mul_sum]
    ring

/-- The leaf vector `(𝟙, 1)`. -/
def leafK : MSpace K s := (fun _ => 1, fun k => if k = 0 then 1 else 0)

theorem EK_apply (M : Matrix (Fin s) (Fin s) K) (p : ℕ) (x : MSpace K s) :
    EK M p x = (M *ᵥ x.1, fun k => if 1 ≤ k ∧ k < p then x.2 (k - 1) / (k : K) else 0) := rfl

theorem MK_apply (p : ℕ) (x y : MSpace K s) :
    MK p x y = (x.1 * y.1, fun k => if k < p then ∑ i ∈ Finset.range (k + 1), x.2 i * y.2 (k - i) else 0) :=
  rfl

theorem lK_apply (b : Fin s → K) (p : ℕ) (x : MSpace K s) :
    lK b p x = b ⬝ᵥ x.1 - ∑ k ∈ Finset.range p, x.2 k / ((k : K) + 1) := rfl

/-- `MK` is symmetric. -/
theorem MK_comm (p : ℕ) (x y : MSpace K s) : MK p x y = MK p y x := by
  rw [MK_apply, MK_apply]
  refine Prod.ext (mul_comm _ _) (funext fun k => ?_)
  by_cases hk : k < p
  · simp only [hk, ↓reduceIte]
    rw [← Finset.sum_range_reflect (fun i => y.2 i * x.2 (k - i)) (k + 1)]
    refine Finset.sum_congr rfl fun i hi => ?_
    rw [Finset.mem_range] at hi
    simp only [show k + 1 - 1 - i = k - i by omega, show k - (k - i) = i by omega]
    ring
  · simp [hk]

/-- The leaf is the identity of `MK` on vectors whose coefficients vanish at `k ≥ p`. -/
theorem MK_leafK (p : ℕ) (x : MSpace K s) (hx : ∀ k, p ≤ k → x.2 k = 0) : MK p leafK x = x := by
  rw [MK_apply]
  refine Prod.ext (funext fun i => by simp [leafK]) (funext fun k => ?_)
  by_cases hk : k < p
  · simp [hk, leafK]
  · simp [hk, hx k (by omega)]

/-! ## Evaluation of certificate lists -/

/-- The evaluated matrix (as in `Cert.mat`). -/
def evMat (ev : ar.Eval K) (s : ℕ) (A : List (List R)) : Matrix (Fin s) (Fin s) K :=
  Matrix.of fun i j => ev.ψ ((A.getD i []).getD j ar.zero)

/-- The evaluated weights (as in `Cert.wts`). -/
def evVec (ev : ar.Eval K) (s : ℕ) (b : List R) : Fin s → K := fun i => ev.ψ (b.getD i ar.zero)

/-- The evaluated joint vector: stage entries `ψ (st[i])`, coefficients `ψ (po[k])` for `k < p`, else `0`. -/
def evJ (ev : ar.Eval K) (s p : ℕ) (w : JV R) : MSpace K s :=
  (fun i => ev.ψ (w.st.getD i ar.zero), fun k => if k < p then ev.ψ (w.po.getD k ar.zero) else 0)

theorem Cert.mat_eq (ev : ar.Eval K) (c : Cert R) : c.mat ev = evMat ev c.s c.A := rfl

theorem Cert.wts_eq (ev : ar.Eval K) (c : Cert R) : c.wts ev = evVec ev c.s c.b := rfl

theorem evJ_trunc (ev : ar.Eval K) (s p : ℕ) (w : JV R) : ∀ k, p ≤ k → (evJ ev s p w).2 k = 0 := by
  intro k hk
  simp [evJ, Nat.not_lt.mpr hk]

/-! ## Bridge lemmas (steps 2–3) -/

theorem leafB_grade (s p : ℕ) : (leafB ar s p).grade = 0 := rfl

theorem evJ_leafB (ev : ar.Eval K) {p : ℕ} (hp : 1 ≤ p) : evJ ev s p (leafB ar s p).v = leafK := by
  refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
  · simp [evJ, leafB, leafK, List.getD_eq_getElem?_getD, i.isLt, ev.map_one]
  · cases k with
    | zero => simp [evJ, leafB, leafK, show 0 < p by omega, ev.map_one]
    | succ k =>
      simp only [evJ, leafB, leafK, List.getD_cons_succ, Nat.add_one_ne_zero, ↓reduceIte]
      split_ifs
      · exact att_evL_replicate_zero ev (p - 1) k
      · rfl

theorem extJ_len (A : List (List R)) {p : ℕ} (w : JV R) (hw : w.po.length = p) (hp : 1 ≤ p) :
    (extJ ar A w).st.length = A.length ∧ (extJ ar A w).po.length = p := by
  refine ⟨att_matVec_length _ _, ?_⟩
  show (integ ar w.po).length = p
  rw [att_integ_length _ (by omega), hw]

theorem mulJ_len (w w' : JV R) {s p : ℕ} (hw : w.st.length = s ∧ w.po.length = p)
    (hw' : w'.st.length = s ∧ w'.po.length = p) :
    (mulJ ar w w').st.length = s ∧ (mulJ ar w w').po.length = p := by
  refine ⟨?_, ?_⟩
  · show (vmul ar w.st w'.st).length = s
    rw [att_vmul_length, hw.1, hw'.1, min_self]
  · show (pmul ar w.po w'.po).length = p
    rw [att_pmul_length, hw'.2]

theorem evJ_extJ [CharZero K] (ev : ar.Eval K) {p : ℕ} {A : List (List R)} (hA : A.length = s)
    (hrows : ∀ r ∈ A, r.length = s) {w : JV R} (hw : w.st.length = s ∧ w.po.length = p) :
    evJ ev s p (extJ ar A w) = EK (evMat ev s A) p (evJ ev s p w) := by
  rw [EK_apply]
  refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
  · show att_evL ev (matVec ar A w.st) i = _
    rw [att_evL_matVec ev w.st hw.1 A hrows, ite_eq_left (by rw [hA]; exact i.isLt)]
    exact (Fin.sum_univ_eq_sum_range (fun j => att_evL ev (A.getD i []) j * att_evL ev w.st j) s).symm
  · show (if k < p then att_evL ev (integ ar w.po) k else 0) = _
    rw [att_evL_integ, hw.2]
    by_cases hk : k < p
    · rcases Nat.eq_zero_or_pos k with h0 | h0
      · subst h0; simp
      · simp [evJ, att_evL, hk, show 1 ≤ k by omega, show k ≠ 0 by omega, show k - 1 < p by omega]
    · simp [hk]

theorem evJ_mulJ (ev : ar.Eval K) {p : ℕ} {w w' : JV R} (hw : w.st.length = s ∧ w.po.length = p)
    (hw' : w'.st.length = s ∧ w'.po.length = p) :
    evJ ev s p (mulJ ar w w') = MK p (evJ ev s p w) (evJ ev s p w') := by
  rw [MK_apply]
  refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
  · show att_evL ev (vmul ar w.st w'.st) i = att_evL ev w.st i * att_evL ev w'.st i
    exact att_evL_vmul ev _ _ (by rw [hw.1, hw'.1]) i
  · show (if k < p then att_evL ev (pmul ar w.po w'.po) k else 0) = _
    rw [att_evL_pmul, hw'.2]
    by_cases hk : k < p
    · simp only [hk, ↓reduceIte]
      refine Finset.sum_congr rfl fun i hi => ?_
      rw [Finset.mem_range] at hi
      simp [evJ, att_evL, show i < p by omega, show k - i < p by omega]
    · simp [hk]

theorem psi_lval [CharZero K] (ev : ar.Eval K) {p : ℕ} {b : List R} (hb : b.length = s) {w : JV R}
    (hw : w.st.length = s ∧ w.po.length = p) :
    ev.ψ (lval ar b w) = lK (evVec ev s b) p (evJ ev s p w) := by
  rw [lK_apply]
  show ev.ψ (ar.sub (dot ar b w.st) (linAux ar 0 w.po)) = _
  rw [ev.map_sub, att_psi_dot ev b w.st (by rw [hb, hw.1]), att_psi_linAux, hb, hw.2]
  congr 1
  · exact (Fin.sum_univ_eq_sum_range (fun j => att_evL ev b j * att_evL ev w.st j) s).symm
  · refine Finset.sum_congr rfl fun k hk => ?_
    rw [Finset.mem_range] at hk
    simp [evJ, att_evL, hk]

theorem att_evJ_elimStep (ev : ar.Eval K) {p : ℕ} (w : JV R) (e : BVec R) (c : R)
    (hw : w.st.length = s ∧ w.po.length = p) (he : e.v.st.length = s ∧ e.v.po.length = p) :
    ((elimStep ar w e c).st.length = s ∧ (elimStep ar w e c).po.length = p) ∧
      ∃ a : K, evJ ev s p (elimStep ar w e c) = evJ ev s p w - a • evJ ev s p e.v := by
  unfold elimStep
  cases hc : ar.isZero c
  · simp only [Bool.cond_false]
    refine ⟨⟨?_, ?_⟩, ev.ψ c, ?_⟩
    · show (vaxpy ar c w.st e.v.st).length = s
      rw [att_vaxpy_length, hw.1, he.1, min_self]
    · show (vaxpy ar c w.po e.v.po).length = p
      rw [att_vaxpy_length, hw.2, he.2, min_self]
    · refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
      · show att_evL ev (vaxpy ar c w.st e.v.st) i = att_evL ev w.st i - ev.ψ c * att_evL ev e.v.st i
        exact att_evL_vaxpy ev c _ _ (by rw [hw.1, he.1]) i
      · show (if k < p then att_evL ev (vaxpy ar c w.po e.v.po) k else 0) =
          (if k < p then att_evL ev w.po k else 0) - ev.ψ c * (if k < p then att_evL ev e.v.po k else 0)
        rw [att_evL_vaxpy ev c _ _ (by rw [hw.2, he.2])]
        split_ifs <;> simp
  · simp only [Bool.cond_true]
    exact ⟨hw, 0, by simp⟩

theorem att_evJ_reduce (ev : ar.Eval K) {p : ℕ} : ∀ (es : List (BVec R)) (w : JV R),
    (∀ e ∈ es, e.v.st.length = s ∧ e.v.po.length = p) → (w.st.length = s ∧ w.po.length = p) →
    evJ ev s p w - evJ ev s p (reduce ar w es) ∈
      Submodule.span K ((fun e : BVec R => evJ ev s p e.v) '' {e | e ∈ es})
  | [], w, _, _ => by simp [reduce]
  | e :: es, w, hes, hw => by
    obtain ⟨hw', a, ha⟩ := att_evJ_elimStep ev w e (jget ar w e.piv) hw (hes e (by simp))
    have ih := att_evJ_reduce ev es _ (fun f hf => hes f (by simp [hf])) hw'
    have hspan : Submodule.span K ((fun e : BVec R => evJ ev s p e.v) '' {f | f ∈ es}) ≤
        Submodule.span K ((fun e : BVec R => evJ ev s p e.v) '' {f | f ∈ e :: es}) :=
      Submodule.span_mono (Set.image_mono fun f hf => by simp only [Set.mem_ofPred_eq] at hf ⊢; simp [hf])
    have he : evJ ev s p e.v ∈ Submodule.span K ((fun e : BVec R => evJ ev s p e.v) '' {f | f ∈ e :: es}) :=
      Submodule.subset_span ⟨e, by simp, rfl⟩
    show evJ ev s p w - evJ ev s p (reduce ar (elimStep ar w e (jget ar w e.piv)) es) ∈ _
    have hsplit : evJ ev s p w - evJ ev s p (reduce ar (elimStep ar w e (jget ar w e.piv)) es) =
        a • evJ ev s p e.v + (evJ ev s p (elimStep ar w e (jget ar w e.piv)) -
          evJ ev s p (reduce ar (elimStep ar w e (jget ar w e.piv)) es)) := by
      rw [ha]; abel
    rw [hsplit]
    exact Submodule.add_mem _ (Submodule.smul_mem _ _ he) (hspan ih)

theorem att_evJ_of_jZero (ev : ar.Eval K) {p : ℕ} {w : JV R} (h : jZero ar w = true) : evJ ev s p w = 0 := by
  simp only [jZero, Bool.and_eq_true] at h
  refine Prod.ext (funext fun i => ?_) (funext fun k => ?_)
  · exact att_allZero_psi ev h.1 i
  · show (if k < p then ev.ψ (w.po.getD k ar.zero) else 0) = 0
    split_ifs
    · exact att_allZero_psi ev h.2 k
    · rfl

theorem evJ_mem_span_of_inSpan (ev : ar.Eval K) {p g : ℕ} {bas : List (BVec R)} {w : JV R}
    (hbas : ∀ e ∈ bas, e.v.st.length = s ∧ e.v.po.length = p) (hw : w.st.length = s ∧ w.po.length = p)
    (h : inSpan ar bas g w = true) :
    evJ ev s p w ∈ Submodule.span K ((fun e : BVec R => evJ ev s p e.v) '' {e | e ∈ bas ∧ e.grade ≤ g}) := by
  have hred := att_evJ_reduce ev (bas.filter (fun e => decide (e.grade ≤ g))) w
    (fun e he => hbas e (List.mem_filter.mp he).1) hw
  have h0 : evJ ev s p (reduce ar w (bas.filter (fun e => decide (e.grade ≤ g)))) = 0 :=
    att_evJ_of_jZero ev h
  rw [h0, sub_zero] at hred
  refine Submodule.span_mono (Set.image_mono ?_) hred
  intro e he
  simp only [Set.mem_ofPred_eq, List.mem_filter, decide_eq_true_eq] at he ⊢
  exact he

/-! ## The checker, unpacked -/

theorem mem_basis (c : Cert R) (e : BVec R) : e ∈ basis ar c ↔ e = leafB ar c.s c.p ∨ e ∈ c.B := by
  simp [basis]

/-- What `check ar c = true` gives. -/
structure CheckFacts (ar : Arith R) (c : Cert R) : Prop where
  one_le_p : 1 ≤ c.p
  len_A : c.A.length = c.s
  len_rows : ∀ r ∈ c.A, r.length = c.s
  len_b : c.b.length = c.s
  len_basis : ∀ e ∈ basis ar c, e.v.st.length = c.s ∧ e.v.po.length = c.p
  grade_B : ∀ e ∈ c.B, 1 ≤ e.grade
  lval_zero : ∀ e ∈ basis ar c, ar.isZero (lval ar c.b e.v) = true
  ext_ok : ∀ e ∈ basis ar c, e.grade + 2 ≤ c.p →
    inSpan ar (basis ar c) (e.grade + 1) (extJ ar c.A e.v) = true
  mul_ok : ∀ e ∈ c.B, ∀ f ∈ c.B, e.grade + f.grade + 1 ≤ c.p →
    inSpan ar (basis ar c) (e.grade + f.grade) (mulJ ar e.v f.v) = true ∨
      inSpan ar (basis ar c) (f.grade + e.grade) (mulJ ar f.v e.v) = true

theorem att_prodOK (c : Cert R) (bas : List (BVec R)) : ∀ (l : List (BVec R)), prodOK ar c bas l = true →
    ∀ e ∈ l, ∀ f ∈ l, e.grade + f.grade + 1 ≤ c.p →
      inSpan ar bas (e.grade + f.grade) (mulJ ar e.v f.v) = true ∨
        inSpan ar bas (f.grade + e.grade) (mulJ ar f.v e.v) = true
  | [], _, e, he, _, _, _ => by simp at he
  | a :: l, h, e, he, f, hf, hle => by
    simp only [prodOK, Bool.and_eq_true, List.all_eq_true] at h
    obtain ⟨hall, hrest⟩ := h
    have key : ∀ x ∈ a :: l, a.grade + x.grade + 1 ≤ c.p →
        inSpan ar bas (a.grade + x.grade) (mulJ ar a.v x.v) = true := by
      intro x hx hlex
      have := hall x hx
      simpa [hlex] using this
    rcases List.mem_cons.mp he with rfl | he'
    · exact Or.inl (key f hf hle)
    · rcases List.mem_cons.mp hf with rfl | hf'
      · exact Or.inr (key e (List.mem_cons_of_mem _ he') (by omega))
      · exact att_prodOK c bas l hrest e he' f hf' hle

theorem checkFacts (c : Cert R) (h : check ar c = true) : CheckFacts ar c := by
  simp only [check, Bool.and_eq_true, List.all_eq_true] at h
  obtain ⟨⟨⟨hshape, hl⟩, hE⟩, hM⟩ := h
  simp only [shapeOK, Bool.and_eq_true, List.all_eq_true, decide_eq_true_eq, beq_iff_eq] at hshape
  obtain ⟨⟨⟨⟨hp, hA⟩, hrows⟩, hb⟩, hB⟩ := hshape
  refine ⟨hp, hA, hrows, hb, ?_, fun e he => (hB e he).2, hl, ?_, ?_⟩
  · intro e he
    rcases (mem_basis c e).mp he with rfl | he'
    · refine ⟨by simp [leafB], ?_⟩
      simp [leafB]; omega
    · exact (hB e he').1
  · intro e he hle
    have := hE e he
    simpa [hle] using this
  · exact fun e he f hf hle => att_prodOK c (basis ar c) c.B hM e he f hf hle

end RKShort.Attain
