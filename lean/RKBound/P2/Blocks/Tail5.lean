import RKBound.P2.Blocks.TailSetup

/-!
# Phase II, part b: `lem:T5` (proof.tex §5.6, `eq:rec5`)

Blueprint: `notes/p2b_blocks_tails_blueprint.md` §4.4 (T5a–T5c), with interface fixes
* 19 (E5): T5(c) is dropped; T5(b′) is `H4 = 0 → H3 = 0` with no condition on `a_{s,s-1}`
  (if `a_{s,s-1} = 0` and `H3 ≠ 0`, the old T5(c) gives `c_e = c_{e+1} = c_{e+2} = 1`, so
  `A²Cv = A²v` on the tail and eq:pairC gives `(n+3) H3 = 0`);
* 13: the wrapper `T5_poly` in the callers' form (`Cat`, `IsRight`, `H j = Lmom (n+j) h`).

0-based: the tail is `e, …, e+4`, `s = e+5`. Helper lemmas added by proof agents must carry the
prefix `t5_`.
-/

open Finset BigOperators Polynomial

noncomputable section

namespace RK

variable {K : Type*} [Field K]

section TailLevel

variable [CharZero K] {a : Tab K} {b d v : Vec K} {n e J : ℕ} {H : ℕ → K}

/-- **T5(a)**: `H4 ≠ 0` ⇒ `H1 = H2 = H3 = 0`. -/
theorem tail5_a (hT : TailData a b d v n (e + 5) J H) (hJ : 4 ≤ J) (hv : ∀ i < e, v i = 0)
    (hds : d (e + 4) ≠ 0) (hbs : b (e + 4) ≠ 0) (hcs : nodes a (e + 4) ≠ 1) (h4 : H 4 ≠ 0) :
    H 1 = 0 ∧ H 2 = 0 ∧ H 3 = 0 := by
  sorry

/-- **T5(b′)** (E5): `H4 = 0` ⇒ `H3 = 0`. -/
theorem tail5_b (hT : TailData a b d v n (e + 5) J H) (hJ : 4 ≤ J) (hv : ∀ i < e, v i = 0)
    (hds : d (e + 4) ≠ 0) (hbs : b (e + 4) ≠ 0) (hcs : nodes a (e + 4) ≠ 1) (h4 : H 4 = 0) :
    H 3 = 0 := by
  sorry

end TailLevel

/-- **`lem:T5`** in the callers' form (fixes 13, 19): (a) and (b′) with `H j = Lmom (n+j) h`. -/
theorem T5_poly [CharZero K] {n p s k e : ℕ} {a : Tab K} {b v : Vec K} {h : K[X]}
    (hG : Cat n p s a b) (hb : b (s - 1) ≠ 0) (hc : nodes a (s - 1) ≠ 1) (hR : IsRight a k v h)
    (hv : ∀ i < e, v i = 0) (hs : e + 5 = s) (hk : k + 6 ≤ p) :
    (Lmom (n + 4) h ≠ 0 → Lmom (n + 1) h = 0 ∧ Lmom (n + 2) h = 0 ∧ Lmom (n + 3) h = 0) ∧
    (Lmom (n + 4) h = 0 → Lmom (n + 3) h = 0) := by
  subst hs
  have hT := tailData_of_cat hG hR (by omega)
  have hJ : 4 ≤ p - 2 - k := by omega
  have hb' : b (e + 4) ≠ 0 := hb
  have hc' : nodes a (e + 4) ≠ 1 := hc
  have hd' : defect a (e + 5) n b (e + 4) ≠ 0 := defect_last_ne n hb hc
  exact ⟨fun h4 => tail5_a hT hJ hv hd' hb' hc' h4, fun h4 => tail5_b hT hJ hv hd' hb' hc' h4⟩

end RK
