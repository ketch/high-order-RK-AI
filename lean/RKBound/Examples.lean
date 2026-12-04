import RKBound.Matrix

/-!
# Instantiation at `ℝ` and `ℂ`

These `example`s check that the principal results need no order on the field (`ℂ` is not
ordered). They fail to elaborate if an order assumption is added by accident.
-/

namespace RK

/-! ### Over ℝ -/

example (hB85 : Butcher1985 ℝ) (hA : StatementA ℝ) (hB : StatementB ℝ) (a : Tab ℝ) (b : Vec ℝ)
    (s p : ℕ) (hp : 9 ≤ p) (h : HasOrder a b s p) : p + 4 ≤ s :=
  stage_bound hB85 hA hB a b s p hp h

example (hB85 : Butcher1985 ℝ) (hA : StatementA ℝ) (hB : StatementB ℝ) {s : ℕ}
    {M : Matrix (Fin s) (Fin s) ℝ} (hM : StrictLower M) (b : Fin s → ℝ) (p : ℕ) (hp : 9 ≤ p)
    (h : MHasOrder M b p) : p + 4 ≤ s :=
  stage_bound_matrix hB85 hA hB hM b p hp h

example {a : Tab ℝ} {b : Vec ℝ} {s p : ℕ} (hp : 1 ≤ p) :
    CaterpillarOrder a b s p ↔ Cat1 0 p s a b := caterpillarOrder_iff_cat1 hp

/-! ### Over ℂ -/

example (hB85 : Butcher1985 ℂ) (hA : StatementA ℂ) (hB : StatementB ℂ) (a : Tab ℂ) (b : Vec ℂ)
    (s p : ℕ) (hp : 9 ≤ p) (h : HasOrder a b s p) : p + 4 ≤ s :=
  stage_bound hB85 hA hB a b s p hp h

example (hB85 : Butcher1985' ℂ) (hA : StatementA' ℂ) (hB : StatementB' ℂ) (n : ℕ) (a : Tab ℂ)
    (b : Vec ℂ) : ¬ Cat1 n 9 12 a b :=
  not_cat1_9_12 hB85 hA hB n a b

example (hB85 : Butcher1985 ℂ) (hA : StatementA ℂ) (hB : StatementB ℂ) {s : ℕ}
    {M : Matrix (Fin s) (Fin s) ℂ} (hM : StrictLower M) (b : Fin s → ℂ) (p : ℕ) (hp : 9 ≤ p)
    (h : MHasOrder M b p) : p + 4 ≤ s :=
  stage_bound_matrix hB85 hA hB hM b p hp h

example {a : Tab ℂ} {b : Vec ℂ} {s p : ℕ} (hp : 1 ≤ p) :
    CaterpillarOrder a b s p ↔ Cat1 0 p s a b := caterpillarOrder_iff_cat1 hp

example {a : Tab ℂ} {b : Vec ℂ} {s p : ℕ} (h : HasOrder a b s p) : Cat 0 p s a b :=
  h.caterpillarOrder.cat

example {n p s : ℕ} {a : Tab ℂ} {b : Vec ℂ} (h : Cat n p s a b) :
    Cat (n + 1) (p - 1) (s - 1) a (peelB a s b) := peel h

example {n : ℕ} {a : Tab ℂ} {b : Vec ℂ} (h : Cat1 n 9 12 a b) (h10 : nodes a 10 = 1)
    (h11 : nodes a 11 = 1) : Cat1 (n + 1) 8 10 a (oneSubCB a n b) := two_ends h h10 h11

example {s : ℕ} {M : Matrix (Fin s) (Fin s) ℂ} (hM : StrictLower M) (b : Fin s → ℂ) (n p : ℕ) :
    MCat1 n p M b ↔ Cat1 n p s (toTab M) (toVec b) := mCat1_iff hM b n p

example {s : ℕ} {M : Matrix (Fin s) (Fin s) ℂ} (hM : StrictLower M) (b : Fin s → ℂ) (p : ℕ) :
    MCaterpillarOrder M b p ↔ CaterpillarOrder (toTab M) (toVec b) s p :=
  mCaterpillarOrder_iff hM b p

example (a : Tab ℂ) (w : Word) : wvec a w 0 = 0 := wvec_zero a w

end RK
