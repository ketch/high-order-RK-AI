import Mathlib
import RKShort.Attain.Cert

/-!
# Arithmetics for the certificate checker (attainment, part att)

* `ratArith : Arith ℚ` with the evaluation `ratEval K` (`Rat.cast`) into any field of characteristic 0;
* `quad ar d e : Arith (R × R)`: the quadratic extension `R[v]/(v² - d - e v)` of an arithmetic `ar`, element
  `(x, y) = x + y v`, with `quadEval ev d e θ hθ` (`ψ (x, y) = ψ x + ψ y * θ`) for any `θ` with
  `θ ^ 2 = ψ d + ψ e * θ`. Nested three times for Stepanov's tower.
* `qp n d = n/d`, `qm n d = -n/d` (`mkRat`): the rational literals of the generated data files.

The arithmetic `ℚ[t]/(F)` of degree 8 (Moenius) is planned for round 2 (lists of coefficients, same interface).
-/

namespace RKShort.Attain

/-- The rational `n/d` (data literal). -/
def qp (n d : ℕ) : ℚ := mkRat n d

/-- The rational `-n/d` (data literal). -/
def qm (n d : ℕ) : ℚ := mkRat (-(n : ℤ)) d

/-- Rational arithmetic: core `Rat` operations, called directly, with shortcuts for zero operands (most entries
of the certificates are zero). -/
def ratArith : Arith ℚ where
  zero := 0
  one := 1
  add x y := cond (x.num == 0) y (cond (y.num == 0) x (Rat.add x y))
  sub x y := cond (y.num == 0) x (Rat.sub x y)
  mul x y := cond (x.num == 0) 0 (cond (y.num == 0) 0 (Rat.mul x y))
  smul q x := cond (x.num == 0) 0 (Rat.mul q x)
  isZero x := x.num == 0

theorem att_rat_zero {x : ℚ} (h : (x.num == 0) = true) : x = 0 :=
  Rat.num_eq_zero.mp (by simpa using h)

/-- `Rat.cast` as an evaluation map of `ratArith`. -/
def ratEval (K : Type*) [Field K] [CharZero K] : ratArith.Eval K where
  ψ := fun x => (x : K)
  map_zero := Rat.cast_zero
  map_one := Rat.cast_one
  map_add x y := by
    cases hx : (x.num == 0)
    · cases hy : (y.num == 0)
      · simp only [ratArith, hx, hy, Bool.cond_false]; exact Rat.cast_add x y
      · simp only [ratArith, hx, hy, Bool.cond_false, Bool.cond_true]; rw [att_rat_zero hy]; simp
    · simp only [ratArith, hx, Bool.cond_true]; rw [att_rat_zero hx]; simp
  map_sub x y := by
    cases hy : (y.num == 0)
    · simp only [ratArith, hy, Bool.cond_false]; exact Rat.cast_sub x y
    · simp only [ratArith, hy, Bool.cond_true]; rw [att_rat_zero hy]; simp
  map_mul x y := by
    cases hx : (x.num == 0)
    · cases hy : (y.num == 0)
      · simp only [ratArith, hx, hy, Bool.cond_false]; exact Rat.cast_mul x y
      · simp only [ratArith, hx, hy, Bool.cond_false, Bool.cond_true]; rw [att_rat_zero hy]; simp
    · simp only [ratArith, hx, Bool.cond_true]; rw [att_rat_zero hx]; simp
  map_smul q x := by
    cases hx : (x.num == 0)
    · simp only [ratArith, hx, Bool.cond_false]; exact Rat.cast_mul q x
    · simp only [ratArith, hx, Bool.cond_true]; rw [att_rat_zero hx]; simp
  map_isZero x h := by simp [att_rat_zero h]

variable {R : Type}

/-- The quadratic extension `R[v]/(v² - d - e v)`, element `(x, y) = x + y v`. Products with a factor in `R`
(second component testing zero) take 2 base products instead of 5. -/
def quad (ar : Arith R) (d e : R) : Arith (R × R) where
  zero := (ar.zero, ar.zero)
  one := (ar.one, ar.zero)
  add x y := (ar.add x.1 y.1, ar.add x.2 y.2)
  sub x y := (ar.sub x.1 y.1, ar.sub x.2 y.2)
  mul x y := cond (ar.isZero x.2) (ar.mul x.1 y.1, ar.mul x.1 y.2)
    (cond (ar.isZero y.2) (ar.mul x.1 y.1, ar.mul x.2 y.1) (quadMulAux ar d e x y (ar.mul x.2 y.2)))
  smul q x := (ar.smul q x.1, ar.smul q x.2)
  isZero x := ar.isZero x.1 && ar.isZero x.2
where
  /-- `(x₁ + y₁ v)(x₂ + y₂ v)` given `vv = y₁ y₂`. -/
  quadMulAux (ar : Arith R) (d e : R) (x y : R × R) (vv : R) : R × R :=
    (ar.add (ar.mul x.1 y.1) (ar.mul d vv), ar.add (ar.add (ar.mul x.1 y.2) (ar.mul x.2 y.1)) (ar.mul e vv))

/-- Evaluation of the quadratic extension at a root `θ` of `v² - ψ d - ψ e v`. -/
def quadEval {ar : Arith R} {K : Type*} [Field K] (ev : ar.Eval K) (d e : R) (θ : K)
    (hθ : θ ^ 2 = ev.ψ d + ev.ψ e * θ) : (quad ar d e).Eval K where
  ψ x := ev.ψ x.1 + ev.ψ x.2 * θ
  map_zero := by simp [quad, ev.map_zero]
  map_one := by simp [quad, ev.map_one, ev.map_zero]
  map_add x y := by simp only [quad, ev.map_add]; ring
  map_sub x y := by simp only [quad, ev.map_sub]; ring
  map_mul x y := by
    simp only [quad]
    cases hx : ar.isZero x.2
    · cases hy : ar.isZero y.2
      · simp only [Bool.cond_false, quad.quadMulAux, ev.map_add, ev.map_mul]
        linear_combination (-(ev.ψ x.2 * ev.ψ y.2)) * hθ
      · simp only [Bool.cond_false, Bool.cond_true, ev.map_mul, ev.map_isZero _ hy]; ring
    · simp only [Bool.cond_true, ev.map_mul, ev.map_isZero _ hx]; ring
  map_smul q x := by simp only [quad, ev.map_smul]; ring
  map_isZero x h := by
    simp only [quad, Bool.and_eq_true] at h
    simp [ev.map_isZero _ h.1, ev.map_isZero _ h.2]

end RKShort.Attain
