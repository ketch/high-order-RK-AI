import RKBound.Matrix

/-!
# Span-closure certificates for the order conditions (attainment, part att)

A computable checker for the span-closure lemma (`realization/checks/tools/spancheck/NOTES.md`, Section 1;
D. K. Zhang's idea), designed for evaluation by the Lean kernel (`decide +kernel`).

* `Arith R`: explicit arithmetic on a type `R` of exact numbers (no typeclasses in the inner loops).
* `Arith.Eval ar K`: an evaluation map `ψ : R → K` into a field that respects the operations.
* Joint vectors `JV R`: a stage part (length `s`) and a polynomial part (length `p`; coefficient `k` of `x^k`,
  unscaled). Extension `extJ` (`(v, f) ↦ (A v, ∫₀ f)`, truncated at `x^p`), product `mulJ` (entrywise and
  truncated polynomial product), functional `lval` (`(v, f) ↦ b ⬝ v - ∫₀¹ f`).
* `Cert R`: tableau `A` (rows), `b`, order `p`, and a list `B` of basis vectors with grades and pivots. The leaf
  vector `(𝟙, 1)` (grade 0, pivot 0) is prepended by the checker.
* `check ar c`: every basis vector `v` has `l(v) = 0`; `E(v)` lies in the span of the basis vectors of grade
  `≤ gr v + 1` (when `gr v + 2 ≤ p`); `M(v, w)` lies in the span of the basis vectors of grade `≤ gr v + gr w`
  (for nonleaf `v`, `w`, `gr v + gr w + 1 ≤ p`). Span membership is tested by forward elimination at the stored
  pivots (`reduce`): soundness does not depend on the pivots or on an echelon form; the generator
  (`lean/notes/short/attain/gen_cert.py`) chooses them so that the test succeeds.
* `check_sound` (in `RKShort/Attain/Sound.lean`): `check ar c = true` gives `RK.MHasOrder` of the evaluated
  tableau through order `c.p`, over any field of characteristic 0.
-/

namespace RKShort.Attain

/-- Explicit arithmetic on a type `R`: the operations used by the checker. `smul q x` is multiplication by a
rational constant; `isZero` is a sound zero test (`isZero x = true` must imply that `x` is zero). -/
structure Arith (R : Type) where
  zero : R
  one : R
  add : R → R → R
  sub : R → R → R
  mul : R → R → R
  smul : ℚ → R → R
  isZero : R → Bool

/-- An evaluation map of an arithmetic into a field `K` that respects its operations. -/
structure Arith.Eval {R : Type} (ar : Arith R) (K : Type*) [Field K] where
  ψ : R → K
  map_zero : ψ ar.zero = 0
  map_one : ψ ar.one = 1
  map_add : ∀ x y, ψ (ar.add x y) = ψ x + ψ y
  map_sub : ∀ x y, ψ (ar.sub x y) = ψ x - ψ y
  map_mul : ∀ x y, ψ (ar.mul x y) = ψ x * ψ y
  map_smul : ∀ (q : ℚ) x, ψ (ar.smul q x) = (q : K) * ψ x
  map_isZero : ∀ x, ar.isZero x = true → ψ x = 0

/-- Joint vector: stage part `st` (length `s`) and polynomial part `po` (length `p`, coefficient of `x^k`). -/
structure JV (R : Type) where
  st : List R
  po : List R

/-- A basis vector of a certificate, with its grade and the index of its pivot in `st ++ po`. -/
structure BVec (R : Type) where
  v : JV R
  grade : ℕ
  piv : ℕ

/-- A span-closure certificate: tableau `A` (list of rows), weights `b`, order `p`, basis `B` (without the
leaf). -/
structure Cert (R : Type) where
  s : ℕ
  p : ℕ
  A : List (List R)
  b : List R
  B : List (BVec R)

variable {R : Type} (ar : Arith R)

/-! ## Vector operations (structural recursion on lists) -/

/-- Entrywise sum. -/
def vadd : List R → List R → List R
  | x :: xs, y :: ys => ar.add x y :: vadd xs ys
  | _, _ => []

/-- Entrywise product. -/
def vmul : List R → List R → List R
  | x :: xs, y :: ys => ar.mul x y :: vmul xs ys
  | _, _ => []

/-- `c • v`. -/
def vscale (c : R) : List R → List R
  | [] => []
  | x :: xs => ar.mul c x :: vscale c xs

/-- `w - c • v` entrywise. -/
def vaxpy (c : R) : List R → List R → List R
  | x :: xs, y :: ys => ar.sub x (ar.mul c y) :: vaxpy c xs ys
  | _, _ => []

/-- Dot product. -/
def dot : List R → List R → R
  | x :: xs, y :: ys => ar.add (ar.mul x y) (dot xs ys)
  | _, _ => ar.zero

/-- Matrix (list of rows) times vector. -/
def matVec : List (List R) → List R → List R
  | [], _ => []
  | row :: rows, v => dot ar row v :: matVec rows v

/-- All entries zero. -/
def allZero : List R → Bool
  | [] => true
  | x :: xs => ar.isZero x && allZero xs

/-- `[f_k, f_{k+1}, …] ↦ [f_k/(k+1), f_{k+1}/(k+2), …]` without the last entry. -/
def integAux : ℕ → List R → List R
  | _, [] => []
  | k, x :: tl =>
    match tl with
    | [] => []
    | _ :: _ => ar.smul (mkRat 1 (k + 1)) x :: integAux (k + 1) tl

/-- Truncated integration from 0: `[f₀, …, f_{p-1}] ↦ [0, f₀/1, f₁/2, …, f_{p-2}/(p-1)]`. -/
def integ (f : List R) : List R := ar.zero :: integAux ar 0 f

/-- Multiplication by `x`, truncated (same length). -/
def shiftT (v : List R) : List R := (ar.zero :: v).dropLast

/-- Truncated polynomial product (length of `h`): `(a :: f) h = a h + x (f h)`. -/
def pmul : List R → List R → List R
  | [], h => h.map (fun _ => ar.zero)
  | a :: f, h => vadd ar (vscale ar a h) (shiftT ar (pmul f h))

/-- `∑ₖ f_k/(k+1)` for the list `[f_k0, f_{k0+1}, …]` starting at index `k0`. -/
def linAux : ℕ → List R → R
  | _, [] => ar.zero
  | k, x :: xs => ar.add (ar.smul (mkRat 1 (k + 1)) x) (linAux (k + 1) xs)

/-! ## Joint-vector operations -/

/-- Extension `E(v, f) = (A v, ∫₀ f)` (truncated). -/
def extJ (A : List (List R)) (w : JV R) : JV R := ⟨matVec ar A w.st, integ ar w.po⟩

/-- Product `M((v, f), (w, h)) = (v ∘ w, f h mod x^p)`. -/
def mulJ (w w' : JV R) : JV R := ⟨vmul ar w.st w'.st, pmul ar w.po w'.po⟩

/-- The functional `l(v, f) = b ⬝ v - ∑ₖ f_k/(k+1)`. -/
def lval (b : List R) (w : JV R) : R := ar.sub (dot ar b w.st) (linAux ar 0 w.po)

/-- Entry `k` of `st ++ po`. -/
def jget (w : JV R) (k : ℕ) : R := (w.st ++ w.po).getD k ar.zero

/-- One elimination step: `w - c • e.v` (skipped when `c` tests zero). -/
def elimStep (w : JV R) (e : BVec R) (c : R) : JV R :=
  cond (ar.isZero c) w ⟨vaxpy ar c w.st e.v.st, vaxpy ar c w.po e.v.po⟩

/-- Forward elimination of `w` against a list of basis vectors, at their pivots. -/
def reduce : JV R → List (BVec R) → JV R
  | w, [] => w
  | w, e :: es => reduce (elimStep ar w e (jget ar w e.piv)) es

/-- The joint vector tests zero. -/
def jZero (w : JV R) : Bool := allZero ar w.st && allZero ar w.po

/-- `w` reduces to zero against the basis vectors of grade `≤ g`. -/
def inSpan (bas : List (BVec R)) (g : ℕ) (w : JV R) : Bool :=
  jZero ar (reduce ar w (bas.filter (fun e => decide (e.grade ≤ g))))

/-- The leaf vector `(𝟙, 1)`, grade 0, pivot 0. -/
def leafB (s p : ℕ) : BVec R := ⟨⟨List.replicate s ar.one, ar.one :: List.replicate (p - 1) ar.zero⟩, 0, 0⟩

/-- The full basis: the leaf, then the certificate's vectors. -/
def basis (c : Cert R) : List (BVec R) := leafB ar c.s c.p :: c.B

/-- Products `M(e, f)` for `e` the head and `f` in the list (head included), then recursively for the tail. -/
def prodOK (c : Cert R) (bas : List (BVec R)) : List (BVec R) → Bool
  | [] => true
  | e :: es =>
    (e :: es).all (fun f => cond (decide (e.grade + f.grade + 1 ≤ c.p))
      (inSpan ar bas (e.grade + f.grade) (mulJ ar e.v f.v)) true) && prodOK c bas es

/-- Shapes: `1 ≤ p`, `A` is `s × s`, `b` has length `s`, every vector of `B` has parts of lengths `s`, `p`, and
grade `≥ 1`. -/
def shapeOK (c : Cert R) : Bool :=
  decide (1 ≤ c.p) && c.A.length == c.s && c.A.all (fun r => r.length == c.s) && c.b.length == c.s &&
    c.B.all (fun e => e.v.st.length == c.s && e.v.po.length == c.p && decide (1 ≤ e.grade))

/-- **The checker.** -/
def check (c : Cert R) : Bool :=
  shapeOK c &&
    (basis ar c).all (fun e => ar.isZero (lval ar c.b e.v)) &&
    (basis ar c).all (fun e => cond (decide (e.grade + 2 ≤ c.p))
      (inSpan ar (basis ar c) (e.grade + 1) (extJ ar c.A e.v)) true) &&
    prodOK ar c (basis ar c) c.B

/-- Strict lower triangularity test: entries `j ≥ i` of row `i` test zero. -/
def lowerAux : ℕ → List (List R) → Bool
  | _, [] => true
  | i, row :: rows => allZero ar (row.drop i) && lowerAux (i + 1) rows

/-- `A` is strictly lower triangular (tested). -/
def checkLower (c : Cert R) : Bool := lowerAux ar 0 c.A

/-! ## Evaluated tableau and the soundness statements -/

variable {ar} {K : Type*} [Field K]

/-- The evaluated matrix `ψ(A)` (entries outside the lists are `ψ 0`). -/
def Cert.mat (ev : ar.Eval K) (c : Cert R) : Matrix (Fin c.s) (Fin c.s) K :=
  Matrix.of fun i j => ev.ψ ((c.A.getD i []).getD j ar.zero)

/-- The evaluated weights `ψ(b)`. -/
def Cert.wts (ev : ar.Eval K) (c : Cert R) : Fin c.s → K := fun i => ev.ψ (c.b.getD i ar.zero)

/-- Entries of a list that tests zero evaluate to `0` (also beyond its length). -/
theorem att_allZero_psi (ev : ar.Eval K) {L : List R} (h : allZero ar L = true) (i : ℕ) :
    ev.ψ (L.getD i ar.zero) = 0 := by
  induction L generalizing i with
  | nil => simp [ev.map_zero]
  | cons x xs ih =>
    simp only [allZero, Bool.and_eq_true] at h
    cases i with
    | zero => simpa using ev.map_isZero x h.1
    | succ i => simpa using ih h.2 i

theorem att_lowerAux_psi (ev : ar.Eval K) : ∀ (k : ℕ) (A : List (List R)), lowerAux ar k A = true →
    ∀ i j, k + i ≤ j → ev.ψ ((A.getD i []).getD j ar.zero) = 0
  | _, [], _, _, _, _ => by simp [ev.map_zero]
  | k, row :: rows, h, i, j, hij => by
    simp only [lowerAux, Bool.and_eq_true] at h
    cases i with
    | zero =>
      have := att_allZero_psi ev h.1 (j - k)
      rw [List.getD_eq_getElem?_getD, List.getElem?_drop, Nat.add_sub_cancel' (by omega),
        ← List.getD_eq_getElem?_getD] at this
      simpa using this
    | succ i => simpa using att_lowerAux_psi ev (k + 1) rows h.2 i j (by omega)

/-- Soundness of the strict lower triangularity test. -/
theorem checkLower_sound (ev : ar.Eval K) (c : Cert R) (h : checkLower ar c = true) :
    RK.StrictLower (c.mat ev) := by
  intro i j hij
  rw [Fin.le_iff_val_le_val] at hij
  simpa [Cert.mat] using att_lowerAux_psi ev 0 c.A h i j (by omega)

end RKShort.Attain
