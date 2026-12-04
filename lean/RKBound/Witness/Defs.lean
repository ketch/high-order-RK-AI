import Mathlib.Data.Rat.Defs

/-!
# Real 13-stage order-9 witness: computable arithmetic and the certificate statement

Blueprint: `lean/notes/p2f_witness_blueprint.md` (Sections 4.1, 4.3, 4.6) and its check
`lean/notes/p2f_witness_blueprint_check.md`.

This file holds only *computable definitions* (no theorems). The generated data and kernel-check
files import this file and nothing else from the witness, so the hand-written proof files
(`Arith`, `Tableau`, `Cover`, `RealPoint`, `Main`) can change without rebuilding the
certificates. It imports only `Mathlib.Data.Rat.Defs`, which keeps the memory of the
certificate-checking processes low.

Arithmetic in `R = ℚ[t,y]/(F(t), y² − P₁(t) y − P₀(t))`: an element is a pair `(u, v)` of
ascending coefficient lists over `ℚ`, standing for `u(t) + v(t) y`. The definitions are those of
the prototype `lean/scripts/p2f_gen_certs.py`, with the tower constants collected in `Tower`.

Tables: `D.tab n` (n = 0..7) lists the distinct *forest values* of total order `n` (= tree values
of order `n+1`): `phi` is the stage vector `Φ`, `g` the density product, `aphi` the vector `A Φ`
(so `(aphi, (n+1) g)` is the value of the tree `node ts` for a forest `ts` of order `n`). The
density of an `atvD k` entry is *defined* as `k * g` (fix 12 of
`lean/notes/phase2_interface_fixes.md`), and `CertOK` states all certificate conditions T0–T4
in terms of `tab`, `fvD` and `atvD`, so no density literal enters the checks.
-/

namespace RK.Witness

/-- Ascending coefficient lists over `ℚ`. -/
abbrev Q := List ℚ
/-- `(u, v)` stands for `u(t) + v(t) y`. -/
abbrev E := Q × Q
/-- Integer triple `(U, V, d)`: the element `(U/d, V/d)` (compact storage of the data). -/
abbrev EI := List Int × List Int × Nat

/-- The tower `ℚ ⊂ ℚ(t) ⊂ ℚ(t, y)`: `F = F₈ t⁸ + F₇ t⁷ + … + F₀` and `y² = P₁(t) y + P₀(t)`. -/
structure Tower where
  /-- Leading coefficient of `F`. -/
  F8 : ℤ
  /-- The other coefficients of `F`, descending: `[F₇, F₆, …, F₀]`. -/
  FdL : List ℤ
  P0 : Q
  P1 : Q
  hlen : FdL.length = 8

/-- `[−F₇/F₈, …, −F₀/F₈]` (descending): `t⁸ = Σ (−Fᵢ/F₈) tⁱ` modulo `F`. -/
def Tower.negFmD (T : Tower) : Q := T.FdL.map fun c : ℤ => -(c : ℚ) / T.F8

/-- `F` as an ascending list of rationals `[F₀, …, F₈]`. -/
def Tower.Fq (T : Tower) : Q := (T.FdL.reverse ++ [T.F8]).map fun c : ℤ => (c : ℚ)

/-- Polynomial sum. -/
def padd : Q → Q → Q
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: padd p q

/-- Scalar multiple. -/
def pscale (c : ℚ) : Q → Q
  | [] => []
  | a :: p => (c * a) :: pscale c p

/-- Polynomial product. -/
def pmul : Q → Q → Q
  | [], _ => []
  | a :: p, q => padd (pscale a q) (0 :: pmul p q)

/-- One reduction step on a *descending* list `c :: rest`: drop the leading term `c t^m`
(`m = rest.length`) and add `c · f` to the next entries (`f` = `negFmD`). -/
def stepD (c : ℚ) : Q → Q → Q
  | r :: rs, f :: fs => (r + c * f) :: stepD c rs fs
  | rs, [] => rs
  | [], _ :: _ => []

/-- `k` reduction steps on a descending list. -/
def redD (T : Tower) : ℕ → Q → Q
  | 0, r => r
  | k + 1, c :: rest => redD T k (stepD c rest T.negFmD)
  | _ + 1, [] => []

/-- Pad with zeros to length at least 8. -/
def pad8 (p : Q) : Q := p ++ List.replicate (8 - p.length) 0

/-- Reduction modulo `F` (ascending in, ascending out, length 8 if the input has length ≤ 8 or
after reduction). -/
def redF (T : Tower) (p : Q) : Q := pad8 (redD T (p.length - 8) p.reverse).reverse

/-- All coefficients zero. -/
def isZ (p : Q) : Bool := p.all (· == 0)

def ZERO : E := (pad8 [], pad8 [])
def ONE : E := (pad8 [1], pad8 [])

def isZero (x : E) : Bool := isZ x.1 && isZ x.2

def add (x y : E) : E := (padd x.1 y.1, padd x.2 y.2)

/-- Product in `R` (`y²` replaced by `P₁ y + P₀`, then reduction modulo `F`). -/
def mul (T : Tower) (x y : E) : E :=
  if isZero x || isZero y then ZERO else
  let uu := pmul x.1 y.1
  let uv := padd (pmul x.1 y.2) (pmul x.2 y.1)
  if isZ x.2 || isZ y.2 then (redF T uu, redF T uv) else
  let ww := redF T (pmul x.2 y.2)
  (redF T (padd uu (pmul ww T.P0)), redF T (padd uv (pmul ww T.P1)))

def sumE : List E → E
  | [] => ZERO
  | x :: xs => add x (sumE xs)

def rowDot (T : Tower) (row v : List E) : E := sumE (List.zipWith (mul T) row v)

/-- `A v` for the rows of a strictly lower triangular matrix (row `i` has `i` entries). -/
def matvec (T : Tower) (A : List (List E)) (v : List E) : List E := A.map (fun row => rowDot T row v)

/-- Hadamard product. -/
def had (T : Tower) (v w : List E) : List E := List.zipWith (mul T) v w

/-- `bᵀ v − 1/g = 0` in `R`. -/
def resOK (T : Tower) (b : List E) (v : List E) (g : Nat) : Bool :=
  isZero (add (sumE (List.zipWith (mul T) b v)) (pad8 [-(1 / (g : ℚ))], pad8 []))

/-- Integer triple `(U, V, d)` to rationals. -/
def ofI (x : EI) : E :=
  (x.1.map (fun c : ℤ => (c : ℚ) / x.2.2), x.2.1.map (fun c : ℤ => (c : ℚ) / x.2.2))

def ofV (v : List EI) : List E := v.map ofI

/-- A table entry: forest value `(phi, g)` of some order `n` and the vector `aphi = A phi`. -/
structure TV where
  phi : List E
  g : ℕ
  aphi : List E

/-- The certificate data: tower, tableau rows, weights, value tables. -/
structure Data where
  T : Tower
  A : List (List E)
  b : List E
  tab : ℕ → List TV

/-- Forest values of total order `n` (= tree values of order `n + 1`): `(Φ, ∏ γ)`. -/
def fvD (D : Data) (n : ℕ) : List (List E × ℕ) := (D.tab n).map fun e => (e.phi, e.g)

/-- Values `(A Φ(t), γ(t))` of the trees `t` of order `k ≥ 1`, aligned with `fvD D (k - 1)`.
The density is `k * g` by definition (fix 12 of `phase2_interface_fixes.md`). -/
def atvD (D : Data) (k : ℕ) : List (List E × ℕ) := (D.tab (k - 1)).map fun e => (e.aphi, k * e.g)

/-- The certificate conditions (blueprint Section 4.3), for 13 stages and order 9.
* shape: `A` has 13 rows, row `i` has `i` entries (`rowsA`); `b` has 13 entries;
* T0: the empty forest has value `(1, 1)`;
* T1: `aphi = A phi` for every table entry of orders 0..7;
* T2 (closure): a tree value of order `i + 1` times a forest value of order `j` is a forest
  value of order `i + j + 1` (for `i + j + 1 ≤ 7`);
* T3: the order conditions for the trees of order ≤ 8;
* T4: the order conditions for the trees of order 9 (head child of order `i + 1`, rest of
  order `7 − i`), without storing a table of order 8. -/
structure CertOK (D : Data) : Prop where
  rowsA : D.A.map List.length = List.range 13
  shapeb : D.b.length = 13
  t0 : (List.replicate 13 ONE, 1) ∈ fvD D 0
  t1 : ∀ k ≤ 7, ∀ e ∈ D.tab k, matvec D.T D.A e.phi = e.aphi
  t2 : ∀ i j, i + j ≤ 6 → ∀ a ∈ atvD D (i + 1), ∀ f ∈ fvD D j,
    (had D.T a.1 f.1, a.2 * f.2) ∈ fvD D (i + j + 1)
  t3 : ∀ n ≤ 7, ∀ e ∈ fvD D n, resOK D.T D.b e.1 ((n + 1) * e.2) = true
  t4 : ∀ i ≤ 7, ∀ a ∈ atvD D (i + 1), ∀ f ∈ fvD D (7 - i),
    resOK D.T D.b (had D.T a.1 f.1) (9 * (a.2 * f.2)) = true

end RK.Witness
