import RKBound.Scripts.P2fProtoData

/-! p2f prototype: computable arithmetic in `R` and the value-table check (generated). -/

namespace P2FProto

def padd : List Int → List Int → List Int
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: padd p q

def pscale (c : Int) : List Int → List Int
  | [] => []
  | a :: p => (c * a) :: pscale c p

def pmul : List Int → List Int → List Int
  | [], _ => []
  | a :: p, q => padd (pscale a q) (0 :: pmul p q)

/-- One reduction step on a descending list `c :: rest` (`rest` has ≥ 8 entries):
`F8 * rest - c * FdL` (FdL padded with zeros). -/
def stepD (c : Int) : List Int → List Int → List Int
  | r :: rs, f :: fs => (F8 * r - c * f) :: stepD c rs fs
  | rs, [] => pscale F8 rs
  | [], _ :: _ => []

/-- Reduce a descending list modulo `F`, `k` times; returns the list and the multiplier. -/
def redD : Nat → List Int → Int → List Int × Int
  | 0, r, m => (r, m)
  | k + 1, c :: rest, m => redD k (stepD c rest FdL) (m * F8)
  | _ + 1, [], m => ([], m)

def pad8 (p : List Int) : List Int := p ++ List.replicate (8 - p.length) 0

/-- `p ≡ q / m (mod F)` with `q` of length 8 (ascending). -/
def redF (p : List Int) : List Int × Int :=
  let r := redD (p.length - 8) p.reverse 1
  (pad8 r.1.reverse, r.2)

def isZ (p : List Int) : Bool := p.all (· == 0)

def gcdL (g : Nat) : List Int → Nat
  | [] => g
  | a :: p => gcdL (Nat.gcd g a.natAbs) p

def norm (U V : List Int) (d : Int) : E :=
  let s : Int := if d < 0 then -1 else 1
  let U := pscale s U
  let V := pscale s V
  let d := (s * d).toNat
  let g := gcdL (gcdL d U) V
  if g ≤ 1 then ⟨U, V, d⟩ else ⟨U.map (· / (g : Int)), V.map (· / (g : Int)), d / g⟩

def ZERO : E := ⟨pad8 [], pad8 [], 1⟩
def ONE : E := ⟨pad8 [1], pad8 [], 1⟩
def isZero (x : E) : Bool := isZ x.U && isZ x.V

def add (x y : E) : E :=
  let L := Nat.lcm x.d y.d
  norm (padd (pscale (L / x.d : Nat) x.U) (pscale (L / y.d : Nat) y.U))
       (padd (pscale (L / x.d : Nat) x.V) (pscale (L / y.d : Nat) y.V)) L

def lcm4 (a b c d : Int) : Int := Int.lcm (Int.lcm a b) (Int.lcm c d)

def mul (x y : E) : E :=
  if isZero x || isZero y then ZERO else
  let uu := redF (pmul x.U y.U)
  let uv := redF (padd (pmul x.U y.V) (pmul x.V y.U))
  let q01 : (List Int × Int) × (List Int × Int) :=
    if isZ x.V || isZ y.V then ((pad8 [], 1), (pad8 [], 1)) else
      let ww := redF (pmul x.V y.V)
      let q0 := redF (pmul ww.1 p0)
      let q1 := redF (pmul ww.1 p1)
      ((q0.1, q0.2 * ww.2 * d0), (q1.1, q1.2 * ww.2 * d1))
  let L := lcm4 uu.2 q01.1.2 uv.2 q01.2.2
  norm (padd (pscale (L / uu.2) uu.1) (pscale (L / q01.1.2) q01.1.1))
       (padd (pscale (L / uv.2) uv.1) (pscale (L / q01.2.2) q01.2.1))
       (L * x.d * y.d)

def constQ (n : Int) (d : Nat) : E := norm (pad8 [n]) (pad8 []) d

def sumE : List E → E
  | [] => ZERO
  | x :: xs => add x (sumE xs)

/-- `(A v)_i` for row `row` (entries `a i j`, `j < i`). -/
def rowDot (row v : List E) : E := sumE (List.zipWith mul row v)

def matvec (A : List (List E)) (v : List E) : List E := A.map (fun row => rowDot row v)

def had (v w : List E) : List E := List.zipWith mul v w

def ones : List E := List.replicate 13 ONE

/-- Residual `b · v - 1/g` is zero. -/
def resOK (b : List E) (vg : List E × Nat) : Bool :=
  isZero (add (sumE (List.zipWith mul b vg.1)) (constQ (-1) vg.2))

abbrev VG := List E × Nat

/-- Combinations `(A Φ(t)) ⊙ w` over `t` of order `k`, forests of order `n - k`, all `k`. -/
def combos : List (List VG) → List (List VG) → List VG
  | a :: as, f :: fs =>
      (a.flatMap (fun av => f.map (fun w => (had av.1 w.1, av.2 * w.2)))) ++ combos as fs
  | _, _ => []

def dedupVG : List VG → List VG → List VG
  | [], acc => acc
  | x :: xs, acc => dedupVG xs (if acc.contains x then acc else x :: acc)

/-- State after order `n`: `atvs = [atv_1, …, atv_n]`, `fvsRev = [fv_n, …, fv_0]`, flag. -/
structure St where
  atvs : List (List VG)
  fvsRev : List (List VG)
  ok : Bool

def step (A : List (List E)) (b : List E) (dd : Bool) (n : Nat) (st : St) : St :=
  let fprev := st.fvsRev.headD []
  let tv : List VG := fprev.map (fun w => (w.1, n * w.2))
  let ok := st.ok && tv.all (resOK b)
  let atv : List VG := tv.map (fun v => (matvec A v.1, v.2))
  let atvs := st.atvs ++ [atv]
  let fvn := combos atvs st.fvsRev
  let fvn := if dd then dedupVG fvn [] else fvn
  ⟨atvs, fvn :: st.fvsRev, ok⟩

def run (A : List (List E)) (b : List E) (dd : Bool) : Nat → St
  | 0 => ⟨[], [[(ones, 1)]], true⟩
  | n + 1 => step A b dd (n + 1) (run A b dd n)

/-- All conditions of order `≤ p` (tree values) hold; `dd`: deduplicate forest values. -/
def checkUpTo (dd : Bool) (p : Nat) : Bool := (run Arows bv dd p).ok

end P2FProto
