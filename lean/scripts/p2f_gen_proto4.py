"""p2f: fourth prototype: the same kernel checks as proto3 (c1: A Phi = atv for the heaviest
order-8 tree value; c3: order-9 residuals), but with elements of R stored as two lists of
rationals (Lean `ℚ`, kernel-normalized by gcd at every operation) instead of (U, V, d) with
explicit integer normalization. The evaluation map is then a sum of Rat.cast images, so the
soundness lemmas need no gcd/division reasoning.
Writes p2f_proto4_ring.lean (module RKBound.Scripts.P2fProto4Ring, data included) and
p2f_proto4_check.lean. Usage (repo root): python3 lean/scripts/p2f_gen_proto4.py [outdir]
"""
import sys, json
from fractions import Fraction as Fr
sys.path.insert(0, ".")
import verify_moenius13 as V

out = sys.argv[1] if len(sys.argv) > 1 else "lean/scripts"
d = json.load(open(V.DATA))
sysd, tw = d["system"], d["tower"]
s, p = 13, 9
R = V.Ring([int(x) for x in tw["F"]], [Fr(x) for x in tw["P0"]], [Fr(x) for x in tw["P1"]])
F = [Fr(int(x)) for x in tw["F"]]
Fm = [c / F[8] for c in F[:8]]                 # monic: t^8 = -sum Fm_i t^i
P0 = [Fr(x) for x in tw["P0"]]
P1 = [Fr(x) for x in tw["P1"]]
val = {}
for k, v in sysd["fixed"].items():
    val[k] = R.const(Fr(v))
for k in sysd["free"]:
    u, w = tw["uv"][k]
    val[k] = R.from_uv(u, w)
A = [[V.ZERO] * s for _ in range(s)]
for i in range(2, s + 1):
    for j in range(1, i):
        A[i - 1][j - 1] = val[f"a{i},{j}"]
b = [val[f"b{i}"] for i in range(1, s + 1)]
ONE = R.const(1)
def matvec(v):
    out = []
    for i in range(s):
        acc = V.ZERO
        for j in range(i):
            if not R.iszero(A[i][j]) and not R.iszero(v[j]):
                acc = R.add(acc, R.mul(A[i][j], v[j]))
        out.append(acc)
    return out
def had(v, w):
    return [R.mul(x, y) for x, y in zip(v, w)]
fv = {0: [([ONE] * s, 1)]}
for n in range(1, 8):
    atv = {k: [(matvec(v), k * g) for (v, g) in fv[k - 1]] for k in range(1, n + 1)}
    new, seen = [], set()
    for k in range(1, n + 1):
        for (av, g) in atv[k]:
            for (w, h) in fv[n - k]:
                x = had(av, w)
                if tuple(x) not in seen:
                    seen.add(tuple(x)); new.append((x, g * h))
    fv[n] = new
dig = lambda x: sum(len(str(abs(c))) for c in list(x[0]) + list(x[1]) + [x[2]])
j8 = max(range(len(fv[7])), key=lambda j: sum(dig(x) for x in fv[7][j][0]))
phi8 = fv[7][j8][0]
atv8 = matvec(phi8)

def q(c):
    c = Fr(c)
    if c.denominator == 1:
        return f"({c.numerator} : ℚ)"
    return f"({c.numerator} / {c.denominator} : ℚ)"
def ql(xs):
    return "[" + ", ".join(q(c) for c in xs) + "]"
def el(x):
    U, Vv, dd = x
    return "(" + ql([Fr(c, dd) for c in U]) + ", " + ql([Fr(c, dd) for c in Vv]) + ")"
def vec(v):
    return "[" + ",\n  ".join(el(x) for x in v) + "]"

T = r'''import RKBound.Order

/-! p2f prototype 4: elements of `R` as pairs of lists of rationals (generated). -/

namespace P2FProto4

abbrev Q := List ℚ
abbrev E := Q × Q

def padd : Q → Q → Q
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: padd p q

def pscale (c : ℚ) : Q → Q
  | [] => []
  | a :: p => (c * a) :: pscale c p

def pmul : Q → Q → Q
  | [], _ => []
  | a :: p, q => padd (pscale a q) (0 :: pmul p q)

/-- `-F_i / F_8`, descending order `i = 7, …, 0`. -/
def negFmD : Q := NEGFMD

/-- One step on a descending list `c :: rest`: `rest + c * negFmD` (padded). -/
def stepD (c : ℚ) : Q → Q → Q
  | r :: rs, f :: fs => (r + c * f) :: stepD c rs fs
  | rs, [] => rs
  | [], _ :: _ => []

def redD : Nat → Q → Q
  | 0, r => r
  | k + 1, c :: rest => redD k (stepD c rest negFmD)
  | _ + 1, [] => []

def pad8 (p : Q) : Q := p ++ List.replicate (8 - p.length) 0

def redF (p : Q) : Q := pad8 (redD (p.length - 8) p.reverse).reverse

def P0 : Q := P0LIST
def P1 : Q := P1LIST

def isZ (p : Q) : Bool := p.all (· == 0)
def ZERO : E := (pad8 [], pad8 [])
def ONE : E := (pad8 [1], pad8 [])
def isZero (x : E) : Bool := isZ x.1 && isZ x.2

def add (x y : E) : E := (padd x.1 y.1, padd x.2 y.2)

def mul (x y : E) : E :=
  if isZero x || isZero y then ZERO else
  let uu := pmul x.1 y.1
  let uv := padd (pmul x.1 y.2) (pmul x.2 y.1)
  if isZ x.2 || isZ y.2 then (redF uu, redF uv) else
  let ww := redF (pmul x.2 y.2)
  (redF (padd uu (pmul ww P0)), redF (padd uv (pmul ww P1)))

def sumE : List E → E
  | [] => ZERO
  | x :: xs => add x (sumE xs)

def rowDot (row v : List E) : E := sumE (List.zipWith mul row v)
def matvec (A : List (List E)) (v : List E) : List E := A.map (fun row => rowDot row v)
def had (v w : List E) : List E := List.zipWith mul v w

def resOK (b : List E) (vg : List E × Nat) : Bool :=
  isZero (add (sumE (List.zipWith mul b vg.1)) (pad8 [-(1 / (vg.2 : ℚ))], pad8 []))

def Arows : List (List E) := AROWS
def bv : List E := BV
def phi8 : List E := PHI8
def atv8 : List E := ATV8

end P2FProto4
'''
rows = ["[]"] + ["[" + ",\n   ".join(el(val[f"a{i},{j}"]) for j in range(1, i)) + "]" for i in range(2, s + 1)]
T = (T.replace("NEGFMD", ql([-c for c in reversed(Fm)]))
      .replace("P0LIST", ql(P0)).replace("P1LIST", ql(P1))
      .replace("AROWS", "[" + ",\n ".join(rows) + "]")
      .replace("BV", vec(b)).replace("PHI8", vec(phi8)).replace("ATV8", vec(atv8)))
open(f"{out}/p2f_proto4_ring.lean", "w").write(T)
open(f"{out}/p2f_proto4_check.lean", "w").write("""import RKBound.Scripts.P2fProto4Ring
namespace P2FProto4
set_option Elab.async false
set_option profiler true
set_option profiler.threshold 50
theorem m1 : isZero (mul ((Arows.getD 12 []).getD 3 ZERO) ((Arows.getD 11 []).getD 5 ZERO)) = false := by decide +kernel
theorem c1 : (matvec Arows phi8 == atv8) = true := by decide +kernel
end P2FProto4
""")
print("written; phi8 digits", sum(dig(x) for x in phi8))
