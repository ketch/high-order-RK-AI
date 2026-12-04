"""p2f: third prototype: certificate data (value tables) + small independent kernel checks.

Computes the deduplicated value tables of lean/scripts/p2f_sizes.py:
  fv[n]  (n = 0..8): distinct forest values (Phi vector, product of child densities) of total order n
                     (= tree values of order n+1),
  atv[k] (k = 1..8): (A Phi, gamma) for each tree value of order k, aligned with fv[k-1].
Writes (outdir, default lean/scripts):
  p2f_proto3_data.lean  (module RKBound.Scripts.P2fProto3Data): the whole table fv[8] (280 vectors,
      one def per vector), one order-8 tree value (Phi and A Phi, the one with the largest integers),
      and one closure pair (atv[k] entry, fv[8-k] entry) whose Hadamard product lies in fv[8];
  p2f_proto3_check.lean: three kinds of kernel checks (matvec, closure membership, order-9 residual).
Prints data sizes. Usage (repo root): python3 lean/scripts/p2f_gen_proto3.py [outdir]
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
atv = {}
pairs = {}
for n in range(1, p):
    atv[n] = [(matvec(v), n * g) for (v, g) in fv[n - 1]]
    new, seen = [], {}
    for k in range(1, n + 1):
        for ia, (av, g) in enumerate(atv[k]):
            for jf, (w, h) in enumerate(fv[n - k]):
                x = had(av, w)
                key = tuple(x)
                if key not in seen:
                    seen[key] = len(new)
                    new.append((x, g * h))
                pairs.setdefault(n, []).append((k, ia, jf, seen[key]))
    fv[n] = new
print("fv sizes", [len(fv[n]) for n in range(p)], "atv sizes", [len(atv[k]) for k in range(1, p)])

def dig(x):
    return sum(len(str(abs(c))) for c in list(x[0]) + list(x[1]) + [x[2]])
print("digits: fv total %.2f M, atv total %.2f M, fv[8] %.2f M" % (
    sum(dig(x) for n in fv for (v, g) in fv[n] for x in v) / 1e6,
    sum(dig(x) for k in atv for (v, g) in atv[k] for x in v) / 1e6,
    sum(dig(x) for (v, g) in fv[8] for x in v) / 1e6))

def il(xs):
    return "[" + ", ".join(str(x) for x in xs) + "]"
def el(x):
    return "⟨" + il(x[0]) + ", " + il(x[1]) + ", " + str(x[2]) + "⟩"
def vec(v):
    return "[" + ",\n  ".join(el(x) for x in v) + "]"

L = ["import RKBound.Scripts.P2fProtoRing", "", "namespace P2FProto", ""]
for i, (v, g) in enumerate(fv[8]):
    L.append(f"def fv8_{i} : List E × Nat := ({vec(v)}, {g})")
L.append("def fv8 : List (List E × Nat) := [" + ", ".join(f"fv8_{i}" for i in range(len(fv[8]))) + "]")
# order-8 tree value with the largest data
j8 = max(range(len(fv[7])), key=lambda j: sum(dig(x) for x in fv[7][j][0]))
L.append(f"def phi8 : List E := {vec(fv[7][j8][0])}")
L.append(f"def atv8 : List E := {vec(atv[8][j8][0])}")
# a closure pair at n = 8 with k = 8 (atv[8][j8] times fv[0][0]) and one with k = 4
k, ia, jf, tgt = next(q for q in pairs[8] if q[0] == 4)
L.append(f"def pairA : List E := {vec(atv[k][ia][0])}")
L.append(f"def pairAg : Nat := {atv[k][ia][1]}")
L.append(f"def pairF : List E := {vec(fv[8 - k][jf][0])}")
L.append(f"def pairFg : Nat := {fv[8 - k][jf][1]}")
L.append(f"def resA : List E := {vec([x for x in b])}")
L += ["", "end P2FProto", ""]
open(f"{out}/p2f_proto3_data.lean", "w").write("\n".join(L))
chk = """import RKBound.Scripts.P2fProto3Data
namespace P2FProto
set_option Elab.async false
set_option profiler true
set_option profiler.threshold 50
/-- (C1) `A Φ = atv` for the order-8 tree value with the largest integers. -/
theorem c1 : (matvec Arows phi8 == atv8) = true := by decide +kernel
/-- (C2) closure: the Hadamard product of a stored `A Φ` (order 4) and a stored forest value
(order 4) is in the table `fv8`. -/
theorem c2 : fv8.contains (had pairA pairF, pairAg * pairFg) = true := by decide +kernel
/-- (C3) order-9 residuals of the first 5 entries of `fv8` (each 9 multiplications). -/
theorem c3a : resOK bv ((fv8.getD 0 ([], 1)).1, 9 * (fv8.getD 0 ([], 1)).2) = true := by decide +kernel
theorem c3b : resOK bv ((fv8.getD 100 ([], 1)).1, 9 * (fv8.getD 100 ([], 1)).2) = true := by decide +kernel
theorem c3c : resOK bv ((fv8.getD 279 ([], 1)).1, 9 * (fv8.getD 279 ([], 1)).2) = true := by decide +kernel
/-- control: a wrong density must fail. -/
theorem c3neg : resOK bv ((fv8.getD 279 ([], 1)).1, 9 * (fv8.getD 279 ([], 1)).2 + 1) = false := by decide +kernel
end P2FProto
"""
open(f"{out}/p2f_proto3_check.lean", "w").write(chk)
print("written")
