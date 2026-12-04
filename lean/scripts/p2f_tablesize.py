"""p2f: size of the certificate tables proposed in lean/notes/p2f_witness_blueprint.md.

Tables: fvD[n] (n = 0..7, forest values = Phi vectors of tree values of order n+1) and
atvD[k] (k = 1..8, A Phi for tree values of order k). Prints the number of vectors and the
size of the Lean source in two encodings: (U, V, d) integers, and per-coefficient rationals (ℚ).
Also prints the numbers of kernel checks of each kind (T1 matvec, T2 closure, T3 residual,
T4 order-9 pair residual) and the multiplications they need.
Usage (repo root): python3 lean/scripts/p2f_tablesize.py
"""
import sys, json
from fractions import Fraction as Fr
sys.path.insert(0, ".")
import verify_moenius13 as V

d = json.load(open(V.DATA))
sysd, tw = d["system"], d["tower"]
s = 13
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
nzA = sum(1 for i in range(s) for j in range(i) if not R.iszero(A[i][j]))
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
ncomb = {}
for n in range(1, 9):
    atv[n] = [(matvec(v), n * g) for (v, g) in fv[n - 1]]
    new, seen = [], set()
    ncomb[n] = 0
    for k in range(1, n + 1):
        for (av, g) in atv[k]:
            for (w, h) in fv[n - k]:
                ncomb[n] += 1
                x = had(av, w)
                if tuple(x) not in seen:
                    seen.add(tuple(x)); new.append((x, g * h))
    fv[n] = new
def size_int(x):
    return sum(len(str(c)) + 2 for c in list(x[0]) + list(x[1])) + len(str(x[2]))
def size_rat(x):
    tot = 0
    for c in list(x[0]) + list(x[1]):
        f = Fr(c, x[2])
        tot += len(str(f.numerator)) + (len(str(f.denominator)) + 3 if f.denominator != 1 else 0) + 8
    return tot
fvv = [v for n in range(0, 8) for (v, g) in fv[n]]
atvv = [v for k in range(1, 9) for (v, g) in atv[k]]
print(f"fvD[0..7]: {len(fvv)} vectors; atvD[1..8]: {len(atvv)} vectors (fv[8] not stored: {len(fv[8])} vectors)")
for name, f in (("(U,V,d) integers", size_int), ("rationals", size_rat)):
    a = sum(f(x) for v in fvv for x in v); b = sum(f(x) for v in atvv for x in v)
    print(f"  source size, {name}: fvD {a/1e6:.1f} MB, atvD {b/1e6:.1f} MB, total {(a+b)/1e6:.1f} MB")
print(f"checks: T1 (A Phi = atv) {len(atvv)}, each <= {nzA} products;"
      f" T2 (closure, n <= 7) {sum(ncomb[n] for n in range(1, 8))}, each 13 products + lookup;"
      f" T3 (residual, order <= 8) {len(fvv)}; T4 (order-9 pairs) {ncomb[8]}, each 13 + 9 products")
