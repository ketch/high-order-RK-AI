"""p2f: operation counts and integer sizes for the exact check of Moenius's 13-stage order-9 tableau.

Reuses the ring arithmetic of verify_moenius13.py (imported, not modified). Computes, with the
deduplicated forest-value tables proposed in lean/notes/p2f_witness_blueprint.md:
  * number of ring multiplications (A*Phi products, Hadamard products, b.Phi dot products),
  * max/total decimal digits of the stored intermediate values,
  * number of distinct (Phi, gamma) values per order (dedup check),
  * number of plane (ordered) rooted trees per order (Catalan numbers) for comparison.
Usage (from repo root): python3 lean/scripts/p2f_sizes.py
"""
import sys, time, json
from fractions import Fraction as Fr
sys.path.insert(0, ".")
import verify_moenius13 as V

t0 = time.time()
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

NM = {"mul": 0, "mulnz": 0}
_mul = R.mul
def cmul(x, y):
    NM["mul"] += 1
    if not R.iszero(x) and not R.iszero(y):
        NM["mulnz"] += 1
    return _mul(x, y)
R.mul = cmul

def digits(x):
    return max(len(str(abs(c))) for c in list(x[0]) + list(x[1]) + [x[2]])
def size(x):
    return sum(len(str(abs(c))) for c in list(x[0]) + list(x[1]) + [x[2]])

nzA = sum(1 for i in range(s) for j in range(i) if not R.iszero(A[i][j]))
nzb = sum(1 for x in b if not R.iszero(x))
print(f"nonzero A entries {nzA} of 78, nonzero b entries {nzb} of 13")
print(f"input digits: max {max(digits(A[i][j]) for i in range(s) for j in range(i))}, "
      f"total size of A,b {sum(size(A[i][j]) for i in range(s) for j in range(i)) + sum(size(x) for x in b)} digits")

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
def key(v):
    return tuple(v)

# fv[n]: dict key(vector) -> (vector, gamma-product); tv[k]: list of (vector, gamma)
fv = {0: {key([ONE] * s): ([ONE] * s, 1)}}
tv, atv = {}, {}
stats = []
for n in range(1, p + 1):
    m0 = NM["mul"]
    tv[n] = [(w, n * g) for (w, g) in fv[n - 1].values()]
    # residual check for trees of order n
    for (v, g) in tv[n]:
        acc = R.const(Fr(-1, g))
        for bi, x in zip(b, v):
            if not R.iszero(bi):
                acc = R.add(acc, R.mul(bi, x))
        assert R.iszero(acc)
    m1 = NM["mul"]
    if n == p:
        stats.append((n, len(tv[n]), 0, m1 - m0, 0, 0))
        break
    atv[n] = [(matvec(v), g) for (v, g) in tv[n]]
    m2 = NM["mul"]
    new, combos = {}, 0
    for k in range(1, n + 1):
        for (av, g) in atv[k]:
            for (w, h) in fv[n - k].values():
                combos += 1
                x = had(av, w)
                kk = key(x)
                if kk in new:
                    assert new[kk][1] == g * h, "same vector, different gamma"
                else:
                    new[kk] = (x, g * h)
    fv[n] = new
    m3 = NM["mul"]
    stats.append((n, len(tv[n]), combos, m1 - m0, m2 - m1, m3 - m2))

print("n  #treevals  #combos(fv_n)  mul(dot)  mul(A*Phi)  mul(hadamard)")
for st in stats:
    print("%d  %5d  %6d  %7d  %7d  %7d" % st)
print(f"distinct tree values per order: {[len(tv[n]) for n in range(1, p + 1)]}")
print(f"total ring multiplications {NM['mul']} (with both factors nonzero {NM['mulnz']})")
allv = [x for n in tv for (v, g) in tv[n] for x in v] + [x for n in atv for (v, g) in atv[n] for x in v]
print(f"stored intermediate entries {len(allv)}, max digits {max(digits(x) for x in allv)}, "
      f"total size {sum(size(x) for x in allv)/1e6:.1f} M digits")
for n in range(1, p + 1):
    print(f"  order {n}: max digits of Phi entries {max(digits(x) for (v, g) in tv[n] for x in v)}")
cat = [1, 1, 2, 5, 14, 42, 132, 429, 1430]
print(f"plane rooted trees per order (Catalan(n-1)): {cat}, total {sum(cat)}")
print(f"time {time.time() - t0:.1f} s")
