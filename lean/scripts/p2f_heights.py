"""p2f: heights of the minimal polynomials of some tableau entries over Q.

For x in R (degree-16 Q-algebra), builds the 16x16 rational multiplication matrix and its
characteristic polynomial (sympy DomainMatrix over QQ), clears denominators (primitive integer
polynomial), and prints the number of decimal digits of its largest coefficient. Compared with the
digit counts of the (U, V, d) coordinates, this indicates how much a better basis of the field could
shrink the integers in an exact kernel check.
Usage (repo root): python3 lean/scripts/p2f_heights.py
"""
import sys, json, time
from fractions import Fraction as Fr
from math import gcd, lcm
sys.path.insert(0, ".")
import verify_moenius13 as V
from sympy import QQ, ZZ
from sympy.polys.matrices import DomainMatrix

d = json.load(open(V.DATA))
sysd, tw = d["system"], d["tower"]
R = V.Ring([int(x) for x in tw["F"]], [Fr(x) for x in tw["P0"]], [Fr(x) for x in tw["P1"]])
val = {}
for k, v in sysd["fixed"].items():
    val[k] = R.const(Fr(v))
for k in sysd["free"]:
    u, w = tw["uv"][k]
    val[k] = R.from_uv(u, w)

basis = [R.from_uv([0] * i + [1], []) for i in range(8)] + [R.from_uv([], [0] * i + [1]) for i in range(8)]
def coords(x):
    U, Vv, dd = x
    return [Fr(c, dd) for c in U] + [Fr(c, dd) for c in Vv]
def dig(x):
    return max(len(str(abs(c))) for c in list(x[0]) + list(x[1]) + [x[2]])

for name in ["a3,1", "c3", "a4,2", "b13", "a13,12", "a12,4", "a12,6", "b1"]:
    t0 = time.time()
    if name == "c3":
        x = basis[1]
    else:
        x = val[name]
    cols = [coords(R.mul(x, e)) for e in basis]
    M = DomainMatrix([[QQ(cols[j][i].numerator, cols[j][i].denominator) for j in range(16)] for i in range(16)], (16, 16), QQ)
    cp = M.charpoly()
    fr = [Fr(int(c.numerator), int(c.denominator)) for c in cp]
    L = 1
    for c in fr:
        L = lcm(L, c.denominator)
    ints = [int(c * L) for c in fr]
    g = 0
    for c in ints:
        g = gcd(g, c)
    ints = [c // g for c in ints]
    print(f"{name:8s} coord digits {dig(x):4d}   charpoly (deg 16, primitive in Z[x]) max coeff digits "
          f"{max(len(str(abs(c))) for c in ints):4d}   ({time.time() - t0:.1f} s)", flush=True)
