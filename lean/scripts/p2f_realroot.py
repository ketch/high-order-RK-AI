"""p2f: rational data for the real point (t0, y0) of Moenius's tower, in the form proposed for Lean.

For each real root of F in [0,1]: find rational lo < hi (dyadic) with F(lo) F(hi) < 0, then shrink
until the *termwise* lower bound
    D(t) >= sum_{k: d_k >= 0} d_k lo^k + sum_{k: d_k < 0} d_k hi^k     (0 <= lo <= t <= hi)
of D = P1^2 + 4 P0 is positive (this bound is a one-line Lean lemma: t^k is monotone on t >= 0).
Prints, per root: the bisection depth needed, digits of lo and hi, and the bound.
Also checks: y0 = (P1(t0) + sqrt(D(t0)))/2 solves y^2 = P1 y + P0 (algebraic identity, sympy).
Usage (repo root): python3 lean/scripts/p2f_realroot.py
"""
import json
from fractions import Fraction as Fr
import sympy as sp

d = json.load(open("data/moenius13_order9_tower.json"))
tw = d["tower"]
F = [Fr(int(x)) for x in tw["F"]]
P0 = [Fr(x) for x in tw["P0"]]
P1 = [Fr(x) for x in tw["P1"]]
D = [Fr(0)] * 15
for i, a in enumerate(P1):
    for j, b in enumerate(P1):
        D[i + j] += a * b
for i, a in enumerate(P0):
    D[i] += 4 * a

def ev(P, x):
    r = Fr(0)
    for a in reversed(P):
        r = r * x + a
    return r

def termwise_lb(P, lo, hi):
    assert 0 <= lo <= hi
    return sum((c * lo ** k if c >= 0 else c * hi ** k) for k, c in enumerate(P))

grid = 2 ** 15
xs = [Fr(k, grid) for k in range(grid + 1)]
vals = [ev(F, x) for x in xs]
assert all(v != 0 for v in vals)
roots = []
for k in range(grid):
    if (vals[k] > 0) != (vals[k + 1] > 0):
        roots.append((xs[k], xs[k + 1]))
print(f"sign changes of F on the grid 1/{grid}: {len(roots)} (deg F = 8)")
assert len(roots) == 8, "roots too close for this grid; refine"
for lo, hi in roots:
    depth = 0
    while termwise_lb(D, lo, hi) <= 0:
        mid = (lo + hi) / 2
        fm = ev(F, mid)
        assert fm != 0
        if (ev(F, lo) > 0) != (fm > 0):
            hi = mid
        else:
            lo = mid
        depth += 1
        assert depth < 4000
    assert ev(F, lo) * ev(F, hi) < 0
    lb = termwise_lb(D, lo, hi)
    print(f"root in [{float(lo):.12f}, {float(hi):.12f}]: bisections {depth}, "
          f"lo,hi denominators 2^{hi.denominator.bit_length() - 1}, numerator digits {len(str(hi.numerator))}, "
          f"D lower bound {float(lb):.3e}, D(lo) {float(ev(D, lo)):.3e}")
# algebraic identity for y0
t, P0s, P1s = sp.symbols("t P0 P1")
Ds = P1s ** 2 + 4 * P0s
y0 = (P1s + sp.sqrt(Ds)) / 2
print("y0^2 - P1 y0 - P0 =", sp.simplify(sp.expand(y0 ** 2 - P1s * y0 - P0s)))
