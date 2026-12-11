"""Substitution test of gen_gform.build at Butcher's 1969 (5, 5) method (effective order exactly 5).
g = beta^(-1) is computed from effcheck's beta in exact rational arithmetic and reduced modulo P.
Expected: all equations of (s, p) = (5, 5) vanish; a perturbed tableau does not satisfy them."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from fractions import Fraction as F
from effcheck import check_effective
from trees import all_trees, product_char, order
import gen_gform

A = [[F(0)] * 5 for _ in range(5)]
A[1][0] = F(1, 5); A[2][1] = F(2, 5); A[3][0] = F(3, 16); A[3][2] = F(5, 16)
A[4][0] = F(1, 4); A[4][2] = F(-5, 4); A[4][3] = F(2)
b = [F(1, 6), F(0), F(0), F(2, 3), F(1, 6)]
eff, beta = check_effective(A, b, 6, verbose=False)
P = 2147483629
red = lambda x: F(x).numerator * pow(F(x).denominator, -1, P) % P
ts = [t for t in all_trees(5)]
bt = {t: F(beta.get(t, 0)) for t in ts}
bt[()] = F(0)
g = {}
for t in sorted(ts, key=order):
    g[t] = F(0)
    g[t] = -product_char(bt, g, t)        # (beta*g)(t) = 0 for the identity
for t in ts:
    assert product_char(bt, g, t) == 0
c = [sum(r) for r in A]
d = [sum(b[i] * A[i][j] for i in range(5)) + b[j] * c[j] - b[j] for j in range(5)]
print("D(1) defects of Butcher's method:", d)


def check(opts, pert=False):
    names, eqs, _ = gen_gform.build(5, 5, d1="d1" in opts, stab="stab" in opts, P=P)
    R = eqs[0].ring
    AA = [row[:] for row in A]
    if pert:
        AA[4][3] += F(1, 7)
    cc = [sum(r) for r in AA]
    val = {f"c{i}": red(cc[i - 1]) for i in range(2, 6)}
    val.update({f"a{i}_{j}": red(AA[i - 1][j - 1]) for i in range(3, 6) for j in range(2, i)})
    val.update({f"b{i}": red(b[i - 1]) for i in range(1, 6)})
    # g unknowns: rebuild the list of free g trees in the same way as build()
    gtrees = [t for t in all_trees(4) if 2 <= order(t) <= 4]
    from trees import trees_of_order
    gtrees = [t for n in range(1, 6) for t in trees_of_order(n) if 2 <= order(t) <= 4]
    if "d1" in opts:
        gtrees = [t for t in gtrees if len(t) != 1]
    for k, t in enumerate(gtrees):
        val[f"g{k}"] = red(g[t])
    pt = [val.get(str(x), 0) for x in R.gens]
    nz = sum(1 for q in eqs if q(*pt) != 0)
    print(f"opts {opts} perturbed={pert}: {len(eqs)} equations, {len(names)} unknowns, nonzero: {nz}")


check([])
check([], pert=True)
check(["stab"])
check(["d1"])
check(["d1"], pert=True)
check(["d1", "stab"])
