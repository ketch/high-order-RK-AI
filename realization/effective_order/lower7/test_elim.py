"""Sanity check of gen_elim.build: at Butcher's 1969 method (effective order exactly 5, ../effcheck.py) the
eliminated equations of (s, p) = (5, 5) all vanish mod P, those of (5, 6) do not, and the eliminated beta
agrees with effcheck's beta on orders 2..4."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from fractions import Fraction as F
from effcheck import check_effective
import gen_elim
A = [[0] * 5 for _ in range(5)]
A[1][0] = F(1, 5); A[2][1] = F(2, 5); A[3][0] = F(3, 16); A[3][2] = F(5, 16)
A[4][0] = F(1, 4); A[4][2] = F(-5, 4); A[4][3] = F(2)
b = [F(1, 6), F(0), F(0), F(2, 3), F(1, 6)]
eff, beta = check_effective(A, b, 6, verbose=False)
P = 2147483629
red = lambda x: F(x).numerator * pow(F(x).denominator, -1, P) % P
for p in (5, 6):
    names, nmain, eqs, _, bsol = gen_elim.build(5, p, P=P, verbose=False)
    val = {f"c{i}": red(sum(A[i - 1])) for i in range(2, 6)}
    val.update({f"a{i}_{j}": red(A[i - 1][j - 1]) for i in range(3, 6) for j in range(2, i)})
    val.update({f"b{i}": red(b[i - 1]) for i in range(2, 6)})
    R = eqs[0].ring
    pt = [val.get(str(g), 0) for g in R.gens]
    nz = sum(1 for q in eqs if q(*pt) != 0)
    print(f"p = {p}: {len(eqs)} equations ({len(names)} unknowns), nonzero at Butcher's method: {nz}")
    bad = [t for t, v in bsol.items() if t != () and t in beta and v(*pt) != red(beta[t])]
    print("   beta mismatches vs effcheck:", len(bad))
