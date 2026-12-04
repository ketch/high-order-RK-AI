"""Exact linear layer at rounded parameters (certifier18, 2026-12-04).

Takes a refined point, sets the interior nodes and weights to the exact Lobatto values in K (nf.py), rounds the
opening nodes c_2..c_7 and the split weights b_10, b_12, b_14 to rationals with D significant digits
(continued-fraction convergent with denominator <= 10^D), solves the linear layer exactly (exact_layer.py) and
reports: pivots, free unknowns, inconsistent and dependent equations; and the distance between the numeric
A and the affine solution set evaluated at the numeric free entries.
Usage: python layer_test.py POINT [--o7 4] [--D 12]
"""
import sys
import time
from fractions import Fraction

import mpmath as mp
from flint import fmpq, ctx

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from nf import lobatto_field, lobatto7_exact  # noqa: E402
from exact_layer import S, IL, NA, layer_equations, rref, parametrize  # noqa: E402

LAB = {8: 4, 9: 5, 10: 1, 11: 1, 12: 2, 13: 2, 14: 3, 15: 3, 16: 4, 17: 5, 18: 6}


def load(path):
    vals = [mp.mpf(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]
    assert len(vals) == NA + S
    return vals


def rat(x, D):
    return Fraction(mp.nstr(x, 60)).limit_denominator(10 ** D)


def main():
    mp.mp.dps = 110
    o7 = int(sys.argv[sys.argv.index("--o7") + 1]) if "--o7" in sys.argv else 4
    D = int(sys.argv[sys.argv.index("--D") + 1]) if "--D" in sys.argv else 12
    order = [0, 1, 2, 3, 3, 3, o7] + [4] * 8 + [5] * 3
    z3 = 6 if o7 == 4 else 7
    x = load(sys.argv[1])
    A = [[mp.mpf(0)] * S for _ in range(S)]
    for k, (i, j) in enumerate(IL):
        A[i][j] = x[k]
    bn = x[NA:]
    cn = [sum(r) for r in A]
    F, s, t = lobatto_field()
    th, w = lobatto7_exact(F, s, t)
    c = [F(0)] * S
    for i in range(1, 7):
        c[i] = F(fmpq(rat(cn[i], D).numerator, rat(cn[i], D).denominator))
    c[2] = c[3] * fmpq(2, 3)                 # c_3 = 2 c_4 / 3 (forced by a_42 = 0 and stage order 3 of row 4)
    for i, l in LAB.items():
        c[i - 1] = th[l]
        assert abs(th[l].arb() - th[l].arb().mid()) < 1e-50 and abs(float(th[l].arb().mid()) - float(cn[i - 1])) < 1e-12
    b = [F(0)] * S
    b[0] = w[0]
    for i, l in ((10, 1), (12, 2), (14, 3)):
        r = rat(bn[i - 1], D)
        b[i - 1] = F(fmpq(r.numerator, r.denominator))
        b[i] = w[l] - b[i - 1]
    b[15], b[16], b[17] = w[4], w[5], w[6]
    print("rounded parameters:", {f"c{i+1}": str(rat(cn[i], D)) for i in range(1, 7)},
          {f"b{i}": str(rat(bn[i - 1], D)) for i in (10, 12, 14)}, flush=True)
    t0 = time.time()
    eqs = layer_equations(F, c, b, order, z3)
    # column order: eliminate later rows' entries last (pivot on the last column in this order)
    colorder = list(range(NA))
    piv, incons, dep = rref(F, eqs, NA, colorder)
    print(f"equations {len(eqs)}, pivots {len(piv)}, free {NA - len(piv)}, inconsistent {len(incons)}, "
          f"dependent {len(dep)} ({time.time() - t0:.0f} s)", flush=True)
    print("inconsistent:", incons, flush=True)
    print("dependent:", dep, flush=True)
    A0, N, free = parametrize(F, piv, NA)
    print("free unknowns:", [f"a{IL[f][0]+1},{IL[f][1]+1}" for f in free], flush=True)
    ctx.dps = 40
    err = mp.mpf(0)
    for p in piv:
        v = float(A0[p].arb().mid())
        for f in free:
            if f in N and p in N[f]:
                v += float(N[f][p].arb().mid()) * float(x[f])
        err = max(err, abs(v - float(x[p])))
    print("max |A_numeric - (A0 + N t_numeric)| over pivot entries:", mp.nstr(err, 3), flush=True)
    hb = max(v.height_bits() for r in piv.values() for v in r.values())
    print("largest coefficient height in the RREF:", hb, "bits", flush=True)


if __name__ == "__main__":
    main()
