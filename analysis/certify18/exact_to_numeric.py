"""Numerical values of an exact tableau file (verify18.py format) and an independent residual check
(certifier18). Evaluates every entry at the root alpha of m in [LO, HI] (mpmath polyroots-free: Newton from the
interval midpoint at the working precision), writes the tableau in rkjit layout (strict lower A row by row, then
b), and evaluates all order conditions of order <= 11 with the search code's evaluator (search/rkfast.py),
which shares no code with verify18.py. Cross-check only (the proof is verify18.py).
Usage: python exact_to_numeric.py EXACT OUT [--dps 60]
"""
import sys
from fractions import Fraction

import numpy as np
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from rkfast import Evaluator  # noqa: E402

S = 18


def main():
    dps = int(sys.argv[sys.argv.index("--dps") + 1]) if "--dps" in sys.argv else 60
    mp.mp.dps = dps + 20
    m, lo, hi, A, b = None, None, None, {}, {}
    for line in open(sys.argv[1]):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split()
        if f[0] == "field":
            m = [mp.mpf(Fraction(v).numerator) / Fraction(v).denominator for v in f[1:]]
        elif f[0] == "root":
            lo, hi = Fraction(f[1]), Fraction(f[2])
        elif f[0] == "a":
            A[(int(f[1]) - 1, int(f[2]) - 1)] = [Fraction(v) for v in f[3:]]
        elif f[0] == "b":
            b[int(f[1]) - 1] = [Fraction(v) for v in f[2:]]
    al = mp.mpf(lo.numerator) / lo.denominator / 2 + mp.mpf(hi.numerator) / hi.denominator / 2
    pm = lambda x: mp.polyval(m[::-1], x)
    dpm = lambda x: mp.polyval([k * m[k] for k in range(len(m) - 1, 0, -1)], x)
    for _ in range(20):
        al = al - pm(al) / dpm(al)
    assert lo <= Fraction(mp.nstr(al, 50)) <= hi

    def ev(co):
        return mp.polyval([mp.mpf(c.numerator) / c.denominator for c in co[::-1]], al)

    x = []
    for i in range(S):
        for j in range(i):
            x.append(ev(A[(i, j)]) if (i, j) in A else mp.mpf(0))
    for i in range(S):
        x.append(ev(b[i]) if i in b else mp.mpf(0))
    mp.mp.dps = dps
    E = Evaluator(S, 11, dtype=object, one=mp.mpf(1))
    r = E.residual(np.array(x, dtype=object))
    print("independent check (rkfast):", len(r), "conditions, max |residual| =", mp.nstr(max(abs(v) for v in r), 3))
    with open(sys.argv[2], "w") as fo:
        fo.write(f"# explicit RK, 18 stages, order 11: numerical values ({dps} digits) of the EXACT tableau in\n"
                 f"# {sys.argv[1]} (entries in the Lobatto-7 field K, all 3047 conditions verified exactly by\n"
                 f"# analysis/certify18/verify18.py); rkfast max residual here {mp.nstr(max(abs(v) for v in r), 3)}.\n"
                 f"# rkjit layout: strict lower part of A row by row, then b.\n")
        for v in x:
            fo.write(mp.nstr(v, dps) + "\n")


if __name__ == "__main__":
    main()
