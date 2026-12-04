"""Candidate exact (11,18) tableau over the Lobatto field K from a high-precision family point (certifier18).

Notation as in exact_layer.py; K = Q(g), g = s + 2t (nf.py), degree 8. Steps:
  1. read a high-precision point (fixsolve.py output: the parameters c_2, c_4, c_5, b_10, b_14 are rationals);
  2. recognize the opening nodes c_2..c_7 and the split weights b_10, b_12, b_14 in K by an integer relation
     (LLL, lllrec.py) among (v, 1, g, ..., g^7); interior nodes and the other weights are the exact Lobatto values;
  3. solve the linear layer exactly over K: A = A0 + sum_f t_f N_f (exact_layer.py);
  4. recognize the free entries t_f in K the same way, assemble A exactly, and check that A agrees with the
     numerical point to the working precision;
  5. write the tableau in the format of verify18.py (field = minimal polynomial of g, isolating interval).
Everything here is heuristic (recognition); the proof is verify18.py on the written file.
Usage: python build_exact.py POINT OUT [--dps 1400] [--o7 4]
"""
import argparse
import sys
import time
from fractions import Fraction

import mpmath as mp
from flint import fmpq, fmpq_poly, ctx

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from nf import lobatto_field, lobatto7_exact  # noqa: E402
from exact_layer import S, IL, NA, layer_equations, rref, parametrize  # noqa: E402
from lllrec import lll_relation  # noqa: E402

LAB = {8: 4, 9: 5, 10: 1, 11: 1, 12: 2, 13: 2, 14: 3, 15: 3, 16: 4, 17: 5, 18: 6}


def gnum():
    r15 = mp.sqrt(15)
    return mp.sqrt((15 + 2 * r15) / 33) + 2 * mp.sqrt((15 - 2 * r15) / 33)


def recognize(F, v, gpow, maxc, tol):
    """element of K equal to v: integer relation (LLL) among (beta_m, v beta_m), beta = 1, s, s^2, s^3, t, s t,
    s^2 t, s^3 t, i.e. alpha + beta v = 0 with alpha, beta in K (small heights); gpow = (numerical beta, exact
    beta as elements of F)."""
    nums, ex = gpow
    vec = nums + [v * bm for bm in nums]            # relation alpha + beta v = 0 with alpha, beta in K
    rel, size, res = lll_relation(vec, mp.mp.dps - 20)
    if res > tol or size > 0.6 * (mp.mp.dps - 20) / len(vec):
        return None
    al, be = F(0), F(0)
    for r, bx in zip(rel[:8], ex):
        al = al + bx * r
    for r, bx in zip(rel[8:], ex):
        be = be + bx * r
    if be.is_zero():
        return None
    return -al / be


def tomp(e):
    """mpmath value of an element of F at the real embedding (exact coefficients, mp evaluation)."""
    g = gnum()
    v = mp.mpf(0)
    for k in range(e.p.degree(), -1, -1):
        cq = e.p[k]
        v = v * g + mp.mpf(int(cq.p)) / int(cq.q)
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("out")
    ap.add_argument("--dps", type=int, default=1400)
    ap.add_argument("--maxc", type=float, default=1e60)
    ap.add_argument("--o7", type=int, default=4)
    a = ap.parse_args()
    mp.mp.dps = a.dps + 20
    x = [mp.mpf(l.split()[0]) for l in open(a.point) if l.strip() and not l.startswith("#")]
    assert len(x) == NA + S
    mp.mp.dps = a.dps
    tol = mp.mpf(10) ** (-(a.dps // 2))         # relation residual bound (genuine ones are ~10^-(dps - height))
    order = [0, 1, 2, 3, 3, 3, a.o7] + [4] * 8 + [5] * 3
    z3 = 6 if a.o7 == 4 else 7
    A = [[mp.mpf(0)] * S for _ in range(S)]
    for k, (i, j) in enumerate(IL):
        A[i][j] = x[k]
    cn = [sum(r) for r in A]
    bn = x[NA:]
    F, s, t = lobatto_field(dps=a.dps + 20)
    th, w = lobatto7_exact(F, s, t)
    g = gnum()
    r15 = mp.sqrt(15)
    sn, tn = mp.sqrt((15 + 2 * r15) / 33), mp.sqrt((15 - 2 * r15) / 33)
    gpow = ([mp.mpf(1), sn, sn ** 2, sn ** 3, tn, sn * tn, sn ** 2 * tn, sn ** 3 * tn],
            [F(1), s, s * s, s * s * s, t, s * t, s * s * t, s * s * s * t])
    c = [F(0)] * S
    for i in range(1, 7):
        e = recognize(F, cn[i], gpow, a.maxc, tol)
        if e is None:
            raise SystemExit(f"c{i+1} = {mp.nstr(cn[i], 20)} not recognized in K")
        c[i] = e
        print(f"c{i+1} in K, height {e.height_bits()} bits: {e.p}", flush=True)
    for i, l in LAB.items():
        c[i - 1] = th[l]
        assert abs(tomp(th[l]) - cn[i - 1]) < tol
    b = [F(0)] * S
    b[0] = w[0]
    for i, l in ((10, 1), (12, 2), (14, 3)):
        e = recognize(F, bn[i - 1], gpow, a.maxc, tol)
        if e is None:
            raise SystemExit(f"b{i} = {mp.nstr(bn[i - 1], 20)} not recognized in K")
        b[i - 1] = e
        b[i] = w[l] - e
        print(f"b{i} in K, height {e.height_bits()} bits: {e.p}", flush=True)
    b[15], b[16], b[17] = w[4], w[5], w[6]
    for i in range(S):
        assert abs(tomp(b[i]) - bn[i]) < tol, i
    t0 = time.time()
    eqs = layer_equations(F, c, b, order, z3)
    piv, incons, dep = rref(F, eqs, NA)
    print(f"layer: {len(eqs)} equations, {len(piv)} pivots, {NA - len(piv)} free, inconsistent {incons} "
          f"({time.time() - t0:.0f} s)", flush=True)
    if incons:
        raise SystemExit("linear layer inconsistent at the recognized parameters")
    A0, N, free = parametrize(F, piv, NA)
    tf = {}
    for f in free:
        e = recognize(F, x[f], gpow, a.maxc, tol)
        if e is None:
            raise SystemExit(f"free entry a{IL[f][0]+1},{IL[f][1]+1} = {mp.nstr(x[f], 20)} not recognized in K")
        tf[f] = e
    print("free entries recognized; max height", max(e.height_bits() for e in tf.values()), "bits", flush=True)
    Ae = {}
    for k in range(NA):
        if k in tf:
            Ae[k] = tf[k]
        else:
            v = A0[k]
            for f in free:
                if k in N[f]:
                    v = v + N[f][k] * tf[f]
            Ae[k] = v
    err = max(abs(tomp(Ae[k]) - x[k]) for k in range(NA))
    print("max |A_exact - A_numeric| =", mp.nstr(err, 3), flush=True)
    if err > mp.mpf(10) ** (-(a.dps // 2)):
        raise SystemExit("assembled exact tableau does not match the numerical point")
    # isolating interval for g: rational endpoints around the numerical value
    gq = Fraction(mp.nstr(g, 60))
    lo, hi = gq - Fraction(1, 10 ** 40), gq + Fraction(1, 10 ** 40)
    with open(a.out, "w") as fo:
        fo.write(f"# exact (11,18) tableau over K = Q(g), g = s + 2t (Lobatto-7 field), built by build_exact.py from "
                 f"{a.point}\n# entries are polynomials in g with rational coefficients (constant first)\n")
        fo.write("field " + " ".join(str(F.m[k]) for k in range(F.deg + 1)) + "\n")
        fo.write(f"root {lo} {hi}\n")
        for k, (i, j) in enumerate(IL):
            if not Ae[k].is_zero():
                fo.write(f"a {i+1} {j+1} " + " ".join(str(Ae[k].p[m]) if m <= Ae[k].p.degree() else "0"
                                                    for m in range(F.deg)) + "\n")
        for i in range(S):
            if not b[i].is_zero():
                fo.write(f"b {i+1} " + " ".join(str(b[i].p[m]) if m <= b[i].p.degree() else "0"
                                               for m in range(F.deg)) + "\n")
    print("written", a.out, flush=True)


if __name__ == "__main__":
    main()
