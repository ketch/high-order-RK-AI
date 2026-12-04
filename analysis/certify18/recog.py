"""Look for a low-degree algebraic relation of a high-precision number (certifier18, 2026-12-04).

For the value v of an entry (c_i, a_ij or b_i, 1-based) of a refined point, PSLQ (mpmath) searches for
  (a) an integer polynomial of degree d <= DQ over Q vanishing at v;
  (b) a polynomial of degree d <= DK over K = Q(s, t) (basis 1, s, s^2, s^3, t, s t, s^2 t, s^3 t; s, t as in
      nf.py), i.e. an integer relation among the 8(d+1) numbers v^k beta_m.
A relation is reported only if PSLQ finds one with max coefficient <= MAXC and its residual is below
10^-(dps - 20). This is a heuristic search (no proof); failure means no relation in that range.
Usage: python recog.py POINT 'ENTRY[;ENTRY...]' [--dps 100] [--DQ 12] [--DK 3] [--maxc 1e12]
"""
import argparse
import sys

import mpmath as mp

S = 18
IL = [(i, j) for i in range(S) for j in range(i)]
IDX = {ij: k for k, ij in enumerate(IL)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("entry")
    ap.add_argument("--dps", type=int, default=100)
    ap.add_argument("--DQ", type=int, default=12)
    ap.add_argument("--DK", type=int, default=3)
    ap.add_argument("--maxc", type=float, default=1e12)
    a = ap.parse_args()
    mp.mp.dps = a.dps + 20
    x = [mp.mpf(l.split()[0]) for l in open(a.point) if l.strip() and not l.startswith("#")]
    for e in a.entry.split(";"):
        one(a, x, e)


def one(a, x, e):
    mp.mp.dps = a.dps + 20
    if e[0] == "c":
        i = int(e[1:]) - 1
        v = sum(x[IDX[(i, j)]] for j in range(i))
    elif e[0] == "a":
        i, j = (int(z) - 1 for z in e[1:].split(","))
        v = x[IDX[(i, j)]]
    else:
        v = x[len(IL) + int(e[1:]) - 1]
    mp.mp.dps = a.dps
    print(e, "=", mp.nstr(v, 40))
    tol = mp.mpf(10) ** (-(a.dps - 20))
    for d in range(1, a.DQ + 1):
        rel = mp.pslq([v ** k for k in range(d + 1)], maxcoeff=int(a.maxc), maxsteps=10 ** 6, tol=tol)
        if rel:
            print(f"over Q, degree {d}: coefficients (constant first) {rel}")
            break
    else:
        print(f"no relation over Q up to degree {a.DQ} with coefficients <= {a.maxc:g}")
    r15 = mp.sqrt(15)
    s = mp.sqrt((15 + 2 * r15) / 33)
    t = mp.sqrt((15 - 2 * r15) / 33)
    basis = [mp.mpf(1), s, s ** 2, s ** 3, t, s * t, s ** 2 * t, s ** 3 * t]
    for d in range(1, a.DK + 1):
        vec = [v ** k * bm for k in range(d + 1) for bm in basis]
        rel = mp.pslq(vec, maxcoeff=int(a.maxc), maxsteps=10 ** 6, tol=tol)
        if rel:
            print(f"over K, degree {d}: coefficients (v^k * basis, k-major) {rel}")
            break
    else:
        print(f"no relation over K up to degree {a.DK} with coefficients <= {a.maxc:g}")


if __name__ == "__main__":
    main()
