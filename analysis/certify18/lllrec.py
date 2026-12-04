"""Algebraic-relation search by LLL (python-flint fmpz_mat.lll) for high-precision values (certifier18).

For a value v (an entry c_i, a_ij or b_i of a point, 1-based), looks for an integer relation among
  over Q:  v^k, k = 0..d;            over K:  v^k beta_m, k = 0..d, beta = 1, s, s^2, s^3, t, s t, s^2 t, s^3 t,
(s, t as in nf.py) using the lattice [I | round(10^P x)], P = working digits. A relation is reported if the
residual |sum r_k x_k| < 10^-(P/2) and the coefficient size is well below the "random" size P/n digits
(the ratio is printed; genuine relations have ratio well below 1). Heuristic, not a proof.
Usage: python lllrec.py POINT 'ENTRY[;ENTRY...]' [--dps 1400] [--DQ 16] [--DK 4]
"""
import argparse

import mpmath as mp
from flint import fmpz_mat

S = 18
IL = [(i, j) for i in range(S) for j in range(i)]
IDX = {ij: k for k, ij in enumerate(IL)}


def value(x, e):
    if e[0] == "c":
        i = int(e[1:]) - 1
        return sum(x[IDX[(i, j)]] for j in range(i))
    if e[0] == "a":
        i, j = (int(z) - 1 for z in e[1:].split(","))
        return x[IDX[(i, j)]]
    return x[len(IL) + int(e[1:]) - 1]


def lll_relation(vec, P):
    n = len(vec)
    scale = mp.mpf(10) ** P
    rows = []
    for i in range(n):
        row = [0] * n + [int(mp.nint(vec[i] * scale))]
        row[i] = 1
        rows.append(row)
    M = fmpz_mat(rows).lll()
    best = None
    for r in range(n):
        rel = [int(M[r, k]) for k in range(n)]
        if not any(rel):
            continue
        res = abs(mp.fsum(c * v for c, v in zip(rel, vec)))
        size = max(len(str(abs(c))) for c in rel)
        if best is None or size < best[1]:
            best = (rel, size, res)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("entries")
    ap.add_argument("--dps", type=int, default=1400)
    ap.add_argument("--DQ", type=int, default=16)
    ap.add_argument("--DK", type=int, default=4)
    a = ap.parse_args()
    mp.mp.dps = a.dps + 30
    x = [mp.mpf(l.split()[0]) for l in open(a.point) if l.strip() and not l.startswith("#")]
    r15 = mp.sqrt(15)
    s = mp.sqrt((15 + 2 * r15) / 33)
    t = mp.sqrt((15 - 2 * r15) / 33)
    basis = [mp.mpf(1), s, s ** 2, s ** 3, t, s * t, s ** 2 * t, s ** 3 * t]
    P = a.dps
    for e in a.entries.split(";"):
        v = value(x, e)
        print(e, "=", mp.nstr(v, 30), flush=True)
        found = False
        for d in range(1, a.DQ + 1):
            vec = [v ** k for k in range(d + 1)]
            rel, size, res = lll_relation(vec, P)
            if res < mp.mpf(10) ** (-P // 2) and size < 0.7 * P / len(vec):
                print(f"  over Q, degree {d}: coefficient digits {size} (random ~{P // len(vec)}), relation "
                      f"(constant first) {rel}", flush=True)
                found = True
                break
        if not found:
            print(f"  no relation over Q up to degree {a.DQ}", flush=True)
        for d in range(1, a.DK + 1):
            vec = [v ** k * bm for k in range(d + 1) for bm in basis]
            rel, size, res = lll_relation(vec, P)
            if res < mp.mpf(10) ** (-P // 2) and size < 0.7 * P / len(vec):
                print(f"  over K, degree {d}: coefficient digits {size} (random ~{P // len(vec)}), relation "
                      f"(v^k beta_m, k-major) {rel}", flush=True)
                break
        else:
            print(f"  no relation over K up to degree {a.DK}", flush=True)


if __name__ == "__main__":
    main()
