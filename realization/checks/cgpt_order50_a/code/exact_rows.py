"""Expand a few rows of the claimed (unit-diagonal) tableau exactly over Q from the checkpoint, report their
sizes, and compare them exactly with the decimal file.

Usage: python3 exact_rows.py CHECKPOINT CORRECTION_Z DECIMAL_FILE SP[,SP...]
SP = reversed correction stage (0..127; tableau row 139+SP, one-based); the vector b is always done.
"""
import pickle
import sys
import time
from math import factorial

from flint import fmpq as Q, fmpq_mat as Mat

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from ring_assemble import to_unit_diagonal
from compare import parse_decimal

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:8.1f}s]", *a, flush=True)


def bits(t):
    return int(t.numerator).bit_length() + int(t.denominator).bit_length()


def main(ckp, hatp, dec, sps):
    ck = to_unit_diagonal(pickle.load(open(ckp, "rb")), pickle.load(open(hatp, "rb")))
    L = lambda v: [Q(t) for t in v]
    n1, n2, E = ck["n1"], ck["n2"], ck["E"]
    Yb = [L(r) for r in ck["Yb"]]
    Fb = [L(r) for r in ck["Fb"]]
    pool, X, zc, zt = L(ck["pool"]), L(ck["X"]), L(ck["zc"]), L(ck["zt"])
    Hc = [L(r) for r in ck["Hc"]]
    At = [L(r) for r in ck["At"]]
    D = Q(ck["D"])
    nY, nF = 25, 20
    log("loaded")
    Linv = Mat([[x ** i for i in range(nF)] for x in pool]).inv()
    Wint = (Mat([[Q(factorial(k) * factorial(j), factorial(k + j + 2)) for j in range(nF)]
                 for k in range(E + 1)]) * Linv).tolist()
    Lint = (Mat([[Q(1, j + 1) for j in range(nF)]]) * Linv).tolist()[0]
    jr = lambda sp: n2 - 1 - sp
    cG = []
    for sp in range(n2):
        x = X[sp]
        q = [Q(0)] * (nY + nF)
        for i in range(24):
            q[i + 1] += (i + 1) * x ** i
        for m in range(nF):
            q[nY + m] += sum((x ** i * Linv[i, m] for i in range(nF)), Q(0))
        cG.append([-zc[sp] * t for t in q])
    basis = Yb + Fb

    def expand(coef):
        nz = [(k, c) for k, c in enumerate(coef) if c != 0]
        return [sum((c * basis[k][l] for k, c in nz), Q(0)) for l in range(n1)]

    rows = {}
    b2 = [zt[jr(sp)] for sp in range(n2)]
    cB = [Q(1)] * nY + list(Lint)
    for sp in range(n2):
        for t in range(nY + nF):
            cB[t] += b2[sp] * cG[sp][t]
    log("coefficients of b: max bits", max(bits(t) for t in cB))
    rows["b"] = expand(cB) + [b2[sp] * zc[sp] for sp in range(n2)]
    log("b expanded")
    for sp in sps:
        j = jr(sp)
        w = [Q(0)] * nY + [sum((Hc[k][j] / D ** k * Wint[k][m] for k in range(E + 1)), Q(0)) for m in range(nF)]
        corr = []
        for up in range(sp):
            a2 = D * At[jr(up)][j]
            for t in range(nY + nF):
                w[t] += a2 * cG[up][t]
            corr.append(a2 * zc[up] / zc[sp])
        u = [t / zc[sp] for t in w]
        for i in range(nY):
            u[i] += X[sp] ** i
        log("coefficients of row", n1 + sp + 1, ": max bits", max(bits(t) for t in u))
        rows[n1 + sp + 1] = expand(u) + corr
        log("row", n1 + sp + 1, "expanded")
    # exact comparison with the decimals
    tol = Q(1, 10 ** 400)
    for line in open(dec):
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        if p[0] == "b":
            key, j, v = "b", int(p[1]), p[2]
        elif int(p[1]) in rows:
            key, j, v = int(p[1]), int(p[2]), p[3]
        else:
            continue
        x = rows[key][j - 1]
        d = parse_decimal(v)
        assert abs(x - d) < tol * max(Q(1), abs(d)), (key, j)
    for key, r in rows.items():
        print("row", key, ": entries", len(r), "; max bits (num+den) of an entry", max(bits(t) for t in r),
              "; total bits", sum(bits(t) for t in r), "; all entries within 1e-400 of the decimals: True")
    log("done")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], [int(t) for t in sys.argv[4].split(",")])
