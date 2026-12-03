"""Refine Khashin's 13-stage order-9 method by Gauss-Newton at high precision and find the
dimension of the solution family it lies on.

Arithmetic: fixed point with Python integers, x_int = round(x * 2^PBITS). Products are
shifted back by PBITS bits, so each operation has error about 2^-PBITS.

Unknowns: the 78 entries of A below the diagonal (row by row) and the 13 weights b; 91 in all.
c = A 1. Residuals: r_t = gamma(t) b.Phi(t) - 1 for the 486 rooted trees with |t| <= 9.

Steps:
 1. Read the tableau and round it to 16 significant digits (the starting point).
 2. In double precision, take the SVD of the Jacobian J (486 x 91). Its numerical null space N
    picks 5 coordinates to hold fixed: those with the largest weight in N, found by QR with
    column pivoting on N^T.
 3. Gauss-Newton on the other 86 unknowns, using the normal equations, at high precision.
 4. At the refined point: the singular values of the full J from the eigenvalues of J^T J,
    computed with mpmath.
 5. Perturb the 5 fixed coordinates by random amounts and solve again. If this converges
    quadratically every time, the solution set near the point is the graph of a function of
    the 5 fixed coordinates, so it is a smooth 5-dimensional family.

Usage: python3 khashin_family.py [pbits]    (default 1100 bits, about 330 digits)
"""
import os
import sys
import time
from fractions import Fraction

import numpy as np
import mpmath as mp
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rkorder import all_trees, gamma  # noqa: E402

S, P = 13, 9
PBITS = int(sys.argv[1]) if len(sys.argv) > 1 else 1100
ONE = 1 << PBITS
IL = np.tril_indices(S, -1)
M = len(IL[0])            # 78
N = M + S                 # 91
TREES = all_trees(P)
GAM = [gamma(t) for t in TREES]
assert len(TREES) == 486


def fix(q):
    q = Fraction(q)
    return (q.numerator * ONE + q.denominator // 2) // q.denominator


def tofloat(v):
    return float(Fraction(int(v), ONE))


def tomp(v):
    return mp.mpf(int(v)) / mp.mpf(2) ** PBITS


def load_khashin(path):
    A = [[Fraction(0)] * S for _ in range(S)]
    b = [Fraction(0)] * S
    c = [Fraction(0)] * S
    for line in open(path):
        f = line.split()
        if not f or f[0] == "#":
            continue
        if f[0] == "a":
            A[int(f[1]) - 1][int(f[2]) - 1] = Fraction(f[3])
        elif f[0] == "b":
            b[int(f[1]) - 1] = Fraction(f[2])
        elif f[0] == "c":
            c[int(f[1]) - 1] = Fraction(f[2])
    return A, b, c


def round_sig(q, digits):
    return Fraction(mp.nstr(mp.mpf(q.numerator) / q.denominator, digits, strip_zeros=False)) if q else q


def residual_and_jacobian(x, want_jac=True):
    """x: object array of N fixed-point ints. Returns r (486,) and J (486, N) as fixed-point ints."""
    A = np.zeros((S, S), dtype=object)
    A[:] = 0
    A[IL] = x[:M]
    b = x[M:]
    # index of parameter a_ij in x
    pidx = {(int(i), int(j)): k for k, (i, j) in enumerate(zip(*IL))}
    phi, dphi, Aphi, dAphi = {}, {}, {}, {}
    zeroJ = np.zeros((S, N), dtype=object)
    zeroJ[:] = 0

    def get_phi(t):
        if t not in phi:
            v = np.array([ONE] * S, dtype=object)
            dv = zeroJ.copy()
            for u in t:
                w, dw = get_Aphi(u)
                if want_jac:
                    dv = (dv * w[:, None] + v[:, None] * dw) >> PBITS
                v = (v * w) >> PBITS
            phi[t], dphi[t] = v, dv
        return phi[t], dphi[t]

    def get_Aphi(t):
        if t not in Aphi:
            v, dv = get_phi(t)
            w = A.dot(v) >> PBITS
            if want_jac:
                dw = A.dot(dv) >> PBITS
                for (i, j), k in pidx.items():
                    dw[i, k] += v[j]
            else:
                dw = None
            Aphi[t], dAphi[t] = w, dw
        return Aphi[t], dAphi[t]

    r = np.zeros(len(TREES), dtype=object)
    J = np.zeros((len(TREES), N), dtype=object) if want_jac else None
    for n, t in enumerate(TREES):
        v, dv = get_phi(t)
        r[n] = GAM[n] * (b.dot(v) >> PBITS) - ONE
        if want_jac:
            row = GAM[n] * (b.dot(dv) >> PBITS)
            row[M:] += GAM[n] * v
            J[n] = row
    return r, J


def solve_fixed(Mx, rhs):
    """Solve Mx y = rhs (fixed point, square, nonsingular) by Gaussian elimination with
    partial pivoting. Fails fast on a zero pivot."""
    n = len(rhs)
    Ma = [list(map(int, Mx[i])) + [int(rhs[i])] for i in range(n)]
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(Ma[i][k]))
        assert Ma[piv][k] != 0, "singular normal matrix"
        Ma[k], Ma[piv] = Ma[piv], Ma[k]
        pk = Ma[k][k]
        for i in range(k + 1, n):
            f = (Ma[i][k] << PBITS) // pk
            if f:
                Mi, Mk = Ma[i], Ma[k]
                for j in range(k, n + 1):
                    Mi[j] -= (f * Mk[j]) >> PBITS
    y = [0] * n
    for i in range(n - 1, -1, -1):
        s = Ma[i][n] - sum((Ma[i][j] * y[j]) >> PBITS for j in range(i + 1, n))
        y[i] = (s << PBITS) // Ma[i][i]
    return y


def gauss_newton(x, free, maxit=30, tol_bits=None, label=""):
    tol_bits = tol_bits or PBITS - 60
    hist = []
    for it in range(maxit):
        r, J = residual_and_jacobian(x)
        rmax = max(abs(int(v)) for v in r)
        hist.append(rmax)
        print(f"{label} iter {it}: max|r| = {mp.nstr(tomp(rmax), 3)}", flush=True)
        if rmax == 0 or rmax.bit_length() < PBITS - tol_bits:
            break
        Jf = J[:, free]
        JtJ = Jf.T.dot(Jf) >> PBITS
        Jtr = Jf.T.dot(r) >> PBITS
        dx = solve_fixed(JtJ, -Jtr)
        for k, d in zip(free, dx):
            x[k] += d
    return x, hist


def main():
    t0 = time.time()
    mp.mp.dps = int(PBITS * 0.30103) + 10
    A, b, c = load_khashin(os.path.join(HERE, "..", "data", "khashin13_order9_refined_S1.txt"))
    # c in the file must equal the row sums of A (to the file's precision)
    worst = max(abs(c[i] - sum(A[i][:i])) for i in range(S))
    print(f"file: max |c_i - sum_j a_ij| = {float(worst):.2e}")
    assert worst < Fraction(1, 10**200)

    # 1. starting point: 16 significant digits
    x16 = [round_sig(A[i][j], 16) for i, j in zip(*IL)] + [round_sig(v, 16) for v in b]
    x = np.array([fix(q) for q in x16], dtype=object)

    # 2. choose the fixed coordinates from the double-precision null space
    r, J = residual_and_jacobian(x)
    Jd = np.array([[tofloat(v) for v in row] for row in J])
    sv = np.linalg.svd(Jd, compute_uv=False)
    print("double-precision singular values of J, smallest 8:", " ".join(f"{v:.2e}" for v in sv[-8:]))
    gap = int(np.argmax(sv[:-1] / sv[1:]))  # largest ratio between consecutive singular values
    rank_d = gap + 1
    print(f"largest gap after singular value {rank_d}: ratio {sv[gap] / sv[gap + 1]:.2e}  => null dim {N - rank_d}")
    _, _, Vt = np.linalg.svd(Jd)
    Nul = Vt[rank_d:].T
    _, _, piv = sla.qr(Nul.T, pivoting=True)
    fixed = sorted(int(k) for k in piv[: N - rank_d])
    names = [f"a{i + 1},{j + 1}" for i, j in zip(*IL)] + [f"b{i + 1}" for i in range(S)]
    print("held fixed:", [names[k] for k in fixed])
    free = [k for k in range(N) if k not in fixed]

    # 3. Gauss-Newton
    x, hist = gauss_newton(x, free, label="refine")
    print(f"refined in {time.time() - t0:.0f} s")

    # distance from the file's (Moenius-refined) point
    xf = [A[i][j] for i, j in zip(*IL)] + list(b)
    dist = max(abs(tomp(x[k]) - mp.mpf(q.numerator) / q.denominator) for k, q in enumerate(xf))
    print(f"max |x - file point| = {mp.nstr(dist, 3)}")

    # 4. singular values of the full Jacobian at the refined point
    r, J = residual_and_jacobian(x)
    JtJ = J.T.dot(J) >> PBITS
    mp.mp.dps = int(PBITS * 0.30103) - 20
    Mmp = mp.matrix([[tomp(JtJ[i, j]) for j in range(N)] for i in range(N)])
    t1 = time.time()
    ev = mp.eigsy(Mmp, eigvals_only=True)
    ev = sorted([abs(e) for e in ev])
    svs = [mp.sqrt(e) for e in ev]
    print(f"eigsy {time.time() - t1:.0f} s. Singular values of J at refined point, smallest 8:")
    print("   ", " ".join(mp.nstr(v, 3) for v in svs[:8]))
    print(f"    largest: {mp.nstr(svs[-1], 3)}")

    # 5. perturb the fixed coordinates and re-solve
    rng = np.random.default_rng(1)
    for trial in range(3):
        y = x.copy()
        for k in fixed:
            y[k] += fix(Fraction(int(rng.integers(-1000, 1001)), 10**6))
        y, h = gauss_newton(y, free, label=f"perturbed {trial}")
        moved = max(abs(tomp(y[k] - x[k])) for k in free)
        print(f"perturbed {trial}: converged to max|r| {mp.nstr(tomp(h[-1]), 3)}; free coordinates moved "
              f"by up to {mp.nstr(moved, 3)}", flush=True)

    out = os.path.join(HERE, "khashin_refined.txt")
    with open(out, "w") as fh:
        fh.write(f"# Khashin 13-stage order-9 tableau, refined from 16 digits by khashin_family.py at {PBITS} bits\n")
        fh.write(f"# held fixed: {[names[k] for k in fixed]}\n")
        for k, nm in enumerate(names):
            fh.write(f"{nm} {mp.nstr(tomp(x[k]), int(PBITS * 0.30103) - 30)}\n")
    print(f"wrote {out}; total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
