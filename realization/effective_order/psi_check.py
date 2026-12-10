"""Check the first-order perturbation invariant psi (NOTES.md, Section 3) on a method file.

psi(x, y) = e^{-x} b^T (I - xA)^{-1} diag(exp((x - y) c)) (I - yA)^{-1} 1,  c = A 1.
Necessary for effective order p: log psi(x,y) - log psi(x,0) - log psi(0,y) = O(degree p)
(all monomials x^i y^j with i, j >= 1 and i + j <= p - 1 vanish).
python3 psi_check.py methodfile p   (prints the largest coefficient of each total degree)
"""
import sys
import mpmath as mp
from check_indep import read_method

mp.mp.dps = 60
D = 0  # truncation degree, set in main


def mul(P, Q):
    R = {}
    for (i, j), a in P.items():
        for (k, l), b in Q.items():
            if i + j + k + l <= D:
                R[(i + k, j + l)] = R.get((i + k, j + l), 0) + a * b
    return R


def add(P, Q, s=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) + s * v
    return R


def log1p_series(P):
    """log(P) for P with P[(0,0)] = 1."""
    X = dict(P); X[(0, 0)] = X.get((0, 0), 0) - 1
    out, pw = {}, {(0, 0): mp.mpf(1)}
    for n in range(1, D + 1):
        pw = mul(pw, X)
        out = add(out, {k: v * mp.mpf((-1) ** (n + 1)) / n for k, v in pw.items()})
    return out


def psi(A, b, deg):
    global D
    D = deg
    s = len(b)
    c = [mp.fsum(A[i]) for i in range(s)]
    # vectors of bivariate series: u = (I - yA)^{-1} 1 = sum_m y^m A^m 1
    u = [{} for _ in range(s)]
    v = [mp.mpf(1)] * s
    for m in range(D + 1):
        for i in range(s):
            u[i][(0, m)] = v[i]
        v = [mp.fsum(A[i][j] * v[j] for j in range(s)) for i in range(s)]
    # multiply by exp((x - y) c_i)
    w = []
    for i in range(s):
        E = {}
        for a in range(D + 1):
            for bb in range(D + 1 - a):
                E[(a, bb)] = c[i] ** (a + bb) * (-1) ** bb / (mp.factorial(a) * mp.factorial(bb))
        w.append(mul(E, u[i]))
    # left: b^T (I - xA)^{-1} = sum_k x^k b^T A^k
    res = {}
    row = list(b)
    for k in range(D + 1):
        for i in range(s):
            res = add(res, {(a + k, bb): row[i] * val for (a, bb), val in w[i].items() if a + k + bb <= D})
        row = [mp.fsum(row[i] * A[i][j] for i in range(s)) for j in range(s)]
    ex = {(a, 0): mp.mpf(-1) ** a / mp.factorial(a) for a in range(D + 1)}
    return mul(ex, res)


if __name__ == "__main__":
    A, b, _ = read_method(sys.argv[1])
    p = int(sys.argv[2])
    P = psi(A, b, p + 1)
    L = log1p_series(P)
    for n in range(2, p + 2):
        mx = max(abs(L.get((i, n - i), 0)) for i in range(1, n))
        print(f"degree {n}: max |mixed coeff of log psi| = {mp.nstr(mx, 3)}")
