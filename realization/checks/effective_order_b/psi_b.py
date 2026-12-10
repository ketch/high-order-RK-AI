"""Checker b: NOTES 3.1 item 3.  psi(x,y) = e^{-x} b^T (I - xA)^{-1} diag(e^{(x-y)c}) (I - yA)^{-1} 1;
claim: effective order p => all mixed coefficients x^i y^j (i, j >= 1, i + j <= p-1) of log psi vanish.
Prints the largest mixed coefficient of log psi at each total degree."""
import sys
import mpmath as mp
from fractions import Fraction as Fr
import eob

mp.mp.dps = 60


def series_psi(A, b, D):
    s = len(b)
    c = [mp.fsum(r) for r in A]
    # u_k = A^k 1, w_k = b^T A^k
    u = [[mp.mpf(1)] * s]
    w = [list(b)]
    for k in range(1, D + 1):
        u.append([mp.fsum(A[i][j] * u[-1][j] for j in range(s)) for i in range(s)])
        w.append([mp.fsum(w[-1][i] * A[i][j] for i in range(s)) for j in range(s)])
    # coefficient of x^a y^b in diag(e^{(x-y)c}): (-1)^b c^(a+b) / (a! b!)
    P = {}
    for k1 in range(D + 1):            # x^k1 from (I - xA)^{-1}
        for k2 in range(D + 1 - k1):   # y^k2 from (I - yA)^{-1}
            for a in range(D + 1 - k1 - k2):
                for bb in range(D + 1 - k1 - k2 - a):
                    coef = mp.fsum(w[k1][i] * c[i] ** (a + bb) * u[k2][i] for i in range(s))
                    coef *= (-1) ** bb / (mp.factorial(a) * mp.factorial(bb))
                    key = (k1 + a, k2 + bb)
                    P[key] = P.get(key, 0) + coef
    # multiply by e^{-x}
    Q = {}
    for (i, j), v in P.items():
        for m in range(D + 1 - i - j):
            key = (i + m, j)
            Q[key] = Q.get(key, 0) + v * (-1) ** m / mp.factorial(m)
    return Q


def mul(F, G, D):
    R = {}
    for (i, j), v in F.items():
        for (k, l), w in G.items():
            if i + j + k + l <= D:
                R[(i + k, j + l)] = R.get((i + k, j + l), 0) + v * w
    return R


def log_series(F, D):
    # F = 1 + G, log F = sum (-1)^{m+1} G^m / m
    G = dict(F)
    G[(0, 0)] = G.get((0, 0), 0) - 1
    assert abs(G[(0, 0)]) < mp.mpf(10) ** -50
    G[(0, 0)] = 0
    L = {}
    Gm = {(0, 0): mp.mpf(1)}
    for m in range(1, D + 1):
        Gm = mul(Gm, G, D)
        for k, v in Gm.items():
            L[k] = L.get(k, 0) + (-1) ** (m + 1) * v / m
    return L


def report(name, A, b, p):
    D = p + 1
    L = log_series(series_psi(A, b, D), D)
    out = []
    for n in range(2, D + 1):
        mx = max(abs(L.get((i, n - i), 0)) for i in range(1, n))
        out.append("deg %d: %s" % (n, mp.nstr(mx, 3)))
    print("%-36s p=%d  max mixed coeff of log psi: %s" % (name, p, "; ".join(out)))


if __name__ == '__main__':
    F = lambda q: mp.mpf(Fr(q).numerator) / Fr(q).denominator
    z = mp.mpf(0)
    bA = [[z] * 5 for _ in range(5)]
    bA[1][0] = F('1/5'); bA[2][1] = F('2/5'); bA[3][0] = F('3/16'); bA[3][2] = F('5/16')
    bA[4][0] = F('1/4'); bA[4][2] = F('-5/4'); bA[4][3] = mp.mpf(2)
    report("Butcher 1969", bA, [F('1/6'), z, z, F('2/3'), F('1/6')], 5)
    rk4A = [[z] * 4 for _ in range(4)]
    rk4A[1][0] = F('1/2'); rk4A[2][1] = F('1/2'); rk4A[3][2] = mp.mpf(1)
    report("RK4", rk4A, [F('1/6'), F('1/3'), F('1/3'), F('1/6')], 4)
    import os, re
    for path in sys.argv[1:]:
        name = os.path.basename(path)
        m = re.match(r's(\d+)_p(\d+)_', name)
        A, b, _ = eob.read_method(path, 60)
        report(name, A, b, int(m.group(2)))
