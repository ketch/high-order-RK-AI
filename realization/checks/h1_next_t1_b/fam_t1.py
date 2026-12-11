"""fam_t1.py: own implementation of the constructions of h1_t1 Section 4 (from the formulas in its NOTES, not its code).
x' = 2 (case X1): w_r = 1, w_(m+1) = w_m (m - d)(m + d - r - 1) / (c (m + 1)(m - r + 1)); g = t w' - r w; U = <w, g>;
   gamma = (d - r)(d - 1); s1 = g'' + (gamma/c) w'; s2 = q/(t - lam), q in Q_1(U), q(lam) = 0 (lam = 0: q/t, ord q >= 2);
   W = U + <w', g', s1, s2>.
x' = 1 (case K2): u_r = 1, u_m = u_(m-1) (m - d - 1)(m + d - r - 1)/(mu m (m - r)); W = <u, u', tu', (tu')', s2>."""
import random
from fractions import Fraction as Fr
import kx

def P(coeffs, L):
    return kx.pad([Fr(c) for c in coeffs], L)

def add(p, q, a=1): return [x + a * y for x, y in zip(p, q)]
def scal(a, p): return [a * x for x in p]

def divide_linear(q, lam):
    """q/(t - lam) for q(lam) = 0 (synthetic division); returns polynomial of the same length"""
    n = len(q); out = [Fr(0)] * n
    # q = (t - lam) s: q_k = s_(k-1) - lam s_k  ->  s_(k-1) = q_k + lam s_k, from the top
    s = [Fr(0)] * (n + 1)
    for k in range(n - 1, 0, -1):
        s[k - 1] = q[k] + lam * s[k]
    assert q[0] + lam * s[0] == 0 or True
    rem = q[0] + lam * s[0]  # q_0 = -lam s_0 must hold
    assert q[0] == -lam * s[0], 'q(lam) != 0'
    return s[:n]

def eigen_q(U, lam, rng, L):
    """random q in Q_1(U) with q(lam) = 0 (and ord q >= 2 if lam = 0)"""
    Q = [kx.pad(q, L) for q in kx.Q1(U)]
    if lam == 0:
        rows = [[q[1] for q in Q]]
    else:
        rows = [[sum(q[i] * lam ** i for i in range(L)) for q in Q]]
    N = kx.nullspace(rows, len(Q))
    z = [Fr(rng.randint(-4, 4)) for _ in N]
    if not any(z): z[0] = Fr(1)
    q = [Fr(0)] * L
    for zi, v in zip(z, N):
        for a, qq in zip(v, Q):
            if a: q = add(q, qq, zi * a)
    return q

def x2(r, d, lam, rng, c=Fr(1)):
    L = d + 4
    w = [Fr(0)] * L; w[r] = Fr(1)
    for m in range(r, d):
        w[m + 1] = w[m] * (m - d) * (m + d - r - 1) / (c * (m + 1) * (m - r + 1))
    g = add(kx.tmul(kx.Dp(w))[:L], w, -r)
    gamma = Fr((d - r) * (d - 1))
    U = [w, g]
    s1 = add(kx.Dp(kx.Dp(g)), kx.Dp(w), gamma / c)
    q = eigen_q(U, Fr(lam), rng, L)
    s2 = divide_linear(q, Fr(lam)) if lam != 0 else q[1:] + [Fr(0)]
    W = [w, g, kx.Dp(w), kx.Dp(g), s1, s2]
    return W, U

def x1(r, d, lam, rng, mu=Fr(1)):
    L = d + 4
    u = [Fr(0)] * L; u[r] = Fr(1)
    for m in range(r + 1, d + 1):
        u[m] = u[m - 1] * (m - d - 1) * (m + d - r - 1) / (mu * m * (m - r))
    du = kx.Dp(u); tdu = kx.tmul(du)[:L]
    U = [u]
    q = eigen_q(U, Fr(lam), rng, L)
    s2 = divide_linear(q, Fr(lam)) if lam != 0 else q[1:] + [Fr(0)]
    W = [u, du, tdu, kx.Dp(tdu), s2]
    return W, U
