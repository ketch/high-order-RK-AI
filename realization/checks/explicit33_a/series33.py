#!/usr/bin/env python3
"""Power-series test of an explicit Runge-Kutta tableau: all trees of each order at once (own code, check A).

For y' = f(y), y(0) = y0 in R^N, with f_k(y) = alpha_k + sum_m beta_km exp(w_m . y) (random rationals, seed SEED),
one step of the method, y1(h), and the exact solution y(h) are computed as truncated power series in h (degree L) in
Arb ball arithmetic. The coefficient of h^n of y1 - y is sum over trees t with |t| = n of
(gamma(t) Phi(t) - 1) F(t)(y0) / (sigma(t) gamma(t)), a combination of all order-n conditions with generic weights.
Printed per order n: e_n = max_k |[y1 - y]_n,k| / max_k |[y]_n,k| (relative series defect) and the ball radius.

Usage: series33.py FILE --seed SEED [--N 3] [--M 3] [--L 34] [--prec 1400] [--perturb ...] [--round D]
"""
import argparse, random, sys, time
from fractions import Fraction
from flint import arb, ctx

import chk33 as C


def exp_series(S, L):
    e = [None] * (L + 1)
    e[0] = S[0].exp()
    for n in range(1, L + 1):
        acc = arb(0)
        for k in range(1, n + 1):
            acc += k * S[k] * e[n - k]
        e[n] = acc / n
    return e


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('file')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--N', type=int, default=3)
    ap.add_argument('--M', type=int, default=3)
    ap.add_argument('--L', type=int, default=34)
    ap.add_argument('--prec', type=int, default=1400)
    ap.add_argument('--perturb', default=None)
    ap.add_argument('--round', type=int, default=None)
    ap.add_argument('--randpert', default=None)
    ap.add_argument('--pseed', type=int, default=0)
    args = ap.parse_args()
    t0 = time.time()
    print('series33.py', ' '.join(sys.argv[1:]), flush=True)
    ctx.prec = args.prec
    s, a, b, upper = C.read_tableau(args.file)
    assert not upper
    A, B = C.to_fraction_tableau(s, a, b, args.perturb, args.round, args.randpert, args.pseed)
    Aa = [[C.arb_of(x) if x else None for x in row] for row in A]
    Ba = [C.arb_of(x) for x in B]
    N, M, L = args.N, args.M, args.L
    rng = random.Random(args.seed)

    def rr():
        return Fraction(rng.randrange(-1000, 1001), 1000)
    alpha = [rr() for _ in range(N)]
    beta = [[rr() for _ in range(M)] for _ in range(N)]
    w = [[rr() for _ in range(N)] for _ in range(M)]
    print('system: N = %d, M = %d, alpha = %s, beta = %s, w = %s' % (N, M, [str(x) for x in alpha],
          [[str(x) for x in r] for r in beta], [[str(x) for x in r] for r in w]), flush=True)
    alpha = [C.arb_of(x) for x in alpha]
    beta = [[C.arb_of(x) for x in r] for r in beta]
    w = [[C.arb_of(x) for x in r] for r in w]
    zero = arb(0)

    def f_series(Y, deg):
        """Y: list of N series (lists of length deg+1); returns f(Y) truncated to degree deg."""
        E = []
        for m in range(M):
            z = [sum((w[m][k] * Y[k][n] for k in range(N)), zero) for n in range(deg + 1)]
            E.append(exp_series(z, deg))
        out = []
        for k in range(N):
            ser = [sum((beta[k][m] * E[m][n] for m in range(M)), zero) for n in range(deg + 1)]
            ser[0] += alpha[k]
            out.append(ser)
        return out

    # exact solution: y_(n+1) = [f(y)]_n / (n+1), y_0 = 0
    y = [[zero] * (L + 1) for _ in range(N)]
    for n in range(L):
        fy = f_series(y, n)
        for k in range(N):
            y[k][n + 1] = fy[k][n] / (n + 1)
    # one RK step: K_i = f(h sum_j a_ij K_j), degree L-1; y1 = h sum_i b_i K_i
    Ks = []
    for i in range(s):
        Z = [[zero] * L for _ in range(N)]
        for j in range(i):
            aij = Aa[i][j]
            if aij is None:
                continue
            Kj = Ks[j]
            for k in range(N):
                Zk, Kjk = Z[k], Kj[k]
                for n in range(L - 1):
                    Zk[n] += aij * Kjk[n]
        Yi = [[zero] + Z[k][:L - 1] for k in range(N)]   # h * Z, degree <= L-1
        Ks.append(f_series(Yi, L - 1))
    y1 = [[zero] * (L + 1) for _ in range(N)]
    for i in range(s):
        for k in range(N):
            for n in range(L):
                y1[k][n + 1] += Ba[i] * Ks[i][k][n]
    print('time %.0f s' % (time.time() - t0), flush=True)
    print(' n   e_n (relative series defect)   radius/|y_n|   max_k |y_n,k|')
    for n in range(1, L + 1):
        ref = max(abs(float(y[k][n].mid())) for k in range(N))
        d = [y1[k][n] - y[k][n] for k in range(N)]
        dm = max(abs(float(x.mid())) for x in d)
        radmax = max((x.rad() for x in d), key=lambda r: float(r.log().mid()) if r > 0 else -1e300)
        lr = float((radmax / ref).log().mid()) / 2.302585092994046 if radmax > 0 else float('-inf')
        dr = 10.0 ** lr if lr > -300 else 0.0
        flag = '' if lr < -300 or 10.0 ** (lr + 2) < dm / ref else '  (|defect| below the radius: upper bound)'
        val = dm / ref if not flag else dm / ref + dr
        print('%2d   %.3e                      1e%.0f        %.3e%s' % (n, val, lr, ref, flag), flush=True)
    print('time %.0f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
