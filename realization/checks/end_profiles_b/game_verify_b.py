# Checker B (2026-12-11): the finish end of a tableau as a system of the game (realization/game_search),
# checked (1) by a port of env.verify to mpmath with numerical ranks, (2) by env.verify itself modulo P
# after rationalizing the decimal coefficients (expected to fail: see CHECK.md).
#
# Orientation.  The finish end of (A, b, c) consists of the columns w(A^T, C) b with polynomials
# w(J*, t) 1, J* p = int_t^1 p.  With s = 1 - t, J* becomes J (int_0^s) and t becomes 1 - s.  Reversing
# the stage order (R = reversal) makes A^T strictly lower triangular.  So the game system is
#   A' = R A^T R,   c' = 1 - R c,   eta' = R b,
# and w(A', C') eta' = R w(A^T, 1 - C) b has the polynomial w(J, s) 1.  Words in (A^T, C) and (A^T, 1 - C)
# of length <= k span the same spaces, with the same linear relations (affine change of one letter).
#
# Usage: python game_verify_b.py METHOD_FILE DPS TAU K [K ...]
import sys
import os
from fractions import Fraction
import mpmath as mp
from mpmath import mpf
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from spans_b import load, matvec


def numrank(M, tau):
    S = mp.svd_r(M, compute_uv=False)
    sv = sorted([S[i] for i in range(len(S))], reverse=True)
    s0 = sv[0] if sv else mpf(1)
    r = sum(1 for s in sv if s > tau * s0)
    kept = sv[r - 1] / s0 if r else mpf(0)
    rej = sv[r] / s0 if r < len(sv) else mpf(0)
    return r, kept, rej


def rowbasis(Z, tau):
    """orthonormal basis of the row space of Z (numerical rank, relative threshold tau)."""
    U, S, V = mp.svd_r(Z, full_matrices=False, compute_uv=True)
    sv = [S[i] for i in range(len(S))]
    s0 = max(sv)
    r = sum(1 for s in sv if s > tau * s0)
    B = mp.matrix(r, Z.cols)
    for i in range(r):
        for j in range(Z.cols):
            B[i, j] = V[i, j]
    return B, r, (sv[r - 1] / s0 if r else 0), (max(sv[r:]) / s0 if r < len(sv) else 0)


def verify_num(Ap, cp, eta, k, tau):
    """port of env.verify: closure of (eta, 1) under (A, J) and (C, t) up to length k."""
    n, L = len(eta), k + 1
    cur = mp.matrix(1, n + L)
    for i in range(n):
        cur[0, i] = eta[i]
    cur[0, n] = 1
    log = []
    for step in range(k):
        rows = [[cur[r, j] for j in range(n + L)] for r in range(cur.rows)]
        new = list(rows)
        for v in rows:
            col, pol = v[:n], v[n:]
            a = matvec(Ap, col) + [mpf(0)] + [pol[i] / (i + 1) for i in range(L - 1)]
            # env.verify truncates pol to degree L-2 here (the top coefficient is 0 up to rounding)
            t = [ci * x for ci, x in zip(cp, col)] + [mpf(0)] + pol[:L - 1]
            new += [a, t]
        Z = mp.matrix(new)
        cur, r, kept, rej = rowbasis(Z, tau)
        log.append((step + 1, r, kept, rej))
    cols = mp.matrix([[cur[i, j] for j in range(n)] for i in range(cur.rows)])
    pols = mp.matrix([[cur[i, j] for j in range(n, n + L)] for i in range(cur.rows)])
    dimE, k1, r1 = numrank(cols, tau)
    rP, k2, r2 = numrank(pols, tau)
    adm = (cur.rows == dimE) and (rP == L)
    aeta = max(abs(x - ci * y) for x, ci, y in zip(matvec(Ap, eta), cp, eta))
    return dimE, adm, aeta, log, (k1, r1), (rP, k2, r2), cur.rows


def game_system(A, b, c):
    n = len(b)
    Ap = [[A[n - 1 - j][n - 1 - i] for j in range(n)] for i in range(n)]   # (R A^T R)[i][j] = A[n-1-j][n-1-i]
    for i in range(n):
        for j in range(i, n):
            assert Ap[i][j] == 0
    cp = [1 - c[n - 1 - i] for i in range(n)]
    eta = [b[n - 1 - i] for i in range(n)]
    return Ap, cp, eta


def modular(fn, k):
    """env.verify itself on the rationalized decimals (reduced modulo P)."""
    sys.path.insert(0, os.environ.get('GAME_DIR', os.path.join(here, '../../game_search')))
    import env
    P = env.P
    a, b, n = {}, {}, 0
    for line in open(fn):
        s = line.split()
        if not s or s[0].startswith('#'):
            continue
        if s[0] == 'a':
            a[(int(s[1]), int(s[2]))] = Fraction(s[3]); n = max(n, int(s[1]))
        elif s[0] == 'b':
            b[int(s[1])] = Fraction(s[2]); n = max(n, int(s[1]))
    A = [[a.get((i + 1, j + 1), Fraction(0)) for j in range(n)] for i in range(n)]
    c = [sum(A[i]) for i in range(n)]
    bb = [b.get(i + 1, Fraction(0)) for i in range(n)]
    Ap, cp, eta = game_system(A, bb, c)
    md = lambda x: x.numerator % P * pow(x.denominator % P, P - 2, P) % P
    from types import SimpleNamespace
    S = SimpleNamespace(k=k, n=n, A=np.array([[md(x) for x in r] for r in Ap], dtype=np.int64),
                        c=[md(x) for x in cp], eta=np.array([md(x) for x in eta], dtype=np.int64))
    return env.verify(S)


def main():
    fn, dps, tau = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    ks = [int(x) for x in sys.argv[4:]]
    mp.mp.dps = dps
    tau = mpf(tau)
    A, b, c = load(fn)
    Ap, cp, eta = game_system(A, b, c)
    n = len(b)
    print(f'# {fn}: finish end as a game system, n = {n}, dps = {dps}, relative tau = {mp.nstr(tau, 3)}')
    print(f'# node of the first stage of the game system: c\'_1 = 1 - c_n = {mp.nstr(cp[0], 5)}; eta\'_1 = b_n = {mp.nstr(eta[0], 5)}')
    print(f'# zero entries of eta\' (|eta\'_s| < 1e-30): {[s + 1 for s in range(n) if abs(eta[s]) < mpf(10) ** -30]}')
    print(f'# smallest |eta\'_s|: {mp.nstr(min(abs(x) for x in eta), 3)}')
    for k in ks:
        dimE, adm, aeta, log, cs, ps, rows = verify_num(Ap, cp, eta, k, tau)
        print(f'== k = {k}: dim E_k = {dimE}, admissible = {adm}, max|A eta - C eta| = {mp.nstr(aeta, 3)}, pair rank = {rows}')
        for st, r, kept, rej in log:
            print(f'   step {st}: pair rank {r}, smallest kept sv/max {mp.nstr(kept, 3)}, largest rejected {mp.nstr(rej, 3)}')
        print(f'   column rank: kept {mp.nstr(cs[0], 3)}, rejected {mp.nstr(cs[1], 3)}; polynomial rank {ps[0]} (of {k + 1}), kept {mp.nstr(ps[1], 3)}')
        print(f'   d_k = {dimE - k - 1}')
    if os.environ.get('MODULAR', '1') == '1':
        for k in ks:
            print(f'== env.verify modulo P on the rationalized decimals, k = {k}: (dim E_k, admissible, A eta == C eta) =', modular(fn, k))


if __name__ == '__main__':
    main()
