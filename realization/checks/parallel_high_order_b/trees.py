"""Rooted trees and order conditions modulo a prime (check B, own code).

Trees are enumerated by the decomposition t = u o r: u = the largest child of the root (in the index
order), r = t with that child removed (r's own children are all <= u). Every tree with at least two
vertices has exactly one such decomposition, so the trees of order k are the pairs (u, r) with
|u| + |r| = k and maxchild(r) <= u (maxchild(leaf) = -1). The counts are checked against A000081.

Elementary weights: Psi(leaf) = 1 (vector of ones), Y(t) = A Psi(t), Psi(u o r) = Y(u) * Psi(r)
(componentwise), Phi(t) = b . Psi(t); gamma(u o r) = |t| * gamma(u) * gamma(r) / |r|.
Order condition: gamma(t) Phi(t) = 1.
"""
import numpy as np
from fractions import Fraction

A000081 = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381, 634847,
           1721159, 4688676, 12826228, 35221832]


def gen_trees(P):
    """Return dict with arrays first, rest, gamma (int64, exact), start[k], end[k] for k = 1..P."""
    first = np.full(1, -1, dtype=np.int64)    # first child (= maxchild); -1 for the leaf
    rest = np.full(1, -1, dtype=np.int64)
    gamma = np.ones(1, dtype=np.int64)
    start = [0, 0]
    end = [0, 1]
    for k in range(2, P + 1):
        fk, rk, gk = [], [], []
        for m in range(1, k):            # order of u
            mr = k - m                   # order of r
            us = np.arange(start[m], end[m], dtype=np.int64)
            mc = first[start[mr]:end[mr]]
            cnt = np.searchsorted(mc, us, side='right')   # r's with maxchild <= u (mc sorted)
            tot = int(cnt.sum())
            if tot == 0:
                continue
            uu = np.repeat(us, cnt)
            offs = np.repeat(np.cumsum(cnt) - cnt, cnt)
            rr = start[mr] + (np.arange(tot, dtype=np.int64) - offs)
            gu = gamma[uu]
            gr = gamma[rr]
            assert np.all(gr % mr == 0)
            est = gu.astype(np.float64) * (gr // mr).astype(np.float64) * k
            assert est.max() < 9.0e18
            fk.append(uu)
            rk.append(rr)
            gk.append(gu * (gr // mr) * k)
        f = np.concatenate(fk)
        assert len(f) == A000081[k], (k, len(f), A000081[k])
        assert np.all(np.diff(f) >= 0)
        first = np.concatenate([first, f])
        rest = np.concatenate([rest] + rk)
        gamma = np.concatenate([gamma] + gk)
        start.append(end[-1])
        end.append(end[-1] + len(f))
    return dict(first=first, rest=rest, gamma=gamma, start=start, end=end)


def init(P):
    return gen_trees(P)


def tree_to_nested(T, t):
    """Children list as nested tuples (for exact checks of single trees)."""
    ch = []
    while t != 0:
        ch.append(int(T['first'][t]))
        t = int(T['rest'][t])
    return tuple(tree_to_nested(T, c) for c in ch)


def nested_order(t):
    return 1 + sum(nested_order(c) for c in t)


def nested_gamma(t):
    g = nested_order(t)
    for c in t:
        g *= nested_gamma(c)
    return g


def exact_phi(A, b, t):
    """Exact elementary weight over Q of a nested tree (Fractions)."""
    s = len(b)

    def psi(t):
        v = [Fraction(1)] * s
        for c in t:
            pc = psi(c)
            y = [sum((A[i][j] * pc[j] for j in range(i) if A[i][j]), Fraction(0)) for i in range(s)]
            v = [v[i] * y[i] for i in range(s)]
        return v
    p = psi(t)
    return sum((b[i] * p[i] for i in range(s)), Fraction(0))


# ---------------------------------------------------------------- modular evaluation
def to_mod(x, q):
    d = x.denominator % q
    if d == 0:
        raise ZeroDivisionError('denominator divisible by q')
    return (x.numerator % q) * pow(d, -1, q) % q


def _split13(M):
    M = np.asarray(M, dtype=np.int64)
    return (M >> 13).astype(np.float64), (M & 8191).astype(np.float64)


def _mulmod(X, Mhi, Mlo, q):
    """(X @ M) mod q for X int (entries < q < 2^26), M split in 13-bit halves; exact in float64."""
    Xf = X.astype(np.float64)
    hi = (Xf @ Mhi).astype(np.int64) % q
    lo = (Xf @ Mlo).astype(np.int64) % q
    return ((hi << 13) + lo) % q


def check_mod(A, b, T, P, q, chunk=200000, count_order=None, keep=None):
    """Return list fails[k] = number of trees of order k (1..P) with gamma*Phi != 1 mod q.

    If count_order = P+1 is wanted, T must contain trees through P+1; then also order P+1 is counted.
    """
    assert q < 2**26
    s = len(b)
    Pmax = P if count_order is None else count_order
    Aq = np.array([[to_mod(A[i][j], q) for j in range(s)] for i in range(s)], dtype=np.int64)
    bq = np.array([to_mod(x, q) for x in b], dtype=np.int64)
    AT_hi, AT_lo = _split13(Aq.T)          # Y = Psi @ A^T
    b_hi, b_lo = _split13(bq.reshape(s, 1))
    nstore = T['end'][Pmax - 1]           # trees of order <= Pmax-1 need Psi and Y stored
    Psi = np.empty((nstore, s), dtype=np.int32)
    Y = np.empty((nstore, s), dtype=np.int32)
    Psi[0] = 1
    Y[0] = _mulmod(Psi[0:1].astype(np.int64), AT_hi, AT_lo, q)[0]
    first, rest, gamma = T['first'], T['rest'], T['gamma']
    fails = [0] * (Pmax + 1)
    # order 1: Phi = sum b
    phi1 = int(bq.sum() % q)
    fails[1] = int(phi1 != 1)
    for k in range(2, Pmax + 1):
        for c0 in range(T['start'][k], T['end'][k], chunk):
            c1 = min(c0 + chunk, T['end'][k])
            u = first[c0:c1]
            r = rest[c0:c1]
            ps = (Y[u].astype(np.int64) * Psi[r].astype(np.int64)) % q
            phi = _mulmod(ps, b_hi, b_lo, q)[:, 0]
            g = gamma[c0:c1] % q
            lhs = (phi * g) % q
            fails[k] += int(np.count_nonzero(lhs != 1))
            if keep is not None:
                keep.append((c0, phi.copy()))
            if k <= Pmax - 1:
                Psi[c0:c1] = ps
                Y[c0:c1] = _mulmod(ps, AT_hi, AT_lo, q)
    return fails
