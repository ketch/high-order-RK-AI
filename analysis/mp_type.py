"""High-precision Khashin type and local dimension of explicit RK methods.

For a tableau (A, b) of order p (to working precision):
  1. polish: Gauss-Newton / Levenberg steps in mpmath on the residuals (exact Jacobian from
     search/rkfast.py; before 2026-12-03 it came from central differences)
         r_t = gamma(t) b.Phi(t) - 1,  |t| <= p,
     with unknowns the strict lower part of A and b (c = A 1);
  2. type: r_k = dim M'_k - dim M'_{k-1}, k = 2..p, M'_k = span{Phi'_t : 2 <= w(t) <= k},
         Phi'_t = delta(t) Phi_t(At) - (At e)^{*w(t)},  At = [[A, 0], [b, 0]]
     (Khashin, CAMQ 17 (2009); "Butcher algebras for Butcher systems", 2012).
     Provably sum_k r_k <= s - 1: every Phi'_t has first coordinate 0 (row 1 of At is 0) and,
     for w(t) <= p, last coordinate 0 by the order conditions.
  3. local dimension: number of unknowns minus rank of the Jacobian of the residuals.
Ranks come from eigenvalues of Gram matrices; the gap across the rank decision is reported.
A rank decision with a gap smaller than 10^GAPMIN is reported as unresolved (fail-fast: the
script raises rather than printing an unreliable type).

Usage:
  python3 mp_type.py zhang:A1|zhang:A2|stepanov|khashin|moenius [dps]
  python3 mp_type.py npy:<file> p [dps]
"""
import os
import sys
from functools import lru_cache

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
GAPMIN = 10          # required orders of magnitude between kept and dropped singular values


@lru_cache(maxsize=None)
def trees(n):
    if n == 1:
        return [()]
    out = set()

    def gen(remaining, maxsize, acc):
        if remaining == 0:
            out.add(tuple(sorted(acc)))
            return
        for m in range(min(remaining, maxsize), 0, -1):
            for t in trees(m):
                gen(remaining - m, m, acc + [t])
    gen(n - 1, n - 1, [])
    return sorted(out)


@lru_cache(maxsize=None)
def order(t):
    return 1 + sum(order(u) for u in t)


@lru_cache(maxsize=None)
def gamma(t):
    g = order(t)
    for u in t:
        g *= gamma(u)
    return g


def weight(t):
    return order(t) - 1


@lru_cache(maxsize=None)
def delta(t):
    d = 1
    for u in t:
        d *= order(u) * delta(u)
    return d


# ------------------------------------------------------------------ residuals
def residuals(A, b, p):
    s = len(b)
    phi, Aphi = {}, {}

    def get_phi(t):
        if t not in phi:
            v = [mp.mpf(1)] * s
            for u in t:
                w = get_Aphi(u)
                v = [x * y for x, y in zip(v, w)]
            phi[t] = v
        return phi[t]

    def get_Aphi(t):
        if t not in Aphi:
            v = get_phi(t)
            Aphi[t] = [mp.fsum(A[i][j] * v[j] for j in range(i)) for i in range(s)]
        return Aphi[t]

    return [gamma(t) * mp.fsum(bi * x for bi, x in zip(b, get_phi(t))) - 1
            for n in range(1, p + 1) for t in trees(n)]


def pack(A, b):
    s = len(b)
    return [A[i][j] for i in range(s) for j in range(i)] + list(b)


def unpack(x, s):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    k = 0
    for i in range(s):
        for j in range(i):
            A[i][j] = x[k]
            k += 1
    return A, list(x[k:k + s])


_EVALUATORS = {}


def jacobian(x, s, p):
    """Residuals and their exact Jacobian at working precision, by forward mode through
    Zhang's instruction table (search/rkfast.py, run on mpmath numbers). This replaced a
    central-difference Jacobian, which was accurate to only about half the working digits
    and needed 2n+1 residual evaluations."""
    import numpy as np
    sys.path.insert(0, os.path.join(ROOT, "search"))
    from rkfast import Evaluator
    key = (s, p, mp.mp.prec)
    if key not in _EVALUATORS:
        ev = Evaluator(s, p, weighted=True, dtype=object, one=mp.mpf(1))
        assert ev.trees == [t for n in range(1, p + 1) for t in trees(n)], "tree order mismatch"
        _EVALUATORS[key] = ev
    r, Jm = _EVALUATORS[key].residual_jacobian(np.array(x, dtype=object))
    J = mp.matrix(Jm.tolist())
    return J, list(r)


def polish(A, b, p, target, maxit=30):
    s = len(b)
    x = pack(A, b)
    hist = []
    for it in range(maxit):
        J, r = jacobian(x, s, p)
        res = max(abs(v) for v in r)
        hist.append(res)
        if res < target:
            return unpack(x, s), hist, J
        rv = mp.matrix(r)
        JT = J.T
        n = len(x)
        G = JT * J
        mu = mp.mpf(10) ** (-(mp.mp.dps - 10)) * max(abs(G[i, i]) for i in range(n))
        for i in range(n):
            G[i, i] += mu
        dx = mp.lu_solve(G, -(JT * rv))
        x = [xi + dx[i] for i, xi in enumerate(x)]
    raise RuntimeError(f"polish did not reach {mp.nstr(target, 3)}; history {[mp.nstr(v, 3) for v in hist]}")


# ------------------------------------------------------------------ ranks
def svd_rank(rows, rel):
    """Rank of the span of 'rows' from singular values computed directly (no squaring).
    Rows are normalized first; zero rows are dropped."""
    norms = [mp.sqrt(mp.fsum(x * x for x in v)) for v in rows]
    cut = max(norms) * mp.mpf(10) ** (-(mp.mp.dps // 2))   # generators that vanish up to rounding
    U = [[x / nv for x in v] for v, nv in zip(rows, norms) if nv > cut]
    M = mp.matrix(U)
    sv = sorted((abs(x) for x in mp.svd_r(M, compute_uv=False)), reverse=True)
    top = sv[0]
    rank = sum(1 for x in sv if x > top * rel)
    kept = sv[rank - 1] / top if rank else mp.mpf(1)
    dropped = sv[rank] / top if rank < len(sv) else mp.mpf(0)
    return rank, kept, dropped


def check_gap(kept, dropped, what):
    if dropped == 0:
        return
    if dropped / kept > mp.mpf(10) ** (-GAPMIN):
        raise RuntimeError(f"{what}: unresolved rank, kept {mp.nstr(kept, 3)}, dropped {mp.nstr(dropped, 3)}")


def khashin_type(A, b, p):
    s = len(b)
    n = s + 1
    At = [list(A[i]) + [mp.mpf(0)] for i in range(s)] + [list(b) + [mp.mpf(0)]]
    Ae = [mp.fsum(row) for row in At]
    phi = {}

    def Phi(t):
        if t not in phi:
            v = [mp.mpf(1)] * n
            for u in t:
                w = Phi(u)
                Aw = [mp.fsum(At[i][j] * w[j] for j in range(n)) for i in range(n)]
                v = [x * y for x, y in zip(v, Aw)]
            phi[t] = v
        return phi[t]

    rel = mp.mpf(10) ** (-(mp.mp.dps // 3))
    rows, dims, gaps = [], [0], []
    for k in range(2, p + 1):
        for t in trees(k + 1):
            pt = Phi(t)
            rows.append([delta(t) * pt[i] - Ae[i] ** k for i in range(n)])
        rank, kept, dropped = svd_rank(rows, rel)
        check_gap(kept, dropped, f"M'_{k}")
        gaps.append((kept, dropped))
        dims.append(rank)
    r = [dims[i] - dims[i - 1] for i in range(1, len(dims))]
    assert sum(r) <= s - 1, "type sum exceeds s-1: impossible for an order-p method"
    return r, gaps


def local_dim(J):
    n = J.cols
    sv = sorted((abs(x) for x in mp.svd_r(J, compute_uv=False)), reverse=True)
    rel = mp.mpf(10) ** (-(mp.mp.dps // 3))
    rank = sum(1 for x in sv if x > sv[0] * rel)
    kept = sv[rank - 1] / sv[0]
    dropped = sv[rank] / sv[0] if rank < len(sv) else mp.mpf(0)
    check_gap(kept, dropped, "Jacobian")
    return n - rank, kept, dropped


# ------------------------------------------------------------------ loaders
def load_text(path, s):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    b = [mp.mpf(0)] * s
    for line in open(path):
        f = line.split()
        if not f or f[0].startswith("#"):
            continue
        if f[0] == "a":
            A[int(f[1]) - 1][int(f[2]) - 1] = mp.mpf(f[3])
        elif f[0] == "b":
            b[int(f[1]) - 1] = mp.mpf(f[2])
    return A, b


def load(which, args):
    if which.startswith("zhang:"):
        A, b = load_text(os.path.join(ROOT, "data", f"zhang16_order10_{which[6:]}.txt"), 16)
        return A, b, 10
    if which.startswith("npy:"):
        import numpy as np
        x = np.load(which[4:])
        p = int(args[0])
        m = len(x)
        s = int(round((-1 + (1 + 8 * m) ** 0.5) / 2))
        assert s * (s + 1) // 2 == m
        A, b = unpack([mp.mpf(float(v)) for v in x], s)
        return A, b, p
    sys.path.insert(0, HERE)
    import stepanov_structure as S
    return {"stepanov": S.load_stepanov, "khashin": S.load_khashin, "moenius": S.load_moenius}[which]()


def main():
    which = sys.argv[1]
    rest = sys.argv[2:]
    if which.startswith("npy:"):
        dps = int(rest[1]) if len(rest) > 1 else 60
    else:
        dps = int(rest[0]) if rest else 60
    mp.mp.dps = dps
    A, b, p = load(which, rest)
    s = len(b)
    target = mp.mpf(10) ** (-(dps - 15))
    (A, b), hist, J = polish(A, b, p, target)
    print(f"{which}: p={p} s={s}  polish max residual history {[mp.nstr(v, 2) for v in hist]}")
    r, gaps = khashin_type(A, b, p)
    worst = max((d / k for k, d in gaps if d != 0), default=mp.mpf(0))
    print(f"  type r_2..r_{p} = {r}, sum = {sum(r)} (s-1 = {s - 1}); worst dropped/kept = {mp.nstr(worst, 3)}")
    ld, kept, dropped = local_dim(J)
    print(f"  local dimension = {ld} (Jacobian kept {mp.nstr(kept, 3)}, dropped {mp.nstr(dropped, 3)})")
    zb = [i + 1 for i in range(s) if abs(b[i]) < mp.mpf(10) ** (-(dps // 2))]
    c = [mp.fsum(A[i]) for i in range(s)]
    print(f"  zero weights at stages {zb};  c_s = {mp.nstr(c[-1], 15)}")


if __name__ == "__main__":
    main()
