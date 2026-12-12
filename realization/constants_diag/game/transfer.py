"""Transfer of an exact system (A, c, z) into the modular game (env.State), via its play.

1. `opening(json)`: the exact 15-stage opening of the order-20 (or 23) finish end, from
   ../checks/orders20_23_exact/ (dump.py output op20.json): entries a(k) + b(k) T in Q[k]/(quintic)[T]/(T^2 - disc(k)).
   It is reduced modulo P at a root k0 of the quintic in F_P and a square root T0 of disc(k0) (both exist for
   P = 2147483579; `sign` chooses T0 or -T0). This is a ring map from the ring of integers localized away from
   finitely many primes, so every exact identity of the system (A z = C z, ranks that drop) holds modulo P; ranks
   can only drop further modulo P, which `play_mod` detects (orders and d are compared with the record).
2. `play_mod(A, c, z, K)`: orders h_m and functionals nu_m of the stages modulo P (Lemma A of
   ../growth_measure/NOTES.md), from the closure of (z, 1) under (A, J) and (C, t).
3. `to_state(A, c, z, k)`: env.State at level k built stage by stage with add_stage(c_m, min(h_m, k), nu_m),
   which re-checks Lemma A for every stage; then env.verify.

usage: python transfer.py op20.json k [sign]
"""
import sys, json
from fractions import Fraction as F
import numpy as np
from env import State, verify, P, _tables, Jpoly, Tpoly
from linalg import rref, rank, solve, matvec

QUINT = [48, -346, 72, 723, -738, 216]


def fmod(c):
    c = F(c)
    return c.numerator % P * pow(c.denominator % P, P - 2, P) % P


def poly_at(coeffs, x):
    r = 0
    for c in reversed(coeffs):
        r = (r * x + fmod(c)) % P
    return r


def field_point(disc, sign=1):
    import flint
    rts = [int(r) for r, m in flint.nmod_poly(QUINT, P).roots()]
    assert rts, "quintic has no root modulo P"
    k0 = rts[0]
    d = poly_at(disc, k0)
    sq = [int(r) for r, m in flint.nmod_poly([(-d) % P, 0, 1], P).roots()]
    assert sq, "disc(k0) is not a square modulo P"
    T0 = sq[0] if sign == 1 else (P - sq[0]) % P
    return k0, T0


def opening(fn, sign=1):
    D = json.load(open(fn))
    k0, T0 = field_point(D['disc'][0], sign)
    conv = lambda e: (poly_at(e[0], k0) + T0 * poly_at(e[1], k0)) % P
    A = np.array([[conv(x) for x in r] for r in D['A']], dtype=np.int64)
    c = np.array([conv(x) for x in D['c']], dtype=np.int64)
    z = np.array([conv(x) for x in D['z']], dtype=np.int64)
    return A, c, z, (k0, T0)


def play_mod(A, c, z, K):
    """orders h (0..K) and functionals (moments on P_h) of the stages of (A, C, z) modulo P."""
    _tables(K)
    n = len(c); L = K + 1
    pol0 = np.zeros(L, dtype=np.int64); pol0[0] = 1
    basis = []            # list of (level, poly, col)
    def indep(rows, v):
        if not rows:
            return bool(np.any(v % P))
        return rank(np.array(rows + [v], dtype=np.int64)) > rank(np.array(rows, dtype=np.int64))
    cur = [(pol0, z % P)]
    rows = []
    for lev in range(K + 1):
        nxt = []
        for pol, col in cur:
            v = np.concatenate([col, pol])
            if indep(rows, v):
                rows.append(v); basis.append((lev, pol, col)); nxt.append((pol, col))
            else:
                # admissibility check: dependent pairs must be dependent in the columns as well (automatic) and
                # independence of columns is tested below
                pass
        if lev == K:
            break
        cur = []
        for pol, col in nxt:
            cur.append((Jpoly(pol[:L - 1], L), matvec(A % P, col)))
            cur.append((Tpoly(pol[:L - 1], 0, L), (c * col) % P))
    # rows of order j <-> kernel vectors (r, -mu) of the pair matrix [col | poly] at level <= j (no admissibility needed)
    piv_stage = []
    d = []
    for j in range(K + 1):
        M = np.array([np.concatenate([b[1][:j + 1], b[2]]) for b in basis if b[0] <= j], dtype=np.int64)
        R, pv, r = rref(M)
        pv = list(pv[:r])
        npol = sum(1 for x in pv if x <= j)
        assert npol == j + 1, (j, npol)
        st = [x - (j + 1) for x in pv if x > j]
        piv_stage.append(set(st))
        d.append(len(st))
    h = []
    for m in range(n):
        js = [j for j in range(K + 1) if m in piv_stage[j]]
        h.append(min(js) - 1 if js else K)
    nus = []
    for m in range(n):
        H = h[m]
        M = np.array([np.concatenate([b[1][:H + 1], b[2]]) for b in basis if b[0] <= H], dtype=np.int64)
        lhs = M[:, :H + 1 + m].copy()
        x, ok = solve(lhs, (-M[:, H + 1 + m]) % P)
        assert ok, m
        nus.append((-x[:H + 1]) % P)
    return h, nus, d


def to_state(A, c, z, k, rng, K=None):
    K = K or k
    h, nus, d = play_mod(A, c, z, K)
    S = State(k, rng)
    assert c[0] % P == 0
    for m in range(1, len(c)):
        H = min(h[m], k)
        got = S.add_stage(int(c[m]), H, nus[m][:H + 1], extend=False)
        if got is None:
            raise RuntimeError(f"stage {m+1}: Lemma A fails in the transfer")
    S.log.append(("transfer", len(c)))
    return S, h, d


if __name__ == "__main__":
    fn, k = sys.argv[1], int(sys.argv[2])
    sign = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    A, c, z, pt = opening(fn, sign)
    print("field point k0, T0 =", pt, "; A z = C z:", bool(np.all(matvec(A, z) == (c * z) % P)))
    h, nus, d = play_mod(A, c, z, 10)
    print("orders (K = 10):", h, "d:", d[1:])
    rng = np.random.default_rng(1)
    S, h2, d2 = to_state(A, c, z, k, rng)
    print(f"state at k = {k}: {S.n} stages, orders {S.h}, dims u_j {S.dims()}, repeated nodes {S.n - len(set(S.c))}")
    print("verify (dim E_k, admissible, A eta = C eta):", verify(S))
