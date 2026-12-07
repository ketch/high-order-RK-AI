"""Exact tests modulo P of statements as worded in short_proofs.tex, section sec:upper. Uses ../nonlinear/build.py."""
import itertools, os, random, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "nonlinear"))
import build as F
from build import el, red, inv, dot, P, R, T, Delta

def rank(M):
    M = [list(map(int, r)) for r in M]; rk = 0
    for c in range(len(M[0])):
        k = next((i for i in range(rk, len(M)) if M[i][c] % P), None)
        if k is None: continue
        M[rk], M[k] = M[k], M[rk]; t = pow(M[rk][c], -1, P)
        for i in range(rk + 1, len(M)):
            if M[i][c] % P:
                u = M[i][c] * t % P
                M[i] = [(a - u * b) % P for a, b in zip(M[i], M[rk])]
        rk += 1
    return rk

# lem:many
rng = random.Random(1)
for D in range(1, 29):
    m = R(D) - 1
    assert T(m + 1) >= D > T(m)
    for mm, ok in ((m, True), (m - 1, False)):
        psi = [rng.randrange(P) for _ in range(D + m + 1)]
        rows = [[1] + [0] * D]
        for l in range(mm + 1):
            for b in range(mm + 1 - l):
                row = []
                for d in range(D + 1):
                    den = 1
                    for u in range(d + b + 1, d + b + l + 1): den = den * u % P
                    row.append(psi[d + b + l] * pow(den, -1, P) % P)
                rows.append(row)
        assert (rank(rows) == D + 1) == ok
print("lem:many: D = 1..28, smallest m spans, m-1 does not")

# the formula for z_i' (any eps with eps*1 = 0, distinct nodes), with r_i = z_i iota_i + r_{i-1}(C-x_i)^{-1}, r_i 1 fixed
for w in range(1, 7):
    c = [rng.randrange(P) for _ in range(5)]; x = [rng.randrange(P) for _ in range(w)]
    eps = [rng.randrange(P) for _ in range(4)]; eps.append(-sum(eps) % P)
    a0 = [rng.randrange(P) for _ in range(5)]; val = [rng.randrange(P) for _ in range(w)]
    def zs(theta):
        nodes = list(c); r = [(-(a - theta * e)) % P for a, e in zip(a0, eps)]; out = []
        for i in range(w):
            r = [u * pow(n - x[i], -1, P) % P for u, n in zip(r, nodes)]
            z = (val[i] - sum(r)) % P; r.append(z); nodes.append(x[i]); out.append(z)
        return out
    z0, z1, z2 = zs(0), zs(1), zs(2)
    for i in range(w):
        phi = sum(e * pow(n - x[i], -1, P) for e, n in zip(eps, c)) % P
        pr = 1
        for u in range(i): pr = pr * (x[i] - x[u]) % P
        assert (z1[i] - z0[i]) % P == (z2[i] - z1[i]) % P == -phi * pow(pr, -1, P) % P
print("z_i' = -phi(x_i)/prod(x_i-x_u), sign and affinity: layers of 1..6 stages")

# eq:back, all words with |w| <= l, and failure at l+1
def poly_int(p): return sum(a * pow(i + 1, -1, P) for i, a in enumerate(p)) % P
for l in range(0, 6):
    t2, Bt, cover, eps = F.linear_system(l, random.Random(l + 3))
    n2 = t2.n; rev = list(range(n2 - 1, -1, -1))
    A2 = t2.A.T[np.ix_(rev, rev)].copy(); X2 = red(1 - t2.c[rev])
    Q = [rng.randrange(P) for _ in range(l + 4)]
    co = []
    for d in range(l + 1):
        q = list(Q)
        for _ in range(d): q = [(a - b) % P for a, b in zip(q + [0], [0] + q)]
        co.append(poly_int(q))
    y = F.vecmat(np.array(co), Bt)[rev]
    bad = 0
    for L in range(l + 2):
        for w in itertools.product("AC", repeat=L):
            v, q = y.copy(), list(Q)
            for ch in reversed(w):
                if ch == "A":
                    v = F.matmul(A2, v[:, None])[:, 0]; q = [0] + [a * pow(i + 1, -1, P) % P for i, a in enumerate(q)]
                else:
                    v = red(X2 * v); q = [0] + q
            eq = int(v.sum() % P) == poly_int(q)
            if L <= l: assert eq
            else: bad += not eq
    assert bad
print("eq:back: all words of length <= l, l = 0..5, deg Q = l+3; fails at length l+1")

# last remark: lem:pipe in the linear sense with q = 0, N = n-1, then lem:endpoint: all caterpillar conditions
for p in range(5, 13):
    n = (p - 1) // 2; l = p - n - 2; r2 = random.Random(p)
    N = 1 + Delta(0, n - 1) + (n - 1) + n + 1 + Delta(0, l) + l
    tab = F.Tableau(N); d1 = tab.unit(0)
    B, _, _ = F.pipeline(tab, 0, n - 1, r2, [(d1, [1])], None, {0, 1}, True)
    b = F.endpoint(tab, B, n, l, r2, True)
    cols = [(np.ones(N, dtype=np.int64), [1])]; order = 0
    for L in range(p + 1):
        if any(dot(b, v) != poly_int(q) for v, q in cols): break
        order = L + 1
        V = np.array([v for v, _ in cols]); AV = F.matmul(V, tab.A.T.copy())
        cols = [(AV[i], [0] + [a * pow(k + 1, -1, P) % P for k, a in enumerate(q)]) for i, (_, q) in enumerate(cols)] \
             + [(V[i] * tab.c % P, [0] + q) for i, (_, q) in enumerate(cols)]
    assert order == p, (order, p)
    print("linear variant: p", p, "stages", N, "caterpillar order", order, "; nonlinear construction:", F.acount(p))
print("table:", [(p, F.acount(p)) for p in (20, 40, 100, 1000)])
