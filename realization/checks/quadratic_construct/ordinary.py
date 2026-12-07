"""Modified pipeline of quadratic/construct/ORDINARY.md, built as in its text (exact, modulo P of core.py).  python3 ordinary.py 3 6 10
One generic nu; inside a layer m' = -r_(i-1); rho = a sparse row + theta*eps with eps from (N) only; free stages with generic m', beta."""
import sys, random
from core import *; from pipeline import r, T
class S:
    def __init__(s): s.A = np.zeros((1, 1), np.int64); s.c = [0]; s.z = [1]
    def lev(s, j): return closure(s.A, j, np.array(s.c), np.array(s.z))[j]
    def row(s, j, mu, theta): return [int(x) for x in solve_row(s.lev(j), len(s.c), mu, rnd, theta)]
    def add(s, x, j, nu, mp):
        """Lemma 1; m' given, g found by solving (sparse). Returns r = delta_s - m'(C-x)^(-1)."""
        n = len(s.c); mp = mp + [0] * (n - len(mp)); assert len(nu) == j + 1
        B, pv = s.lev(j - 1); want = np.array([(x * nu[d] - nu[d + 1]) % P for d in range(j)] + [0] * (B.shape[1] - n - j), np.int64)
        assert (mm(B[:, :n], np.array(mp)[:, None]) == mm(B[:, n:], want[:, None])).all()         # m' has order j-1 and the functional -nu((t-x)f)
        g = s.row(j - 1, [nu[d + 1] * int(IV[d + 1]) % P for d in range(j)], False)
        m = [a * inv(cv - x) % P for a, cv in zip(mp, s.c)]; row = (np.array(g) + mm(np.array([m], np.int64), s.A)[0]) % P
        M = np.zeros((n + 1, n + 1), np.int64); M[:n, :n] = s.A; M[n, :n] = row
        s.z.append((nu[0] + sum(a * b for a, b in zip(m, s.z))) % P); s.A = M; s.c.append(x); assert s.z[-1] != 0
        return [-a % P for a in m] + [1]
    def hasorder(s, rw, j, mu):
        n = len(s.c); B, _ = s.lev(j); rw = rw + [0] * (n - len(rw)); mu = list(mu) + [0] * (B.shape[1] - n - len(mu))
        return (mm(B[:, :n], np.array(rw)[:, None]) == mm(B[:, n:], np.array(mu, np.int64)[:, None])).all()
for k in [int(a) for a in sys.argv[1:]]:
    rnd = random.Random(900 + k); R = lambda: rnd.randrange(1, P); s = S(); h = k + r(k) - 1; nu = [R() for _ in range(h + 1)]; f = 0; eps = None; free = 0
    for n in range(1, h + 1):
        psi = [nu[d + h - n] for d in range(n + 1)]
        for d in range(n + 1):
            for u in range(1, h - n + 1): psi[d] = psi[d] * int(IV[d + u]) % P
        w = n - f; xs = [R() for _ in range(w)]; p = {w: [1]}
        for u in range(w, 0, -1): p[u - 1] = pmul(p[u], [-xs[u - 1] % P, 1])
        fun = lambda q, j: [sum(a * psi[d + i] for i, a in enumerate(q)) % P for d in range(j + 1)]
        rho = s.row(f, fun(p[0], f), False)
        if f: th = R(); rho = [(a + th * b) % P for a, b in zip(rho, eps + [0] * (len(rho) - len(eps)))]
        else: assert n == 1
        prev = rho
        for u in range(1, w + 1): prev = s.add(xs[u - 1], f + u, fun(p[u], f + u), [-a % P for a in prev])
        assert s.hasorder(prev, n, fun([1], n)) and all(prev[-w:])              # r_(n,n): order n, nonzero on its layer
        if f < k and (f + 1) + r(f + 1) - 1 <= n:
            f += 1; N = len(s.c); x = R()
            mu = [R() for _ in range(f)]; mp = s.row(f - 1, mu, True); assert all(mp)          # generic m' in Lam_(f-1), nonzero everywhere
            v = [R()]                                                                        # nu(1) = beta, nu(t^(d+1)) = x nu(t^d) - m'(t^d)
            for d in range(f): v.append((x * v[d] - mu[d]) % P)
            old = s.row(f, v, False); rr = s.add(x, f, v, mp); free += 1
            eps = [(a - b) % P for a, b in zip(rr, old + [0])]
            assert s.hasorder(rr, f, v) and all(rr) and eps[-1] == 1 and s.hasorder(eps, f, [0] * (f + 1))          # (U) and (N)
    assert f == k and free == k; n = len(s.c); N1 = 1 + sum(r(i) for i in range(1, k + 1)) + T(r(k) - 1); assert n == N1 + k and len(set(s.c)) == n
    iz = np.array([inv(a) for a in s.z], np.int64); A = (s.A * np.array(s.z) % P) * iz[:, None] % P; pr = profile(A, k + 1)
    assert ((A.sum(1) - np.array(s.c)) % P == 0).all() and all(o for _, o in pr[:k + 1]) and not pr[k + 1][1] and zero_units(A, k) == []
    J = join(A, k, A, k, rnd, True); assert J[3].all(); A2, b2 = normalize(*J); q = order(A2, b2, 2 * k + 3); assert q == 2 * k + 2
    print(f"k={k}: {n} = N1+k = {N1}+{k} stages, dim E_k={pr[k][0]}, admissible at k not k+1, distinct nodes, all z_s != 0, (N) and (U) at each front, "
          f"no unit column in F_k; joined with itself: {len(A2)} stages, ordinary, order exactly {q}", flush=True)
