"""Test of the proof in CHECK.md that all z_s != 0 in the pipeline. The layers are built exactly as in Theorem 1 of the notes
(one nu, psi_n = nu J^(h-n), m' = -r_(i-1) inside a layer); the only freedom used is rho_n + (random null row of order f) at the first stage of a layer.
Checked in every layer: z_u prod_{v<u}(x_u-x_v) = psi(prod_{v != u}(t-x_v)) - rho (C-x_u)^(-1) z;  null rows of order f exist unless
f = T(R) and n = f+R;  all z_s != 0;  no unit column in F_f after the layer."""
import sys, random
from core import *; from pipeline import r, T
for k in [int(x) for x in sys.argv[1:]]:
    rnd = random.Random(k); h = k + r(k) - 1; nu = [rnd.randrange(1, P) for _ in range(h + 1)]; f = 0; special = []
    A = np.zeros((1, 1), np.int64); c = [0]; z = [1]
    for n in range(1, h + 1):
        psi = []
        for d in range(n + 1):
            v = nu[d + h - n]
            for u in range(1, h - n + 1): v = v * int(IV[d + u]) % P
            psi.append(v)
        w = n - f; xs = [rnd.randrange(1, P) for _ in range(w)]; p = {w: [1]}; n0 = len(c); z0 = list(z); c0 = list(c)
        for u in range(w, 0, -1): p[u - 1] = pmul(p[u], [-xs[u - 1] % P, 1])
        ev = lambda q, d=0: sum(a * psi[d + i] for i, a in enumerate(q)) % P
        lev = closure(A, f, np.array(c), np.array(z))[f]; null = n0 - len(lev[1])
        if null == 0: special.append((f, n))
        assert (null == 0) == (f == 0 or (T(r(f)) == f and n == f + r(f)))
        rho = solve_row(lev, n0, [ev(p[0], d) for d in range(f + 1)], rnd, True); prev = [int(x) for x in rho]
        for u in range(1, w + 1):
            o = f + u; m0 = len(c); L2 = closure(A, o - 1, np.array(c), np.array(z))[o - 1]
            g = solve_row(L2, m0, [sum(a * psi[d + 1 + i] for i, a in enumerate(p[u])) * int(IV[d + 1]) % P for d in range(o)], rnd, False)
            m = [(-a) * inv(cv - xs[u - 1]) % P for a, cv in zip(prev, c)]                      # m = m'(C-x)^(-1), m' = -r_(i-1)
            row = (g + mm(np.array([m], np.int64), A)[0]) % P; zs = (ev(p[u]) + sum(a * b for a, b in zip(m, z))) % P
            B = np.zeros((m0 + 1, m0 + 1), np.int64); B[:m0, :m0] = A; B[m0, :m0] = row; A = B; c.append(xs[u - 1]); z.append(zs); assert zs
            prev = [(-a) % P for a in m] + [1]
            sig = [1]
            for v in range(w):
                if v != u - 1: sig = pmul(sig, [-xs[v] % P, 1])
            lhs = zs
            for v in range(u - 1): lhs = lhs * (xs[u - 1] - xs[v]) % P
            assert lhs == (ev(sig) - sum(int(a) * zz * inv(cv - xs[u - 1]) for a, zz, cv in zip(rho, z0, c0))) % P
        if (f + 1) + r(f + 1) - 1 <= n and f < k: f += 1
        S = np.array(z, np.int64); iz = np.array([inv(x) for x in z], np.int64); assert zero_units((A * S % P) * iz[:, None] % P, f) == []
    AN = (A * np.array(z) % P) * np.array([inv(x) for x in z], np.int64)[:, None] % P; pr = profile(AN, k + 1); assert pr[k][1] and not pr[k + 1][1]
    print(f"k={k}: {len(c)} stages, formula for z holds at every stage, all z != 0, no unit column in F; (f,n) without null rows: {special}")
