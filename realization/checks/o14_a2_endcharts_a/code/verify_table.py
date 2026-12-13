"""Own-code check of the residue data in the table "The three compact curves in branch 3"
(interior/end_checks/README.md): at each (p, k, u, c, w) rebuild the shape from the compact parametrization,
check that it is a one-end A2 solution modulo p, and that the division remainder at t' = 1 - w is nonzero.
Also enumerate, at the same (p, k, u), all residue scales c and nodes w satisfying the one-end equations
(the README says the displayed one is the only one), using the definitions in fp_sweep.py.  [M]
"""
import sys
from math import factorial

KV = [1, -27, 225, -825, 1485, -1287, 429]


def tools(p):
    inv = lambda x: pow(x % p, p - 2, p)
    def mul(u, v):
        out = [0] * (len(u) + len(v) - 1)
        for i, x in enumerate(u):
            for j, y in enumerate(v):
                out[i + j] = (out[i + j] + x * y) % p
        return out
    J = lambda v: [0] + [x * inv(i + 1) % p for i, x in enumerate(v)]
    T = lambda v: [0] + list(v)
    pad = lambda v, n: (list(v) + [0] * n)[:n]
    def rank(rows):
        m = [[x % p for x in r] for r in rows]; r = 0
        for j in range(len(m[0])):
            i = next((i for i in range(r, len(m)) if m[i][j]), None)
            if i is None: continue
            m[r], m[i] = m[i], m[r]; w = inv(m[r][j]); m[r] = [x * w % p for x in m[r]]
            for i2 in range(len(m)):
                if i2 != r and m[i2][j]:
                    t = m[i2][j]; m[i2] = [(x - t * y) % p for x, y in zip(m[i2], m[r])]
            r += 1
        return r
    def det(rows):
        m = [[x % p for x in r] for r in rows]; n = len(m); d = 1
        for j in range(n):
            i = next((i for i in range(j, n) if m[i][j]), None)
            if i is None: return 0
            if i != j: m[i], m[j] = m[j], m[i]; d = -d
            d = d * m[j][j] % p; w = inv(m[j][j])
            for i2 in range(j + 1, n):
                if m[i2][j]:
                    t = m[i2][j] * w % p; m[i2] = [(x - t * y) % p for x, y in zip(m[i2], m[j])]
        return d % p
    return inv, mul, J, T, pad, rank, det


def one_end(p, f, c, w):
    """Return (scale_ok, node_ok, remainder) for the normalized quintic f (list by power) at physical c, w."""
    inv, mul, J, T, pad, rank, det = tools(p)
    fp = [0] + [f[j] * pow(c, 5 - j, p) % p for j in range(1, 6)]
    Q = [pad(v, 8)[1:] for v in (fp, T(fp), T(T(fp)), J(fp), T(J(fp)), J(J(fp)))]
    Kc = [x % p for x in KV]
    scale_ok = rank(Q) == 6 and rank(Q + [Kc]) == 6
    L = lambda v: [(x - w * y) % p for x, y in zip(T(v), list(v) + [0])]
    cols = [pad(v, 8)[1:] for v in (L(fp), T(L(fp)), L(J(fp)), J(J(fp)))]
    node_ok = rank(cols) == 4 and rank(cols + [Kc]) == 4
    psi = [(-1) ** j * det([[cc[i] for cc in Q] for i in range(7) if i != j]) % p for j in range(7)]
    gram = [[factorial(i) * factorial(j) * inv(factorial(i + j + 1)) % p for j in range(1, 7)] for i in range(1, 7)]
    n = 6; m = [list(r) + [y] for r, y in zip(gram, psi[:6])]
    for j in range(n):
        i = next(i for i in range(j, n) if m[i][j] % p); m[j], m[i] = m[i], m[j]
        ww = inv(m[j][j]); m[j] = [x * ww % p for x in m[j]]
        for i2 in range(n):
            if i2 != j and m[i2][j]:
                t = m[i2][j]; m[i2] = [(x - t * y) % p for x, y in zip(m[i2], m[j])]
    u = [0] + [m[i][n] for i in range(n)]
    z = (1 - w) % p
    rem = sum(u[j] * pow(z, j, p) for j in range(7)) % p
    return scale_ok, node_ok, rem


def shape(p, chart, k, u):
    inv, mul, J, T, pad, rank, det = tools(p)
    half = inv(2)
    if chart in ('IIa', 'IIb'):
        q4 = mul(mul(mul([0, 1], [-1, 1]), [-half, 1]), [-k, 1])
        s = k ** 3 * (6 * k * k - 15 * k + 10)
        F = [(pow(k, j, p) - s) % p for j in range(1, 6)]
    if chart == 'IIa':
        h = pad(J(q4), 7)
        # (j+1+u) f_j = (j+1)(h_j - G h_{j+1}); G from F(f) = 0, then check (jF)(f) = 0
        v = [0] + [(j + 1) * h[j] * inv(j + 1 + u) % p for j in range(1, 6)]
        zz = [0] + [(j + 1) * h[j + 1] * inv(j + 1 + u) % p for j in range(1, 6)]
        Fv = sum(F[j - 1] * v[j] for j in range(1, 6)) % p
        Fz = sum(F[j - 1] * zz[j] for j in range(1, 6)) % p
        G = Fv * inv(Fz) % p
        f = [(x - G * y) % p for x, y in zip(v, zz)]
        extra = [sum(j * F[j - 1] * f[j] for j in range(1, 6)) % p, 'tail', h]
    elif chart == 'IIb':
        q = mul([-k, 1], mul(mul([0, 1], [-1, 1]), [-half, 1]))
        q = [2 * x % p for x in q]                         # q = 2t(t-1)(t-1/2)(t-k)
        q = pad(q, 6)
        # (j+u) f_j = h_j = q_{j-1} - x q_j; x from F(f) = 0; then N(f) = N(Jf) = 0
        v = [0] + [q[j - 1] * inv(j + u) % p for j in range(1, 6)]
        zz = [0] + [q[j] * inv(j + u) % p for j in range(1, 6)]
        Fv = sum(F[j - 1] * v[j] for j in range(1, 6)) % p
        Fz = sum(F[j - 1] * zz[j] for j in range(1, 6)) % p
        x = Fv * inv(Fz) % p
        f = [(a_ - x * b_) % p for a_, b_ in zip(v, zz)]
        # beta rows at (k, x)
        A = [0, 1]; P = [0, 0]
        for j in range(1, 6):
            A.append(x * A[-1] % p); P.append((x * P[-1] + F[j - 1]) % p)
        ell = pad(J(J(q4)), 7)
        e = sum(ell[j] * A[j] for j in range(1, 7)) % p
        pp = sum(ell[j] * P[j] for j in range(1, 7)) % p
        N = [0] + [(pp * A[j] - e * P[j]) % p for j in range(1, 7)]
        Jf = pad(J(f), 7)
        extra = [sum(N[j] * f[j] for j in range(1, 6)) % p, sum(N[j] * Jf[j] for j in range(1, 7)) % p]
        h = pad(mul([-x, 1], q4), 7)
    elif chart == 'Ib':
        # I-beta: k = x (beta node), d eliminated by F(f) = f'(1) + d f_1 = 0
        q4 = [0, 0, 1, -2, 1]
        h = pad(mul([-k, 1], q4), 7)
        v = [0] + [(j + 1) * h[j] * inv(j + 1 + u) % p for j in range(1, 6)]
        zz = [0] + [(j + 1) * h[j + 1] * inv(j + 1 + u) % p for j in range(1, 6)]
        # rows depend on d: N = N^0 + d * (e/k) e_1 and F(f) = f'(1) + d f_1
        def Nrow(dd):
            F = [(1 + dd) % p, 2, 3, 4, 5]
            A = [0, 1]; P = [0, 0]
            for j in range(1, 6):
                A.append(k * A[-1] % p); P.append((k * P[-1] + F[j - 1]) % p)
            ell = pad(J(J(q4)), 7)
            e = sum(ell[j] * A[j] for j in range(1, 7)) % p
            pp = sum(ell[j] * P[j] for j in range(1, 7)) % p
            return [0] + [(pp * A[j] - e * P[j]) % p for j in range(1, 7)], e
        N0, e0 = Nrow(0); N1, e1 = Nrow(1)
        assert e0 == e1
        slope = [(y - x_) % p for x_, y in zip(N0, N1)]
        assert all(s == 0 for s in slope[2:]), 'N depends on d beyond N_1'
        # with d = -f'(1)/f_1: row r1_j = N0_j - j * slope_1 (on f), r2 = NJ
        r1 = [0] + [(N0[j] - j * slope[1]) % p for j in range(1, 6)]
        r2 = [0] + [N0[j + 1] * inv(j + 1) % p for j in range(1, 6)]
        Rv = sum(r1[j] * v[j] for j in range(1, 6)) % p
        Rz = sum(r1[j] * zz[j] for j in range(1, 6)) % p
        G = Rv * inv(Rz) % p
        f = [(x_ - G * y) % p for x_, y in zip(v, zz)]
        extra = [sum(r2[j] * f[j] for j in range(1, 6)) % p]
    f = pad(f, 6)
    # tail det[Q(f), J^2 h]
    Q = [pad(vv, 8)[1:] for vv in (f, T(f), T(T(f)), J(f), T(J(f)), J(J(f)))]
    J2h = pad(J(J(h)), 8)[1:]
    tail = det([[cc[i] for cc in Q] + [J2h[i]] for i in range(7)])
    return f, [e for e in extra if not isinstance(e, (str, list))], tail


if __name__ == '__main__':
    table = [('Ib', 1013, 448, 897, 955, 782), ('IIa', 1009, 58, 387, 55, 49), ('IIb', 1009, 170, 542, 109, 53)]
    for chart, p, k, u, c, w in table:
        f, extra, tail = shape(p, chart, k, u)
        sc, nd, rem = one_end(p, f, c, w)
        print('[M] %s at (p,k,u,c,w)=(%d,%d,%d,%d,%d): extra row equations %s, tail %d, scale %s, node %s, '
              'division remainder %d' % (chart, p, k, u, c, w, extra, tail, sc, nd, rem))
        # all residue scales and nodes at this (k, u)
        sols = []
        for cc in range(1, p):
            s_ok, _, _ = one_end(p, f, cc, 2)
            if not s_ok:
                continue
            for ww in range(2, p):
                s2, n2, r2 = one_end(p, f, cc, ww)
                if n2:
                    sols.append((cc, ww, r2))
        print('[M]    all residue (c, w, remainder) at this (k, u):', sols)
