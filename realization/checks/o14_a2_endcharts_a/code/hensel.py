"""p-adic lifting of finite-field one-end A2 solutions that pass the partner division test.

Question: is a solution over F_p found by fp_sweep.py the reduction of a solution of the one-end system over
Q_p (a characteristic-zero field), and does its partner division remainder vanish there?  If the one-end
point is a simple point of a square subsystem, Hensel's lemma gives a unique lift; on that lift we evaluate
all one-end equations and the division remainder to p-adic precision p^M.
  - all one-end equations vanish mod p^M and the remainder has valuation v < M: the F_p pass is an accident
    of reduction (the characteristic-zero point fails the division test) [M, consistent with the claim];
  - the remainder also vanishes mod p^M: the characteristic-zero one-end point would pass division
    (evidence against the claimed exclusion; to be investigated).
Definitions as in fp_sweep.py (written from interior/README.md); variables (a, b, lambda, c, w), ordinary
charts only.  All arithmetic is in Z/p^M with division-free (Berkowitz) determinants.
"""
import sys, itertools
from math import factorial

KV = [1, -27, 225, -825, 1485, -1287, 429]


def berkowitz(Mx, N):
    n = len(Mx)
    if n == 0:
        return 1
    # characteristic polynomial coefficients via Berkowitz; det = (-1)^n c_n
    A = [[x % N for x in r] for r in Mx]
    C = [1, (-A[0][0]) % N]
    for r in range(1, n):
        # T matrix for step r
        Rrow = A[r][:r]
        Scol = [A[i][r] for i in range(r)]
        Asub = [row[:r] for row in A[:r]]
        arr = A[r][r]
        # powers: R * Asub^k * S
        vals = []
        v = Scol[:]
        vals.append(sum(x * y for x, y in zip(Rrow, v)) % N)
        for _ in range(r - 1):
            v = [sum(Asub[i][j] * v[j] for j in range(r)) % N for i in range(r)]
            vals.append(sum(x * y for x, y in zip(Rrow, v)) % N)
        # Toeplitz column: [1, -a_rr, -R S, -R A S, ...]
        col = [1, (-arr) % N] + [(-x) % N for x in vals]
        newC = []
        for i in range(r + 2):
            s = 0
            for j in range(len(C)):
                if 0 <= i - j < len(col):
                    s += col[i - j] * C[j]
            newC.append(s % N)
        C = newC
    return ((-1) ** n * C[n]) % N


class Model:
    def __init__(self, p, M, st, flag):
        self.p, self.M, self.N = p, M, p ** M
        self.st, self.flag = st, flag
        N = self.N
        self.inv = lambda x: pow(x % N, -1, N)
        self.gram_inv = None

    # polynomial helpers (lists by power)
    def mul(self, u, v):
        N = self.N
        out = [0] * (len(u) + len(v) - 1)
        for i, x in enumerate(u):
            for j, y in enumerate(v):
                out[i + j] = (out[i + j] + x * y) % N
        return out

    def J(self, v):
        return [0] + [x * self.inv(i + 1) % self.N for i, x in enumerate(v)]

    def T(self, v):
        return [0] + list(v)

    def pad(self, v, n):
        return (list(v) + [0] * n)[:n]

    def det(self, rows):
        return berkowitz(rows, self.N)

    def cof(self, rows):   # rows: n-1 vectors of length n
        n = len(rows[0])
        return [(-1) ** j * self.det([r[:j] + r[j + 1:] for r in rows]) % self.N for j in range(n)]

    def state(self, a, b):
        N, st = self.N, self.st
        II = st.startswith('II')
        alpha = st.endswith('a')
        half = self.inv(2)
        if II:
            k = a
            q4 = self.mul(self.mul(self.mul([0, 1], [-1, 1]), [-half, 1]), [-k, 1])
            s = k ** 3 * (6 * k * k - 15 * k + 10)
            F = [0] + [(k ** j - s) % N for j in range(1, 6)]
            x = b
        else:
            d = a if alpha else b
            q4 = [0, 0, 1, -2, 1]
            F = [0, (1 + d) % N, 2, 3, 4, 5]
            x = a
        if alpha:
            Nr = [0, b % N] + [(j + 1) * F[j] % N for j in range(1, 5)]
            rows = [F[1:6], [j * F[j] % N for j in range(1, 6)], Nr[1:6]]
            h = self.J(q4)
        else:
            A = [0, 1]; P = [0, 0]
            for j in range(1, 6):
                A.append(x * A[-1] % N); P.append((x * P[-1] + F[j]) % N)
            ell = self.pad(self.J(self.J(q4)), 7)
            e = sum(ell[j] * A[j] for j in range(1, 7)) % N
            pp = sum(ell[j] * P[j] for j in range(1, 7)) % N
            Nr = [0] + [(pp * A[j] - e * P[j]) % N for j in range(1, 7)]
            rows = [F[1:6], Nr[1:6], [Nr[j + 1] * self.inv(j + 1) % N for j in range(1, 6)]]
            h = self.mul([-x, 1], q4)
        h = self.pad(h, 6)
        q = [0] + self.cof([r[:4] for r in rows]) + [0]
        return h, q, rows

    def Qcols(self, f):
        T, J = self.T, self.J
        return [self.pad(c, 8)[1:] for c in (f, T(f), T(T(f)), J(f), T(J(f)), J(J(f)))]

    def equations(self, X):
        """All one-end equations (must vanish) and auxiliary quantities."""
        a, b, lam, c, w = X
        N = self.N
        T, J, pad = self.T, self.J, self.pad
        h, q, rows = self.state(a, b)
        f = [(x + lam * y) % N for x, y in zip(h, q)]
        eqs = []
        if self.flag == 'F4':
            th = [j * f[j] % N for j in range(1, 6)]
            for ix in itertools.combinations(range(5), 3):
                eqs.append(self.det([[h[i + 1], q[i + 1], th[i]] for i in ix]))
        else:
            base = [pad(v, 7)[1:7] for v in (h, q, T(h), T(q), J(f))]
            for ix in itertools.combinations(range(6), 5):
                eqs.append(self.det([[cc[i] for cc in base] for i in ix]))
        Qf = self.Qcols(f)
        J2q = pad(J(J(q)), 8)[1:]
        eqs.append(self.det([[cc[i] for cc in Qf] + [J2q[i]] for i in range(7)]))
        fp = [0] + [f[j] * pow(c, 5 - j, N) % N for j in range(1, 6)]
        Qp = self.Qcols(fp)
        psi = self.cof([[cc[i] for i in range(7)] for cc in Qp])
        eqs.append(sum(x * y for x, y in zip(psi, KV)) % N)          # scale (physical)
        L = lambda v: [(x - w * y) % N for x, y in zip(T(v), list(v) + [0])]
        cols = [pad(cc, 8)[1:] for cc in (L(fp), T(L(fp)), L(J(fp)), J(J(fp)))] + [[x % N for x in KV]]
        for ix in itertools.combinations(range(7), 5):
            eqs.append(self.det([[cc[i] for cc in cols] for i in ix]))
        # partner
        if self.gram_inv is None:
            import fractions
            G = [[fractions.Fraction(factorial(i) * factorial(j), factorial(i + j + 1)) for j in range(1, 7)] for i in range(1, 7)]
            # exact inverse over Q (Gauss-Jordan)
            n = 6
            Aug = [row[:] + [fractions.Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(G)]
            for j in range(n):
                piv = next(i for i in range(j, n) if Aug[i][j])
                Aug[j], Aug[piv] = Aug[piv], Aug[j]
                pv = Aug[j][j]
                Aug[j] = [x / pv for x in Aug[j]]
                for i in range(n):
                    if i != j and Aug[i][j]:
                        tt = Aug[i][j]
                        Aug[i] = [x - tt * y for x, y in zip(Aug[i], Aug[j])]
            Gi = [row[n:] for row in Aug]
            assert all(x.denominator == 1 for r in Gi for x in r)
            self.gram_inv = [[int(x) for x in r] for r in Gi]
        u = [0] + [sum(self.gram_inv[i][j] * psi[j] for j in range(6)) % N for i in range(6)]
        z = (1 - w) % N
        rem = sum(u[j] * pow(z, j, N) for j in range(7)) % N
        aux = dict(f=f, fp=fp, psi=psi, u=u, remainder=rem, f1f5=(f[1] * f[5]) % N,
                   normal=psi)
        return eqs, aux


def val(x, p, M):
    if x % (p ** M) == 0:
        return M
    v = 0
    while x % p == 0:
        x //= p; v += 1
    return v


def lift(p, st, flag, X0, M=8):
    model = Model(p, M, st, flag)
    N = model.N
    eqs0, aux0 = model.equations(X0)
    assert all(e % p == 0 for e in eqs0), 'not a solution mod p'
    # Jacobian mod p by finite differences with step p
    def jac(X):
        base, _ = model.equations(X)
        cols = []
        for i in range(5):
            Y = list(X); Y[i] = (Y[i] + p) % N
            e2, _ = model.equations(Y)
            cols.append([((u - v) % N) // p % p for u, v in zip(e2, base)])
            assert all((u - v) % p == 0 for u, v in zip(e2, base))
        return [[cols[i][r] for i in range(5)] for r in range(len(base))]
    Jm = jac(X0)
    # choose 5 independent rows mod p
    sel = []
    Mx = []
    def rank_mod(rows):
        m = [r[:] for r in rows]; rk = 0
        for j in range(5):
            i = next((i for i in range(rk, len(m)) if m[i][j] % p), None)
            if i is None:
                continue
            m[rk], m[i] = m[i], m[rk]
            w_ = pow(m[rk][j], -1, p); m[rk] = [x * w_ % p for x in m[rk]]
            for i2 in range(len(m)):
                if i2 != rk and m[i2][j]:
                    t_ = m[i2][j]; m[i2] = [(x - t_ * y) % p for x, y in zip(m[i2], m[rk])]
            rk += 1
        return rk
    for r, row in enumerate(Jm):
        if rank_mod(Mx + [row]) > len(Mx):
            Mx.append(row); sel.append(r)
        if len(sel) == 5:
            break
    full_rank = rank_mod(Jm)
    if len(sel) < 5:
        return dict(status='singular', jacobian_rank=full_rank)
    # inverse of the selected Jacobian mod p
    A = [Mx[i][:] + [int(i == j) for j in range(5)] for i in range(5)]
    for j in range(5):
        i = next(i for i in range(j, 5) if A[i][j] % p)
        A[j], A[i] = A[i], A[j]
        w_ = pow(A[j][j], -1, p); A[j] = [x * w_ % p for x in A[j]]
        for i2 in range(5):
            if i2 != j and A[i2][j] % p:
                t_ = A[i2][j]; A[i2] = [(x - t_ * y) % p for x, y in zip(A[i2], A[j])]
    Jinv = [r[5:] for r in A]
    X = list(X0)
    for n in range(1, M):
        eqs, _ = model.equations(X)
        Fsel = [eqs[r] for r in sel]
        assert all(v % p ** n == 0 for v in Fsel), ('lift failed at', n)
        digits = [(v // p ** n) % p for v in Fsel]
        corr = [sum(Jinv[i][j] * digits[j] for j in range(5)) % p for i in range(5)]
        X = [(x - c_ * p ** n) % N for x, c_ in zip(X, corr)]
    eqs, aux = model.equations(X)
    vals = [val(e, p, M) for e in eqs]
    return dict(status='lifted', selected=sel, jacobian_rank=full_rank, X=X,
                min_valuation_all_equations=min(vals), valuations=vals,
                remainder_valuation=val(aux['remainder'], p, M),
                f1f5_valuation=val(aux['f1f5'], p, M))


if __name__ == '__main__':
    # usage: hensel.py p state flag a b lambda c w [M]
    p = int(sys.argv[1]); st, flag = sys.argv[2], sys.argv[3]
    X0 = [int(v) for v in sys.argv[4:9]]
    M = int(sys.argv[9]) if len(sys.argv) > 9 else 8
    r = lift(p, st, flag, X0, M)
    r.pop('valuations', None)
    print('[M] p-adic lift', p, st, flag, X0, r, flush=True)
