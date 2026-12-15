"""Check B, order 100: Taylor test [N] of a numerical representation of the 769-stage method.

Input either the decimal file (search/solutions/s769_p100_rational_1.txt) or the factor archive
(cgpt/order100/s769_p100_factors.zip; JSON rows x, z-numerator f0, g and m weights per stage and the
dense-coefficient inverse).  The archive is applied in factored form with this check's own code
(FactoredMethod: the signed rows r, g weights and z of each block, A_gen = r^{-1} Gw r applied by triangular solves,
and Theorem E's assembly applied to a stage-by-column matrix K), from the archive's numbers only (midpoints); the
ordinary tableau is never formed.  Then the Taylor coefficients in h of one step are computed in ball arithmetic
for nonlinear systems in dimension 3 (exp, reciprocals, products) and compared with the exact Taylor coefficients
of the solution (rational arithmetic, y0 = 0).  Field and series code as in ../../cgpt_order60_b/code/taylor.py.

Usage: python3 taylor100.py dec|fac PATH SEED [DEG] [BITS] [perturb]
"""
import json
import os
import sys
import time
import zipfile
from random import Random

from flint import arb, arb_mat, fmpq as Q, ctx

T0 = time.time()
DEG = 101
if __name__ == '__main__':
    KIND, PATH, SEED = sys.argv[1], sys.argv[2], int(sys.argv[3])
    DEG = int(sys.argv[4]) if len(sys.argv) > 4 else 101
    ctx.prec = int(sys.argv[5]) if len(sys.argv) > 5 else 12288


def load_dec(path):
    n = sum(1 for line in open(path) if line.startswith('b '))
    A = arb_mat(n, n)
    b = arb_mat(1, n)
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            t = line.split()
            if t[0] == 'a':
                A[int(t[1]) - 1, int(t[2]) - 1] = arb(t[3])
            else:
                b[0, int(t[1]) - 1] = arb(t[2])
    return A, b


class FactorSystem:
    """The stage data of one block, read from the archive (Lemma A, generalized form)."""

    def __init__(self, R, recs, name):
        from build100 import System
        self.R, self.name, self.linear = R, name, name == 'adjoint'
        self.assemble = lambda: System.assemble(self)
        stages, (self.ids, inv) = recs[:-1], recs[-1]
        self.inv = [[arb(t) for t in r] for r in inv]
        self.x, self.xr, self.z, self.rows, self.g, self.mask = [], [], [], [], [], []
        for i, (x, f0, g, m) in enumerate(stages):
            x = Q(x)
            mm = [R.zero] * i
            support = 1 << i
            for j, w in m:
                w = arb(w)
                support |= self.mask[j]
                for h, t in enumerate(self.rows[j]):
                    mm[h] += w * t
            for j in range(i):
                if support >> j & 1:
                    if self.x[j] == x:
                        assert mm[j].contains(0)
                        mm[j] = R.zero
                    else:
                        mm[j] = mm[j] / (arb(x) - arb(self.x[j]))
            zi = arb(f0) + sum((a * b for a, b in zip(mm, self.z)), R.zero)
            self.x.append(x); self.xr.append(arb(x)); self.z.append(zi); self.mask.append(support)
            self.rows.append([-t for t in mm] + [R.one])
            self.g.append([(j, arb(w)) for j, w in g])

    def coefficients(self, k):
        n = len(self.x)
        rows = [self.rows[j] + [self.R.zero] * (n - 1 - j) for j in self.ids]
        assert len(self.ids) == k + 1
        return self.R.mmul(self.inv, rows, n)


_LCACHE = {}


def tri_lower(L, Y, transpose=False):
    """Solve L X = Y (L unit lower triangular arb_mat) or L^T X = Y, by blocks with arb_mat products."""
    n = L.nrows()
    key = (id(L), transpose)
    if key not in _LCACHE:
        Lr = [[L[i, j] for j in range(n)] for i in range(n)]
        if transpose:
            Lr = [[Lr[j][i] for j in range(n)] for i in range(n)]   # upper triangular
            Lr = [row[::-1] for row in Lr[::-1]]                      # reverse: lower again
        _LCACHE[key] = Lr
    Lr = _LCACHE[key]
    Yr = [[Y[i, j] for j in range(Y.ncols())] for i in range(n)]
    if transpose:
        Yr = Yr[::-1]

    def rec(lo, hi, rhs):
        m = hi - lo
        if m <= 16:
            out = [list(r) for r in rhs]
            for i in range(m):
                for j in range(i):
                    a = Lr[lo + i][lo + j]
                    if not a.is_zero():
                        out[i] = [b - a * w for b, w in zip(out[i], out[j])]
                out[i] = [t.mid() for t in out[i]]
            return out
        cut = m // 2
        top = rec(lo, lo + cut, rhs[:cut])
        L21 = arb_mat([r[lo:lo + cut] for r in Lr[lo + cut:hi]])
        low = arb_mat(rhs[cut:]) - L21 * arb_mat(top)
        return top + rec(lo + cut, hi, [[low[i, j].mid() for j in range(low.ncols())] for i in range(low.nrows())])
    X = rec(0, n, Yr)
    if transpose:
        X = X[::-1]
    return arb_mat(X)


class FactoredMethod:
    """Theorem E's assembly applied as an operator: action(K) = (A K, b K) for a stage-by-column matrix K, computed
    from the factor rows (signed rows r, g weights, z) of the two blocks without forming the ordinary tableau."""

    def __init__(self, fw, ad, pool, idx):
        from rings import Ball
        self.fw, self.ad = fw, ad
        self.N, self.L = len(fw.x), len(ad.x)
        self.pool, self.idx = pool, idx
        self.newp = pool[len(idx):]
        self.L1 = self.N + len(self.newp)
        R = fw.R
        mid = lambda M: arb_mat([[t.mid() for t in r] for r in M])
        def blocks(sy):
            n = len(sy.x)
            Rm = mid([r + [R.zero] * (n - len(r)) for r in sy.rows])
            Gm = arb_mat(n, n)
            for i in range(n):
                for j, w in sy.g[i]:
                    Gm[i, j] += w.mid()
            ids = sy.ids
            H = mid(sy.inv) * arb_mat([[Rm[j, h] for h in range(n)] for j in ids])
            return Rm, Gm, mid([[t] for t in sy.z]), H
        self.Rf, self.Gf, self.zf, self.Hf = blocks(fw)
        self.Rt, self.Gt, self.zt, self.Ht = blocks(ad)
        self.X = [1 - x for x in ad.x]
        V = lambda xs, k: arb_mat([[arb(Q(x) ** i) for i in range(k)] for x in xs])
        Vq = lambda xs, k: [[Q(x) ** i for i in range(k)] for x in xs]
        from flint import fmpq_mat
        lag = fmpq_mat(Vq(pool, len(pool))).inv()
        self.lag = arb_mat(lag)
        self.lag0 = arb_mat(fmpq_mat(Vq(pool[:len(idx)], len(idx))).inv())
        self.V0, self.V1, self.VX50 = V(pool[:len(idx)], 50), V(self.newp, 50), V(self.X, 50)
        self.VX49, self.Vp49 = V(self.X, 49), V(pool, 49)
        self.VXlag = V(self.X, len(pool)) * self.lag
        from math import factorial
        self.W = arb_mat(fmpq_mat([[Q(factorial(i) * factorial(k), factorial(i + k + 2)) for k in range(len(pool))]
                                   for i in range(50)]) * lag)
        self.quad = arb_mat(fmpq_mat([[Q(1, k + 1) for k in range(len(pool))]]) * lag)
        rho = [ad.rows[-1][s].mid() for s in range(self.L)]
        self.zeta = []
        for x, r in zip(self.X, rho):
            pi = Q(1)
            for y in pool:
                pi *= x - y
            self.zeta.append((r / arb(pi)).mid() if pi != 0 else arb(1))

    def action(self, K):
        N, L, L1, d = self.N, self.L, self.L1, K.ncols()
        rows = [[K[i, j] for j in range(d)] for i in range(K.nrows())]
        zf = [self.zf[i, 0] for i in range(N)]
        U = arb_mat([[t * zf[i] for t in rows[i]] for i in range(N)])                 # physical -> generalized
        Xg = tri_lower(self.Rf, self.Gf * (self.Rf * U))                              # A_gen U
        base = [[(Xg[i, j] / zf[i]).mid() for j in range(d)] for i in range(N)]
        Hk = self.Hf * U                                                              # 49 x d
        beta = [[arb(0)] * d] + [[(Hk[k, j] / (k + 1)).mid() for j in range(d)] for k in range(49)]
        B = arb_mat(beta)
        gap = self.lag0 * (arb_mat([base[i] for i in self.idx]) - self.V0 * B)
        for i in range(len(self.idx)):
            for j in range(d):
                B[i, j] += gap[i, j]
        extra = self.V1 * B
        D = arb_mat([[B[k, j] * k for j in range(d)] for k in range(1, 50)])
        src = arb_mat([rows[i] for i in list(self.idx) + list(range(N, L1))])
        F = src - self.Vp49 * D
        Uc = arb_mat([rows[L1 + L - 1 - s] for s in range(L)])                       # unreversed correction stages
        G = Uc - self.VX49 * D - self.VXlag * F
        for s in range(L):
            for j in range(d):
                G[s, j] = (G[s, j] * self.zeta[s]).mid()
        AtG = self.Rt.transpose() * (self.Gt.transpose() * tri_lower(self.Rt, G, transpose=True))
        Y1 = self.VX50 * B
        Y2 = self.Ht.transpose() * (self.W * F) + AtG
        top = [[(Y1[s, j] + Y2[s, j] / self.zeta[s]).mid() for j in range(d)] for s in range(L)]
        AK = arb_mat(base + [[extra[i, j].mid() for j in range(d)] for i in range(extra.nrows())] + top[::-1])
        ones = arb_mat([[arb(1)] * 50])
        zt = arb_mat([[self.zt[s, 0] for s in range(L)]])
        bK = ones * B + self.quad * F + zt * G
        return AK, arb_mat([[bK[0, j].mid() for j in range(d)]])


def truncate(recs, nd):
    # keep nd significant digits of every number (a coarser copy of the same factors)
    if nd is None:
        return recs
    def tr(v):
        return arb(v).mid().str(nd, radius=False)
    out = [[x, tr(f0), [[j, tr(w)] for j, w in g], [[j, tr(w)] for j, w in m]] for x, f0, g, m in recs[:-1]]
    ids, inv = recs[-1]
    return out + [[ids, [[tr(w) for w in row] for row in inv]]]


def load_fac(path):
    from rings import Ball
    R = Ball(ctx.prec)
    nd = int(os.environ['TRUNC']) if os.environ.get('TRUNC') else None
    if path.endswith('.zip'):
        z = zipfile.ZipFile(path)
        read = lambda side: z.read(side + '.moves').decode().splitlines()
    else:                                   # a folder with own_forward.moves, own_adjoint.moves (build100.py dump)
        read = lambda side: open(os.path.join(path, 'own_' + side + '.moves')).read().splitlines()
    fw = FactorSystem(R, truncate([json.loads(l) for l in read('forward')], nd), 'forward')
    ad = FactorSystem(R, truncate([json.loads(l) for l in read('adjoint')], nd), 'adjoint')
    if nd:
        print('factor values truncated to', nd, 'significant digits', flush=True)
    pool = [Q(0)] + [Q(j, 1033) for j in range(1, 11)] + [Q(52, 55), Q(681, 1009)] + [Q(j, 1049) for j in range(1, 28)]
    idx = [0] + list(range(370, 380))
    M = FactoredMethod(fw, ad, pool, idx)
    nodes = list(fw.x) + pool[11:] + [1 - x for x in ad.x][::-1]
    n = len(nodes)
    one = arb_mat([[arb(1)] for _ in range(n)])
    c, b1 = M.action(one)
    err = max(abs(c[i, 0] - arb(nodes[i])) for i in range(n))
    print('[%6.1fs] factored action: max |A1 - designed nodes| = %s; b.1 - 1 = %s'
          % (time.time() - T0, err.str(3), (b1[0, 0] - 1).str(3)), flush=True)
    return M


class Pert:
    """The factored method with a(200,100) += 1, a(200,1) -= 1 (row sum kept)."""

    def __init__(self, M):
        self.M = M

    def action(self, K):
        AK, bK = self.M.action(K)
        for j in range(K.ncols()):
            AK[199, j] += K[99, j] - K[0, j]
        return AK, bK


class Field:
    """Right-hand side f(y) for y in R^3, evaluated coefficient by coefficient on power series.
    f1 = c0 + c1 y2 y3 + 1/(1 + c2 y1 + c3 y3)
    f2 = c4 exp(c5 y1 + c6 y2) + c7 y1 y3
    f3 = c8/(1 + c9 y2) + c10 y1 y2 y3 + c11 exp(c12 y3)
    """

    def __init__(self, seed):
        rng = Random(seed)
        self.c = [Q(rng.choice([-3, -2, -1, 1, 2, 3]), rng.choice([1, 2, 3, 5])) for _ in range(13)]

    def new_state(self, zero):
        return {k: [] for k in ('y1', 'y2', 'y3', 'D1', 'R1', 'S2', 'E2', 'D3', 'R3', 'S3', 'E3', 'P23', 'P13', 'P12', 'P123')}

    @staticmethod
    def conv(a, b, m, zero):
        s = zero
        for j in range(m + 1):
            s += a[j] * b[m - j]
        return s

    def push(self, st, y, m, one, zero, exp0):
        """Append coefficient m of y = (y1, y2, y3) and of the auxiliary series; return [h^m] f."""
        c = self.c
        st['y1'].append(y[0]); st['y2'].append(y[1]); st['y3'].append(y[2])
        y1, y2, y3 = st['y1'], st['y2'], st['y3']
        cv = self.conv
        # D1 = 1 + c2 y1 + c3 y3, R1 = 1/D1
        st['D1'].append((one if m == 0 else zero) + c[2] * y[0] + c[3] * y[2])
        D, R = st['D1'], st['R1']
        R.append(one / D[0] if m == 0 else -sum((D[j] * R[m - j] for j in range(1, m + 1)), zero) / D[0])
        # E2 = exp(S2), S2 = c5 y1 + c6 y2
        st['S2'].append(c[5] * y[0] + c[6] * y[1])
        S, E = st['S2'], st['E2']
        E.append(exp0(S[0]) if m == 0 else sum((j * S[j] * E[m - j] for j in range(1, m + 1)), zero) / m)
        # D3 = 1 + c9 y2, R3 = 1/D3
        st['D3'].append((one if m == 0 else zero) + c[9] * y[1])
        D3, R3 = st['D3'], st['R3']
        R3.append(one / D3[0] if m == 0 else -sum((D3[j] * R3[m - j] for j in range(1, m + 1)), zero) / D3[0])
        # E3 = exp(c12 y3)
        st['S3'].append(c[12] * y[2])
        S3, E3 = st['S3'], st['E3']
        E3.append(exp0(S3[0]) if m == 0 else sum((j * S3[j] * E3[m - j] for j in range(1, m + 1)), zero) / m)
        st['P23'].append(cv(y2, y3, m, zero))
        st['P13'].append(cv(y1, y3, m, zero))
        st['P12'].append(cv(y1, y2, m, zero))
        st['P123'].append(cv(st['P12'], y3, m, zero))
        f1 = (c[0] if m == 0 else zero) + c[1] * st['P23'][m] + R[m]
        f2 = c[4] * E[m] + c[7] * st['P13'][m]
        f3 = c[8] * R3[m] + c[10] * st['P123'][m] + c[11] * E3[m]
        return [f1, f2, f3]


def exact_series(F):
    """[h^m] y(h), m = 0..DEG, for y' = f(y), y(0) = 0, exactly."""
    st = F.new_state(Q(0))
    ys = [[Q(0)] * 3]
    for m in range(DEG):
        fm = F.push(st, ys[m], m, Q(1), Q(0), lambda s: Q(1) if s == 0 else None)
        ys.append([t / (m + 1) for t in fm])
    return ys


class Ordinary:
    def __init__(self, A, b):
        self.A, self.b = A, b

    def action(self, K):
        return self.A * K, self.b * K


def method_series(F, M, n):
    F = Field.__new__(Field)
    F.c = [arb(int(q.p)) / arb(int(q.q)) for q in Field.c_of]
    zero, one = arb(0), arb(1)
    states = [F.new_state(zero) for _ in range(n)]
    K = arb_mat(n, 3)              # [h^m] k_j, m = 0: k = h f(.) has no h^0 term
    out = []
    for m in range(DEG + 1):
        Y, bK = M.action(K)        # [h^m] U_j - y0 (y0 = 0), [h^m] y1 (y0 = 0)
        out.append([bK[0, i] for i in range(3)])
        if m == DEG:
            break
        Knew = arb_mat(n, 3)
        for j in range(n):
            fm = F.push(states[j], [Y[j, 0], Y[j, 1], Y[j, 2]], m, one, zero,
                        lambda s: arb(1) if s == 0 else s.exp())
            for i in range(3):
                Knew[j, i] = fm[i]
        K = Knew                    # [h^{m+1}] k_j = [h^m] f(U_j)
    return out


def report(M, n, seed, label=''):
    F = Field(seed)
    ex = exact_series(F)
    Field.c_of = F.c
    me = method_series(F, M, n)
    worst = arb(0)
    first_bad = None
    profile = []
    for m in range(1, DEG + 1):
        err = arb(0)
        for i in range(3):
            t = arb(ex[m][i].p) / arb(ex[m][i].q)
            e = abs(me[m][i] - t) / max(arb(1), abs(t))
            if e.upper() > err.upper():
                err = e
        profile.append(err)
        if m <= DEG - 1 and err.upper() > worst.upper():
            worst = err
        if first_bad is None and err.lower() > arb('1e-30'):
            first_bad = m
    print('  scaled error by m:', ' '.join(f'{m}:{e.mid().str(2, radius=False)}' for m, e in enumerate(profile, 1)))
    print(f'[{time.time() - T0:6.1f}s] {label}seed {seed}: max scaled error for m <= {DEG - 1}: {worst.str(5)}; '
          f'first m with error > 1e-30: {first_bad}', flush=True)


def main():
    if KIND == 'dec':
        A, b = load_dec(PATH)
        if 'perturb' in sys.argv[6:]:
            A[199, 99] += 1
            A[199, 0] -= 1
        M = Ordinary(A, b)
    else:
        M = load_fac(PATH)
        if 'perturb' in sys.argv[6:]:
            M = Pert(M)
    if 'perturb' in sys.argv[6:]:
        print('perturbed a(200,100) += 1, a(200,1) -= 1 (row sum kept)')
    n = 769
    print('[%6.1fs] loaded %s, %d stages, precision %d bits' % (time.time() - T0, KIND, n, ctx.prec), flush=True)
    report(M, n, SEED)


if __name__ == '__main__':
    main()
