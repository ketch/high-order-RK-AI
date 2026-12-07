"""Section 'The upper bound' of the preprint, implemented from its text."""
import math
from core import *


def grid(K, m):
    return [K.q(0)] if m == 1 else [K.q(i, m-1) for i in range(m)]


class Finite:
    def __init__(s, K, cap, sites=grid, variant=None):
        s.K, s.R, s.sites, s.variant, s.actions = K, Recorder(K, cap), sites, variant, 0

    def act(s, x, v):
        """action: two field calls"""
        s.actions += 1
        y = s.K.ev(s.Y, [x])[0]
        return s.K.red(s.R.call(s.K.red(y+v)) - s.R.call(y))

    def product(s, V, r):
        """P_r(V): interpolate the actions at deg V + r sites"""
        K = s.K; m = len(V)-1+r
        xs = s.sites(K, m); vals = K.ev(V, xs)
        return K.dot(K.interp(xs), np.array([s.act(x, v) for x, v in zip(xs, vals)]))

    def recover(s, F, W0, anchors):
        """DenseRecovery. W0: values at the r anchors"""
        K, r, D = s.K, len(anchors), len(F)-1
        L = K.from_roots(anchors); dL = [K.red(K.q(i)*L[i]) for i in range(1, len(L))]
        dLx = [K.red(sum(K.red(a*(x**i if K.exact else pow(x, i, PR))) for i, a in enumerate(dL))) for x in anchors]
        I = K.interp(anchors); U = K.dot(I, W0)
        Q, MQ, Lj = U, K.zeros(1, F.shape[1]), [K.q(1)]       # Lj = L^j
        for j in range((D+r)//r):
            MQ = K.add(MQ, K.mulpoly(Lj, s.product(U, r)))
            E = K.add(K.add(F, MQ), K.D(Q), -1)
            q, _ = K.divmod(E, Lj)
            v = K.ev(q, anchors)
            for i in range(r):
                d = K.q(j+1) if s.variant == 'noLprime' else K.red(K.q(j+1)*dLx[i])
                v[i] = K.red(v[i]*K.inv(d))
            U = K.dot(I, v); Lj = K.pmul(Lj, L); Q = K.add(Q, K.mulpoly(Lj, U))
        return Q[:D+r+1]

    def solve(s, F, r):
        """RecursiveLinearSolve: W' = F + M W, W(0) = 0, r further powers of h. Returns degree <= deg F + r"""
        K, before = s.K, s.actions
        D = len(F)-1
        if r == 1:
            return K.J(F)
        anchors = s.sites(K, r); assert 0 in anchors
        L = K.from_roots(anchors); Lr = [K.q(1)]
        for _ in range(r):
            Lr = K.pmul(Lr, L)
        H = F
        for _ in range(r):
            H = K.J(H)
        H = K.divmod(H, Lr)[1]
        for _ in range(r):
            H = K.D(H)
        G = H; assert len(G) <= r*r-r
        b = r//2; c = r-b
        if s.variant == 'floor':
            c = b
        U = s.solve(G, b)
        P = s.product(U, b if s.variant == 'childwidth' else r)
        R = K.add(K.add(G, P), K.D(U), -1)
        V = s.solve(R, c)
        W = s.recover(F, K.ev(K.add(U, V), anchors), anchors)
        assert s.actions-before <= 2*D+24*r*r and len(W)-1 <= D+r
        if s.variant is None:
            assert not np.any(W[0] != 0)
        return W

    def lift(s, r):
        K, k = s.K, len(s.Y)-1
        n = k+r; assert 1 <= r and (r <= k or s.variant == 'wide')
        xs = s.sites(K, n); raw = s.R.raw
        F = K.dot(K.interp(xs), np.array([s.R.call(v) for v in K.ev(s.Y, xs)]))
        F = K.add(F, K.D(s.Y), -1); assert len(F) == n
        W = s.solve(F, r)
        s.Y = K.add(s.Y, W)[:n+1]
        assert len(s.Y) == n+1 and s.R.raw-raw <= 5*n+48*r*r

    def build(s, p, widths=None):
        K = s.K
        s.Y = K.zeros(2, s.R.cap); s.Y[1] = s.R.call(K.zeros(s.R.cap))
        if widths is None:
            q = math.isqrt(p-1)+1
            widths = [1]*(q-1)
            while 1+sum(widths) < p:
                widths.append(min(q, p-1-sum(widths)))
        for r in widths:
            s.lift(r)
        assert len(s.Y)-1 == p
        A, B = s.R.tableau(s.Y)
        return A, B


def finite_method(p, exact=False, cap=None, widths=None, sites=grid, variant=None):
    K = Field(exact)
    m = Finite(K, cap or 400, sites, variant)
    A, B = m.build(p, widths)
    return K, A, B, m
