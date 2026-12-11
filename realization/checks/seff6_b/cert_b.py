# Checker B: own Krawczyk test (python-flint arb / arb_mat) for the effective-order square systems.
# Shares no code with seff6/cert.py, seff6/bseries.py or checks/orders20_23_exact/ballc.py.
#
# Krawczyk: X = x0 + [-r, r]^n, Y = (midpoint of F'(x0))^(-1) (any real matrix),
#   K = x0 - Y F(x0) + (I - Y F'(X)) (X - x0).  If K lies in the interior of X, F has exactly one zero in X
#   (Krawczyk 1969; Neumaier, Interval methods for systems of equations, 1990, Thm 5.1.8), and that zero lies in K.
# F'(X) is enclosed by forward differentiation in ball arithmetic over the box X.
import json
import sys
import time
from fractions import Fraction as Fr
from flint import arb, arb_mat, fmpq, ctx
from trees_b import AD, gamma, compose, rk_character, cuts, LEAF, parse_tree, order, graft, add_root_leaf
from eff_b import System, tree_list, h_extend

ctx.prec = 1200
ONE, ZERO = arb(1), arb(0)


def inv_gamma_factory(eps_tree=None, eps=None):
    def f(t):
        v = ONE / gamma(t)
        if eps_tree is not None and t == eps_tree:
            v = v + eps
        return v
    return f


def read_method(path):
    A, b = {}, {}
    for line in open(path):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            A[(int(w[1]), int(w[2]))] = w[3]
        elif w[0] == 'b':
            b[int(w[1])] = w[2]
    return A, b


def mid(x):
    return arb(x.mid())


def solve_g_orderwise(S, A, b, form):
    """Conjugating character g (g(.) = 0) on all trees of order 2..p-1, order by order, by linear least squares
    (E on order-n trees is affine in g on order n-1 trees). Numerical (midpoints)."""
    s, p, cat = S.s, S.p, S.cat
    trees = S.alltrees
    alpha = rk_character(A, b, trees, ZERO, ONE)
    e = {t: ONE / gamma(t) for t in trees}
    alpha = {t: AD(v) for t, v in alpha.items()}
    e = {t: AD(v) for t, v in e.items()}
    g = {t: ZERO for t in trees}
    maxres = []
    for n in range(3, p + 1):
        cols = tree_list(n - 1, cat)
        gg = {t: AD(v) for t, v in g.items()}
        for k, t in enumerate(cols):
            gg[t] = AD(ZERO, {k: ONE})
        rows = tree_list(n, cat)
        Ev = []
        for t in rows:
            E = (compose(gg, alpha, t) - compose(e, gg, t)) if form == 'd' else \
                (compose(alpha, gg, t) - compose(gg, e, t))
            if not isinstance(E, AD):
                E = AD(E, {})
            Ev.append(E)
        m, k = len(rows), len(cols)
        J = arb_mat(m, k)
        r = arb_mat(m, 1)
        for i, E in enumerate(Ev):
            r[i, 0] = mid(E.v)
            for j, v in E.g.items():
                J[i, j] = mid(v)
        JT = J.transpose()
        sol = (JT * J).solve(-(JT * r))
        for j, t in enumerate(cols):
            g[t] = mid(sol[j, 0])
        res = J * sol + r
        maxres.append(max(abs(res[i, 0]).mid() for i in range(m)) if m else 0)
    return g, maxres


def h_defect(g, p, cat):
    """max |g([v]) + g(v o .)| over 2 <= |v| <= p-2, and |g([.])|."""
    m = abs(g[graft(LEAF)]).upper()
    for n in range(2, p - 1):
        for v in tree_list(n, cat):
            m = max(m, abs(g[graft(v)] + g[add_root_leaf(v)]).upper())
    return m


class Problem:
    def __init__(self, S, fixed, inv_gamma=None):
        """fixed: dict index -> Fraction (exact). Unknowns: the other indices, in increasing order."""
        self.S = S
        self.fixed = fixed
        self.freeidx = [i for i in range(S.n_unk) if i not in fixed]
        assert len(self.freeidx) == S.n_eq, (len(self.freeidx), S.n_eq)
        self.inv_gamma = inv_gamma or inv_gamma_factory()

    def full(self, xfree):
        x = [None] * self.S.n_unk
        for i, q in self.fixed.items():
            x[i] = arb(fmpq(q.numerator, q.denominator))
        for k, i in enumerate(self.freeidx):
            x[i] = xfree[k]
        return x

    def F(self, xfree):
        return self.S.residual(self.full(xfree), ZERO, ONE, self.inv_gamma)

    def FJ(self, xfree):
        xs = [AD(v, {k: ONE}) for k, v in enumerate(xfree)]
        x = self.full(xs)
        x = [xi if isinstance(xi, AD) else AD(xi, {}) for xi in x]
        Ev = self.S.residual(x, AD(ZERO), AD(ONE), self.inv_gamma)
        n = len(xfree)
        Fv = arb_mat(n, 1)
        J = arb_mat(n, n)
        for i, E in enumerate(Ev):
            Fv[i, 0] = E.v
            for j, v in E.g.items():
                J[i, j] = v
        return Fv, J

    def newton(self, x, iters=40, tol_digits=None, log=print):
        tol = arb(10) ** (-(tol_digits or int(ctx.prec * 0.26)))
        for it in range(iters):
            Fv, J = self.FJ(x)
            nr = max(abs(Fv[i, 0]).mid() for i in range(Fv.nrows()))
            log('  newton %d: max|F| = %s' % (it, arb(nr).str(3, radius=False)))
            if arb(nr) < tol:
                return x, nr
            Jm = arb_mat([[J[i, j].mid() for j in range(J.ncols())] for i in range(J.nrows())])
            Fm = arb_mat([[Fv[i, 0].mid()] for i in range(Fv.nrows())])
            dx = Jm.solve(-Fm)
            x = [arb((x[i] + dx[i, 0]).mid()) for i in range(len(x))]
        raise RuntimeError('Newton did not converge: last max|F| = %s' % arb(nr).str(3, radius=False))

    def krawczyk(self, x0, r):
        n = len(x0)
        x0 = [arb(v.mid()) for v in x0]                     # exact points
        Fx0 = arb_mat([[v] for v in self.F(x0)])
        X = [arb(v.mid(), r) for v in x0]
        _, JX = self.FJ(X)
        _, J0 = self.FJ(x0)
        Jm = arb_mat([[J0[i, j].mid() for j in range(n)] for i in range(n)])
        Yb = Jm.inv()
        Y = arb_mat([[Yb[i, j].mid() for j in range(n)] for i in range(n)])
        I = arb_mat([[ONE if i == j else ZERO for j in range(n)] for i in range(n)])
        M = I - Y * JX
        D = arb_mat([[arb(0, r)] for _ in range(n)])
        Kmx = -(Y * Fx0) + M * D                          # K - x0
        rr = arb(r)
        inside = all(abs(Kmx[i, 0]) < rr for i in range(n))
        maxK = max(abs(Kmx[i, 0]).upper() for i in range(n))
        normM = max(sum((abs(M[i, j]).upper() for j in range(n)), arb(0)) for i in range(n))
        K = [x0[i] + Kmx[i, 0] for i in range(n)]
        return inside, K, maxK, normM, max(abs(Fx0[i, 0]).upper() for i in range(n))


def fmt(x, d=3):
    return arb(x).str(d, radius=False)
