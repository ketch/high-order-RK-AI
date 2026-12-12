"""Checker B (seff7): own formulation of the effective-order conditions, written without the author's code.

Trees: canonical nested tuples, () = one vertex, (c1, ..., ck) = root with subtrees c_i (sorted).
Characters: alpha(t) = b^T Phi(t) (RK method), e(t) = 1/gamma(t) (exact flow), beta (unknown, beta(.) = 0).
Product (chi*psi)(t) = sum over admissible cuts of the concrete tree t (edge sets with at most one cut edge on
every root-to-leaf path, including the empty cut and the cut that removes the whole tree) of
chi(pruned forest) * psi(trunk); chi(empty forest) = psi(empty trunk) = 1.
Effective order p: (alpha*beta)(t) = (beta*e)(t) for all trees t with |t| <= p ("joint" formulation:
unknowns A, b, beta(t) for 2 <= |t| <= p-1; beta on order-p trees cancels and is set to 0).
Residual r(t) = gamma(t) * ((alpha*beta)(t) - (beta*e)(t)), solved with MINPACK Levenberg-Marquardt
(scipy least_squares method='lm') and an analytic Jacobian (forward mode for the elementary weights).
"""
import itertools
from fractions import Fraction
import numpy as np


def canon(t):
    return tuple(sorted(canon(c) for c in t))


def order(t):
    return 1 + sum(order(c) for c in t)


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def leaves(t):
    return 1 if t == () else sum(leaves(c) for c in t)


def height(t):  # number of edges on the longest root-to-leaf path
    return 0 if t == () else 1 + max(height(c) for c in t)


def is_cat(t):  # caterpillar: every vertex has at most one child that is not a leaf
    return sum(1 for c in t if c != ()) <= 1 and all(is_cat(c) for c in t)


def add_leaf(t):
    out = [canon(t + ((),))]
    for i, c in enumerate(t):
        for v in add_leaf(c):
            out.append(canon(t[:i] + (v,) + t[i + 1:]))
    return out


def trees_upto(p):
    levels = [[()]]
    for n in range(2, p + 1):
        s = set()
        for t in levels[-1]:
            s.update(add_leaf(t))
        levels.append(sorted(s))
    return levels  # levels[n-1] = trees of order n


def cuts_keep(t):
    """Admissible cuts of the concrete tree t that keep the root: list of (forest list, trunk)."""
    opts = []
    for c in t:
        oc = [([c], None)]
        oc += cuts_keep(c)
        opts.append(oc)
    res = []
    for combo in itertools.product(*opts):
        forest = []
        trunk = []
        for f, tr in combo:
            forest += f
            if tr is not None:
                trunk.append(tr)
        res.append((forest, canon(tuple(trunk))))
    return res


def cuts(t):
    """All admissible cuts, aggregated: dict (sorted forest tuple, trunk or None) -> multiplicity."""
    d = {}
    for f, tr in cuts_keep(t) + [([t], None)]:
        key = (tuple(sorted(f)), tr)
        d[key] = d.get(key, 0) + 1
    return d


def product_exact(chi, psi, t):
    """(chi*psi)(t) for dict-valued characters (empty forest/trunk -> 1)."""
    acc = 0
    for (f, tr), m in cuts(t).items():
        a = 1
        for u in f:
            a *= chi[u]
        acc += m * a * (1 if tr is None else psi[tr])
    return acc


def parse_tree(s):
    """'[]' -> (), '[[][]]' -> ((), ())."""
    pos = 0

    def rec():
        nonlocal pos
        assert s[pos] == '['
        pos += 1
        ch = []
        while s[pos] != ']':
            ch.append(rec())
        pos += 1
        return canon(tuple(ch))
    t = rec()
    assert pos == len(s)
    return t


def read_method(fn):
    A = {}; b = {}; beta = {}
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        w = line.split()
        if w[0] == 'a':
            A[(int(w[1]), int(w[2]))] = w[3]
        elif w[0] == 'b':
            b[int(w[1])] = w[2]
        elif w[0] == 'beta':
            beta[parse_tree(w[1])] = w[2]
    s = max(b)
    return s, A, b, beta


class System:
    """Joint system for (s stages, effective order p) on a cut-closed family of trees.

    fam: predicate on trees (None = all trees). fix: dict {(i, j): value} of fixed A entries (1-based).
    Parameter vector theta = [free A entries (row by row), b (s entries), beta on unknown trees]."""

    def __init__(self, s, p, fam=None, fix=None):
        self.s, self.p = s, p
        levels = trees_upto(p)
        alltrees = [t for lev in levels for t in lev]
        self.trees = alltrees
        self.idx = {t: k for k, t in enumerate(alltrees)}
        nt = len(alltrees)
        self.nt = nt
        fam = fam or (lambda t: True)
        self.eqtrees = [t for t in alltrees if fam(t)]
        # closure check: every forest tree and trunk of a family tree is in the family
        for t in self.eqtrees:
            for (f, tr) in cuts(t):
                for u in f:
                    assert fam(u), ("family not cut-closed", t, u)
                if tr is not None:
                    assert fam(tr), ("family not cut-closed", t, tr)
        self.btrees = [t for t in self.eqtrees if 2 <= order(t) <= p - 1]
        fix = fix or {}
        self.fix = dict(fix)
        self.Apos = [(i, j) for i in range(s) for j in range(i) if (i + 1, j + 1) not in fix]
        self.nA = len(self.Apos)
        self.nAb = self.nA + s
        self.nbeta = len(self.btrees)
        self.n = self.nAb + self.nbeta
        self.m = len(self.eqtrees)
        self.gam = np.array([float(gamma(t)) for t in self.eqtrees])
        self.e_ext = np.array([1.0 / gamma(t) for t in alltrees] + [1.0])
        # beta_ext index map: tree index -> parameter index (or -1 = zero), slot nt = 1
        self.bpar = {self.idx[t]: self.nAb + k for k, t in enumerate(self.btrees)}
        # children index lists for Phi recursion
        self.children = [[self.idx[c] for c in t] for t in alltrees]
        # term table
        rows, mult, F, trunk = [], [], [], []
        for r, t in enumerate(self.eqtrees):
            for (f, tr), mm in cuts(t).items():
                rows.append(r); mult.append(mm)
                F.append([self.idx[u] for u in f])
                trunk.append(nt if tr is None else self.idx[tr])
        maxF = max(len(f) for f in F)
        self.Fm = np.array([f + [nt] * (maxF - len(f)) for f in F], dtype=np.int64)
        self.rows = np.array(rows); self.mult = np.array(mult, dtype=float)
        self.trunk = np.array(trunk, dtype=np.int64)
        self.maxF = maxF

    # ---------- tableau from parameters ----------
    def tableau(self, th):
        s = self.s
        A = np.zeros((s, s))
        for k, (i, j) in enumerate(self.Apos):
            A[i, j] = th[k]
        for (i, j), v in self.fix.items():
            A[i - 1, j - 1] = v
        b = np.array(th[self.nA:self.nAb], dtype=float)
        return A, b

    def alpha(self, th, deriv=True):
        s, nt = self.s, self.nt
        A, b = self.tableau(th)
        nAb = self.nAb
        Phi = np.ones((nt, s)); APhi = np.zeros((nt, s))
        dPhi = np.zeros((nt, s, nAb)); dAPhi = np.zeros((nt, s, nAb))
        Ai = np.array([i for i, j in self.Apos], dtype=np.int64)
        Aj = np.array([j for i, j in self.Apos], dtype=np.int64)
        ar = np.arange(self.nA)
        for t in range(nt):
            ch = self.children[t]
            if ch:
                P = np.ones(s)
                for c in ch:
                    P = P * APhi[c]
                Phi[t] = P
                if deriv:
                    d = np.zeros((s, nAb))
                    for k, c in enumerate(ch):
                        others = np.ones(s)
                        for l, c2 in enumerate(ch):
                            if l != k:
                                others = others * APhi[c2]
                        d += others[:, None] * dAPhi[c]
                    dPhi[t] = d
            APhi[t] = A @ Phi[t]
            if deriv:
                dAPhi[t] = A @ dPhi[t]
                dAPhi[t][Ai, ar] += Phi[t][Aj]
        al = Phi @ b
        if not deriv:
            return al, None
        dal = np.einsum('tsk,s->tk', dPhi, b)
        dal[:, self.nA:self.nAb] += Phi
        return al, dal

    def beta_ext(self, th):
        be = np.zeros(self.nt + 1)
        be[self.nt] = 1.0
        for ti, k in self.bpar.items():
            be[ti] = th[k]
        return be

    def resid(self, th):
        al, _ = self.alpha(th, deriv=False)
        al_ext = np.concatenate([al, [1.0]])
        be = self.beta_ext(th)
        T1 = self.mult * np.prod(al_ext[self.Fm], axis=1) * be[self.trunk]
        T2 = self.mult * np.prod(be[self.Fm], axis=1) * self.e_ext[self.trunk]
        r = np.zeros(self.m)
        np.add.at(r, self.rows, T1 - T2)
        return r * self.gam

    def jac(self, th):
        al, dal = self.alpha(th, deriv=True)
        al_ext = np.concatenate([al, [1.0]])
        be = self.beta_ext(th)
        nt1 = self.nt + 1
        AF = al_ext[self.Fm]; BF = be[self.Fm]
        # leave-one-out products
        def loo(X):
            # prefix products prod_{l < k} X_l and suffix products prod_{l > k} X_l
            pre = np.cumprod(np.concatenate([np.ones((X.shape[0], 1)), X[:, :-1]], axis=1), axis=1)
            sufp = np.ones_like(X)
            for k in range(X.shape[1] - 2, -1, -1):
                sufp[:, k] = sufp[:, k + 1] * X[:, k + 1]
            return pre * sufp
        LA = loo(AF); LB = loo(BF)
        dRa = np.zeros((self.m, nt1)); dRb = np.zeros((self.m, nt1))
        mt = self.mult
        bt = be[self.trunk]; et = self.e_ext[self.trunk]
        for k in range(self.maxF):
            np.add.at(dRa, (self.rows, self.Fm[:, k]), mt * LA[:, k] * bt)
            np.add.at(dRb, (self.rows, self.Fm[:, k]), -mt * LB[:, k] * et)
        np.add.at(dRb, (self.rows, self.trunk), mt * np.prod(AF, axis=1))
        J = np.zeros((self.m, self.n))
        J[:, :self.nAb] = dRa[:, :self.nt] @ dal
        for ti, k in self.bpar.items():
            J[:, k] = dRb[:, ti]
        return J * self.gam[:, None]

    def theta_from(self, A, b, beta):
        th = np.zeros(self.n)
        for k, (i, j) in enumerate(self.Apos):
            th[k] = A[i, j]
        th[self.nA:self.nAb] = b
        for t, k in zip(self.btrees, range(self.nAb, self.n)):
            th[k] = beta.get(t, 0.0)
        return th


class Elim:
    """Full system (all trees of order <= p), beta eliminated exactly, order by order.

    Unknowns theta = [free A entries (row by row), b_2..b_s]; b_1 = 1 - sum(b_2..b_s), so alpha(.) = 1.
    At order n >= 3 the equations read E(t) = K(t) + (L_n beta_{n-1})(t), where K(t) is E(t) with beta_{n-1} = 0
    (it involves alpha and beta of orders <= n-2 only) and L_n[t, u] = (number of cuts of t with forest {.} and
    trunk u) - (number of cuts with forest {u} and trunk .), a constant integer matrix. The rows of L_n at the
    trees u o . (u with an extra leaf at the root), |u| = n-1, form a square matrix N_n; if N_n is invertible,
    beta_{n-1} = -N_n^{-1} K(rows u o .), and the residuals are gamma(t) E(t) at the other trees of order n.
    So the residual vanishes iff the method has effective order p (with beta(.) = 0)."""

    def __init__(self, s, p, fix=None):
        self.s, self.p = s, p
        levels = trees_upto(p)
        alltrees = [t for lev in levels for t in lev]
        self.trees = alltrees; self.levels = levels
        self.idx = {t: k for k, t in enumerate(alltrees)}
        nt = len(alltrees); self.nt = nt
        self.fix = dict(fix or {})
        self.Apos = [(i, j) for i in range(s) for j in range(i) if (i + 1, j + 1) not in self.fix]
        self.nA = len(self.Apos)
        self.n = self.nA + s - 1
        self.e_ext = np.array([1.0 / gamma(t) for t in alltrees] + [1.0])
        self.children = [[self.idx[c] for c in t] for t in alltrees]
        self.orders = []
        nres = 0
        for n in range(1, p + 1):
            T = levels[n - 1]
            U = levels[n - 2] if n >= 3 else []
            uidx = {u: k for k, u in enumerate(U)}
            L = np.zeros((len(T), len(U)))
            rows, mult, F, trunk = [], [], [], []
            for r, t in enumerate(T):
                for (f, tr), mm in cuts(t).items():
                    # the terms beta(t) (empty cut, alpha side; full cut, beta side) cancel; beta on order-n
                    # trees is still 0 when order n is processed, so they drop out automatically
                    if n >= 3 and tr is not None and order(tr) == n - 1:   # forest {.}, trunk of order n-1
                        L[r, uidx[tr]] += mm
                    if n >= 3 and tr is not None and order(tr) == 1 and len(f) == 1 and order(f[0]) == n - 1:
                        L[r, uidx[f[0]]] -= mm
                    rows.append(r); mult.append(mm)
                    F.append([self.idx[u] for u in f]); trunk.append(nt if tr is None else self.idx[tr])
            if n >= 3:
                R = [T.index(canon(u + ((),))) for u in U]
                assert len(set(R)) == len(R)
                Rc = [r for r in range(len(T)) if r not in R]
                N = L[R, :]
                assert np.linalg.matrix_rank(N) == len(U), ('N_n singular', n)
                Ninv = np.linalg.inv(N)
            else:
                R, Rc, Ninv = [], list(range(len(T))), None
            maxF = max(len(f) for f in F)
            Fm = np.array([f + [nt] * (maxF - len(f)) for f in F], dtype=np.int64)
            self.orders.append(dict(T=[self.idx[t] for t in T], U=[self.idx[u] for u in U], L=L, R=R, Rc=Rc,
                                    Ninv=Ninv, rows=np.array(rows), mult=np.array(mult, float), Fm=Fm,
                                    trunk=np.array(trunk, dtype=np.int64), maxF=maxF,
                                    gam=np.array([float(gamma(T[r])) for r in Rc])))
            nres += len(Rc)
        self.m = nres

    def tableau(self, th):
        s = self.s
        A = np.zeros((s, s))
        for k, (i, j) in enumerate(self.Apos):
            A[i, j] = th[k]
        for (i, j), v in self.fix.items():
            A[i - 1, j - 1] = v
        b = np.zeros(s)
        b[1:] = th[self.nA:]
        b[0] = 1.0 - b[1:].sum()
        return A, b

    def eval(self, th, deriv=True):
        s, nt, nth = self.s, self.nt, self.n
        A, b = self.tableau(th)
        Phi = np.ones((nt, s)); APhi = np.zeros((nt, s))
        dPhi = np.zeros((nt, s, nth)); dAPhi = np.zeros((nt, s, nth))
        Ai = np.array([i for i, j in self.Apos], dtype=np.int64)
        Aj = np.array([j for i, j in self.Apos], dtype=np.int64)
        ar = np.arange(self.nA)
        for t in range(nt):
            ch = self.children[t]
            if ch:
                P = np.ones(s)
                for c in ch:
                    P = P * APhi[c]
                Phi[t] = P
                if deriv:
                    d = np.zeros((s, nth))
                    for k, c in enumerate(ch):
                        others = np.ones(s)
                        for l, c2 in enumerate(ch):
                            if l != k:
                                others = others * APhi[c2]
                        d += others[:, None] * dAPhi[c]
                    dPhi[t] = d
            APhi[t] = A @ Phi[t]
            if deriv:
                dAPhi[t] = A @ dPhi[t]
                dAPhi[t][Ai, ar] += Phi[t][Aj]
        al = np.concatenate([Phi @ b, [1.0]])
        dal = np.zeros((nt + 1, nth))
        if deriv:
            dal[:nt] = np.einsum('tsk,s->tk', dPhi, b)
            # b_j (j >= 2) free, b_1 = 1 - sum: d alpha / d b_j = Phi_j - Phi_1
            dal[:nt, self.nA:] += Phi[:, 1:] - Phi[:, [0]]
        be = np.zeros(nt + 1); be[nt] = 1.0
        dbe = np.zeros((nt + 1, nth))
        res = np.zeros(self.m); J = np.zeros((self.m, nth)); off = 0
        for O in self.orders:
            Fm = O['Fm']; mt = O['mult']; tr = O['trunk']; nT = len(O['T'])
            AF = al[Fm]; BF = be[Fm]
            T1 = mt * np.prod(AF, axis=1) * be[tr]
            T2 = mt * np.prod(BF, axis=1) * self.e_ext[tr]
            K = np.zeros(nT); np.add.at(K, O['rows'], T1 - T2)
            if deriv:
                pre = lambda X: np.cumprod(np.concatenate([np.ones((X.shape[0], 1)), X[:, :-1]], axis=1), axis=1)
                def loo(X):
                    suf = np.ones_like(X)
                    for k in range(X.shape[1] - 2, -1, -1):
                        suf[:, k] = suf[:, k + 1] * X[:, k + 1]
                    return pre(X) * suf
                LA = loo(AF); LB = loo(BF)
                dT = (mt * np.prod(AF, axis=1))[:, None] * dbe[tr]
                for k in range(O['maxF']):
                    dT += (mt * LA[:, k] * be[tr])[:, None] * dal[Fm[:, k]]
                    dT -= (mt * LB[:, k] * self.e_ext[tr])[:, None] * dbe[Fm[:, k]]
                dK = np.zeros((nT, nth)); np.add.at(dK, O['rows'], dT)
            if O['Ninv'] is not None:
                bn = -O['Ninv'] @ K[O['R']]
                be[O['U']] = bn
                if deriv:
                    dbn = -O['Ninv'] @ dK[O['R']]
                    dbe[O['U']] = dbn
                E = K[O['Rc']] + O['L'][O['Rc'], :] @ bn
                if deriv:
                    dE = dK[O['Rc']] + O['L'][O['Rc'], :] @ dbn
            else:
                E = K[O['Rc']]
                if deriv:
                    dE = dK[O['Rc']]
            k = len(O['Rc'])
            res[off:off + k] = O['gam'] * E
            if deriv:
                J[off:off + k] = O['gam'][:, None] * dE
            off += k
        self._beta = be[:nt].copy()
        return res, (J if deriv else None)

    def resid(self, th):
        return self.eval(th, deriv=False)[0]

    def jac(self, th):
        return self.eval(th, deriv=True)[1]
