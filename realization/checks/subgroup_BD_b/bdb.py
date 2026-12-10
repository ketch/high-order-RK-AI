"""Independent library (checker b) for the D(1..n) subgroup check.

Written from Butcher (2016), Subsection 383, without reading the author's scripts.

Trees: a tree is the sorted tuple of its children; LEAF = () is the one-vertex tree.
Characters: dicts tree -> ring element, with the empty tree implicit (value 1).
Product (Butcher 2016, (383d)/(383e)): (a b)(t) = a(t) + sum_R a(t \\ R) b(R), R over the
nonempty root-keeping subtrees of t (vertex subsets, with multiplicity), t \\ R the cut forest.
"""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
import itertools, random

LEAF = ()


def canon(children):
    return tuple(sorted(children))


def order(t):
    return 1 + sum(order(c) for c in t)


@lru_cache(maxsize=None)
def trees_of_order(m):
    if m == 1:
        return (LEAF,)
    out = set()
    for t in trees_of_order(m - 1):
        for w in add_leaf_everywhere(t):
            out.add(w)
    return tuple(sorted(out, key=lambda x: (repr(x))))


def add_leaf_everywhere(t):
    """List (with multiplicity over vertices of t) of trees t + one leaf."""
    res = [canon(t + (LEAF,))]
    for i, c in enumerate(t):
        for w in add_leaf_everywhere(c):
            res.append(canon(t[:i] + (w,) + t[i + 1:]))
    return res


def all_trees(N):
    return [t for m in range(1, N + 1) for t in trees_of_order(m)]


@lru_cache(maxsize=None)
def rk_subtrees(t):
    """Counter {(R, forest): multiplicity} over nonempty root-keeping vertex subsets R of t.
    forest is a sorted tuple of the cut-off trees."""
    # options per child: cut (None) or keep with a subtree of the child
    opts = []
    for c in t:
        o = [(None, (c,), 1)]
        for (R, Fo), m in rk_subtrees(c).items():
            o.append((R, Fo, m))
        opts.append(o)
    res = Counter()
    for combo in itertools.product(*opts):
        kept = [x[0] for x in combo if x[0] is not None]
        forest = []
        mult = 1
        for x in combo:
            forest.extend(x[1])
            mult *= x[2]
        res[(canon(kept), tuple(sorted(forest)))] += mult
    return res


def fval(chi, forest):
    p = 1
    for f in forest:
        p = p * chi[f]
    return p


def product(a, b, N):
    out = {}
    for t in all_trees(N):
        s = a[t]
        for (R, Fo), m in rk_subtrees(t).items():
            s = s + m * fval(a, Fo) * b[R]
        out[t] = s
    return out


def inverse(a, N):
    """Right inverse b with (a b)(t) = 0 for all t (= two-sided inverse)."""
    b = {}
    for t in all_trees(N):
        s = a[t]
        for (R, Fo), m in rk_subtrees(t).items():
            if R == t:
                continue
            s = s + m * fval(a, Fo) * b[R]
        b[t] = -s
    return b


def identity(N):
    return {t: F(0) for t in all_trees(N)}


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def exact(T, N):
    return {t: F(T) ** order(t) / gamma(t) for t in all_trees(N)}


def rk_weights(A, b, N):
    s = len(b)
    phi = {}

    def Phi(t):
        if t in phi:
            return phi[t]
        v = [F(1)] * s
        for c in t:
            pc = Phi(c)
            Apc = [sum(A[i][j] * pc[j] for j in range(s)) for i in range(s)]
            v = [v[i] * Apc[i] for i in range(s)]
        phi[t] = v
        return v

    return {t: sum(b[i] * Phi(t)[i] for i in range(s)) for t in all_trees(N)}, Phi


def compose_tableaux(A1, b1, A2, b2):
    s1, s2 = len(b1), len(b2)
    A = [[F(0)] * (s1 + s2) for _ in range(s1 + s2)]
    for i in range(s1):
        for j in range(s1):
            A[i][j] = A1[i][j]
    for i in range(s2):
        for j in range(s1):
            A[s1 + i][j] = b1[j]
        for j in range(s2):
            A[s1 + i][s1 + j] = A2[i][j]
    return A, list(b1) + list(b2)


# ----- the relations -----

def bushy_with(v, k):
    """[v, .^(k-1)]: new root with children v and k-1 leaves."""
    return canon((v,) + (LEAF,) * (k - 1))


def graft_leaves(v, k):
    """v o .^k: v with k new leaves at its root."""
    return canon(v + (LEAF,) * k)


def Dk(chi, k, v):
    if k == 0:
        return 0
    return k * chi[bushy_with(v, k)] + chi[graft_leaves(v, k)] - chi[LEAF] ** k * chi[v]


def relations(n, M):
    """(k, v) with |v| + k = M, 1 <= k <= n."""
    return [(k, v) for k in range(1, min(n, M - 1) + 1) for v in trees_of_order(M - k)]


def defects(chi, n, N, minv=1):
    """dict (k,v) -> D^k_chi(v) for all relations of order <= N (with |v| >= minv)."""
    out = {}
    for M in range(2, N + 1):
        for (k, v) in relations(n, M):
            if order(v) >= minv:
                out[(k, v)] = Dk(chi, k, v)
    return out


# ----- exact linear algebra -----

def rref_solve_random(rows, rhs, ncols, rng, lo=-3, hi=3):
    """Solve rows x = rhs (Fractions) with random integer-ish values for free variables.
    Returns (x, rank). Raises if inconsistent."""
    M = [list(r) + [c] for r, c in zip(rows, rhs)]
    piv = []
    r = 0
    for col in range(ncols):
        p = None
        for i in range(r, len(M)):
            if M[i][col] != 0:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][col]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col] != 0:
                f = M[i][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(col)
        r += 1
    for i in range(r, len(M)):
        if M[i][ncols] != 0:
            raise ValueError("inconsistent system")
    x = [None] * ncols
    free = [c for c in range(ncols) if c not in piv]
    for c in free:
        x[c] = F(rng.randint(lo, hi), rng.randint(1, 4))
    for i, col in enumerate(piv):
        s = M[i][ncols]
        for c in free:
            s -= M[i][c] * x[c]
        x[col] = s
    return x, r


def rank(rows, ncols):
    M = [list(r) for r in rows]
    r = 0
    for col in range(ncols):
        p = None
        for i in range(r, len(M)):
            if M[i][col] != 0:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][col]
        M[r] = [x / pv for x in M[r]]
        for i in range(r + 1, len(M)):
            if M[i][col] != 0:
                f = M[i][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r


def kernel_basis(rows, ncols):
    """Basis of {x : rows x = 0} over Q."""
    M = [list(r) for r in rows]
    piv = []
    r = 0
    for col in range(ncols):
        p = None
        for i in range(r, len(M)):
            if M[i][col] != 0:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][col]
        M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col] != 0:
                f = M[i][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(col)
        r += 1
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for fc in free:
        x = [F(0)] * ncols
        x[fc] = F(1)
        for i, col in enumerate(piv):
            x[col] = -M[i][fc]
        basis.append(x)
    return basis


def linear_part(n, M):
    """Matrix of x -> (k x([v,.^(k-1)]) + x(v o .^k))_{(k,v)} on order-M trees."""
    cols = list(trees_of_order(M))
    idx = {t: i for i, t in enumerate(cols)}
    rows = []
    rels = relations(n, M)
    for (k, v) in rels:
        row = [F(0)] * len(cols)
        row[idx[bushy_with(v, k)]] += k
        row[idx[graft_leaves(v, k)]] += 1
        rows.append(row)
    return rows, rels, cols


def random_Sn(n, N, T, rng, lo=-3, hi=3):
    """Random element of S_n truncated at order N with chi(.) = T (exact rationals)."""
    chi = {LEAF: F(T)}
    for M in range(2, N + 1):
        rows, rels, cols = linear_part(n, M)
        rhs = [F(T) ** k * chi[v] for (k, v) in rels]
        x, r = rref_solve_random(rows, rhs, len(cols), rng, lo, hi)
        for t, val in zip(cols, x):
            chi[t] = val
    return chi


def random_char(N, rng, T=None, lo=-3, hi=3):
    chi = {t: F(rng.randint(lo, hi), rng.randint(1, 4)) for t in all_trees(N)}
    if T is not None:
        chi[LEAF] = F(T)
    return chi


class Dual:
    """a + b eps, eps^2 = 0, over Fractions (exact derivatives)."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = F(a); self.b = F(b)

    def _c(self, o):
        return o if isinstance(o, Dual) else Dual(o, 0)

    def __add__(self, o):
        o = self._c(o); return Dual(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __sub__(self, o):
        o = self._c(o); return Dual(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        o = self._c(o); return Dual(o.a - self.a, o.b - self.b)

    def __mul__(self, o):
        o = self._c(o); return Dual(self.a * o.a, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def __neg__(self):
        return Dual(-self.a, -self.b)

    def __pow__(self, k):
        r = Dual(1, 0)
        for _ in range(k):
            r = r * self
        return r

    def __repr__(self):
        return f"({self.a}+{self.b}e)"
