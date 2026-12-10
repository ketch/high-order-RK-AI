"""Checker b: own implementation of trees, Butcher-group composition and the
effective-order test (written before reading the author's scripts).

Trees: a tree is the sorted tuple of its children; the one-vertex tree is ().
Composition convention (as in NOTES Section 1): (chi*psi)(t) = chi(t) + sum over
root-keeping admissible cuts c of t of chi(P_c) psi(R_c), chi of a forest = product,
chi(empty forest) = 1. "chi first, then psi".
Effective order p: there is beta with (alpha*beta)(t) = (beta*e)(t) for |t| <= p.
"""
from functools import lru_cache
from itertools import product
import mpmath as mp


def canon(children):
    return tuple(sorted(children))


def order(t):
    return 1 + sum(order(c) for c in t)


@lru_cache(maxsize=None)
def trees_of_order(n):
    if n == 1:
        return [()]
    out = set()
    for t in trees_of_order(n - 1):
        out.update(add_leaf_everywhere(t))
    return sorted(out, key=lambda t: (repr(t)))


def add_leaf_everywhere(t):
    res = [canon(t + ((),))]  # leaf at the root
    for i, c in enumerate(t):
        for c2 in add_leaf_everywhere(c):
            res.append(canon(t[:i] + (c2,) + t[i + 1:]))
    return res


def all_trees(nmax):
    out = []
    for n in range(1, nmax + 1):
        out += trees_of_order(n)
    return out


@lru_cache(maxsize=None)
def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def root_degree(t):
    return len(t)


def is_caterpillar(t):
    """every vertex has at most one non-leaf child"""
    nonleaf = [c for c in t if c != ()]
    if len(nonleaf) > 1:
        return False
    return all(is_caterpillar(c) for c in nonleaf)


@lru_cache(maxsize=None)
def cuts(t):
    """root-keeping admissible cuts of t: tuple of (forest, trunk), forest a sorted tuple
    of trees.  Includes the empty cut (forest (), trunk t)."""
    per_child = []
    for c in t:
        opts = [((c,), None)]  # cut the edge to c: whole subtree c goes to the forest
        for (P, R) in cuts(c):
            opts.append((P, R))  # keep the edge; R = trunk of c
        per_child.append(opts)
    out = []
    for combo in product(*per_child):
        forest = []
        trunk_children = []
        for (P, R) in combo:
            forest += list(P)
            if R is not None:
                trunk_children.append(R)
        out.append((tuple(sorted(forest)), canon(trunk_children)))
    return tuple(out)


def forest_val(chi, P):
    v = mp.mpf(1)
    for u in P:
        v *= chi[u]
    return v


def compose_at(chi, psi, t):
    s = chi[t]
    for (P, R) in cuts(t):
        s += forest_val(chi, P) * psi[R]
    return s


def compose(chi, psi, nmax):
    return {t: compose_at(chi, psi, t) for t in all_trees(nmax)}


def exact(nmax, theta=1):
    return {t: mp.mpf(theta) ** order(t) / gamma(t) for t in all_trees(nmax)}


def rk_char(A, b, nmax, tree_list=None):
    s = len(b)
    Phi = {}
    tl = tree_list if tree_list is not None else all_trees(nmax)
    # need subtrees too: compute recursively with memo
    def phi(t):
        if t in Phi:
            return Phi[t]
        v = [mp.mpf(1)] * s
        for c in t:
            pc = phi(c)
            Apc = [mp.fsum(A[i][j] * pc[j] for j in range(s)) for i in range(s)]
            v = [v[i] * Apc[i] for i in range(s)]
        Phi[t] = v
        return v
    return {t: mp.fsum(b[i] * phi(t)[i] for i in range(s)) for t in tl}


def L_matrix(n, cat=False):
    """coefficient of beta(u), |u| = n-1, in (alpha*beta)(t) - (beta*e)(t), |t| = n,
    derived from the cut enumeration with alpha(.) = 1, e(.) = 1, beta(.) = 0."""
    rows = [t for t in trees_of_order(n) if (not cat or is_caterpillar(t))]
    cols = [u for u in trees_of_order(n - 1) if (not cat or is_caterpillar(u))]
    ci = {u: k for k, u in enumerate(cols)}
    M = [[0] * len(cols) for _ in rows]
    for r, t in enumerate(rows):
        for (P, R) in cuts(t):
            # alpha*beta: alpha(P) beta(R); linear in beta(u) for |R| = n-1, P = (leaf,)
            if order(R) == n - 1 and P == ((),):
                M[r][ci[R]] += 1
            # beta*e: beta(P) e(R); linear term in beta(u), |u| = n-1: P = (u,), R = root
            if len(P) == 1 and order(P[0]) == n - 1 and R == ():
                M[r][ci[P[0]]] -= 1
    return rows, cols, M


def rank_mod(M, p):
    M = [[x % p for x in row] for row in M]
    nr, nc = len(M), len(M[0]) if M else 0
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [x * inv % p for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r


def graft_leaf_root(u):
    return canon(u + ((),))


_tri_cache = {}


def triangular_plan(n, cat=False):
    """Square subsystem: rows u o leaf (leaf grafted at the root) for the unknowns u of
    order n-1, columns ordered by decreasing root degree.  Asserts that it is triangular
    with nonzero diagonal (the claim in the proof of Theorem 3, here for L_n)."""
    key = (n, cat)
    if key in _tri_cache:
        return _tri_cache[key]
    rows, cols, M = L_matrix(n, cat)
    ri = {t: k for k, t in enumerate(rows)}
    order_cols = sorted(cols, key=lambda u: (-root_degree(u), repr(u)))
    ci = {u: k for k, u in enumerate(cols)}
    plan = []
    for k, u in enumerate(order_cols):
        t = graft_leaf_root(u)
        row = M[ri[t]]
        diag = row[ci[u]]
        assert diag != 0, ("zero diagonal", n, u)
        others = []
        for w in cols:
            if w != u and row[ci[w]] != 0:
                assert root_degree(w) > root_degree(u), ("not triangular", n, u, w)
                others.append((w, row[ci[w]]))
        plan.append((u, t, diag, others))
    _tri_cache[key] = (rows, cols, M, plan)
    return _tri_cache[key]


def eff_residuals(alpha, pmax, cat=False):
    """Solve for beta order by order (beta(.) = 0); return (beta, res) where res[n] =
    list of (t, F(t)) for |t| = n, F = (alpha*beta)(t) - (beta*e)(t), n = 1..pmax.
    beta on order n-1 is fixed by the triangular square subsystem of the order-n rows
    (unique, since that subsystem is nonsingular); the remaining rows give the residual."""
    keep = (lambda t: is_caterpillar(t)) if cat else (lambda t: True)
    e = exact(pmax)
    beta = {t: mp.mpf(0) for t in all_trees(pmax)}
    res = {}

    def F(t):
        ab = compose_at(alpha, beta, t)
        be = compose_at(beta, e, t)
        return ab - be

    res[1] = [((), F(()))]
    if pmax >= 2:
        res[2] = [(((),), F(((),)))]
    for n in range(3, pmax + 1):
        rows, cols, M, plan = triangular_plan(n, cat)
        # beta on order n-1 currently 0: residual g(t) = F(t) with those zeros
        g = {t: F(t) for t in rows}
        # solve rows u o leaf: g(t) + sum_w M[t][w] beta(w) = 0
        for (u, t, diag, others) in plan:
            acc = g[t]
            for (w, m) in others:
                acc += m * beta[w]
            beta[u] = -acc / diag
        res[n] = [(t, F(t)) for t in trees_of_order(n) if keep(t)]
    return beta, res


def read_method(path, dps):
    A = {}
    b = {}
    betaf = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            if parts[0] == 'a':
                A[(int(parts[1]), int(parts[2]))] = mp.mpf(parts[3])
            elif parts[0] == 'b':
                b[int(parts[1])] = mp.mpf(parts[2])
            elif parts[0] == 'beta':
                betaf[parts[1]] = mp.mpf(parts[2])
            else:
                raise ValueError("unknown line: " + line)
    s = max(b)
    assert sorted(b) == list(range(1, s + 1))
    for (i, j) in A:
        assert 1 <= j < i <= s, (i, j)
    Am = [[A.get((i, j), mp.mpf(0)) for j in range(1, s + 1)] for i in range(1, s + 1)]
    bv = [b[i] for i in range(1, s + 1)]
    return Am, bv, betaf


def parse_tree(sx):
    """'[[][]]' -> tree tuple; '[]' is the one-vertex tree."""
    pos = 0

    def rec():
        nonlocal pos
        assert sx[pos] == '['
        pos += 1
        ch = []
        while sx[pos] != ']':
            ch.append(rec())
        pos += 1
        return canon(ch)
    t = rec()
    assert pos == len(sx)
    return t
