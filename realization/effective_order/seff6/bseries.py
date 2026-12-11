"""Rooted trees, characters (B-series coefficients), their product, and effective-order residuals.

Written from scratch for seff6/ (nothing imported from ../ or ../../checks/ except the ball library, which is
used only by the callers).  All functions are generic in the number type: Fraction, sympy expressions, or
ballc balls work.

Conventions.
- A tree is a sorted tuple of its child subtrees; the one-vertex tree is ().  |t| = number of vertices.
- B-series: B(a, y) = y + sum_t h^|t| a(t) F(t)(y) / sigma(t), a(empty) = 1.
  An RK method (A, b) has a(t) = b . Phi(t), Phi(()) = 1, Phi((t1..tk)) = prod_i (A Phi(ti)) componentwise.
  Exact flow over time theta: e_theta(t) = theta^|t| / gamma(t).
- Product "a first, then b":  B(b, B(a, y)) = B(prod(a, b), y), where
      prod(a, b)(t) = sum over vertex sets S of t that contain the root and are closed under taking parents
                      (S empty allowed) of  b(t|S) * prod over the components C of t minus S of a(C),
  with b(empty) = a(empty) = 1.  Checked against the concatenation of RK tableaux in test_bseries.py.
- Effective order (Butcher and Sanz-Serna 1996, eqs. (8), (14)): a method with character c has effective order
  >= p if there is a character d (the processor) with B(c, B(d, y)) = B(d, B(e, y)) + O(h^(p+1)), i.e.
      E(t) := prod(d, c)(t) - prod(e, d)(t) = 0 for all t with |t| <= p   (e = e_1).
"""
from fractions import Fraction
from functools import lru_cache
from math import factorial

LEAF = ()

def canon(children):
    return tuple(sorted(children))

@lru_cache(maxsize=None)
def trees_of_order(n):
    """all trees with n vertices (canonical, no duplicates)"""
    if n == 1:
        return [LEAF]
    out = set()
    # children form a multiset of trees with total order n-1; build by partitions of n-1
    def rec(rem, maxkey, acc):
        if rem == 0:
            out.add(canon(acc)); return
        for m in range(1, rem+1):
            for t in trees_of_order(m):
                key = (m, t)
                if maxkey is None or key <= maxkey:
                    rec(rem-m, key, acc+[t])
    rec(n-1, None, [])
    return sorted(out, key=lambda t: (repr(t)))

def order(t):
    return 1 + sum(order(c) for c in t)

def all_trees(p):
    return [t for n in range(1, p+1) for t in trees_of_order(n)]

def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g

def graft_leaf(v):
    """v o . : v with a new leaf at its root"""
    return canon(list(v) + [LEAF])

def bracket(v):
    """[v] : new root with the single child v"""
    return (v,)

def is_caterpillar(t):
    """every vertex has at most one child that is not a leaf"""
    return sum(1 for c in t if c != LEAF) <= 1 and all(is_caterpillar(c) for c in t)

def show(t):
    return '.' if t == LEAF else '[' + ','.join(show(c) for c in t) + ']'

# ---------- labeled form and cuts ----------
@lru_cache(maxsize=None)
def labeled(t):
    """parent array (vertex 0 = root, parent[0] = -1) and children lists"""
    parent = []
    def rec(u, p):
        i = len(parent); parent.append(p)
        for c in u:
            rec(c, i)
        return i
    rec(t, -1)
    n = len(parent); ch = [[] for _ in range(n)]
    for i, p in enumerate(parent):
        if p >= 0:
            ch[p].append(i)
    return tuple(parent), tuple(tuple(c) for c in ch)

def _subtree(ch, i, allowed=None):
    """canonical tree of vertex i and its descendants (restricted to 'allowed' if given)"""
    return canon([_subtree(ch, j, allowed) for j in ch[i] if allowed is None or j in allowed])

@lru_cache(maxsize=None)
def cuts(t):
    """list of (trunk, forest) over all vertex sets S that contain the root and are closed under taking parents,
    plus S empty (trunk None, forest (t,)).  trunk = t restricted to S; forest = the subtrees hanging off S."""
    parent, ch = labeled(t); n = len(parent)
    sets = []
    def rec(v, S):                       # vertices in preorder, so parent[v] < v
        if v == n:
            sets.append(S); return
        if parent[v] in S:
            rec(v+1, S | {v})
        rec(v+1, S)
    rec(1, frozenset([0]))
    res = [(None, (t,))]
    for S in sets:
        forest = tuple(_subtree(ch, j) for j in range(1, n) if j not in S and parent[j] in S)
        res.append((_subtree(ch, 0, S), forest))
    return res

def product(a, b, t, one=1):
    """(a first, then b)(t); a, b: dicts or callables on trees"""
    A = a if callable(a) else a.__getitem__
    B = b if callable(b) else b.__getitem__
    s = None
    for trunk, forest in cuts(t):
        term = one if trunk is None else B(trunk)
        for f in forest:
            term = term * A(f)
        s = term if s is None else s + term
    return s

# ---------- characters ----------
def rk_character(A, b, p, zero=0, one=1):
    """dict t -> b . Phi(t) for |t| <= p; A: dict (i, j) -> a_ij for i > j (stages 1..s, explicit), b: list"""
    s = len(b); Phi = {}
    def phi(t):
        if t in Phi: return Phi[t]
        v = [one]*s
        for c in t:
            pc = phi(c)
            w = [zero]*s
            for (i, j), x in A.items():
                w[i-1] = w[i-1] + x*pc[j-1]
            v = [x*y for x, y in zip(v, w)]
        Phi[t] = v; return v
    out = {}
    for t in all_trees(p):
        ph = phi(t); acc = zero
        for i in range(s):
            acc = acc + b[i]*ph[i]
        out[t] = acc
    return out

def exact_flow(p, theta=Fraction(1)):
    return {t: theta**order(t) / gamma(t) for t in all_trees(p)}

def eff_residual(c, d, p, trees=None, one=1):
    """E(t) = (d first, then c)(t) - (e first, then d)(t), for t in trees (default all |t| <= p)"""
    e = exact_flow(p)
    T = trees if trees is not None else all_trees(p)
    return {t: product(d, c, t, one) - product(e, d, t, one) for t in T}

def h_extend(dfree, p, zero=0):
    """character d through order p in H with d(.) = 0: d([v]) = -d(v o .); d given on the trees of order
    3..p with root degree >= 2 by dfree (missing entries = zero), d([.]) = 0."""
    d = {LEAF: zero}
    for n in range(2, p+1):
        for t in sorted(trees_of_order(n), key=lambda t: len(t) == 1):    # root degree >= 2 first
            if len(t) == 1:          # t = [v]
                v = t[0]
                d[t] = zero if v == LEAF else -d[graft_leaf(v)]
            else:
                d[t] = dfree.get(t, zero)
    return d

def free_trees(p, caterpillar=False):
    """trees of order 3..p with root degree >= 2 (the free coordinates of d in H)"""
    return [t for n in range(3, p+1) for t in trees_of_order(n) if len(t) >= 2 and (not caterpillar or is_caterpillar(t))]

def kept_trees(p, caterpillar=False):
    """the effective-order equations kept in the square system: . and the trees of order 3..p with root degree >= 2"""
    return [LEAF] + free_trees(p, caterpillar)

def read_method(path):
    """(A, b) as decimal strings from a file with lines 'a i j value' and 'b i value'"""
    a, b = {}, {}
    for line in open(path):
        w = line.split()
        if not w or w[0].startswith('#'): continue
        if w[0] == 'a': a[(int(w[1]), int(w[2]))] = w[3]
        elif w[0] == 'b': b[int(w[1])] = w[2]
    s = max(b)
    return s, a, b
