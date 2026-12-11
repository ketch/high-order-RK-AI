# Checker B for realization/effective_order/seff6 (2026-12-11).
# Own code: rooted trees, admissible cuts, the composition of characters, RK elementary weights,
# a forward-mode differentiation type. Shares no code with seff6/bseries.py, cert.py or ballc.py.
#
# Trees: canonical nested tuples; a tree is the sorted tuple of its children; the one-vertex tree is ().
# Characters: dicts tree -> number (any type with +, -, *).
# Composition "x first, then y":  (x*y)(t) = x(t) + sum over cuts (T, F) of t of y(T) prod_{f in F} x(f),
# where T is a nonempty parent-closed vertex set containing the root (as a tree) and F the forest hanging off it.
# (Butcher and Sanz-Serna 1996, eq. (13): their (cd) = "d first, then c" = d*c here.)

from functools import lru_cache

LEAF = ()


def canon(children):
    return tuple(sorted(children))


def order(t):
    return 1 + sum(order(c) for c in t)


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def add_leaf_everywhere(t):
    """All trees obtained from t by attaching one new leaf at some vertex."""
    out = {canon(t + (LEAF,))}
    for i, c in enumerate(t):
        for c2 in add_leaf_everywhere(c):
            out.add(canon(t[:i] + (c2,) + t[i + 1:]))
    return out


@lru_cache(None)
def trees_of_order(n):
    if n == 1:
        return (LEAF,)
    s = set()
    for t in trees_of_order(n - 1):
        s |= add_leaf_everywhere(t)
    return tuple(sorted(s))


def is_caterpillar(t):
    nonleaf = [c for c in t if c != LEAF]
    return len(nonleaf) <= 1 and all(is_caterpillar(c) for c in nonleaf)


def trees_upto(n, cat=False):
    out = []
    for k in range(1, n + 1):
        out += [t for t in trees_of_order(k) if (not cat or is_caterpillar(t))]
    return out


@lru_cache(None)
def cuts(t):
    """List of (trunk, forest) with trunk a nonempty parent-closed subtree containing the root of t."""
    res = [((), ())]  # partial: (list of trunk children, forest)
    for c in t:
        new = []
        opts = [(None, (c,))] + [(T, F) for (T, F) in cuts(c)]
        for (tc, fo) in res:
            for (T, F) in opts:
                if T is None:
                    new.append((tc, fo + F))
                else:
                    new.append((tc + (T,), fo + F))
        res = new
    return tuple((canon(tc), fo) for (tc, fo) in res)


def compose(x, y, t, one=1):
    """(x*y)(t), x first then y."""
    val = x[t]
    for (T, F) in cuts(t):
        term = y[T]
        for f in F:
            term = term * x[f]
        val = val + term
    return val


def graft(v):          # [v]
    return (v,)


def add_root_leaf(v):  # v o leaf
    return canon(v + (LEAF,))


def root_degree(t):
    return len(t)


def tree_str(t):
    if t == LEAF:
        return '.'
    return '[' + ','.join(tree_str(c) for c in t) + ']'


def parse_tree(s):
    """Parse the author's notation: '.' = one vertex, '[x,y,...]' = root with children x, y, ..."""
    pos = 0

    def p():
        nonlocal pos
        if s[pos] == '.':
            pos += 1
            return LEAF
        assert s[pos] == '['
        pos += 1
        ch = [p()]
        while s[pos] == ',':
            pos += 1
            ch.append(p())
        assert s[pos] == ']'
        pos += 1
        return canon(ch)
    t = p()
    assert pos == len(s), s
    return t


def parse_bracket_tree(s):
    """Parse the method-file notation: '[]' = one vertex, '[[][]]' = root with two leaves."""
    pos = 0

    def p():
        nonlocal pos
        assert s[pos] == '['
        pos += 1
        ch = []
        while s[pos] == '[':
            ch.append(p())
        assert s[pos] == ']'
        pos += 1
        return canon(ch)
    t = p()
    assert pos == len(s), s
    return t


def rk_character(A, b, trees, zero, one):
    """alpha(t) = b . Phi(t); A[i][j] defined for j < i (explicit), lists of numbers."""
    s = len(b)
    phi = {}

    def Phi(t):
        if t in phi:
            return phi[t]
        v = [one] * s
        for c in t:
            pc = Phi(c)
            Apc = [zero] * s
            for i in range(s):
                acc = zero
                for j in range(i):
                    acc = acc + A[i][j] * pc[j]
                Apc[i] = acc
            v = [v[i] * Apc[i] for i in range(s)]
        phi[t] = v
        return v
    out = {}
    for t in trees:
        p = Phi(t)
        acc = zero
        for i in range(s):
            acc = acc + b[i] * p[i]
        out[t] = acc
    return out


class AD:
    """Forward-mode differentiation: value and sparse gradient {index: number}."""
    __slots__ = ('v', 'g')

    def __init__(self, v, g=None):
        self.v = v
        self.g = g if g is not None else {}

    def __add__(self, o):
        if isinstance(o, AD):
            g = dict(self.g)
            for k, x in o.g.items():
                g[k] = g[k] + x if k in g else x
            return AD(self.v + o.v, g)
        return AD(self.v + o, self.g)
    __radd__ = __add__

    def __neg__(self):
        return AD(-self.v, {k: -x for k, x in self.g.items()})

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, AD):
            g = {k: x * o.v for k, x in self.g.items()}
            for k, x in o.g.items():
                y = x * self.v
                g[k] = g[k] + y if k in g else y
            return AD(self.v * o.v, g)
        return AD(self.v * o, {k: x * o for k, x in self.g.items()})
    __rmul__ = __mul__
