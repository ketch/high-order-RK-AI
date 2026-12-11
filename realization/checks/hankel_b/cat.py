"""Checker B of effective_order/hankel/NOTES.md: independent library (nothing imported from the author's code).

Caterpillar trees as words.  A word w over {A, C} acts on the vector 1 from the right (the last letter acts first):
A x = A x, C x = diag(c) x.  On trees: A t = [t] (new root above), C t = t o . (new leaf at the root).  The tree of
w1 is called t_w; t_{wA} = t_{wC}, so a caterpillar is identified with the word ending in A (or '' for the
one-vertex tree).

Rooted trees as canonically sorted nested tuples: () is the one-vertex tree, (t1, ..., tm) a root with children.
Characters are dicts tree -> value, value in any field (Fraction, Fp, mpf).
Product "chi first, then psi": (chi psi)(t) = sum over root-keeping subtrees R of t (R may be empty or all of t)
chi(forest t minus R) psi(R), psi(empty) = 1, chi(empty forest) = 1.
"""
from fractions import Fraction
import itertools, random


# ---------------------------------------------------------------- finite field
class Fp:
    __slots__ = ("v",)
    P = 2147483647

    def __init__(self, v):
        self.v = v % Fp.P

    def _c(self, o):
        return o if isinstance(o, Fp) else Fp(o)

    def __add__(self, o): return Fp(self.v + self._c(o).v)
    __radd__ = __add__
    def __sub__(self, o): return Fp(self.v - self._c(o).v)
    def __rsub__(self, o): return Fp(self._c(o).v - self.v)
    def __mul__(self, o): return Fp(self.v * self._c(o).v)
    __rmul__ = __mul__
    def __neg__(self): return Fp(-self.v)
    def inv(self):
        if self.v == 0:
            raise ZeroDivisionError("Fp inverse of 0")
        return Fp(pow(self.v, Fp.P - 2, Fp.P))
    def __truediv__(self, o): return self * self._c(o).inv()
    def __rtruediv__(self, o): return self._c(o) * self.inv()
    def __eq__(self, o): return self.v == self._c(o).v
    def __hash__(self): return hash(self.v)
    def __repr__(self): return "Fp(%d)" % self.v
    def iszero(self): return self.v == 0


# ---------------------------------------------------------------- trees and words
def canon(children):
    return tuple(sorted(children))


def word_tree(w):
    t = ()
    for ch in reversed(w):
        if ch == "A":
            t = (t,)
        elif ch == "C":
            t = canon(t + ((),))
        else:
            raise ValueError(w)
    return t


def order(t):
    return 1 + sum(order(c) for c in t)


def density(t):
    g = order(t)
    for c in t:
        g *= density(c)
    return g


def cat_words(n):
    """words of length n ending in A (n >= 1), or [''] for n = 0: one per caterpillar of order n+1"""
    if n == 0:
        return [""]
    return ["".join(x) + "A" for x in itertools.product("AC", repeat=n - 1)]


def all_words(n):
    return ["".join(x) for x in itertools.product("AC", repeat=n)]


def caterpillars(maxorder):
    """list of caterpillar trees of order 1..maxorder"""
    out = []
    for n in range(maxorder):
        out += [word_tree(w) for w in cat_words(n)]
    assert len(set(out)) == len(out)
    return out


def parse_bracket(s):
    """'[]' -> (), '[[][]]' -> ((), ())"""
    pos = 0

    def rec():
        nonlocal pos
        assert s[pos] == "["
        pos += 1
        ch = []
        while s[pos] == "[":
            ch.append(rec())
        assert s[pos] == "]"
        pos += 1
        return canon(ch)

    t = rec()
    assert pos == len(s)
    return t


# ---------------------------------------------------------------- characters
_split_cache = {}


def splits(t):
    """all (forest, R) with R a nonempty root-keeping subtree of t; forest = tuple of cut-off trees"""
    if t in _split_cache:
        return _split_cache[t]
    opts_per_child = []
    for c in t:
        opts = [((c,), None)]  # cut the child edge
        for f, r in splits(c):
            opts.append((f, r))
        opts_per_child.append(opts)
    out = []
    for combo in itertools.product(*opts_per_child):
        forest = []
        kept = []
        for f, r in combo:
            forest += list(f)
            if r is not None:
                kept.append(r)
        out.append((tuple(forest), canon(kept)))
    _split_cache[t] = out
    return out


def forest_val(chi, forest, one):
    v = one
    for s in forest:
        v = v * chi[s]
    return v


def product(chi, psi, trees, one):
    out = {}
    for t in trees:
        v = chi[t]  # R empty
        for f, r in splits(t):
            v = v + forest_val(chi, f, one) * psi[r]
        out[t] = v
    return out


def inverse(chi, trees, one):
    trees = sorted(trees, key=order)
    inv = {}
    for t in trees:
        v = chi[t]
        for f, r in splits(t):
            if r == t:
                continue
            v = v + forest_val(chi, f, one) * inv[r]
        inv[t] = -v
    return inv


def exact_flow(trees, one, T=1):
    """e_T(t) = T^|t| / density(t); T an integer"""
    return {t: (one * (T ** order(t))) / density(t) for t in trees}


def conjugate(beta, trees, one):
    """gamma = beta * e * beta^(-1)"""
    e = exact_flow(trees, one)
    bi = inverse(beta, trees, one)
    return product(product(beta, e, trees, one), bi, trees, one)


# ---------------------------------------------------------------- linear algebra mod Fp.P (ints)
def rank_mod(M, P=None):
    P = P or Fp.P
    M = [[x % P for x in row] for row in M]
    if not M or not M[0]:
        return 0
    nr, nc = len(M), len(M[0])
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
        iv = pow(M[r][c], P - 2, P)
        for i in range(nr):
            if i != r and M[i][c]:
                f = M[i][c] * iv % P
                Mi, Mr = M[i], M[r]
                M[i] = [(Mi[k] - f * Mr[k]) % P for k in range(nc)]
        r += 1
        if r == nr:
            break
    return r


def kernel_mod(M, ncols, P=None):
    """basis of the right kernel of M (list of rows, ints) mod P"""
    P = P or Fp.P
    M = [[x % P for x in row] for row in M]
    nr = len(M)
    pivcols = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, nr):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = pow(M[r][c], P - 2, P)
        M[r] = [x * iv % P for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(M[i][k] - f * M[r][k]) % P for k in range(ncols)]
        pivcols.append(c)
        r += 1
    free = [c for c in range(ncols) if c not in pivcols]
    basis = []
    for fcol in free:
        v = [0] * ncols
        v[fcol] = 1
        for i, pc in enumerate(pivcols):
            v[pc] = (-M[i][fcol]) % P
        basis.append(v)
    return basis


# ---------------------------------------------------------------- Hankel blocks
def rows_words(j):
    out = []
    for n in range(j + 1):
        out += all_words(n)
    return out


def cols_words(k):
    out = []
    for n in range(k + 1):
        out += cat_words(n)
    return out


def nA(w):
    return w.count("A")


def block(gamma_word, j, k, a=0, ap=0):
    """matrix (gamma(t_{uv})) for rows |u| <= j with #A(u) >= a, columns v (ending in A or empty),
    |v| <= k, #A(v) >= ap.  gamma_word: function word -> value"""
    R = [u for u in rows_words(j) if nA(u) >= a]
    X = [v for v in cols_words(k) if nA(v) >= ap]
    return [[gamma_word(u + v) for v in X] for u in R]


def profile(rank_fn, p):
    """r(j,k) for j + k <= p - 1"""
    return {(j, k): rank_fn(j, k, 0, 0) for j in range(p) for k in range(p - j)}


def window_bound(rank_fn, p, detail=False):
    """W = max a + a' + r_{a,a'}(j1,k) + r_{a,a'}(j,k1) - r_{a,a'}(j,k) over j+k, j1+k, j+k1 <= p-1."""
    best, arg = -1, None
    cache = {}

    def r(a, ap, j, k):
        key = (a, ap, j, k)
        if key not in cache:
            cache[key] = rank_fn(j, k, a, ap)
        return cache[key]

    for a in range(p):
        for ap in range(p):
            for j in range(p):
                for k in range(p - j):
                    rjk = r(a, ap, j, k)
                    if rjk == 0:
                        # the window argument needs a nonempty window (s - a - a' >= 1); a nonzero pairing
                        # guarantees it.  (Lemma W as stated in NOTES omits this; for a <= j, a' <= k the
                        # tall-tree entry 1/(a+a'+1)! makes rjk >= 1.)
                        continue
                    m1 = max(r(a, ap, j1, k) for j1 in range(p - k))
                    m2 = max(r(a, ap, j, k1) for k1 in range(p - j))
                    W = a + ap + m1 + m2 - rjk
                    if W > best:
                        best, arg = W, (a, ap, j, k)
    return (best, arg) if detail else best
