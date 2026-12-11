"""Caterpillar characters, the Butcher-group product restricted to caterpillars, conjugates of the exact
flow, and Hankel matrices of word series.  Written 2026-12-11 for realization/effective_order/hankel/.

Conventions (same as ../trees.py and ../NOTES.md, Section 1):
- A caterpillar is stored as a canonical tuple (k_0, ..., k_m) with k_m = 0: spine vertices 0..m (0 = root),
  vertex i has k_i leaf children besides its spine child; the last spine vertex m is a leaf.  The one-vertex
  tree is (0,).  Order = (m + 1) + sum k_i.
- A word w in the letters 'A', 'C' gives the caterpillar of the column w 1 (read left to right: C adds a
  leaf at the current spine vertex, A adds a new spine vertex below it), so that b w 1 = alpha(t_w) for an RK
  method.  |t_w| = |w| + 1.  Words that differ only in the last letter give the same tree.
- Characters: dicts tuple -> value, chi(empty) = 1 implicitly.  Product "chi first, then psi":
  (chi*psi)(t) = sum over root-keeping vertex subsets R (empty and full included) of chi(t minus R) psi(R),
  chi of a forest = product.  Effective order p: alpha*beta = beta*e through order p, beta((0,)) = 0;
  so alpha = beta*e*beta^(-1) through order p.
- Arithmetic is generic: works with Fraction, mpmath mpf, or the class Mod below (integers modulo a prime).
"""
from math import comb
from functools import lru_cache
from itertools import product as iproduct
from fractions import Fraction
import random

P1 = 2**61 - 1          # primes used for ranks modulo p
P2 = 1000000007


class Mod:
    """Integer modulo a fixed prime (set Mod.P)."""
    __slots__ = ('v',)
    P = P1

    def __init__(self, v):
        if isinstance(v, Fraction):
            self.v = v.numerator % Mod.P * pow(v.denominator % Mod.P, Mod.P - 2, Mod.P) % Mod.P
        else:
            self.v = int(v) % Mod.P

    def _c(self, o):
        return o if isinstance(o, Mod) else Mod(o)

    def __add__(self, o): return Mod(self.v + self._c(o).v)
    __radd__ = __add__
    def __sub__(self, o): return Mod(self.v - self._c(o).v)
    def __rsub__(self, o): return Mod(self._c(o).v - self.v)
    def __mul__(self, o): return Mod(self.v * self._c(o).v)
    __rmul__ = __mul__
    def __neg__(self): return Mod(-self.v)
    def __eq__(self, o): return self.v == self._c(o).v
    def __hash__(self): return hash(self.v)
    def __repr__(self): return 'Mod(%d)' % self.v
    def inv(self): return Mod(pow(self.v, Mod.P - 2, Mod.P))
    def __truediv__(self, o): return self * self._c(o).inv()
    def iszero(self): return self.v == 0


# ---------------------------------------------------------------- caterpillars

def canon(ks):
    ks = list(ks)
    if ks[-1] > 0:
        ks[-1] -= 1
        ks.append(0)
    return tuple(ks)


def corder(t):
    return len(t) + sum(t)


@lru_cache(None)
def cats_of_order(n):
    """All canonical caterpillars with n vertices."""
    if n == 1:
        return [(0,)]
    out = set()
    for w in iproduct('AC', repeat=n - 1):
        out.add(word_tree(''.join(w)))
    return sorted(out)


def all_cats(p):
    return [t for n in range(1, p + 1) for t in cats_of_order(n)]


@lru_cache(None)
def word_tree(w):
    ks = [0]
    for ch in w:
        if ch == 'C':
            ks[-1] += 1
        else:
            ks.append(0)
    return canon(ks)


def words(n):
    """All words of length <= n, by length."""
    return [''.join(x) for l in range(n + 1) for x in iproduct('AC', repeat=l)]


@lru_cache(None)
def cuts(t):
    """List of (forest (tuple of canonical caterpillars), trunk (canonical or None), multiplicity),
    over all root-keeping vertex subsets R of t; trunk None means R empty (forest = (t,))."""
    m = len(t) - 1
    out = [((t,), None, 1)]
    for j in range(m + 1):              # keep spine vertices 0..j
        for ls in iproduct(*[range(t[i] + 1) for i in range(j + 1)]):
            mult = 1
            for i in range(j + 1):
                mult *= comb(t[i], ls[i])
            nleaves = sum(t[i] - ls[i] for i in range(j + 1))
            forest = [(0,)] * nleaves
            if j < m:
                forest.append(tuple(t[j + 1:]))
            out.append((tuple(sorted(forest)), canon(ls), mult))
    return out


def gamma_density(t):
    g = 1
    tail = 0
    for k in reversed(t):
        tail += 1 + k
        g *= tail
    return g


def exact(p, one=Fraction(1)):
    return {t: one * Fraction(1, gamma_density(t)) if not isinstance(one, Mod) else Mod(Fraction(1, gamma_density(t)))
            for t in all_cats(p)}


def prod_char(chi, psi, p, zero=0):
    out = {}
    for t in all_cats(p):
        s = zero
        for forest, trunk, mult in cuts(t):
            v = mult
            for u in forest:
                v = v * chi[u]
            if trunk is not None:
                v = v * psi[trunk]
            s = s + v
        out[t] = s
    return out


def inverse(chi, p, zero=0):
    """chi^(-1): (chi^(-1) * chi)(t) = 0 for every nonempty t."""
    inv = {}
    for t in all_cats(p):
        s = zero
        for forest, trunk, mult in cuts(t):
            if trunk is None:
                continue                 # this is inv(t) itself
            v = mult
            for u in forest:
                v = v * inv[u]
            v = v * chi[trunk]
            s = s + v
        inv[t] = -s
    return inv


def conjugate(beta, p, one=Fraction(1), zero=0):
    """gamma = beta * e * beta^(-1) through order p (the character of a method of effective order p with
    conjugating character beta)."""
    e = exact(p, one)
    be = prod_char(beta, e, p, zero)
    return prod_char(be, inverse(beta, p, zero), p, zero)


def random_beta(p, rng, kind='generic', field='mod', scale=None):
    """Random beta on caterpillars of order 2..p-1, beta((0,)) = 0, values 0 on order p.
    kind: 'generic'; 'H' (D(1) relations beta(Aw) = -beta(Cw), i.e. delta_beta = 0, through order p-1);
    'zero' (identity)."""
    def rnd():
        if field == 'mod':
            return Mod(rng.randrange(Mod.P))
        if field == 'frac':
            return Fraction(rng.randint(-20, 20), rng.randint(1, 20))
        raise ValueError(field)
    zero = Mod(0) if field == 'mod' else Fraction(0)
    beta = {t: zero for t in all_cats(p)}
    if kind == 'zero':
        return beta
    for n in range(2, p):
        for t in cats_of_order(n):
            beta[t] = rnd()
    if kind == 'H':
        # impose beta(t_{Aw}) + beta(t_{Cw}) = beta(.) beta(t_w) = 0 for |t_w| <= p-2: set the A-value
        for n in range(1, p - 1):
            for w in words(n - 1):
                if len(w) != n - 1:
                    continue
                beta[word_tree('A' + w)] = -beta[word_tree('C' + w)]
    return beta


# ---------------------------------------------------------------- Hankel matrices and ranks

def hankel(gam, j, k, dedup_cols=True):
    """Rows: words u, |u| <= j; columns: words v, |v| <= k (one per distinct column v 1 if dedup_cols, i.e.
    words ending in C are dropped when the same word ending in A is present); entry gam(t_{uv})."""
    rows = words(j)
    cols = [v for v in words(k) if not (dedup_cols and v.endswith('C'))]
    return [[gam[word_tree(u + v)] for v in cols] for u in rows], rows, cols


def rank_mod(M):
    """Rank of a matrix of Mod entries (Gaussian elimination)."""
    M = [[x.v for x in row] for row in M]
    P = Mod.P
    if not M:
        return 0
    nr, nc = len(M), len(M[0])
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if M[i][c] % P:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = pow(M[r][c], P - 2, P)
        for i in range(nr):
            if i != r and M[i][c] % P:
                f = M[i][c] * iv % P
                M[i] = [(a - f * b) % P for a, b in zip(M[i], M[r])]
        r += 1
        if r == nr:
            break
    return r


def rank_frac(M):
    M = [list(row) for row in M]
    if not M:
        return 0
    nr, nc = len(M), len(M[0])
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r


def profile(gam, p, rankf):
    """r(j, k) for all j, k >= 0 with j + k <= p - 1."""
    return {(j, k): rankf(hankel(gam, j, k)[0]) for j in range(p) for k in range(p - j)}


def fmt_profile(prof, p):
    lines = []
    lines.append('      k=' + ' '.join('%3d' % k for k in range(p)))
    for j in range(p):
        lines.append('j=%d    ' % j + ' '.join('%3d' % prof[(j, k)] if (j, k) in prof else '  .' for k in range(p)))
    return '\n'.join(lines)
