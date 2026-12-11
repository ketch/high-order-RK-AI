"""Checker B library: rooted trees, forests, forest stage vectors, words, and
high-precision linear algebra helpers.  Written from the statements of
realization/real_certificates/NOTES.md, without reading the author's code.

Conventions
- A tree is represented by the sorted tuple of its child trees; the leaf is ().
  So the tree [phi] and the forest phi have the same representation.
- u(tau) = A v(children(tau)),  v(phi) = componentwise product of u(tau) over
  the trees of phi,  v(()) = 1.
- |phi| = number of vertices, gamma(phi) = product of the densities.
- The polynomial of v(phi) is t^|phi| / gamma(phi).
- A word w = L1 L2 ... Ln (letters 'A', 'C'): column w1 = L1(L2(...(Ln 1))),
  row bw = b^T L1 L2 ... Ln.
"""
import sys
from fractions import Fraction
from functools import lru_cache
import mpmath as mp


# ----------------------------------------------------------------------------
# tableau input
# ----------------------------------------------------------------------------
def read_tableau(fname, exact=False):
    A, b, s = {}, {}, 0
    with open(fname) as f:
        for line in f:
            t = line.strip()
            if not t or t.startswith('#'):
                continue
            p = t.split()
            if p[0] == 'a' and len(p) == 4:
                i, j = int(p[1]), int(p[2])
                A[(i, j)] = p[3]
                s = max(s, i, j)
            elif p[0] == 'b' and len(p) == 3:
                i = int(p[1])
                b[i] = p[2]
                s = max(s, i)
            else:
                raise ValueError('unrecognized line in %s: %r' % (fname, t[:80]))
    conv = Fraction if exact else mp.mpf
    zero = conv(0)
    Am = [[zero] * s for _ in range(s)]
    for (i, j), v in A.items():
        Am[i - 1][j - 1] = conv(v)
    bm = [zero] * s
    for i, v in b.items():
        bm[i - 1] = conv(v)
    c = [sum(r, zero) for r in Am]
    return Am, bm, c


# ----------------------------------------------------------------------------
# trees and forests
# ----------------------------------------------------------------------------
@lru_cache(maxsize=None)
def size(phi):
    """number of vertices of a forest (tuple of trees)"""
    return sum(1 + size(t) for t in phi)


@lru_cache(maxsize=None)
def gamma_tree(t):
    g = 1 + size(t)
    for ch in t:
        g *= gamma_tree(ch)
    return g


@lru_cache(maxsize=None)
def gamma(phi):
    g = 1
    for t in phi:
        g *= gamma_tree(t)
    return g


def forests_upto(n):
    """dict m -> sorted list of all forests with exactly m vertices, m <= n"""
    F = {0: [()]}
    trees = {}  # size -> list of trees
    for m in range(1, n + 1):
        trees[m] = F[m - 1]  # tree with m vertices = root + forest of m-1
        S = set()
        for a in range(1, m + 1):
            for t in trees[a]:
                for f in F[m - a]:
                    S.add(tuple(sorted(f + (t,))))
        F[m] = sorted(S)
    return F


def word_forest(w):
    """forest whose stage vector is the word column w1"""
    phi = ()
    for L in reversed(w):
        if L == 'C':
            phi = tuple(sorted(phi + ((),)))
        elif L == 'A':
            phi = (phi,)
        else:
            raise ValueError(w)
    return phi


def words_upto(n):
    W = ['']
    out = {0: ['']}
    for m in range(1, n + 1):
        W = [x + L for x in W for L in 'AC']
        out[m] = W
    return out


def word_poly_coef(w):
    """w(J,t) 1 = coef * t^|w|; returns coef (Fraction)"""
    deg, coef = 0, Fraction(1)
    for L in reversed(w):
        if L == 'A':
            coef /= (deg + 1)
        deg += 1
    return coef


def row_value_on_monomial(w, n, coef):
    """int_0^1 w(J,t)[coef t^n] dt, exactly"""
    deg, cf = n, Fraction(coef)
    for L in reversed(w):
        if L == 'A':
            cf /= (deg + 1)
        deg += 1
    return cf / (deg + 1)


# ----------------------------------------------------------------------------
# stage vectors
# ----------------------------------------------------------------------------
class Stages:
    def __init__(self, A, b, c, one):
        self.A, self.b, self.c, self.s = A, b, c, len(b)
        self.one = one
        self.nzA = [[(j, A[i][j]) for j in range(self.s) if A[i][j]] for i in range(self.s)]
        self._u, self._v = {}, {}

    def matvec(self, x):
        return [sum((a * x[j] for j, a in row), self.one * 0) for row in self.nzA]

    def u(self, t):
        if t not in self._u:
            self._u[t] = self.matvec(self.v(t))
        return self._u[t]

    def v(self, phi):
        if phi not in self._v:
            if len(phi) == 0:
                r = [self.one] * self.s
            else:
                r = list(self.u(phi[0]))
                for t in phi[1:]:
                    ut = self.u(t)
                    r = [x * y for x, y in zip(r, ut)]
            self._v[phi] = r
        return self._v[phi]

    def rows(self, m):
        """dict word -> row vector b w for all words |w| <= m"""
        R = {'': list(self.b)}
        frontier = ['']
        for _ in range(m):
            new = []
            for w in frontier:
                r = R[w]
                # r * C
                R[w + 'C'] = [x * y for x, y in zip(r, self.c)]
                # r * A
                ra = [self.one * 0] * self.s
                for i in range(self.s):
                    if r[i]:
                        for j, a in self.nzA[i]:
                            ra[j] += r[i] * a
                R[w + 'A'] = ra
                new += [w + 'C', w + 'A']
            frontier = new
        return R


# ----------------------------------------------------------------------------
# mp linear algebra
# ----------------------------------------------------------------------------
def norm(x):
    return mp.sqrt(mp.fsum(xi * xi for xi in x))


def orth_from_gens(gens, s, tol=mp.mpf('1e-80')):
    """gens: list of (vector, scale).  Builds G = sum (g/scale)(g/scale)^T,
    returns (U, evals_sorted, rank, gap) with U a list of orthonormal columns
    spanning the numerically nonzero eigenspace (eigenvalue > tol)."""
    G = mp.zeros(s, s)
    for g, sc in gens:
        if sc == 0:
            continue
        h = [gi / sc for gi in g]
        for i in range(s):
            if h[i]:
                for j in range(i, s):
                    G[i, j] += h[i] * h[j]
    for i in range(s):
        for j in range(i):
            G[i, j] = G[j, i]
    E, Q = mp.eigsy(G)
    ev = [E[i] for i in range(s)]
    keep = [i for i in range(s) if ev[i] > tol]
    small = [abs(ev[i]) for i in range(s) if ev[i] <= tol]
    big = [ev[i] for i in keep]
    gap = (max(small) if small else mp.mpf(0), min(big) if big else mp.mpf(0))
    U = [[Q[r, i] for r in range(s)] for i in keep]
    return U, sorted(ev), len(keep), gap


def rank_restricted(U, S, tol=mp.mpf('1e-80')):
    """rank of the span of the orthonormal columns U restricted to coordinates S;
    returns (rank, (largest 'zero' eigenvalue, smallest 'nonzero'))."""
    d = len(U)
    if d == 0 or len(S) == 0:
        return 0, (mp.mpf(0), mp.mpf(0))
    M = mp.zeros(d, d)
    for a in range(d):
        for bb in range(a, d):
            M[a, bb] = mp.fsum(U[a][i] * U[bb][i] for i in S)
            M[bb, a] = M[a, bb]
    E, _ = mp.eigsy(M)
    ev = [E[i] for i in range(d)]
    r = sum(1 for e in ev if e > tol)
    small = [abs(e) for e in ev if e <= tol]
    big = [e for e in ev if e > tol]
    return r, (max(small) if small else mp.mpf(0), min(big) if big else mp.mpf(0))


def support(U, tol=mp.mpf('1e-80')):
    """stages where some vector of span(U) is nonzero; returns (list, gap)"""
    if not U:
        return [], (mp.mpf(0), mp.mpf(0))
    s = len(U[0])
    w = [mp.fsum(u[i] ** 2 for u in U) for i in range(s)]
    S = [i for i in range(s) if w[i] > tol]
    small = [w[i] for i in range(s) if w[i] <= tol]
    big = [w[i] for i in S]
    return S, (max(small) if small else mp.mpf(0), min(big) if big else mp.mpf(0))


# ----------------------------------------------------------------------------
# nodes, clusters, sign sequences
# ----------------------------------------------------------------------------
def clusters(c, idx, tol):
    """group stage indices idx by equal nodes (|difference| <= tol);
    returns list of lists sorted by node"""
    order = sorted(idx, key=lambda i: c[i])
    out = []
    for i in order:
        if out and abs(c[i] - c[out[-1][0]]) <= tol:
            out[-1].append(i)
        else:
            out.append([i])
    return out


def sign_changes(vals):
    sg = [1 if v > 0 else -1 for v in vals if v != 0]
    return sum(1 for a, b in zip(sg, sg[1:]) if a != b)


def g_m(cl_counts, m):
    """cl_counts: list of (npos, nneg) per cluster in node order.  Least number
    of mismatches with a +-1 step function (constant on clusters) with at most
    m changes."""
    INF = 10 ** 9
    # dp[(sign, changes)] = cost
    dp = {}
    for (p, n) in cl_counts[:1]:
        dp[(1, 0)] = n
        dp[(-1, 0)] = p
    for (p, n) in cl_counts[1:]:
        nd = {}
        for (sg, ch), cost in dp.items():
            for nsg in (1, -1):
                nch = ch + (nsg != sg)
                if nch > m:
                    continue
                add = n if nsg == 1 else p
                key = (nsg, nch)
                if cost + add < nd.get(key, INF):
                    nd[key] = cost + add
        dp = nd
    return min(dp.values()) if dp else 0


# ----------------------------------------------------------------------------
# nonnegative polynomials on [0,1] of degree <= m: sign patterns on the nodes
# ----------------------------------------------------------------------------
def fmt(x, n=4):
    return '%.*g' % (n, float(x))


def q_candidates(nodes, m):
    """nodes: sorted list of distinct node values (mp or Fraction).
    Returns a list of (name, lead, roots): Q(t) = lead * prod (t - r).
    Complete up to the sign pattern on the nodes for m <= 2; for m >= 3 a
    finite sample (products of the m <= 2 patterns)."""
    half = lambda x, y: (x + y) / 2
    left = sorted(set([x for x in nodes if x <= 0] + [nodes[0] * 0]))
    right = sorted(set([x for x in nodes if x >= 1] + [nodes[0] * 0 + 1]))
    Rl = list(left) + [half(x, y) for x, y in zip(left, left[1:])]
    Rr = list(right) + [half(x, y) for x, y in zip(right, right[1:])]
    out = [('1', 1, [])]
    if m >= 1:
        out += [('t-(%s)' % fmt(a, 4), 1, [a]) for a in Rl]
        out += [('(%s)-t' % fmt(a, 4), -1, [a]) for a in Rr]
    if m >= 2:
        out += [('(t-%s)^2' % fmt(r, 4), 1, [r, r]) for r in nodes]
        for i, r1 in enumerate(Rl):
            for r2 in Rl[i + 1:]:
                out.append(('(t-%s)(t-%s)' % (fmt(r1, 4), fmt(r2, 4)), 1, [r1, r2]))
        for i, r1 in enumerate(Rr):
            for r2 in Rr[i + 1:]:
                out.append(('(t-%s)(t-%s)' % (fmt(r1, 4), fmt(r2, 4)), 1, [r1, r2]))
        for r1 in Rl:
            for r2 in Rr:
                out.append(('-(t-%s)(t-%s)' % (fmt(r1, 4), fmt(r2, 4)), -1, [r1, r2]))
    if m >= 3:
        inner = [x for x in nodes if 0 < x < 1]
        for r in inner:
            for a in Rl:
                out.append(('(t-%s)^2(t-%s)' % (fmt(r, 4), fmt(a, 4)), 1, [r, r, a]))
            for a in Rr:
                out.append(('(t-%s)^2(%s-t)' % (fmt(r, 4), fmt(a, 4)), -1, [r, r, a]))
        out.append(('t(1-t)', -1, [nodes[0] * 0, nodes[0] * 0 + 1]))
    if m >= 4:
        inner = [x for x in nodes if 0 < x < 1]
        for i, r1 in enumerate(inner):
            for r2 in inner[i + 1:]:
                out.append(('(t-%s)^2(t-%s)^2' % (fmt(r1, 4), fmt(r2, 4)), 1, [r1, r1, r2, r2]))
    return out


def q_sign(lead, roots, x):
    """exact sign of lead * prod (x - r) given that x and r are taken from the
    same list of representatives (equality is then exact)"""
    sg = 1 if lead > 0 else -1
    for r in roots:
        if x == r:
            return 0
        if x < r:
            sg = -sg
    return sg


def q_value(lead, roots, x):
    v = x * 0 + lead
    for r in roots:
        v *= (x - r)
    return v
