"""Independent library for checking realization/effective_order/seff7/NOTES.md (checker A, 2026-12-11).

Written from the definitions in realization/effective_order/seff6/NOTES.md, Section 1 (checked twice); no code from
the seff7 folder is used.

Trees: canonical nested sorted tuples; the one-vertex tree is ().  A tree t = (t_1, ..., t_k) is a root with
subtrees t_i.

Product of characters ("a first, then b"), seff6/NOTES.md eq. (1):
    (a.b)(t) = a(t) + sum over nonempty parent-closed vertex sets S (containing the root) of b(t|S) prod_C a(C),
C the subtrees hanging off S.
Effective order p (Butcher and Sanz-Serna 1996): there is a character d (d(empty) = 1, d(.) = 0 w.l.o.g.) with
    E(t) := (d.alpha)(t) - (e.d)(t) = 0 for |t| <= p,   e(t) = 1/gamma(t).

All arithmetic is generic (Fraction, mpf, mpc, float, sympy ring elements).
"""
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product as iproduct


def canon(t):
    return tuple(sorted(canon(c) for c in t))


@lru_cache(maxsize=None)
def order(t):
    return 1 + sum(order(c) for c in t)


@lru_cache(maxsize=None)
def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


@lru_cache(maxsize=None)
def leaves(t):
    return 1 if len(t) == 0 else sum(leaves(c) for c in t)


def _partitions(n, maxpart=None):
    """partitions of n into parts (non-increasing)."""
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in _partitions(n - k, k):
            yield (k,) + rest


@lru_cache(maxsize=None)
def trees_of_order(n):
    if n == 1:
        return [()]
    out = set()
    for part in _partitions(n - 1):
        for combo in iproduct(*[trees_of_order(k) for k in part]):
            out.add(canon(combo))
    return sorted(out, key=lambda t: (order(t), repr(t)))


def all_trees(p):
    return [t for n in range(1, p + 1) for t in trees_of_order(n)]


@lru_cache(maxsize=None)
def trunks(t):
    """List of (trunk, hanging) over nonempty parent-closed vertex sets S containing the root of t.
    trunk = t|S (canonical), hanging = tuple of subtrees hanging off S (canonical).  Each vertex set counted once
    (children are treated as labelled positions)."""
    opts = []
    for c in t:
        o = [(None, (c,))]                      # cut child c: c hangs off S
        for tr, h in trunks(c):
            o.append((tr, h))                  # include c with trunk tr of c
        opts.append(o)
    out = []
    for choice in iproduct(*opts):
        ch = tuple(tr for tr, _ in choice if tr is not None)
        hang = tuple(x for _, h in choice for x in h)
        out.append((canon(ch), hang))
    return tuple(out)


def prod_char(a, b, t, one):
    """(a.b)(t), a and b dicts (or callables) on trees; empty tree has value 1."""
    acc = a(t)
    for tr, hang in trunks(t):
        term = b(tr)
        for h in hang:
            term = term * a(h)
        acc = acc + term
    return acc


# ------------------------------------------------------------------------------------------------ RK weights
def rk_weights(A, b, trees, one, zero):
    s = len(b)
    APhi = {}
    al = {}
    for t in trees:                               # trees sorted by order: children before parents
        Phi = [one] * s
        for c in t:
            v = APhi[c]
            Phi = [Phi[i] * v[i] for i in range(s)]
        APhi[t] = [sum((A[i][j] * Phi[j] for j in range(i)), zero) for i in range(s)]
        al[t] = sum((b[i] * Phi[i] for i in range(s)), zero)
    return al


# ------------------------------------------------------------------------------------------------ Newton chart
class NewtonAlgebra:
    """C[t]/(f), f = prod_{l=1..s} (t - c_l), in the Newton basis N_k = prod_{l<=k} (t - c_l), k = 0..s-1.
    Works for coinciding nodes (confluent case)."""

    def __init__(self, c, one, zero):
        self.s = s = len(c)
        self.one, self.zero = one, zero
        # M[j][k] = coefficient of t^j in N_k  (unit upper triangular)
        polys = [[one]]
        for k in range(1, s + 1):
            prev = polys[-1]
            nxt = [zero] * (len(prev) + 1)
            for j, cf in enumerate(prev):
                nxt[j + 1] = nxt[j + 1] + cf
                nxt[j] = nxt[j] - c[k - 1] * cf
            polys.append(nxt)
        self.M = [[(polys[k][j] if j < len(polys[k]) else zero) for k in range(s)] for j in range(s)]
        self.f = polys[s]                                 # monic, degree s

    def to_mono(self, v):
        s = self.s
        return [sum((self.M[j][k] * v[k] for k in range(j, s)), self.zero) for j in range(s)]

    def to_newton(self, m):
        s = self.s
        v = [self.zero] * s
        for j in range(s - 1, -1, -1):                    # M unit upper triangular
            acc = m[j]
            for k in range(j + 1, s):
                acc = acc - self.M[j][k] * v[k]
            v[j] = acc
        return v

    def mul(self, u, v):
        s = self.s
        mu, mv = self.to_mono(u), self.to_mono(v)
        pr = [self.zero] * (2 * s - 1)
        for i in range(s):
            for j in range(s):
                pr[i + j] = pr[i + j] + mu[i] * mv[j]
        for d in range(2 * s - 2, s - 1, -1):             # reduce modulo monic f
            q = pr[d]
            for j in range(s + 1):
                pr[d - s + j] = pr[d - s + j] - q * self.f[j]
        return self.to_newton(pr[:s])


def newton_weights(c, Ah, bh, trees, one, zero):
    """alpha(t) = bh^T Phihat(t), Phihat(.) = e_1, Phihat([t_1..t_k]) = prod (in the algebra) of Ah Phihat(t_i)."""
    s = len(c)
    alg = NewtonAlgebra(c, one, zero)
    e1 = [one] + [zero] * (s - 1)
    APhi, al = {}, {}
    for t in trees:
        Phi = e1
        for cc in t:
            Phi = alg.mul(Phi, APhi[cc])
        APhi[t] = [sum((Ah[i][j] * Phi[j] for j in range(s)), zero) for i in range(s)]
        al[t] = sum((bh[i] * Phi[i] for i in range(s)), zero)
    return al


def newton_unpack(z, s, one, zero, c2=None):
    """Layout of seff7/data/newton_*.sol: z = [c_2..c_s, Ahat rows 3..s cols 2..i-1, bhat_2..bhat_s].
    If c2 is given, z omits c_2.  Ahat[1][0] = 1 (first column e_2), bhat_1 = 1, c_1 = 0."""
    z = list(z)
    if c2 is not None:
        z = [c2] + z
    k = 0
    c = [zero]
    for i in range(1, s):
        c.append(z[k]); k += 1
    Ah = [[zero] * s for _ in range(s)]
    Ah[1][0] = one
    for i in range(2, s):
        for j in range(1, i):
            Ah[i][j] = z[k]; k += 1
    bh = [one] + list(z[k:k + s - 1]); k += s - 1
    assert k == len(z), (k, len(z))
    return c, Ah, bh


def ab_unpack(z, s, zero, one):
    """Layout of eosearch2.jl tableau_of (non-D(1)): A rows 2..s cols 1..i-1, then b_2..b_s, b_1 = 1 - sum."""
    A = [[zero] * s for _ in range(s)]
    k = 0
    for i in range(1, s):
        for j in range(i):
            A[i][j] = z[k]; k += 1
    b2 = list(z[k:k + s - 1]); k += s - 1
    assert k == len(z)
    b1 = one - sum(b2, zero)
    return A, [b1] + b2


# ------------------------------------------------------------------------------------------------ effective order
def eff_residual(al, dvals, trees_eq, dtrees, one, zero, scale=True):
    """E(t) (times gamma(t) if scale) for t in trees_eq; d given on dtrees (others: d(.) = 0; d on trees of order
    >= max order cancels and is set to 0 -- asserted to be harmless by the cancellation check in the tests)."""
    dd = dict(zip(dtrees, dvals))
    def d(t):
        if t == ():
            return zero
        return dd.get(t, zero)
    def a(t):
        return al[t]
    def e(t):
        return one / gamma(t) if not isinstance(one, Fr) else Fr(1, gamma(t))
    out = []
    for t in trees_eq:
        v = prod_char(d, a, t, one) - prod_char(e, d, t, one)
        out.append(v * gamma(t) if scale else v)
    return out
