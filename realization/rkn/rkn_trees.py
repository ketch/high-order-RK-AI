"""Order conditions of explicit Runge-Kutta-Nystrom (RKN) methods for y'' = f(y) (and y'' = f(t, y)).

Special Nystrom trees (SN-trees, HNW I, Definition 14.11): a fat root; fat vertices have only meagre sons; a
meagre vertex is either a leaf or has exactly one fat son.  A tree is stored canonically as (k, kids), where k is
the number of meagre leaves at the root and kids is a sorted tuple of the SN-trees hanging below the root through
a meagre vertex.  Order rho = number of vertices: rho((k, kids)) = 1 + k + sum(1 + rho(kid)).

Stage weights (HNW Definition 14.7): Phi((k, kids)) = c^k * prod_kid (A Phi(kid))   (componentwise products),
with A = abar.  Exact counterpart: polynomial Q((k, kids)) = t^k * prod_kid J^2 Q(kid), J = integration from 0.
Conditions (HNW Theorem 14.12, derived independently in NOTES.md Section 1):
   d . Phi(tau) = int_0^1 Q(tau)          for rho(tau) <= p        (weights of y'_1; HNW's b)
   b . Phi(tau) = int_0^1 (1-t) Q(tau)    for rho(tau) <= p - 1    (weights of y_1;  HNW's bbar)
int_0^1 Q = 1/gamma(tau) and int_0^1 (1-t) Q = 1/((rho+1) gamma) (checked in check_rkn.py against HNW Table 14.3).
"""
from fractions import Fraction
from functools import lru_cache
import itertools


def rho(t):
    k, kids = t
    return 1 + k + sum(1 + rho(s) for s in kids)


@lru_cache(maxsize=None)
def trees_of_order(n):
    """All SN-trees of order n (canonical, sorted)."""
    out = set()
    # kids contribute weight 1 + rho(kid) >= 2 each; leaves weight 1
    for W in range(0, n):           # total weight of kids
        k = n - 1 - W
        if k < 0:
            continue
        for ms in multisets_of_weight(W):
            out.add((k, ms))
    return tuple(sorted(out, key=repr))


@lru_cache(maxsize=None)
def multisets_of_weight(W, minkey=None):
    """Sorted tuples of SN-trees, each of weight 1+rho, total weight W; elements in nondecreasing repr order
    starting at minkey."""
    if W == 0:
        return ((),)
    res = []
    for w in range(2, W + 1):
        for t in trees_of_order(w - 1):
            if minkey is not None and repr(t) < minkey:
                continue
            for rest in multisets_of_weight(W - w, repr(t)):
                res.append((t,) + rest)
    # canonical: sorted by repr
    res2 = set(tuple(sorted(r, key=repr)) for r in res)
    return tuple(sorted(res2, key=repr))


def trees_upto(p):
    return [t for n in range(1, p + 1) for t in trees_of_order(n)]


def is_linear(t):
    """Tree whose conditions are those of y'' = M(t) y: every fat vertex has at most one fat descendant chain
    (a 'caterpillar' word in A and C)."""
    k, kids = t
    if len(kids) > 1:
        return False
    return all(is_linear(s) for s in kids)


def word_of(t):
    """For a linear tree: the word (string in 'A','C') with Phi = word applied to 1."""
    k, kids = t
    w = 'C' * k
    if kids:
        w += 'A' + word_of(kids[0])
    return w


# ---------- exact polynomials (lists of Fractions, index = power) ----------

def pmul(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i + j] += a * b
    return r


def J2(p):
    # t^n -> t^(n+2)/((n+1)(n+2))
    return [Fraction(0), Fraction(0)] + [a / ((n + 1) * (n + 2)) for n, a in enumerate(p)]


@lru_cache(maxsize=None)
def Q(t):
    k, kids = t
    r = [Fraction(0)] * k + [Fraction(1)]
    for s in kids:
        r = pmul(r, J2(list(Q(s))))
    return tuple(r)


def int01(p):
    return sum(a / (n + 1) for n, a in enumerate(p))


def int01_1mt(p):
    return sum(a / ((n + 1) * (n + 2)) for n, a in enumerate(p))


@lru_cache(maxsize=None)
def rhs_d(t):
    return int01(Q(t))


@lru_cache(maxsize=None)
def rhs_b(t):
    return int01_1mt(Q(t))


def gamma(t):
    return 1 / rhs_d(t)


# ---------- stage weights for given tableau (works with Fractions, floats, sympy, mpmath) ----------

def make_phi(A, c, one=1):
    s = len(c)
    cache = {}

    def phi(t):
        if t in cache:
            return cache[t]
        k, kids = t
        v = [ci ** k if k else one for ci in c]
        for sk in kids:
            u = phi(sk)
            Au = [sum(A[i][j] * u[j] for j in range(i)) for i in range(s)]
            v = [v[i] * Au[i] for i in range(s)]
        cache[t] = v
        return v
    return phi


def residuals_exact(A, c, d, b, p, linear_only=False):
    """List of (tree, kind, residual) with kind 'd' or 'b'."""
    phi = make_phi(A, c)
    out = []
    for t in trees_upto(p):
        if linear_only and not is_linear(t):
            continue
        v = phi(t)
        out.append((t, 'd', sum(d[i] * v[i] for i in range(len(c))) - rhs_d(t)))
        if rho(t) <= p - 1:
            out.append((t, 'b', sum(b[i] * v[i] for i in range(len(c))) - rhs_b(t)))
    return out


def order_of(A, c, d, b, pmax=12, zero=lambda x: x == 0):
    """Largest p <= pmax such that all conditions of order p hold."""
    phi = make_phi(A, c)
    p = 0
    for n in range(1, pmax + 1):
        ok = True
        for t in trees_of_order(n):
            v = phi(t)
            if not zero(sum(d[i] * v[i] for i in range(len(c))) - rhs_d(t)):
                ok = False
                break
        if ok and n >= 2:
            for t in trees_of_order(n - 1):
                v = phi(t)
                if not zero(sum(b[i] * v[i] for i in range(len(c))) - rhs_b(t)):
                    ok = False
                    break
        if not ok:
            return p
        p = n
    return p


if __name__ == '__main__':
    for n in range(1, 13):
        ts = trees_of_order(n)
        print(n, len(ts), sum(1 for t in ts if is_linear(t)))
