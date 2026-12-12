"""Independent brute-force order checker (check B of the spancheck tool). Written from scratch; does not import or
copy any code of realization/checks/tools/spancheck/.

Rings:
  QQ                      rationals (fractions.Fraction)
  PolyMod(base, f)        base[x]/(f), f monic over the base ring; elements are tuples of base elements of length
                          deg f. With base a field and f irreducible over it, this is a field; towers are built by
                          nesting (PolyMod(PolyMod(QQ, u^2-2), v^3-2)).
Order conditions: all rooted trees t with |t| <= P, Phi(t) = b.u(t), u(leaf) = (1,...,1),
u([t1..tm]) = (A u(t1)) o ... o (A u(tm)); condition Phi(t) = 1/gamma(t).
"""
from fractions import Fraction
from itertools import combinations_with_replacement
import math


class QQ_:
    name = 'Q'

    def __init__(self):
        self.zero, self.one = Fraction(0), Fraction(1)

    def from_rat(self, q):
        return Fraction(q)

    def add(self, a, b):
        return a + b

    def sub(self, a, b):
        return a - b

    def neg(self, a):
        return -a

    def mul(self, a, b):
        return a * b

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError('inverse of 0 in Q')
        return 1 / a

    def is_zero(self, a):
        return a == 0

    def to_float(self, a):
        return float(a)


QQ = QQ_()


class PolyMod:
    """base[x]/(f), f = list of base elements, constant first, monic (f[-1] == base.one)."""

    def __init__(self, base, f, point=None, name='x'):
        self.base, self.f, self.d = base, list(f), len(f) - 1
        assert self.d >= 1 and f[-1] == base.one, 'f must be monic of degree >= 1'
        self.zero = tuple([base.zero] * self.d)
        self.one = tuple([base.one] + [base.zero] * (self.d - 1))
        self.point = point          # float value of the generator (for to_float), with base already at a point
        self.name = name

    def gen(self):
        if self.d == 1:
            return self.reduce([self.base.zero, self.base.one])
        return tuple([self.base.zero, self.base.one] + [self.base.zero] * (self.d - 2))

    def embed(self, c):
        """element of the base ring -> element of this ring"""
        return tuple([c] + [self.base.zero] * (self.d - 1))

    def from_rat(self, q):
        return self.embed(self.base.from_rat(q))

    def reduce(self, p):
        """p: list of base elements (any length) -> element"""
        B = self.base
        p = list(p)
        for k in range(len(p) - 1, self.d - 1, -1):
            c = p[k]
            if not B.is_zero(c):
                for i in range(self.d):
                    p[k - self.d + i] = B.sub(p[k - self.d + i], B.mul(c, self.f[i]))
            p[k] = B.zero
        p = p[:self.d] + [B.zero] * max(0, self.d - len(p))
        return tuple(p)

    def add(self, a, b):
        return tuple(self.base.add(x, y) for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(self.base.sub(x, y) for x, y in zip(a, b))

    def neg(self, a):
        return tuple(self.base.neg(x) for x in a)

    def mul(self, a, b):
        B = self.base
        r = [B.zero] * (2 * self.d - 1)
        for i, x in enumerate(a):
            if B.is_zero(x):
                continue
            for j, y in enumerate(b):
                if B.is_zero(y):
                    continue
                r[i + j] = B.add(r[i + j], B.mul(x, y))
        return self.reduce(r)

    def is_zero(self, a):
        return all(self.base.is_zero(x) for x in a)

    # polynomial helpers over the base field (lists, constant first, no trailing zeros)
    def _trim(self, p):
        p = list(p)
        while p and self.base.is_zero(p[-1]):
            p.pop()
        return p

    def _divmod(self, a, b):
        B = self.base
        a, b = self._trim(a), self._trim(b)
        q = [B.zero] * max(1, len(a) - len(b) + 1)
        lc_inv = B.inv(b[-1])
        while len(a) >= len(b) and a:
            c = B.mul(a[-1], lc_inv)
            k = len(a) - len(b)
            q[k] = c
            for i in range(len(b)):
                a[k + i] = B.sub(a[k + i], B.mul(c, b[i]))
            a = self._trim(a)
        return q, a

    def _pmul(self, a, b):
        B = self.base
        if not a or not b:
            return []
        r = [B.zero] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] = B.add(r[i + j], B.mul(x, y))
        return self._trim(r)

    def _psub(self, a, b):
        B = self.base
        n = max(len(a), len(b))
        a = list(a) + [B.zero] * (n - len(a))
        b = list(b) + [B.zero] * (n - len(b))
        return self._trim([B.sub(x, y) for x, y in zip(a, b)])

    def inv(self, a):
        """extended Euclid; raises ZeroDivisionError if a is not a unit"""
        B = self.base
        r0, r1 = self._trim(self.f), self._trim(a)
        s0, s1 = [], [B.one]
        if not r1:
            raise ZeroDivisionError('inverse of 0')
        while len(r1) > 1:
            q, r = self._divmod(r0, r1)
            r0, r1 = r1, r
            s0, s1 = s1, self._psub(s0, self._pmul(q, s1))
            if not r1:
                raise ZeroDivisionError('not a unit (gcd with the modulus is nontrivial)')
        c = B.inv(r1[0])
        return self.reduce([B.mul(c, x) for x in s1])

    def to_float(self, a):
        assert self.point is not None
        return sum(self.base.to_float(c) * self.point ** k for k, c in enumerate(a))


# ---------------------------------------------------------------- rooted trees

LEAF = ()


def trees_of_order(n, _cache={}):
    """canonical rooted trees of order n: a tree is the sorted tuple of its root's subtrees"""
    if n in _cache:
        return _cache[n]
    if n == 1:
        res = [LEAF]
    else:
        res = set()
        for parts in _partitions(n - 1):
            # parts: dict size -> multiplicity
            groups = [combinations_with_replacement(trees_of_order(k), mult) for k, mult in sorted(parts.items())]
            for combo in _product_lists(groups):
                res.add(tuple(sorted(sum(combo, ()))))
        res = sorted(res)
    _cache[n] = res
    return res


def _partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield {}
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in _partitions(n - k, k):
            r = dict(rest)
            r[k] = r.get(k, 0) + 1
            yield r


def _product_lists(groups):
    groups = [list(g) for g in groups]
    out = [()]
    for g in groups:
        out = [o + (tuple(x),) for o in out for x in g]
    return out


def order(t):
    return 1 + sum(order(c) for c in t)


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def tree_str(t):
    if t == LEAF:
        return '*'
    return '[' + ','.join(tree_str(c) for c in t) + ']'


def parse_tree(s):
    """parse the tool's notation ('*' leaf, '[t1,...,tm]' root with subtrees t1..tm)"""
    pos = 0

    def node():
        nonlocal pos
        if s[pos] == '*':
            pos += 1
            return LEAF
        assert s[pos] == '[', s
        pos += 1
        ch = [node()]
        while s[pos] == ',':
            pos += 1
            ch.append(node())
        assert s[pos] == ']', s
        pos += 1
        return tuple(sorted(ch))
    t = node()
    assert pos == len(s), s
    return t


# ---------------------------------------------------------------- order conditions

class Evaluator:
    def __init__(self, R, A, b):
        self.R, self.A, self.b, self.s = R, A, b, len(b)
        self.u = {LEAF: [R.one] * self.s}
        self.Au = {}

    def matvec(self, v):
        R = self.R
        out = []
        for i in range(self.s):
            acc = R.zero
            for j in range(self.s):
                if not R.is_zero(self.A[i][j]) and not R.is_zero(v[j]):
                    acc = R.add(acc, R.mul(self.A[i][j], v[j]))
            out.append(acc)
        return out

    def U(self, t):
        if t in self.u:
            return self.u[t]
        R = self.R
        v = None
        for c in t:
            if c not in self.Au:
                self.Au[c] = self.matvec(self.U(c))
            w = self.Au[c]
            v = list(w) if v is None else [R.mul(x, y) for x, y in zip(v, w)]
        self.u[t] = v
        return v

    def residual(self, t):
        R = self.R
        acc = R.zero
        for bi, ui in zip(self.b, self.U(t)):
            if not R.is_zero(bi):
                acc = R.add(acc, R.mul(bi, ui))
        return R.sub(acc, R.from_rat(Fraction(1, gamma(t))))

    def first_failure(self, P):
        """(q, list of failing trees of order q, number of trees checked) or (None, [], n)"""
        n = 0
        for q in range(1, P + 1):
            fails = []
            for t in trees_of_order(q):
                n += 1
                if not self.R.is_zero(self.residual(t)):
                    fails.append(t)
            if fails:
                return q, fails, n
        return None, [], n


A000081 = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766]


def selftest():
    for n, cnt in enumerate(A000081, 1):
        assert len(trees_of_order(n)) == cnt, (n, len(trees_of_order(n)), cnt)
    # RK4 over Q: order 4, fails at 5
    F = Fraction
    A = [[0] * 4 for _ in range(4)]
    A[1][0] = F(1, 2); A[2][1] = F(1, 2); A[3][2] = F(1)
    A = [[F(x) for x in r] for r in A]
    b = [F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
    q, fails, n = Evaluator(QQ, A, b).first_failure(8)
    assert q == 5, q
    # Gauss 2 over Q(sqrt3): order 4, fails at 5
    K = PolyMod(QQ, [F(-3), F(0), F(1)], point=math.sqrt(3))
    r3 = K.gen()
    h = lambda q: K.from_rat(q)
    A = [[h(F(1, 4)), K.sub(h(F(1, 4)), K.mul(h(F(1, 6)), r3))],
         [K.add(h(F(1, 4)), K.mul(h(F(1, 6)), r3)), h(F(1, 4))]]
    b = [h(F(1, 2)), h(F(1, 2))]
    q, fails, n = Evaluator(K, A, b).first_failure(6)
    assert q == 5, q
    # inverse in Q(cbrt 2) and in a tower
    C = PolyMod(QQ, [F(-2), F(0), F(0), F(1)])
    y = C.add(C.gen(), C.from_rat(F(1, 3)))
    assert C.mul(y, C.inv(y)) == C.one
    S = PolyMod(QQ, [F(-2), F(0), F(1)])
    T = PolyMod(S, [S.from_rat(-2), S.zero, S.zero, S.one])
    z = T.add(T.gen(), T.embed(S.gen()))
    assert T.mul(z, T.inv(z)) == T.one
    for t in trees_of_order(6):
        assert parse_tree(tree_str(t)) == t
    return True


if __name__ == '__main__':
    print('selftest', selftest())
