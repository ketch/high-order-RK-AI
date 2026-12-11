"""Exact order verification by span closure, written from the description in Zhang's archive
(research/rk-filtered-exact-order-verification/README.md); no code from there or from realization/zhang_review/.

Joint space V = K^s (+) K[x]/(x^p). Leaf = (1, 1). Extension: (v, f) -> (A v, integral_0^x f) truncated below x^p.
Rooted sum: (v, f), (w, g) -> (v o w, f g) truncated. Order conditions: b.v = integral_0^1 f on every tree of grade
<= p-1 (grade = size - 1). Candidates are processed in increasing grade; a candidate is retained iff it enlarges the
span; on retention its extension and its rooted sums with every retained nonleaf (itself included) are scheduled.
The first failing retained candidate is an actual tree of the smallest failing order.

usage: python3 spancheck.py FILE P [PRIME]   (exact over Q, or modulo PRIME)
       optional: --perturb i j delta  (adds delta to a_ij before the check)
"""
import sys, heapq, time
from fractions import Fraction
from rkcore import read_tableau


class FieldQ:
    zero, one = Fraction(0), Fraction(1)
    def conv(self, q): return Fraction(q)
    def inv(self, x): return 1 / x
    def red(self, x): return x


class FieldP:
    def __init__(self, P):
        self.P = P
        self.zero, self.one = 0, 1
    def conv(self, q):
        q = Fraction(q)
        if q.denominator % self.P == 0:
            raise ZeroDivisionError('denominator divisible by the prime')
        return q.numerator * pow(q.denominator, -1, self.P) % self.P
    def inv(self, x): return pow(x, -1, self.P)
    def red(self, x): return x % self.P


def check(A, b, p, K, test=True):
    s = len(A)
    A = [[K.conv(x) for x in row] for row in A]
    b = [K.conv(x) for x in b]
    inv = [None] + [K.inv(K.conv(k)) for k in range(1, p + 1)]
    n = s + p
    basis = {}  # pivot -> reduced row (echelon, normalized pivot 1)

    def reduce(vec):
        v = vec[:]
        for piv in sorted(basis):
            if v[piv] != 0:
                f = v[piv]
                row = basis[piv]
                v = [K.red(x - f * y) for x, y in zip(v, row)]
        return v

    def insert(vec):
        v = reduce(vec)
        piv = next((i for i, x in enumerate(v) if x != 0), None)
        if piv is None:
            return False
        f = K.inv(v[piv])
        v = [K.red(x * f) for x in v]
        for q in list(basis):  # keep fully reduced
            r = basis[q]
            if r[piv] != 0:
                g = r[piv]
                basis[q] = [K.red(x - g * y) for x, y in zip(r, v)]
        basis[piv] = v
        return True

    def ext(v):
        st, po = v[:s], v[s:]
        st2 = [K.red(sum(A[i][j] * st[j] for j in range(s))) for i in range(s)]
        po2 = [K.zero] + [K.red(po[k] * inv[k + 1]) for k in range(p - 1)]
        return st2 + po2

    def rsum(v, w):
        st = [K.red(x * y) for x, y in zip(v[:s], w[:s])]
        po = [K.zero] * p
        for i in range(p):
            if v[s + i] != 0:
                for j in range(p - i):
                    po[i + j] = K.red(po[i + j] + v[s + i] * w[s + j])
        return st + po

    def functional(v):
        return K.red(sum(x * y for x, y in zip(b, v[:s])) - sum(v[s + k] * inv[k + 1] for k in range(p)))

    leaf = [K.one] * s + [K.one] + [K.zero] * (p - 1)
    retained = []  # (grade, vector, tree)
    heap = []
    cnt = 0
    evaluated = 0

    def push(g, kind, i, j):
        nonlocal cnt
        if g <= p - 1:
            heapq.heappush(heap, (g, cnt, kind, i, j))
            cnt += 1

    # leaf
    evaluated += 1
    if test and functional(leaf) != 0:
        return dict(ok=False, fail_order=1, tree='leaf', evaluated=evaluated, retained=0)
    insert(leaf)
    retained.append((0, leaf, ()))
    push(1, 'ext', 0, None)
    while heap:
        g, _, kind, i, j = heapq.heappop(heap)
        if kind == 'ext':
            v = ext(retained[i][1])
            tree = (retained[i][2],)  # root with one child
        else:
            v = rsum(retained[i][1], retained[j][1])
            tree = tuple(sorted(retained[i][2] + retained[j][2]))
        evaluated += 1
        if not insert(v):
            continue
        if test and functional(v) != 0:
            return dict(ok=False, fail_order=g + 1, tree=tree, evaluated=evaluated, retained=len(retained))
        k = len(retained)
        retained.append((g, v, tree))
        push(g + 1, 'ext', k, None)
        for m in range(1, k + 1):  # nonleaf retained so far, including itself
            push(g + retained[m][0], 'sum', k, m)
    return dict(ok=True, fail_order=None, tree=None, evaluated=evaluated, retained=len(retained),
                grades=[g for g, _, _ in retained])


def tree_str(t):
    # t: tuple of children (each a tuple); leaf = ()
    if t == 'leaf':
        return 'leaf'
    return '[' + ','.join(tree_str(c) for c in t) + ']' if t else '*'


def tree_size(t):
    return 1 + sum(tree_size(c) for c in t)


if __name__ == '__main__':
    args = sys.argv[1:]
    pert = None
    if '--perturb' in args:
        k = args.index('--perturb')
        pert = (int(args[k + 1]), int(args[k + 2]), Fraction(args[k + 3]))
        args = args[:k] + args[k + 4:]
    path, p = args[0], int(args[1])
    K = FieldP(int(args[2])) if len(args) > 2 else FieldQ()
    s, A, b = read_tableau(path)
    if pert:
        A[pert[0] - 1][pert[1] - 1] += pert[2]
        print('perturbed a_%d,%d by %s' % pert)
    t0 = time.time()
    r = check(A, b, p, K)
    where = 'Q' if isinstance(K, FieldQ) else 'F_%d' % K.P
    if r['ok']:
        print('%s: s = %d, all trees through order %d hold over %s (%d candidates evaluated, %d retained), %.2f s' % (
            path, s, p, where, r['evaluated'], r['retained'], time.time() - t0))
    else:
        t = r['tree']
        print('%s: s = %d, over %s first failure at order %d, tree %s (size %s) (%d candidates evaluated), %.2f s' % (
            path, s, where, r['fail_order'], tree_str(t), tree_size(t) if t != 'leaf' else 1, r['evaluated'], time.time() - t0))
