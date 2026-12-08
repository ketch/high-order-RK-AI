"""Order conditions for all rooted trees (own program).
Every tree with more than one vertex is written once as t = t' o c: c is the child of the root with the largest index,
t' is t without this child.  Phi(root) = 1, Phi(t' o c) = Phi(t') * (A Phi(c)), gamma(t) = |t| * product of gamma(children).
usage: treetest.py FILE ORDER [i j eps]     (decimal file with lines a i j value, b i value; fixed point, 400 bits)"""
import sys, time
from fractions import Fraction
COUNTS = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381]


def run(A, b, order, reduce_, defect, one, each):
    """A: rows with entries only for nonzero coefficients [(j, a_ij)]; calls each(n, number of trees, list of defects)"""
    s = len(b)
    bb = [(i, x) for i, x in enumerate(b) if x]
    phi, aphi, big, gch, size = [], [], [], [], []
    by = {1: [0]}

    def put(v, g, n, last):
        phi.append(v if n < order else None)
        gch.append(g)
        big.append(last)
        size.append(n)
        aphi.append([reduce_(sum(a * v[j] for j, a in row)) for row in A] if n < order else None)
        return defect(sum(x * v[i] for i, x in bb), g * n)
    d = put([one] * s, 1, 1, -1)
    each(1, 1, [d])
    for n in range(2, order + 1):
        by[n] = []
        ds = []
        for k in range(1, n):                       # k = |c|
            for c in by[k]:
                ac, gc = aphi[c], gch[c] * k
                for tp in by[n - k]:
                    if big[tp] <= c:
                        v = [reduce_(x * y) for x, y in zip(phi[tp], ac)]
                        ds.append(put(v, gch[tp] * gc, n, c))
                        by[n].append(len(phi) - 1)
        assert len(ds) == COUNTS[n]
        each(n, len(ds), ds)


def fixed(A, b, order, bits=400, out=print):
    """A, b: Fractions.  Returns {order: (number, largest |gamma b.Phi - 1|, smallest)}"""
    one = 1 << bits
    f = lambda x: (x.numerator << bits) // x.denominator
    AA = [[(j, f(x)) for j, x in enumerate(r) if x] for r in A]
    res, t0 = {}, time.time()

    def each(n, cnt, ds):
        res[n] = (cnt, max(ds), min(ds))
        out(f"order {n:2d}: {cnt:6d} trees, |gamma b.Phi - 1| between {min(ds):.2e} and {max(ds):.2e}  ({time.time()-t0:.0f} s)")
    run(AA, [f(x) for x in b], order, lambda x: x >> bits,
        lambda x, g: abs(float(Fraction((x >> bits) * g - one, one))), one, each)
    return res


def modp(A, b, order, p):
    """A, b: integers modulo p.  Returns {order: (number, number of failing conditions)}"""
    AA = [[(j, x % p) for j, x in enumerate(r) if x % p] for r in A]
    res = {}
    run(AA, [x % p for x in b], order, lambda x: x % p, lambda x, g: (x * g - 1) % p != 0, 1,
        lambda n, cnt, ds: res.__setitem__(n, (cnt, sum(ds))))
    return res


def read(fn):
    a, b, s = {}, {}, 0
    for line in open(fn):
        w = line.split()
        if not w or w[0] == '#':
            continue
        if w[0] == 'a':
            i, j = int(w[1]), int(w[2])
            assert i > j >= 1 and (i, j) not in a
            a[i, j] = Fraction(w[3])
            s = max(s, i)
        else:
            assert w[0] == 'b'
            b[int(w[1])] = Fraction(w[2])
            s = max(s, int(w[1]))
    z = Fraction(0)
    return [[a.get((i, j), z) for j in range(1, s + 1)] for i in range(1, s + 1)], [b.get(i, z) for i in range(1, s + 1)]


if __name__ == "__main__":
    A, b = read(sys.argv[1])
    print("stages", len(b), " max|a|", float(max(abs(x) for r in A for x in r)), " max|b|", float(max(map(abs, b))))
    if len(sys.argv) > 3:
        i, j, eps = int(sys.argv[3]), int(sys.argv[4]), Fraction(sys.argv[5])
        A[i - 1][j - 1] += eps
        A[i - 1][0] -= eps
        print(f"control: a[{i},{j}] changed by {float(eps)}, a[{i},1] by the opposite number")
    r = fixed(A, b, int(sys.argv[2]))
    print("trees in total", sum(v[0] for v in r.values()), " largest defect", max(v[1] for v in r.values()))
