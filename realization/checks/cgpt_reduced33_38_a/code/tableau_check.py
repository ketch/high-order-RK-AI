"""Check A of cgpt/order33..37: own reader and order-condition test of the stored decimal tableaux.

Usage: python3 -I tableau_check.py FILE STAGES ORDER [NRANDOM] [SEED] [ROOTS]
  - structure: strictly lower triangular, number of stages, number of entries, b given for every stage
  - nodes c = A 1, max |a_ij|, max |b_i|, the normalized bush defects (k+1) b.c^k - 1 for k = 0..ORDER+1
  - all rooted trees through order 8, plus fixed shapes and NRANDOM random trees at each order 9..ORDER+1
    (elementary weights in fixed-point integer arithmetic with 2^-1600 resolution; the decimals are read exactly)
Own code; nothing from cgpt/ is imported.
"""
import sys, random, time
from fractions import Fraction as F

S = 1600                       # fixed-point bits
ONE = 1 << S


def fx(fr):                    # Fraction -> fixed point (nearest)
    return (fr.numerator * ONE + fr.denominator // 2) // fr.denominator if fr >= 0 else -((-fr.numerator * ONE + fr.denominator // 2) // fr.denominator)


def read(path, s):
    A = {}
    b = {}
    header = []
    for line in open(path):
        if line.startswith('#'):
            header.append(line.rstrip())
            continue
        w = line.split()
        if not w:
            continue
        if w[0] == 'a':
            i, j = int(w[1]), int(w[2])
            assert 1 <= j < i <= s, ('not strictly lower triangular', i, j)
            assert (i, j) not in A
            A[i, j] = F(w[3])
        else:
            assert w[0] == 'b' and len(w) == 3
            i = int(w[1])
            assert 1 <= i <= s and i not in b
            b[i] = F(w[2])
    assert sorted(b) == list(range(1, s + 1)), 'b must list every stage'
    return A, b, header


def fmt(fr, d=3):
    if fr == 0:
        return '0'
    import math
    sgn = '-' if fr < 0 else ''
    fr = abs(fr)
    e = math.floor(math.log10(fr.numerator) - math.log10(fr.denominator))
    m = float(fr / F(10) ** e)
    if m >= 10:
        m, e = m / 10, e + 1
    return f'{sgn}{m:.{d-1}f}e{e}'


def grow(t):
    """all trees obtained by adding one leaf to t"""
    yield canon(t + ((),))
    for i, ch in enumerate(t):
        for g in grow(ch):
            yield canon(t[:i] + (g,) + t[i + 1:])


def trees_upto(n):
    """all rooted trees (canonical nested tuples of children), by order"""
    T = {1: [()]}
    for m in range(2, n + 1):
        T[m] = sorted(set(g for t in T[m - 1] for g in grow(t)), key=lambda x: (order(x), x))
    return T


_order = {}
def order(t):
    if t not in _order:
        _order[t] = 1 + sum(order(c) for c in t)
    return _order[t]


def canon(t):
    return tuple(sorted((canon(c) for c in t), key=lambda x: (order(x), x), reverse=True))


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def from_parents(par):
    """vertex 0 is the root; par[k] < k for k >= 1"""
    n = len(par) + 1
    ch = [[] for _ in range(n)]
    for k, p in enumerate(par, 1):
        ch[p].append(k)
    def build(v):
        return canon(tuple(build(c) for c in ch[v]))
    return build(0)


def random_trees(n, count, rng):
    out = set()
    tries = 0
    while len(out) < count and tries < 50 * count:
        tries += 1
        kind = rng.random()
        if kind < 0.5:        # random recursive tree
            par = [rng.randrange(k) for k in range(1, n)]
        elif kind < 0.8:      # deep: attach to one of the last three vertices
            par = [rng.randrange(max(0, k - 3), k) for k in range(1, n)]
        else:                 # bushy near the root: attach to one of the first three vertices
            par = [rng.randrange(min(k, 3)) for k in range(1, n)]
        out.add(from_parents(par))
    return sorted(out, key=lambda x: (order(x), x))


def fixed_shapes(n):
    chain = lambda m: () if m == 1 else (chain(m - 1),)
    bush = tuple(() for _ in range(n - 1))
    shapes = [bush, chain(n), canon(((), chain(n - 2))) if n >= 3 else bush,
              canon((tuple(() for _ in range(n - 2)),)) if n >= 3 else bush]
    if n >= 5:
        h = (n - 1) // 2
        shapes.append(canon((chain(h), chain(n - 1 - h))))
    return sorted(set(shapes), key=lambda x: (order(x), x))


def main():
    path, s, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    nrand = int(sys.argv[4]) if len(sys.argv) > 4 else 20
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    rng = random.Random(seed)
    t0 = time.time()
    A, b, header = read(path, s)
    print('\n'.join(header))
    print(f'file {path}: {s} stages, {len(A)} nonzero a_ij listed, {sum(1 for v in b.values() if v == 0)} b_i exactly 0')
    c = [F(0)] * (s + 1)
    for (i, j), v in A.items():
        c[i] += v
    print('max |a_ij| =', fmt(max(abs(v) for v in A.values())), ' max |b_i| =', fmt(max(abs(v) for v in b.values())),
          ' min c =', fmt(min(c[1:])), ' max c =', fmt(max(c[1:])))
    # bush conditions exactly (rational arithmetic on the decimals)
    bush = []
    for k in range(p + 2):
        bush.append((k + 1) * sum(b[i] * c[i] ** k for i in range(1, s + 1)) - 1)
    print('normalized bush defects (k+1) b.c^k - 1, k = 0..p-1: max', fmt(max(abs(v) for v in bush[:p])),
          f'; k = p: {fmt(bush[p], 12)}; k = p+1: {fmt(bush[p+1], 4)}')
    # fixed point data
    rows = [[] for _ in range(s + 1)]
    for (i, j), v in A.items():
        rows[i].append((j, fx(v)))
    bf = [0] + [fx(b[i]) for i in range(1, s + 1)]
    cache = {(): [0] + [ONE] * s}

    def Psi(t):
        if t in cache:
            return cache[t]
        vec = [0] + [ONE] * s
        for ch in t:
            u = Psi(ch)
            Au = [0] * (s + 1)
            for i in range(1, s + 1):
                Au[i] = sum(a * u[j] for j, a in rows[i]) >> S
            vec = [x * y >> S for x, y in zip(vec, Au)]
        cache[t] = vec
        return vec

    def defect(t):
        phi = sum(x * y for x, y in zip(bf, Psi(t))) >> S
        return F(abs(gamma(t) * phi - ONE), ONE)

    T = trees_upto(8)
    counts = [len(T[k]) for k in range(1, 9)]
    assert counts == [1, 1, 2, 4, 9, 20, 48, 115], counts
    worst = {}
    ntrees = 0
    for n in range(1, p + 2):
        if n <= 8:
            ts = T[n]
        else:
            ts = sorted(set(fixed_shapes(n)) | set(random_trees(n, nrand, rng)), key=lambda x: (order(x), x))
        ds = [defect(t) for t in ts]
        ntrees += len(ts)
        worst[n] = (max(ds), min(ds), len(ts))
        if n >= 9 and len(cache) > 20000:
            cache.clear()
            cache[()] = [0] + [ONE] * s
    for n in range(1, p + 2):
        mx, mn, k = worst[n]
        tag = 'ORDER p+1' if n == p + 1 else ''
        print(f'  order {n:2d}: {k:4d} trees, max relative defect {fmt(mx)}, min {fmt(mn)} {tag}')
    upto = max(worst[n][0] for n in range(1, p + 1))
    print(f'RESULT: {ntrees} trees; through order {p} max |gamma Phi - 1| = {fmt(upto)}; '
          f'order {p+1}: max {fmt(worst[p+1][0])}, {worst[p+1][2]} trees; time {time.time()-t0:.0f} s')


if __name__ == '__main__':
    main()
