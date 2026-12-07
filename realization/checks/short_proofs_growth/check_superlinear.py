"""Checks for CHECK_SUPERLINEAR.md. Run in this directory: python3 check_superlinear.py (exact arithmetic)."""
import glob
import itertools
import math


def dmin(j):                                   # smallest delta with j+1 <= delta^2+3 delta+1
    d = 0
    while j + 1 > d*d + 3*d + 1:
        d += 1
    return d


# 1. Step 5: the largest sum of max(f-1,0), by enumeration of all orders of the new stages
for delta in range(0, 5):
    for a in range(0, delta + 1):
        best, steps = 0, a + (a + 2) + (delta - a)
        for ups in itertools.combinations(range(steps), a):
            rest = [i for i in range(steps) if i not in ups]
            for flat in itertools.combinations(rest, delta - a):
                f, tot = 2, 1
                for i in range(steps):
                    f += 1 if i in ups else (0 if i in flat else -1)
                    tot += max(f - 1, 0)
                best = max(best, tot)
        assert best == (a + 1)*(delta + 1)
print("Step 5: ok")


# 2. Corollary and table. start: dim at k = 5; growth by lem:two and thm:super
def gmin(k):                                   # Theorem 2 of superlinear/general/NOTES.md (not in the LaTeX text)
    g = 0
    while k + 1 > 6*(g + 1)**2 + g:
        g += 1
    return g


def grow(start, K):
    d = dict(start)
    for k in range(max(d) + 1, K + 1):
        d[k] = max(d[k-1] + max(2, gmin(k-1) if SINGLE else 0), d[k-2] + dmin(k-2))
    return d[K]


COL = {0: 0, 1: 0, 2: 1, 3: 2, 4: 3, 5: 5}      # lem:growth, cor:surplus (also rows if h = 0)
ROW = {0: 0, 1: 1, 2: 2, 3: 3, 4: 4, 5: 5}      # rows, h != 0
ROW0 = {0: 0, 1: 1, 2: 2, 3: 3, 4: 5, 5: 6}     # rows, h != 0, no end column


def bound(p):
    q, E = p//2, p//2 + 1 + grow(COL, p//2)
    if p % 2 == 0:
        return E + min(grow(s, q - 1) for s in (COL, ROW, ROW0))
    return E + min(1 + grow(COL, q), 1 + grow(ROW, q), grow(ROW0, q))


old = lambda p: 5*(p//2) - (11 if p % 2 == 0 else 8)
P = (60, 80, 100, 200, 500, 1000)
assert [old(p) for p in P] == [139, 189, 239, 489, 1239, 2489]
for SINGLE, expect in ((True, [139, 199, 267, 701, 2673, 7494]), (False, [139, 199, 267, 699, 2669, 7487])):
    assert [bound(p) for p in P] == expect
    assert min(p for p in range(12, 90) if bound(p) > old(p)) == 62
    print("lem:two and thm:super", "and the single-step Theorem 2:" if SINGLE else "only:", expect)
for p in range(6, 3001):
    q = p//2
    plain = lambda K: sum(dmin(j) for j in range(K - 2, -1, -2))
    if p <= 600 or p % 100 == 0:
        c = 2/3*(q - 3)**1.5 - q/2
        assert q + 1 + plain(q) + plain(p - 1 - q) >= c - 1e-9
        for k in (q, p - 1 - q):
            assert plain(k) >= (k - 2)**1.5/3 - 0.75*k - 1e-9
print("corollary: ok; constant", 1/(3*math.sqrt(2)))


# 3. Steps 1 to 5 on examples, modulo a prime, with columns tagged by their polynomials
def echelon(rows, M):
    """reduced list {pivot: row}"""
    B = {}
    for v in rows:
        v = [x % M for x in v]
        for i in range(len(v)):
            if v[i]:
                if i in B:
                    m, w = v[i], B[i]
                    v = [(x - m*y) % M for x, y in zip(v, w)]
                else:
                    inv = pow(v[i], -1, M)
                    B[i] = [x*inv % M for x in v]
                    break
    return B


def test(A, D, z, K, M, name):
    """K: largest degree for which lem:sep gives unique polynomials"""
    n, L = len(z), K + 1
    nz = [[(l, A[i][l]) for l in range(i) if A[i][l]] for i in range(n)]
    inv = [0] + [pow(i, -1, M) for i in range(1, L + 1)]

    def mA(v):
        return [sum(a*v[l] for l, a in nz[i]) % M for i in range(n)] + \
               [0] + [v[n+i]*inv[i+1] % M for i in range(L - 1)]

    def mD(v):
        return [D[i]*v[i] % M for i in range(n)] + [0] + v[n:n+L-1]

    E = [echelon([list(z) + [1] + [0]*(L-1)], M)]
    for k in range(1, K + 1):
        old_ = list(E[-1].values())
        E.append(echelon(old_ + [g(v) for v in old_ for g in (mA, mD)], M))
    assert all(max(e) < n for e in E)          # a pivot >= n: the zero column has a nonzero polynomial
    F = []
    for e in E:                                # kernel of the polynomial map
        sw = echelon([v[n:] + v[:n] for v in e.values()], M)
        F.append(echelon([v[L:] + v[:L] for i, v in sw.items() if i >= L], M))
    dF = [len(f) for f in F]
    assert all(len(E[i]) == i + 1 + dF[i] for i in range(K + 1))
    poly = lambda i, s: echelon([v[n:] for q, v in E[i].items() if q >= s], M)
    blocks = 0
    for j in range(K - 1):
        delta = dF[j+2] - dF[j]
        assert j + 1 <= delta**2 + 3*delta + 1
        nE, nF, G = set(E[j+2]) - set(E[j]), set(F[j+2]) - set(F[j]), set(E[j]) - set(F[j])
        assert len(nE) == delta + 2 and len(nF) == delta and len(G) == j + 1
        a = len(nF - nE)
        assert G & (nE | nF) == nF - nE
        cuts, total = sorted(nE | nF), 0
        for s, t in zip([0] + [x + 1 for x in cuts], cuts + [n]):   # block = stages s..t-1 (from 0)
            Pj, Pn, Pq = poly(j, s), poly(j+2, s), poly(j+2, t)
            f = len(Pn) - len(Pj)
            assert f == sum(x >= s for x in nE) - sum(x >= s for x in nF) >= 0
            J2 = [[0, 0] + [v[i]*inv[i+1]*inv[i+2] % M for i in range(L-2)] for v in Pj.values()]
            assert len(echelon(list(Pq.values()) + J2, M)) == len(Pq)           # eq:pass
            assert not Pj or len(Pq) > len(Pj)                                  # strict
            assert sum(s <= x < t for x in G) <= max(f - 1, 0)
            total += max(f - 1, 0)
            blocks += 1
        assert total <= (a + 1)*(delta + 1)
    print(f"{name}: dim F = {dF}, {blocks} blocks ok")


def both(A, c, eta, b, p, M, name):
    n = len(c)
    test(A, c, eta, p//2, M, name + " columns")
    Ar = [[A[n-1-l][n-1-i] for l in range(n)] for i in range(n)]
    h = [(sum(b[i]*A[i][l] for i in range(n)) - b[l]*(1 - c[l])) % M for l in range(n)]
    test(Ar, [(1 - x) % M for x in c[::-1]], b[::-1], (p-1)//2, M, name + f" rows (h {'!=' if any(h) else '='} 0)")


def extrapolation(p, M):
    n = p*(p-1)//2 + 1
    A, c, b, pos = [[0]*n for _ in range(n)], [0]*n, [0]*n, 1
    for m in range(1, p + 1):
        w = 1
        for l in range(1, p + 1):
            if l != m:
                w = w*m*pow(m - l, -1, M) % M
        st, hh = [0] + list(range(pos, pos + m - 1)), pow(m, -1, M)
        pos += m - 1
        for i, x in enumerate(st):
            b[x] = (b[x] + w*hh) % M
            if i:
                c[x] = i*hh % M
                for y in st[:i]:
                    A[x][y] = hh
    assert pos == n
    return A, c, [1]*n, b


M = 2**31 - 1
for p in (6, 8, 10, 12, 13):
    both(*extrapolation(p, M), p, M, f"extrapolation p={p}, {p*(p-1)//2+1} stages")
for pr in (463, 1231):
    (name,), n = glob.glob(f"../order10_short/tableau_F{pr}_*.txt"), 14
    A, vec = [[0]*n for _ in range(n)], {s: [None]*n for s in ("c", "eta", "b")}
    for t in (line.split() for line in open(name)):
        if t[0] == "a":
            A[int(t[1])-1][int(t[2])-1] = int(t[3])
        elif t[0] != "#":
            vec[t[0]][int(t[1])-1] = int(t[2])
    both(A, vec["c"], vec["eta"], vec["b"], 10, pr, f"14 stages, F_{pr}")
