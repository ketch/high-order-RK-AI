"""Linear algebra and univariate polynomials modulo a prime P (plain Python integers)."""
import random
P = 2**61 - 1
def inv(a): return pow(a, -1, P)
def rref(M):
    """returns (reduced rows without zero rows, pivot columns)"""
    M = [[x % P for x in r] for r in M]; out = []; piv = []; n = len(M[0]) if M else 0; r = 0
    for j in range(n):
        q = next((i for i in range(r, len(M)) if M[i][j]), None)
        if q is None: continue
        M[r], M[q] = M[q], M[r]; iv = inv(M[r][j]); M[r] = [x*iv % P for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][j]:
                f = M[i][j]; M[i] = [(x-f*y) % P for x, y in zip(M[i], M[r])]
        piv.append(j); r += 1
        if r == len(M): break
    return M[:r], piv
def rank(M): return len(rref(M)[1]) if M else 0
def null(M, n):
    """basis of {v in F^n: M v = 0}"""
    if not M: return [[int(i == j) for j in range(n)] for i in range(n)]
    R, piv = rref(M); free = [j for j in range(n) if j not in piv]; N = []
    for j in free:
        v = [0]*n; v[j] = 1
        for r, q in zip(R, piv): v[q] = (-r[j]) % P
        N.append(v)
    return N
def solve(M, rhs):
    """one solution v of M v = rhs (None if there is none)"""
    n = len(M[0]); R, piv = rref([r+[b] for r, b in zip(M, rhs)])
    if n in piv: return None
    v = [0]*n
    for r, q in zip(R, piv): v[q] = r[n]
    return v
def dot(a, b): return sum(x*y for x, y in zip(a, b)) % P
def comb(cs, vs): n = len(vs[0]); return [sum(c*v[i] for c, v in zip(cs, vs)) % P for i in range(n)]
def T(M): return [list(c) for c in zip(*M)]
def det(M):
    M = [r[:] for r in M]; n = len(M); d = 1
    for j in range(n):
        q = next((i for i in range(j, n) if M[i][j] % P), None)
        if q is None: return 0
        if q != j: M[j], M[q] = M[q], M[j]; d = -d
        d = d*M[j][j] % P; iv = inv(M[j][j])
        for i in range(j+1, n):
            f = M[i][j]*iv % P
            if f: M[i] = [(x-f*y) % P for x, y in zip(M[i], M[j])]
    return d % P
# polynomials: coefficient lists, constant first
def trim(a):
    a = [x % P for x in a]
    while a and a[-1] == 0: a.pop()
    return a
def pmul(a, b):
    r = [0]*(len(a)+len(b)-1) if a and b else []
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] = (r[i+j]+x*y) % P
    return r
def pdivmod(a, b):
    a = trim(a); iv = inv(b[-1]); q = [0]*max(len(a)-len(b)+1, 0)
    while len(a) >= len(b):
        c = a[-1]*iv % P; d = len(a)-len(b); q[d] = c
        for i, x in enumerate(b): a[d+i] = (a[d+i]-c*x) % P
        a = trim(a)
    return q, a
def pgcd(a, b):
    a, b = trim(a), trim(b)
    while b: a, b = b, pdivmod(a, b)[1]
    return [x*inv(a[-1]) % P for x in a] if a else a
def pev(a, x):
    r = 0
    for c in reversed(a): r = (r*x+c) % P
    return r
def interp(xs, ys):
    """coefficients of the polynomial through the points (Newton)"""
    n = len(xs); c = list(ys)
    for k in range(1, n):
        for i in range(n-1, k-1, -1): c[i] = (c[i]-c[i-1])*inv((xs[i]-xs[i-k]) % P) % P
    r = [c[-1]]
    for i in range(n-2, -1, -1):
        r = pmul(r, [(-xs[i]) % P, 1]) ; r[0] = (r[0]+c[i]) % P
    return trim(r)
def roots(f, rnd=random):
    """set of roots in F_P with multiplicities: list of (root, mult)"""
    f = trim(f); assert f
    if len(f) < 2: return []
    def pw(a, e, m):
        r = [1]
        while e:
            if e & 1: r = pdivmod(pmul(r, a), m)[1]
            a = pdivmod(pmul(a, a), m)[1]; e >>= 1
        return r
    if len(f) == 2: return [((-f[0]*inv(f[1])) % P, 1)]
    x = pw([0, 1], P, f); x = x+[0]*(2-len(x)); x[1] = (x[1]-1) % P; g = pgcd(f, x); out = []
    def split(g):
        if len(g) < 2: return
        if len(g) == 2: out.append((-g[0]*inv(g[1])) % P); return
        while True:
            h = pw([rnd.randrange(P), 1], (P-1)//2, g); h = h+[0]*(1-len(h)); h[0] = (h[0]-1) % P; d = pgcd(g, h)
            if 1 < len(d) < len(g): split(d); split(pdivmod(g, d)[0]); return
    split(g); res = []
    for r in out:
        m = 0; q = f
        while pev(q, r) == 0 and len(q) > 1: q = pdivmod(q, [(-r) % P, 1])[0]; m += 1
        res.append((r, m))
    return sorted(res)
