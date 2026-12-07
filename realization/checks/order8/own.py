"""Exact linear algebra modulo a prime and a class for data (A, C, eta, b) of index m; every space is computed from its definition.  Used by methods.py and extremal.py."""
from math import factorial
class Field:
    def __init__(s, P): s.P = P
    def inv(s, x): assert x % s.P; return pow(x, -1, s.P)
    def fr(s, n, d=1): return n*s.inv(d) % s.P
    def ech(s, rows, lo=0, hi=None):
        """reduced echelon form of rows w.r.t. columns lo..hi-1: (rows with pivots, pivots, remaining rows)"""
        P = s.P; M = [[x % P for x in r] for r in rows]; hi = hi if hi is not None else (len(M[0]) if M else 0); B, pc = [], []
        for c in range(lo, hi):
            k = next((i for i, r in enumerate(M) if r[c]), None)
            if k is None: continue
            r = M.pop(k); f = s.inv(r[c]); r = [x*f % P for x in r]; el = lambda v: [(x - v[c]*y) % P for x, y in zip(v, r)] if v[c] else v
            M = [el(v) for v in M]; B = [el(v) for v in B]; M = [v for v in M if any(v)]; B.append(r); pc.append(c)
        return B, pc, M
    def rank(s, rows): return len(s.ech(rows)[0]) if rows else 0
    def ker(s, rows, n):
        B, pc, _ = s.ech(rows, 0, n) if rows else ([], [], []); out = []
        for c in range(n):
            if c in pc: continue
            v = [0]*n; v[c] = 1
            for b, p in zip(B, pc): v[p] = -b[c] % s.P
            out.append(v)
        return out
    def solve(s, rows, n):
        """rows (coefficients | rhs) -> (particular solution, kernel), or None if inconsistent"""
        B, pc, rest = s.ech(rows, 0, n)
        if any(r[n] for r in rest): return None
        x = [0]*n
        for b, p in zip(B, pc): x[p] = b[n]
        return x, s.ker([b[:n] for b in B], n)
class Datum:
    """opening data for columns: shift mu, model A x^i = x^(i+1)/(mu+i+1), C = multiplication by x.  S[k] = rows (vector | coefficients of x^0..x^kmax)."""
    def __init__(D, F, A, c, eta, b, m, p, mu=0, refl=None, kmax=None):
        D.F, D.A, D.c, D.eta, D.b, D.m, D.p, D.mu, D.s = F, A, [x % F.P for x in c], eta, b, m, p, mu, len(c); D.K = kmax or p - 1; s, P = D.s, F.P
        assert all(A[i][j] % P == 0 for i in range(s) for j in range(i, s))
        cur = [list(eta) + [1] + [0]*D.K]; D.S = [cur]; new = cur
        for k in range(D.K):
            new = [f for r in D.S[k] for f in (D.lA(r), D.lC(r))]; D.S.append(F.ech(D.S[k] + new)[0])
        D.Fk = [[r[:s] for r in F.ech(B, s, s + D.K + 1)[2]] for B in D.S]; D.f = [len(x) for x in D.Fk]
        D.e = [F.rank([r[:s] for r in B]) for B in D.S]
        D.sep = [len(B) == e for B, e in zip(D.S, D.e)]                         # (0,P) in S_k => P = 0
        D.R = refl
    def Av(D, v): return [sum(x*y for x, y in zip(r, v)) % D.F.P for r in D.A]
    def lA(D, r): s = D.s; return D.Av(r[:s]) + [0] + [r[s + i]*D.F.inv(D.mu + i + 1) % D.F.P for i in range(D.K)]
    def lC(D, r): s = D.s; return [x*y % D.F.P for x, y in zip(D.c, r[:s])] + [0] + r[s:s + D.K]
    def reflect(D):
        """rows b w as columns: A^T, I-C, b^T, reversed stages, shift m (only for mu = 0)"""
        assert D.mu == 0; s = D.s; rv = range(s - 1, -1, -1)
        return Datum(D.F, [[D.A[j][i] for j in rv] for i in rv], [1 - D.c[i] for i in rv], [D.b[i] for i in rv], [D.eta[i] for i in rv], D.m, D.p, D.m, kmax=D.K)
    def violations(D, L):
        """b w eta = l_m(w^ 1) for all 2^(L+1)-1 words of length <= L in A and C separately (A eta = C eta not used)"""
        P, F = D.F.P, D.F; lev = [(D.eta, 1)]; bad = []; n = 0
        for k in range(L + 1):
            # l_m(t^k) = k!/(m+k+1)!
            ex = factorial(k)*F.inv(factorial(D.m + k + 1)) % P; bad.append(sum((sum(x*y for x, y in zip(D.b, v)) - q*ex) % P != 0 for v, q in lev)); n += len(lev)
            lev = [z for v, q in lev for z in ((D.Av(v), q*F.inv(k + 1) % P), ([x*y % P for x, y in zip(D.c, v)], q))]
        assert n == 2**(L + 1) - 1; return bad
    def irreducible(D): return D.e[-1] == D.s or D.closure() == D.s
    def closure(D):
        B = [list(D.eta)]
        while True:
            N = D.F.ech(B + [D.Av(v) for v in B] + [[x*y for x, y in zip(D.c, v)] for v in B])[0]
            if len(N) == len(B): return len(N)
            B = N
    def rows(D, k, r):
        """rows on stages 2..r killing F_k (index 0 = stage 1 set to 0)"""
        return [[0] + v + [0]*(D.s - r) for v in D.F.ker([x[1:r] for x in D.Fk[k]], r - 1)]
    def low(D, k):
        """nonzero elements of S_k whose vector vanishes on as many first stages as possible: (number of zero stages, (vector | polynomial))"""
        r = D.F.ech(D.S[k], 0, D.s)[0][-1]; return next(i for i in range(D.s) if r[i]), r
    def dot(D, u, v): return sum(x*y for x, y in zip(u, v)) % D.F.P
    def mom(D, u, n):
        z, o = D.eta, []
        for _ in range(n): z = [x*y % D.F.P for x, y in zip(D.c, z)]; o.append(D.dot(u, z))
        return o
def types(D, v, q):
    """types of the moments M_1..M_q of a row v supported on stages 1..q+1 (nodes D.c)"""
    M = [None] + D.mom(v, q); P = D.F.P; c = D.c[q]; T = []
    if not any(M[2:]): T.append('o')
    if not any(M[3:]): T.append('i')
    if not any(M[2:q]): T.append('ii')
    if c and D.c[q - 1] == c and all((M[k + 1] - c*M[k]) % P == 0 for k in range(1, q)): T.append('iii')
    return M[1:], T
def check_lemmas(D, name, rmax=None):
    """all preliminary lemmas that make sense, for the columns of D (call again with D.reflect()).  D: order D.p, shift D.mu"""
    F, P, s = D.F, D.F.P, D.s; Ae = [x*(D.mu + 1) % P for x in D.Av(D.eta)]; h = any((x - y*z) % P for x, y, z in zip(Ae, D.c, D.eta))
    for k in range(1, D.p - 1): assert D.f[k] >= k - 1 + h, 'growth'                  # F_j != F_{j+1} as long as j <= p-2 ... (b C eta != 0)
    irr = D.irreducible(); out = []
    if irr and not h:
        for r in range(1, min(s, D.K) + 1):
            assert not D.rows(r, r), '(4)'
            if r >= 2: w = D.rows(r - 1, r); assert len(w) <= 1 and all(u[r - 1] for u in w), '(4b)'
        for q in range(4, min(s - 1, D.K) + 1):
            for u in D.rows(q, q + 1):
                M, T = types(D, u, q); assert T and not (q >= 5 and T == ['iii']); out.append((q, T))
    print(f'  {name}: s={s} shift={D.mu} irreducible={irr} [first relation holds: {not h}] dim E {D.e[:D.p//2+2]} dim F {D.f[:D.p//2+2]} separated {sum(D.sep)-1}; rows on q+1 stages killing F_q (q, type): {out}')
    return irr, h
