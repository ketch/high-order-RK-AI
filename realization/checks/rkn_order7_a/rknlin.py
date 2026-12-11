"""Own implementation (check A) of the word/cut spaces of realization/rkn/NOTES.md Section 3.1, for testing the
lemmas of realization/rkn/order7/NOTES.md Section 4 on known methods. mpmath, 80 digits."""
import mpmath as mp
from fractions import Fraction
mp.mp.dps = 80

def load(path):
    A = {}; c = {}; d = {}; b = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        val = mp.mpf(Fraction(f[-1]).numerator) / Fraction(f[-1]).denominator if '/' in f[-1] or ('.' not in f[-1] and 'e' not in f[-1].lower()) else mp.mpf(f[-1])
        if f[0] == 'a': A[(int(f[1]), int(f[2]))] = val
        elif f[0] == 'c': c[int(f[1])] = val
        elif f[0] == 'd': d[int(f[1])] = val
        elif f[0] == 'b': b[int(f[1])] = val
    n = max(c) if c else max(d)
    Am = mp.zeros(n, n)
    for (i, j), v in A.items(): Am[i-1, j-1] = v
    cv = mp.matrix([c.get(i, mp.mpf(0)) for i in range(1, n+1)])
    dv = mp.matrix([[d.get(i, mp.mpf(0)) for i in range(1, n+1)]])
    bv = mp.matrix([[b.get(i, mp.mpf(0)) for i in range(1, n+1)]])
    return Am, cv, dv, bv

def words(m):
    """words of degree exactly m in letters 'A' (2) and 'C' (1)"""
    if m < 0: return []
    if m == 0: return ['']
    return ['C' + w for w in words(m-1)] + ['A' + w for w in words(m-2)]

def words_le(m):
    return [w for k in range(m+1) for w in words(k)]

def col(w, A, c, x):
    """w applied to column x (rightmost letter first)"""
    y = x.copy()
    for L in reversed(w):
        y = A*y if L == 'A' else mp.matrix([c[i]*y[i] for i in range(len(c))])
    return y

def row(r, w, A, c):
    """row r times word w (leftmost letter first)"""
    y = r.copy()
    for L in w:
        y = y*A if L == 'A' else mp.matrix([[y[i]*c[i] for i in range(len(c))]])
    return y

# polynomials (as callables on mp numbers) p_m = (J*)^2 t^m
def p_m(m, t):
    return ((1-t) - (1-t**(m+2))/(m+2))/(m+1)

def C_(c, y):  # diag(c) y for column
    return mp.matrix([c[i]*y[i] for i in range(len(c))])

def spaces(A, c, d, b):
    n = len(c); one = mp.matrix([1]*n)
    nu = lambda j: (lambda y: A*col('C'*j, A, c, y) - mp.matrix([c[i]**(j+2)/((j+1)*(j+2))*y[i] for i in range(n)]))
    rho = lambda j: row(d, 'C'*j + 'A', A, c) - mp.matrix([[d[i]*p_m(j, c[i]) for i in range(n)]])
    I_C = mp.matrix([[d[i]*(1-c[i]) for i in range(n)]])
    bhat = b - I_C
    def E(l): return [col(w, A, c, one) for w in words_le(l)]
    def F(l):
        out = []
        for j in range(0, l-1):
            for u in words_le(l - j - 2):
                out.append(col(u, A, c, nu(j)(one)))
        return out
    def Eh(k): return [row(d, u, A, c).T for u in words_le(k)] + [row(b, u, A, c).T for u in words_le(k-1)]
    def Fh(k):
        out = []
        for j in range(0, k-1):
            for u in words_le(k - j - 2):
                out.append(row(rho(j), u, A, c).T)
        for u in words_le(k-1):
            out.append(row(bhat, u, A, c).T)
        return out
    return E, F, Eh, Fh, nu, rho, bhat

def rank(vecs, n, tol=mp.mpf('1e-30')):
    if not vecs: return 0, []
    M = mp.matrix(n, len(vecs))
    for k, v in enumerate(vecs):
        for i in range(n): M[i, k] = v[i]
    s = mp.svd_r(M, compute_uv=False)
    s = sorted([abs(x) for x in s], reverse=True)
    r = sum(1 for x in s if x > tol*max(1, s[0]))
    return r, s

def in_span(x, vecs, n, tol=mp.mpf('1e-30')):
    r0, _ = rank(vecs, n, tol); r1, s = rank(vecs + [x], n, tol)
    return r1 == r0

def lin_residual(A, c, d, b, p):
    n = len(c); one = mp.matrix([1]*n)
    worst = mp.mpf(0)
    import sympy as sp
    t = sp.symbols('t')
    def Q(w):
        q = sp.Integer(1)
        for L in reversed(w):
            q = sp.integrate(sp.integrate(q, (t, 0, t)), (t, 0, t)) if L == 'A' else t*q
        return sp.expand(q)
    for w in words_le(p-1):
        q = Q(w); val = (d*col(w, A, c, one))[0]
        exact = sp.integrate(q, (t, 0, 1)); worst = max(worst, abs(val - mp.mpf(sp.Rational(exact).p)/sp.Rational(exact).q))
        if len(w) >= 0 and sum(2 if L == 'A' else 1 for L in w) <= p-2:
            ex2 = sp.integrate((1-t)*q, (t, 0, 1)); val2 = (b*col(w, A, c, one))[0]
            worst = max(worst, abs(val2 - mp.mpf(sp.Rational(ex2).p)/sp.Rational(ex2).q))
    return worst
