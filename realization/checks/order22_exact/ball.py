"""Own tools on top of python-flint balls (arb): forward gradients, linear solver, Newton, Krawczyk, polynomials.
No code is shared with iv.py / ball.py of the other folders."""
from flint import arb, arb_mat, fmpq, ctx
from fractions import Fraction
from math import factorial
def setprec(bits): ctx.prec = bits
def R(x):
    if isinstance(x, (arb, D)): return x
    if isinstance(x, Fraction): return arb(fmpq(x.numerator, x.denominator))
    if isinstance(x, str): f = Fraction(x); return arb(fmpq(f.numerator, f.denominator))
    return arb(x)
class D:
    """value and gradient"""
    __slots__ = ('v', 'g')
    def __init__(s, v, g): s.v, s.g = v, g
    def __neg__(s): return D(-s.v, [-a for a in s.g])
    def __add__(s, o): return D(s.v+o.v, [a+b for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v+R(o), s.g)
    __radd__ = __add__
    def __sub__(s, o): return s+(-o if isinstance(o, D) else -R(o))
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if isinstance(o, D): return D(s.v*o.v, [s.v*b+a*o.v for a, b in zip(s.g, o.g)])
        o = R(o); return D(s.v*o, [a*o for a in s.g])
    __rmul__ = __mul__
    def inv(s): chk(s.v); i = 1/s.v; m = -i*i; return D(i, [m*a for a in s.g])
    def __truediv__(s, o):
        if isinstance(o, D): return s*o.inv()
        o = R(o); chk(o); return s*(1/o)
    def __rtruediv__(s, o): return s.inv()*o
def val(x): return x.v if isinstance(x, D) else R(x)
def chk(x):
    if val(x).contains(0): raise ZeroDivisionError('ball contains 0')
def mid(x): return val(x).mid()
def dot(a, b):
    s = R(0)
    for x, y in zip(a, b): s = s+(R(x)*R(y))
    return s
def solve(M, B):
    """X with M X = B; elimination, the pivot is the entry with the largest lower bound of abs; fails if it contains 0"""
    n = len(M); T = [[R(x) for x in r]+[R(x) for x in q] for r, q in zip(M, B)]; w = len(T[0]); assert all(len(r) == n for r in M)
    for c in range(n):
        k = max(range(c, n), key=lambda i: val(T[i][c]).abs_lower()); T[c], T[k] = T[k], T[c]; p = T[c][c]; chk(p); ip = 1/p
        T[c] = T[c][:c+1]+[x*ip for x in T[c][c+1:]]
        for i in range(n):
            if i != c:
                q = T[i][c]
                for j in range(c+1, w): T[i][j] = T[i][j]-q*T[c][j]
    return [r[n:] for r in T]
def indep(X): n = len(X); return [D(x, [arb(int(i == j)) for j in range(n)]) for i, x in enumerate(X)]
def jac(F, X): f = [x if isinstance(x, D) else D(R(x), [arb(0)]*len(X)) for x in F(indep(X))]; return [x.v for x in f], [x.g for x in f]
def newton(F, x, steps, log=print):
    for _ in range(steps):
        x = [mid(v) for v in x]; f, J = jac(F, x); d = solve([[mid(a) for a in r] for r in J], [[mid(a)] for a in f]); x = [mid(a-b[0]) for a, b in zip(x, d)]
        log('   Newton: max|F| %s  max|step| %s' % (max(abs(a) for a in f).str(3, radius=False), max(abs(b[0]) for b in d).str(3, radius=False)))
    return x
def krawczyk(F, x0, r, log=print):
    """componentwise test: K = x0 - Y F(x0) + (1 - Y F'(X))(X - x0) in the interior of X = x0 + [-r,r]^n. Returns K (the enclosure of the only zero in X)."""
    n = len(x0); x0 = [mid(v) for v in x0]; r = R(r).upper(); X = [arb(a, r) for a in x0]
    _, J0 = jac(F, x0); Y = [[mid(a) for a in q] for q in solve([[mid(a) for a in q] for q in J0], [[int(i == j) for j in range(n)] for i in range(n)])]
    f0 = [val(a) for a in F(x0)]; _, J = jac(F, X); ball = arb(0, r); K = []; norm = arb(0)
    for i in range(n):
        s = -dot(Y[i], f0); t = arb(0)
        for j in range(n):
            e = -dot(Y[i], [J[k][j] for k in range(n)])+int(i == j); t += abs(e).upper(); s += e*ball
        K.append(s); norm = norm.max(t) if hasattr(norm, 'max') else max(norm, t)
    ok = all(bool(abs(k).upper() < r) for k in K)
    log('   Krawczyk n=%d: radius %s, max|K-x0| <= %s, norm(1-YF\') <= %s : %s' % (n, r.str(3, radius=False), max(abs(k).upper() for k in K).str(3, radius=False), norm.str(3, radius=False), 'PASSED' if ok else 'FAILED'))
    if not ok: raise ArithmeticError('Krawczyk test failed')
    return [a+k for a, k in zip(x0, K)]
# polynomials: coefficient lists
def mul(f, g):
    r = [R(0)]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = r[i+j]+a*b
    return r
def prod(*F):
    r = [R(1)]
    for f in F: r = mul(r, f)
    return r
def lin(x): return [-x, R(1)]
def J(f): return [R(0)]+[a*Fraction(1, i+1) if isinstance(a, D) else R(a)/(i+1) for i, a in enumerate(f)]
def dif(f): return [a*i for i, a in enumerate(f)][1:]
def ev(f, x):
    r = R(0)
    for a in reversed(f): r = r*x+a
    return r
def comb(*S):
    n = max(len(f) for c, f in S); return [dot([c for c, f in S if len(f) > k], [f[k] for c, f in S if len(f) > k]) for k in range(n)]
def shift(f, k=1): return [R(0)]*k+list(f)
def pows(x, n):
    r = [R(1)]
    for _ in range(n): r.append(r[-1]*x)
    return r
def B(g, f):
    """int_0^1 g(1-t) f(t) dt"""
    return dot(g, [dot(f, [Fraction(factorial(i)*factorial(j), factorial(i+j+1)) for j in range(len(f))]) for i in range(len(g))])
def ap(nu, f): assert len(f) <= len(nu); return dot(nu, f)
