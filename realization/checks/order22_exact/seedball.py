"""Replacement for checks/one_more_order12_nonlinear/ball.py with the same interface, on top of python-flint balls (arb).
seed22own.py puts it into sys.modules['ball'], so that refine.py and halves.py run with another arithmetic and with more bits."""
from flint import arb, fmpq, ctx
from fractions import Fraction
import math
P = 4000; ctx.prec = P; ONE = 1 << P; SC = arb(2)**P
class B:
    __slots__ = ('x',)
    def __init__(s, m, r=0): s.x = m if isinstance(m, arb) else (arb(arb(m)/SC, arb(r)/SC) if r else arb(m)/SC)
    m = property(lambda s: int((s.x.mid()*SC).floor().unique_fmpz()))
    r = property(lambda s: 0 if s.x.rad().is_zero() else int((s.x.rad()*SC).upper().ceil().unique_fmpz())+1)
    def __neg__(s): return B(-s.x)
    def has0(s): return s.x.contains(0)
    def mid(s): return B(s.x.mid())
    def mag(s): return int((abs(s.x).upper()*SC).ceil().unique_fmpz())
def op(f, rev=False):
    def g(s, o):
        if isinstance(o, D): return NotImplemented
        o = Q(o); return B(f(o.x, s.x) if rev else f(s.x, o.x))
    return g
def div(a, b):
    if b.contains(0): raise ZeroDivisionError('divisor ball contains 0')
    return a/b
B.__add__ = B.__radd__ = op(lambda a, b: a+b); B.__sub__ = op(lambda a, b: a-b); B.__rsub__ = op(lambda a, b: a-b, True); B.__mul__ = B.__rmul__ = op(lambda a, b: a*b); B.__truediv__ = op(div); B.__rtruediv__ = op(div, True)
def Q(x):
    if isinstance(x, B): return x
    if isinstance(x, float): raise TypeError('float')
    x = Fraction(x); return B(arb(fmpq(x.numerator, x.denominator)))
def lg(n):
    if n == 0: return '0'
    k = max(0, abs(n).bit_length()-60); l = math.log10(abs(n) >> k)+(k-P)*math.log10(2); e = math.floor(l); return '%s%.2fe%d' % ('-' if n < 0 else '', 10**(l-e), e)
class D:
    __slots__ = ('v', 'g')
    def __init__(s, v, g): s.v, s.g = v, g
    def __add__(s, o): return D(s.v+o.v, [a+b for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v+o, s.g)
    __radd__ = __add__
    def __neg__(s): return D(-s.v, [-a for a in s.g])
    def __sub__(s, o): return s+(-o if isinstance(o, D) else -Q(o))
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o): return D(s.v*o.v, [s.v*b+a*o.v for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v*o, [a*o for a in s.g])
    __rmul__ = __mul__
    def __truediv__(s, o):
        if not isinstance(o, D): return D(s.v/o, [a/o for a in s.g])
        q = s.v/o.v; return D(q, [(a-q*b)/o.v for a, b in zip(s.g, o.g)])
    def __rtruediv__(s, o): q = o/s.v; return D(q, [-(q*b)/s.v for b in s.g])
def val(x): return x.v if isinstance(x, D) else Q(x)
def zero(q): return not isinstance(q, D) and Q(q).x.is_zero()
def variables(X): n = len(X); return [D(x, [Q(int(i == j)) for j in range(n)]) for i, x in enumerate(X)]
def solve(M, R):
    n = len(M); T = [list(a)+list(b) for a, b in zip(M, R)]; w = len(T[0])
    for c in range(n):
        k = max(range(c, n), key=lambda i: val(T[i][c]).x.abs_lower()); T[c], T[k] = T[k], T[c]; p = T[c][c]; T[c] = [None]*(c+1)+[x/p for x in T[c][c+1:]]
        for i in range(n):
            q = T[i][c]
            if i != c and not zero(q): T[i] = [None]*(c+1)+[T[i][j]-q*T[c][j] for j in range(c+1, w)]
    return [r[n:] for r in T]
def krawczyk(F, x0, radius, log=print, must=True):
    n = len(x0); x0 = [v.x.mid() for v in x0]; r = (arb(radius)/SC).upper(); pt = [B(v) for v in x0]
    Y = [[e.x.mid() for e in q] for q in solve([[e.mid() for e in f.g] for f in F(variables(pt))], [[Q(int(i == j)) for j in range(n)] for i in range(n)])]
    f0 = [val(f).x for f in F(pt)]; J = [[e.x for e in f.g] for f in F(variables([B(arb(v, r)) for v in x0]))]; K = []; box = arb(0, r)
    for i in range(n):
        s = -sum((Y[i][k]*f0[k] for k in range(n)), arb(0))
        for j in range(n): s += (int(i == j)-sum((Y[i][k]*J[k][j] for k in range(n)), arb(0)))*box
        K.append(s)
    ok = all(bool(abs(k).upper() < r) for k in K); log('  Krawczyk (arb): n = %d, box radius %s, max|K-x0| <= %s: %s' % (n, r.str(3, radius=False), max(abs(k).upper() for k in K).str(3, radius=False), 'PASSED' if ok else 'FAILED'))
    if not ok: raise ArithmeticError('Krawczyk test failed')
    return [B(a+k) for a, k in zip(x0, K)]
def newton(F, x, steps, log=print):
    for _ in range(steps):
        x = [e.mid() for e in x]; f = F(variables(x)); d = solve([[g.mid() for g in q.g] for q in f], [[q.v.mid()] for q in f]); x = [(a-b[0]).mid() for a, b in zip(x, d)]
        log('  Newton: |F| %s, |dx| %s' % (max(abs(q.v.x) for q in f).str(3, radius=False), max(abs(b[0].x) for b in d).str(3, radius=False)))
    return x
