"""D. K. Zhang's DIRK method of order 12 with 15 stages (dzhang314/RKResearch, ai-generated/research/dirk12-fifteen-midpoint-real-upper), tested from the definitions.
Usage: python3 zhang12.py DIR   where DIR contains construct.py (folder above) and field12.json (= field.json of dirk12-fifteen-rank3-invisible-midpoint-zero-fourth-projection).
The coefficients lie in a number field of degree 216.  For a prime P such that the defining equations (degrees 36, 3, 2) have roots modulo P, the formulas give the reduction
of the method modulo P (one place of the field); the caterpillar conditions and all dimensions are then computed exactly modulo P with lib.py.
Dimensions modulo P are at most the dimensions in characteristic 0."""
import sys, json, random, importlib.util, os
from fractions import Fraction as Q
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib
D = sys.argv[1]; spec = importlib.util.spec_from_file_location('zc', os.path.join(D, 'construct.py')); zc = importlib.util.module_from_spec(spec); spec.loader.exec_module(zc)
fld = json.load(open(os.path.join(D, 'field12.json')))
class Fp:
    P = None
    __slots__ = ('v',)
    def __init__(s, x): s.v = x.v if isinstance(x, Fp) else Fp.r(x)
    @staticmethod
    def r(x): q = Q(x); return q.numerator*pow(q.denominator, -1, Fp.P) % Fp.P
    def n(v): o = Fp.__new__(Fp); o.v = v % Fp.P; return o
    def __add__(s, o): return Fp.n(s.v + Fp(o).v)
    __radd__ = __add__
    def __neg__(s): return Fp.n(-s.v)
    def __sub__(s, o): return Fp.n(s.v - Fp(o).v)
    def __rsub__(s, o): return Fp.n(Fp(o).v - s.v)
    def __mul__(s, o): return Fp.n(s.v*Fp(o).v)
    __rmul__ = __mul__
    def __truediv__(s, o): return Fp.n(s.v*pow(Fp(o).v, -1, Fp.P))
    def __rtruediv__(s, o): return Fp(o)/s
    def __pow__(s, k): return Fp.n(pow(s.v, k, Fp.P))
    def __eq__(s, o): return s.v == Fp(o).v
    def __bool__(s): return bool(s.v)
def roots(f, P, rnd):
    """roots in F_P of a polynomial (ascending coefficients)"""
    def tr(a):
        while a and not a[-1]: a.pop()
        return a
    def mod(a, b):
        a = tr(a[:]); i = pow(b[-1], -1, P)
        while len(a) >= len(b):
            c = a[-1]*i % P; o = len(a)-len(b)
            for k, y in enumerate(b): a[o+k] = (a[o+k] - c*y) % P
            tr(a)
        return a
    def quo(a, b):
        a = a[:]; i = pow(b[-1], -1, P); q = [0]*(len(a)-len(b)+1)
        for o in range(len(a)-len(b), -1, -1):
            c = q[o] = a[o+len(b)-1]*i % P
            for k, y in enumerate(b): a[o+k] = (a[o+k] - c*y) % P
        assert not any(a); return q
    def gcd(a, b):
        while b: a, b = b, mod(a, b)
        return a
    def mul(a, b, m):
        c = [0]*(len(a)+len(b)-1) if a and b else []
        for i, x in enumerate(a):
            for j, y in enumerate(b): c[i+j] = (c[i+j] + x*y) % P
        return mod(c, m)
    def pw(a, e, m):
        r = [1]
        while e:
            if e & 1: r = mul(r, a, m)
            a = mul(a, a, m); e >>= 1
        return r
    def sub(a, b): L = max(len(a), len(b)); return tr([((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % P for i in range(L)])
    f = tr([x % P for x in f])
    if len(f) == 2: return [-f[0]*pow(f[1], -1, P) % P]
    g = gcd(f, sub(pw([0, 1], P, f), [0, 1])); out = []; st = [g]
    while st:
        g = st.pop()
        if len(g) <= 1: continue
        if len(g) == 2: out.append(-g[0]*pow(g[1], -1, P) % P); continue
        while True:
            h = gcd(g, sub(pw([rnd.randrange(P), 1], (P-1)//2, g), [1]))
            if 1 < len(h) < len(g): st += [h, quo(g, h)]; break
    return sorted(out)
def isprime(n): return all(pow(a, n-1, n) == 1 for a in (2, 3, 5, 7, 11, 13)) and all(n % d for d in range(3, 2000, 2))
rnd = random.Random(1); found = 0; P = 10**9; sols = set(); types = set()
while found < 4:
    P += 1
    if P % 2 == 0 or not isprime(P): continue
    Fp.P = P; done = False
    for x in roots(fld['x'], P, rnd):
        ev = lambda r: sum((Fp(Q(*c))*Fp(x)**i for i, c in enumerate(r)), Fp(0))
        y, t = ev(fld['y']), ev(fld['t']); cub = [ev(r).v for r in fld['f']]
        for f in roots(cub, P, rnd):
            a = Fp(Q(1, 2)); _, s, pr, u = zc.support(a, Fp(x), y, t, Fp(f))
            for d in roots([pr.v, (-s).v, 1], P, rnd):
                zc.ghost_checks(); A, b, c = zc.construct(a, Fp(x), y, t, Fp(f), Fp(d), Fp)
                A = [[Fp(z).v for z in r] for r in A]; b = [Fp(z).v for z in b]; c = [Fp(z).v for z in c]; assert len(b) == 15 and all(sum(r) % P == z for r, z in zip(A, c))
                if not done: print('P =', P, 'nonzero diagonal entries at stages', [i+1 for i in range(15) if A[i][i]], 'equal nodes', [(i+1, j+1) for i in range(15) for j in range(i) if c[i] == c[j]])
                res = lib.check('Zhang 12/15', A, c, b, 12, P, quiet=done); done = True; last = (P, A, b, c); sols.add((P, x, f, d)); types.add(str(res))
    found += done
json.dump(last, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'zhang12_modP.json'), 'w'))
print(len(sols), 'reductions (places) tested, different results:', types)
print('all assertions hold')
