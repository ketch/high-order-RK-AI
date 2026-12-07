"""Checker's own linear algebra and word spaces (independent of checks/lib.py and of order9/test_methods.py; only file readers are taken from lib.py).
Fields: Fraction (exact), integers mod P via Fp, F_{P^2} via Fq, mpmath with a tolerance.  Elements support + - * and the field object gives inv and zero test.
F_k is built from F_1 = 0, F_{k+1} = F_k + A F_k + C F_k + <A C^k eta - C^{k+1} eta/(k+1)>; separation and dim E_k are then found from S_k."""
from fractions import Fraction as Fr
import mpmath as mp

class QQ:
    zero = staticmethod(lambda x: x == 0); size = staticmethod(lambda x: int(x != 0)); exact = True
    @staticmethod
    def el(x): return Fr(x)
class FpEl:
    __slots__ = ('v', 'P')
    def __init__(s, v, P): s.v, s.P = v % P, P
    def _o(s, o): return o.v if isinstance(o, FpEl) else o
    def __add__(s, o): return FpEl(s.v + s._o(o), s.P)
    __radd__ = __add__
    def __sub__(s, o): return FpEl(s.v - s._o(o), s.P)
    def __rsub__(s, o): return FpEl(s._o(o) - s.v, s.P)
    def __mul__(s, o): return FpEl(s.v*s._o(o), s.P)
    __rmul__ = __mul__
    def __neg__(s): return FpEl(-s.v, s.P)
    def __truediv__(s, o): return FpEl(s.v*pow(s._o(o), -1, s.P), s.P)
    def __rtruediv__(s, o): return FpEl(s._o(o)*pow(s.v, -1, s.P), s.P)
    def __repr__(s): return str(s.v)
class Fp:
    exact = True
    def __init__(s, P): s.P = P
    def el(s, x): x = Fr(x); return FpEl(x.numerator*pow(x.denominator, -1, s.P), s.P)
    def zero(s, x): return x.v == 0
    def size(s, x): return int(x.v != 0)
class FqEl:
    """x + y r, r^2 = n (n a nonresidue mod P)"""
    __slots__ = ('x', 'y', 'F')
    def __init__(s, x, y, F): s.x, s.y, s.F = x % F.P, y % F.P, F
    def _o(s, o): return (o.x, o.y) if isinstance(o, FqEl) else (o, 0)
    def __add__(s, o): a, b = s._o(o); return FqEl(s.x + a, s.y + b, s.F)
    __radd__ = __add__
    def __sub__(s, o): a, b = s._o(o); return FqEl(s.x - a, s.y - b, s.F)
    def __rsub__(s, o): a, b = s._o(o); return FqEl(a - s.x, b - s.y, s.F)
    def __neg__(s): return FqEl(-s.x, -s.y, s.F)
    def __mul__(s, o): a, b = s._o(o); return FqEl(s.x*a + s.F.n*s.y*b, s.x*b + s.y*a, s.F)
    __rmul__ = __mul__
    def inv(s): N = pow(s.x*s.x - s.F.n*s.y*s.y, -1, s.F.P); return FqEl(s.x*N, -s.y*N, s.F)
    def __truediv__(s, o): return s*(o.inv() if isinstance(o, FqEl) else pow(o, -1, s.F.P))
    def __rtruediv__(s, o): return o*s.inv()
    def __repr__(s): return f'{s.x}+{s.y}r' if s.y else str(s.x)
class Fq:
    exact = True
    def __init__(s, P, n): s.P, s.n = P, n; assert pow(n, (P - 1)//2, P) == P - 1
    def el(s, x): x = Fr(x); return FqEl(x.numerator*pow(x.denominator, -1, s.P), 0, s)
    def zero(s, x): return x.x == 0 and x.y == 0
    def size(s, x): return int(x.x != 0 or x.y != 0)
class MPF:
    exact = False
    def __init__(s, tol): s.tol = mp.mpf(tol); s.lo, s.hi = mp.inf, mp.mpf(0)       # smallest accepted / largest rejected pivot
    def el(s, x): x = x if isinstance(x, mp.mpf) else Fr(x); return x if isinstance(x, mp.mpf) else mp.mpf(x.numerator)/x.denominator
    def size(s, x): return abs(x)
    def zero(s, x): return abs(x) <= s.tol

def ech(K, rows, ncol=None):
    """reduced echelon form with pivots restricted to the first ncol columns, full pivoting.  Returns (pivot rows, pivot columns, rest)"""
    M = [list(r) for r in rows]; out, pc = [], []
    if not M: return [], [], []
    n = len(M[0]); ncol = n if ncol is None else ncol
    if not K.exact: M = [[x/s for x in r] for r in M for s in [max(abs(x) for x in r)] if s > K.tol]
    while M:
        b = None
        for i, r in enumerate(M):
            for j in range(ncol):
                if j in pc: continue
                z = K.size(r[j])
                if b is None or z > b[0]: b = (z, i, j)
                if K.exact and z: break
            if K.exact and b and b[0]: break
        if b is None: break
        ok = b[0] if K.exact else b[0] > K.tol
        if not K.exact:
            if ok: K.lo = min(K.lo, b[0])
            else: K.hi = max(K.hi, b[0])
        if not ok: break
        _, i, j = b; p = M.pop(i); p = [x/p[j] for x in p]
        M = [[x - r[j]*y for x, y in zip(r, p)] for r in M]; out = [[x - r[j]*y for x, y in zip(r, p)] for r in out]
        out.append(p); pc.append(j)
    return out, pc, M
def rk(K, rows): return len(ech(K, rows)[0])
def bas(K, rows): return ech(K, rows)[0]
def ker(K, rows, n):
    """basis of {u : r.u = 0 for all r}"""
    B, pc, _ = ech(K, rows) if rows else ([], [], []); o, e = K.el(0), K.el(1); out = []
    for f in range(n):
        if f in pc: continue
        x = [o]*n; x[f] = e
        for r, j in zip(B, pc): x[j] = -r[f]
        out.append(x)
    return out
def dot(u, v):
    s = u[0]*v[0]
    for a, b in zip(u[1:], v[1:]): s = s + a*b
    return s

class Datum:
    def __init__(D, K, A, c, eta, b):
        D.K, D.s, D.A, D.c, D.eta, D.b = K, len(A), A, c, eta, b; D.o = K.el(0)
        assert all(K.zero(A[i][j]) for i in range(D.s) for j in range(i, D.s))
        assert all(K.zero(x - y) for x, y in zip(D.Ax(eta), D.Cx(eta))) and not K.zero(eta[0])
    def Ax(D, v): return [sum((D.A[i][j]*v[j] for j in range(i)), D.o) for i in range(D.s)]
    def Cx(D, v): return [x*y for x, y in zip(D.c, v)]
    def xA(D, u): return [sum((u[i]*D.A[i][j] for i in range(j + 1, D.s)), D.o) for j in range(D.s)]
    def xC(D, u): return D.Cx(u)
    def residual(D, p):
        """largest violation of b w eta = <w^ 1>, |w| <= p-1, and the number of words (A eta = C eta counted once)"""
        K = D.K; lev = [(D.eta, K.el(1))]; worst, n = 0, 0
        for k in range(p):
            for v, l in lev: worst = max(worst, K.size(dot(D.b, v) - l*K.el(Fr(1, k + 1)))); n += 1
            lev = [(D.Cx(v), l) for v, l in lev] + ([(D.Ax(v), l*K.el(Fr(1, k + 1))) for v, l in lev] if k else [])
        assert n == 2**(p - 1); return worst
    def pw(D, k):
        v = D.eta
        for _ in range(k): v = D.Cx(v)
        return v
    def poly(D, f): return [sum((a*x for a, x in zip(f, r)), D.o) for r in zip(*[D.pw(k) for k in range(len(f))])]
    def Fs(D, n):
        K = D.K; F = [[], []]
        for k in range(1, n):
            d = [x - y*K.el(Fr(1, k + 1)) for x, y in zip(D.Ax(D.pw(k)), D.pw(k + 1))]
            F.append(bas(K, F[-1] + [D.Ax(v) for v in F[-1]] + [D.Cx(v) for v in F[-1]] + [d]))
        return F
    def sep(D, F, k):
        """(0,P) in S_k => P = 0  <=>  P_k(C) eta is independent modulo F_k"""
        return rk(D.K, F[k] + [D.pw(i) for i in range(k + 1)]) == len(F[k]) + k + 1
    def T(D, n):
        """list over k of bases of the pairs (row | weight coefficients), rows first; also returns whether the zero row has only weight 0"""
        K = D.K; N = n + 1; e = [K.el(i == 0) for i in range(N)]; cur = [D.b + e]; out = [cur]
        def JS(w):                                                             # int_t^1
            q = [D.o] + [w[i]*K.el(Fr(1, i + 1)) for i in range(N - 1)]; q = [-x for x in q]; q[0] = -sum(q[1:], D.o); return q
        for k in range(n):
            new = list(cur)
            for r in cur: v, w = r[:D.s], r[D.s:]; new += [D.xA(v) + JS(w), D.xC(v) + [D.o] + w[:N - 1]]
            cur = bas(K, new); out.append(cur)
        return out
    def reflect(D):
        s = D.s; e = D.K.el(1)
        return Datum(D.K, [[D.A[s-1-j][s-1-i] for j in range(s)] for i in range(s)], [e - x for x in D.c[::-1]], D.b[::-1], D.eta[::-1])
    def h1(D): return [x - y + z for x, y, z in zip(D.xA(D.b), D.b, D.xC(D.b))]
    def spandim(D):
        K = D.K; cur = [D.eta]
        while True:
            new = bas(K, cur + [D.Ax(v) for v in cur] + [D.Cx(v) for v in cur])
            if len(new) == len(cur): return len(cur)
            cur = new
    def S_elem_vanishing(D, F, k, r):
        """elements (x, P) of S_k with x = 0 on stages 1..r: list of (x, coefficients of P)"""
        K = D.K; rows = [D.pw(i) + [K.el(i == j) for j in range(k + 1)] for i in range(k + 1)] + [f + [D.o]*(k + 1) for f in F[k]]
        _, _, rest = ech(K, rows, r); return [(x[:D.s], x[D.s:]) for x in rest]
