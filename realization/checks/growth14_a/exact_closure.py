"""exact_closure.py (checker A of growth14): closure of growth14 NOTES 3.1 over the algebraic closure of Q, with ALL nodes c in Qbar.
At each round with current S (defined over Q), the system of (a), (b), (c) in the unknowns (f, a) [g = sum a_l S_l] is M(c) (f,a) = 0,
M(c) = M0 + c M1.  New functionals at c exist iff rank [M(c); Pi] > rank M(c) (Pi: f -> f mod S).
 - generic c: span of the f-parts over n1+1 random rational c (the f-parts are rational functions of c);
 - special c: rank M(c) < r1 (generic rank). Every such c is a root of D(c) = det(U M(c) V) for random integer U, V
   (Cauchy-Binet: D is in the ideal of the r1-minors), so the roots of gcd(D1, D2) contain all special c.  Each irreducible
   factor q of degree d is handled exactly in K = Q[c]/(q); the Q-span of the conjugates of an f in K^n1 is the span of its
   power-basis coefficient vectors.
Usage: python3 -B exact_closure.py k "[(xi,j0,L),...]" """
import sys, ast, random
from fractions import Fraction
import sympy
sys.path.insert(0, __import__('os').path.dirname(__file__))
import myclosure as MC

# ---- polynomials over Q as lists of Fractions (index = power)
def ptrim(a):
    while a and a[-1] == 0: a = a[:-1]
    return a
def pmul(a, b):
    if not a or not b: return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): out[i + j] += x * y
    return ptrim(out)
def psub(a, b):
    n = max(len(a), len(b)); return ptrim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])
def pdivmod(a, b):
    a = list(a); q = [Fraction(0)] * max(len(a) - len(b) + 1, 1)
    while len(a) >= len(b) and a:
        f = a[-1] / b[-1]; sh = len(a) - len(b); q[sh] = f
        for i, y in enumerate(b): a[i + sh] -= f * y
        a = ptrim(a)
    return ptrim(q), a

class NF:
    """element of Q[c]/(q), q irreducible (list of Fractions, monic not required)"""
    q = None
    def __init__(self, coeffs):
        self.c = pdivmod(ptrim([Fraction(v) for v in coeffs]), NF.q)[1]
    def __add__(s, o): o = o if isinstance(o, NF) else NF([o]); n = max(len(s.c), len(o.c)); return NF([(s.c[i] if i < len(s.c) else 0) + (o.c[i] if i < len(o.c) else 0) for i in range(n)])
    __radd__ = __add__
    def __neg__(s): return NF([-v for v in s.c])
    def __sub__(s, o): return s + (-(o if isinstance(o, NF) else NF([o])))
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o): o = o if isinstance(o, NF) else NF([o]); return NF(pmul(s.c, o.c))
    __rmul__ = __mul__
    def __eq__(s, o): o = o if isinstance(o, NF) else NF([o]); return s.c == o.c
    def __ne__(s, o): return not s == o
    def __hash__(s): return hash(tuple(s.c))
    def inv(s):   # extended Euclid
        r0, r1 = NF.q, s.c; t0, t1 = [], [Fraction(1)]
        while r1:
            qq, rr = pdivmod(r0, r1); r0, r1 = r1, rr; t0, t1 = t1, psub(t0, pmul(qq, t1))
        assert len(r0) == 1, 'not invertible'
        return NF([v / r0[0] for v in t0])
class FieldNF:
    P = 0
    def norm(self, a): return a if isinstance(a, NF) else NF([a])
    def inv(self, a): return a.inv()

FQ = MC.Field(0)

def build(k, chains):
    W, W1, D = MC.spaces(FQ, k, chains)
    x, n1 = len(W), len(W1)
    if MC.has_monomial(FQ, W, D): return None
    try:
        Jc = [MC.coords(FQ, W1, MC.pad(MC.opJ(FQ, w[:D - 1]), D)) for w in W]
        Tc = [MC.coords(FQ, W1, MC.pad(MC.opT(FQ, w[:D - 1]), D)) for w in W]
        Ic = [MC.coords(FQ, W1, w) for w in W]
    except ValueError:
        return None
    return x, n1, Jc, Tc, Ic

def system(S, x, n1, Jc, Tc, Ic):
    """M0, M1 with M(c) = M0 + c M1; unknowns f (n1), a (len S)"""
    m = len(S); M0 = []; M1 = []
    dot = lambda u, v: sum(p * q for p, q in zip(u, v))
    for i in range(x):
        M0.append(list(Tc[i]) + [0] * m);  M1.append([-v for v in Ic[i]] + [0] * m)                     # (a)
        M0.append(list(Jc[i]) + [-dot(Sl, Ic[i]) for Sl in S]); M1.append([0] * (n1 + m))               # (b)
        M0.append([0] * n1 + [dot(Sl, [p + q for p, q in zip(Jc[i], Tc[i])]) for Sl in S])                # (c)
        M1.append([0] * n1 + [-dot(Sl, Ic[i]) for Sl in S])
    return M0, M1

def at(M0, M1, c): return [[a + c * b for a, b in zip(r0, r1)] for r0, r1 in zip(M0, M1)]

def det_poly(M0, M1, U, V, r):
    """det(U M(c) V) as a polynomial in c (interpolation at r+1 integer points)"""
    pts = list(range(r + 1)); vals = []
    for c in pts:
        M = at(M0, M1, Fraction(c))
        UM = [[sum(U[i][l] * M[l][j] for l in range(len(M))) for j in range(len(M[0]))] for i in range(r)]
        A = [[sum(UM[i][l] * V[l][j] for l in range(len(V))) for j in range(r)] for i in range(r)]
        vals.append(sympy.Matrix(A).det(method='bareiss'))
    cs = sympy.symbols('c')
    return sympy.Poly(sympy.interpolate(list(zip(pts, vals)), cs), cs, domain='QQ')

def fparts(F, M, n1):
    return [v[:n1] for v in MC.kernel(F, M, len(M[0]))]

def closure_exact(k, chains, verbose=True, seed=1):
    B = build(k, chains)
    if B is None: return None
    x, n1, Jc, Tc, Ic = B; rnd = random.Random(seed)
    S = []; r = 0
    while True:
        M0, M1 = system(S, x, n1, Jc, Tc, Ic); ncol = n1 + len(S)
        new = list(S); info = []
        # generic nodes
        for _ in range(n1 + 1):
            c = Fraction(rnd.randrange(-10**6, 10**6), rnd.randrange(1, 10**6))
            new += fparts(FQ, at(M0, M1, c), n1)
        gen_dim = MC.rank(FQ, new) if new else 0
        info.append(('generic', gen_dim - len(S)))
        # special nodes
        cgen = Fraction(rnd.randrange(10**6, 2 * 10**6), 7)
        r1 = MC.rank(FQ, at(M0, M1, cgen))
        if r1 > 0:
            dets = []
            for _ in range(2):
                U = [[rnd.randrange(-5, 6) for _ in range(len(M0))] for _ in range(r1)]
                V = [[rnd.randrange(-5, 6) for _ in range(r1)] for _ in range(ncol)]
                dets.append(det_poly(M0, M1, U, V, r1))
            g = sympy.gcd(dets[0], dets[1]) if not dets[0].is_zero else dets[1]
            assert not g.is_zero, 'random determinant vanished identically'
            for fac, _ in sympy.factor_list(g)[1]:
                cf = [Fraction(int(sympy.fraction(v)[0]), int(sympy.fraction(v)[1])) for v in reversed(fac.all_coeffs())]
                if len(cf) == 2:
                    c = -cf[0] / cf[1]; vs = fparts(FQ, at(M0, M1, c), n1)
                else:
                    NF.q = cf; F = FieldNF(); cK = NF([0, 1])
                    MK = [[NF([a]) + cK * NF([b]) for a, b in zip(r0, r1_)] for r0, r1_ in zip(M0, M1)]
                    vs = []
                    for v in fparts(F, MK, n1):          # coefficient vectors of the power basis
                        for e in range(len(cf) - 1):
                            vs.append([(vi.c[e] if e < len(vi.c) else Fraction(0)) for vi in v])
                before = MC.rank(FQ, new) if new else 0
                new += vs
                after = MC.rank(FQ, new) if new else 0
                info.append((str(fac.as_expr()), after - before))
        R = MC.echelon(FQ, new)[0] if new else []
        if verbose: print('  round', r, 'dim', len(R), 'contributions (node or minimal polynomial of node, +dim):',
                          [i for i in info if i[1]], ' special factors tested:', len(info) - 1, flush=True)
        r += 1
        if len(R) == len(S): return x, n1 - x, len(S)
        S = R

if __name__ == '__main__':
    k = int(sys.argv[1]); chains = ast.literal_eval(sys.argv[2])
    res = closure_exact(k, chains)
    if res is None: print('skipped (monomial in W, or Q_1(W) not in W1)')
    else:
        x, b, cd = res
        print('over Qbar, all nodes: k=%d %s x=%d b=%d closure=%d %s' % (k, chains, x, b, cd, 'KILLED' if cd == x + b else 'not killed'))
