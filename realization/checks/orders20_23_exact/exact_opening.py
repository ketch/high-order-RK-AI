"""Openings of orders 20 and 23 [X]: own exact arithmetic (FLINT polynomials through ballc.c) in Q[k]/(quintic)[T]/(T^2-disc). All 1023 words, no rank decisions; kernels U(7), U(8), U(9).
Adapted from ../order22_exact/open21.py (there with python-flint). usage: exact_opening.py OPENING.json"""
import sys, json
from fractions import Fraction as F
from ballc import lib, P, L_, c_char_p, c_int
for n, r, a in [('e_new', P, []), ('e_free', None, [P]), ('e_coef', None, [P, c_int, L_, c_char_p, c_char_p]), ('e_field', None, [P, P]), ('e_divsi', P, [P, L_]), ('e_inv', P, [P]), ('e_is0', c_int, [P])]+[(s, P, [P, P]) for s in ('e_add', 'e_sub', 'e_mul')]: f = getattr(lib, n); f.restype = r; f.argtypes = a
class E:
    __slots__ = ('p',)
    def __init__(s, p): assert p, 'not invertible'; s.p = p
    def __del__(s): lib.e_free(s.p)
    def __add__(s, o): return E(lib.e_add(s.p, o.p))
    def __sub__(s, o): return E(lib.e_sub(s.p, o.p))
    def __mul__(s, o): return E(lib.e_mul(s.p, o.p))
    def div(s, n): return E(lib.e_divsi(s.p, n))
    def inv(s): return E(lib.e_inv(s.p))
    def zero(s): return bool(lib.e_is0(s.p))
def el(a, b=()):
    x = E(lib.e_new())
    for part, l in ((0, a), (1, b)):
        for i, c in enumerate(l): c = F(c); lib.e_coef(x.p, part, i, str(c.numerator).encode(), str(c.denominator).encode())
    return x
D = json.load(open(sys.argv[1])); print('arguments', D['args']); quint = [48, -346, 72, 723, -738, 216]; assert not D['disc'][1]; m, disc = el(quint), el(D['disc'][0]); lib.e_field(m.p, disc.p); O, I = el([]), el([1])
import sympy as sp
t = sp.Symbol('t'); q5 = sp.Poly(quint[::-1], t); N = sp.resultant(q5, sp.Poly([sp.Rational(c) for c in D['disc'][0][::-1]], t))*sp.Rational(1, 216**(len(D['disc'][0])-1)); rt = lambda x: sp.sqrt(x).is_rational
print('quintic irreducible over Q:', q5.is_irreducible, '; norm of disc a square in Q:', bool(N > 0 and rt(N)), '(not a square => a field)')
conv = lambda t: el(*t); A = [[conv(x) for x in r] for r in D['A']]; c = [conv(x) for x in D['c']]; z = [conv(x) for x in D['z']]; rows = [(o, [conv(x) for x in f], [conv(x) for x in r]) for o, f, r in D['rows']]; n = len(c)
def dot(a, b):
    s = O
    for x, y in zip(a, b):
        if not x.zero() and not y.zero(): s = s+x*y
    return s
print('stages', n, '; strictly lower triangular:', all(A[i][j].zero() for i in range(n) for j in range(i, n)), '; A z = C z:', all((dot(A[i], z)-c[i]*z[i]).zero() for i in range(n)), '; pairs of equal nodes:', [(i+1, j+1) for i in range(n) for j in range(i) if (c[i]-c[j]).zero()]); print('rows (order):', [o for o, f, r in rows]); W = [(z, 1)]; ok = True; cnt = 0
for h in range(10):
    for v, w in W:
        cnt += 1
        for o, f, r in rows:
            if o >= h: ok &= (dot(r, v)-f[h].div(w)).zero()
    if h < 9: W = [t for v, w in W for t in (([dot(A[i][:i], v) for i in range(n)], w*(h+1)), ([a*b for a, b in zip(c, v)], w))]
print('words tested: %d; all rows of order >= length exact: %s' % (cnt, ok))
r9 = [r for o, f, r in rows if o == 9][0]; W10 = [t for v, w in W for t in (([dot(A[i][:i], v) for i in range(n)], w*10), ([a*b for a, b in zip(c, v)], w))]; V10 = [dot(r9, v)*el([w]) for v, w in W10]; print('control: on the %d words of length 10 the row of order 9 has no common functional value (it is not of order 10):' % len(V10), any(not (x-V10[0]).zero() for x in V10))
def solve(M, b):
    T = [list(r)+[x] for r, x in zip(M, b)]; piv = []
    for j in range(len(M[0])):
        i = next((i for i in range(len(piv), len(T)) if not T[i][j].zero()), None)
        if i is None: continue
        r = len(piv); T[r], T[i] = T[i], T[r]; p = T[r][j].inv(); T[r] = [x*p for x in T[r]]
        for l in range(len(T)):
            if l != r and not T[l][j].zero(): f = T[l][j]; T[l] = [x-f*y for x, y in zip(T[l], T[r])]
        piv.append(j)
    return piv, [T[i][-1] for i in range(len(piv))], all(T[i][-1].zero() for i in range(len(piv), len(T)))
def pm(f, g):
    r = [O]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = r[i+j]+a*b
    return r
def lin(*s):
    r = [O]*max(len(f) for _, f in s)
    for q, f in s:
        for i, a in enumerate(f): r[i] = r[i]+q*a
    return r
J = lambda f: [O]+[x.div(i+1) for i, x in enumerate(f)]; S = lambda f: [O]+f; Q = lambda *a: el([F(*a)]); k = el([0, 1]); g_ = lambda f, j: f[j] if j < len(f) else O; neg = lambda x: O-x
h = J(pm([O, Q(1, 2), Q(-3, 2), I], [neg(k), I])); e = el([12, 12, -108, 72])*el([0, 0, 3, -10, 6]).inv(); v0 = [O, I]+[(e*h[j]).div(j-1) for j in range(2, 6)]; om = J(v0); u = J(om); a = lin((I, S(v0)), (Q(-2), om)); Ls = [S(a), a, u, S(u), J(u)]; tg = S(S(a))
piv, x, cons = solve([[g_(f, j) for f in Ls] for j in range(9)], [neg(g_(tg, j)) for j in range(9)]); b = pm([x[1], x[0], I], v0); L0, L1, L2 = Q(2)*x[0]-x[2], Q(4)-x[3], Q(-4)-x[4]; print('s^2 a in <s a, a, u, s u, J u>: rank', len(piv), 'consistent in all coefficients:', cons, '; s b - 2 J b = L0 u + L1 s u + L2 J u:', all(t.zero() for t in lin((I, S(b)), (Q(-2), J(b)), (neg(L0), u), (neg(L1), S(u)), (neg(L2), J(u)))), '; discriminant of g equals disc:', (x[0]*x[0]-Q(4)*x[1]-disc).zero())
B8 = [u, S(u), J(u), b, J(b)]; G = [J(J(u)), J(J(b)), J(u), J(b), S(J(u))]; B9 = B8+[J(f) for f in B8]+[S(f) for f in B8]
def rank(ps, j): return len(solve([[g_(p, i) for p in ps] for i in range(j+1)], [O]*(j+1))[0])
for j, ps in ((7, [u, b]), (8, B8), (9, B9)):
    use = [f for o, f, r in rows if o >= j]; print('U(%d): kernel dimension %d; the listed polynomials are killed: %s, their rank: %d' % (j, j+1-rank([f[:j+1] for f in use], j), all(dot(f[:j+1], p).zero() for f in use for p in ps), rank(ps, j)))
print('order 23: G = <J^2u, J^2b, Ju, Jb, sJu> has dimension %d; sJb in G: %s; J(U(8)) in G: %s' % (rank(G, 9), rank(G+[S(J(b))], 9) == 5, rank(G+[J(f) for f in B8], 9) == 5))
