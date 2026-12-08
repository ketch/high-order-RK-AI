"""Order 15 with 29 stages: left half (15 stages, type P: zero-weight stages 2..7, 9, 10), right half (14 reflected stages), join.
Numbers: float, mpf or residues modulo a prime (class Fp); only + - * / are used, and size() for pivoting.  See NOTES.md."""
from math import factorial
class Fp:
    __slots__ = ('v',); p = 0
    def __init__(s, v): s.v = v % Fp.p
    def _o(o): return o.v if isinstance(o, Fp) else o
    def __add__(s, o): return Fp(s.v+Fp._o(o))
    __radd__ = __add__
    def __sub__(s, o): return Fp(s.v-Fp._o(o))
    def __rsub__(s, o): return Fp(Fp._o(o)-s.v)
    def __mul__(s, o): return Fp(s.v*Fp._o(o))
    __rmul__ = __mul__
    def __neg__(s): return Fp(-s.v)
    def __truediv__(s, o):
        d = Fp._o(o) % Fp.p
        if d == 0: raise ZeroDivisionError
        return Fp(s.v*pow(d, -1, Fp.p))
    def __rtruediv__(s, o): return Fp(Fp._o(o))/s
    def __repr__(s): return str(s.v)
size = lambda x: (1 if x.v else 0) if isinstance(x, Fp) else abs(x)
exact = lambda x: isinstance(x, Fp)
ONE = 1.0                                                                    # set_one(...) chooses the arithmetic
def set_one(o):
    global ONE, BE
    ONE = o; BE = [[ONE*factorial(i)*factorial(j)/factorial(i+j+1) if not exact(o) else Fp(factorial(i)*factorial(j)*pow(factorial(i+j+1), -1, Fp.p)) for j in range(18)] for i in range(18)]
set_one(1.0)
def solve(M, R):
    """M x = R (R: list of rows, several right-hand sides), square; partial pivoting after row scaling"""
    n = len(M); A = [list(M[i])+list(R[i]) for i in range(n)]
    for i in range(n):
        s = max(size(x) for x in A[i][:n])
        if not exact(ONE) and s: A[i] = [x/s for x in A[i]]
    for k in range(n):
        p = max(range(k, n), key=lambda i: size(A[i][k]))
        if size(A[p][k]) == 0: raise ZeroDivisionError
        A[k], A[p] = A[p], A[k]; q = ONE/A[k][k]; A[k] = [x*q for x in A[k]]
        for i in range(n):
            if i != k and size(A[i][k]): f = A[i][k]; A[i] = [x-f*y for x, y in zip(A[i], A[k])]
    return [r[n:] for r in A]
CONS = []                                                                    # residuals of consistent overdetermined systems
def consistent(M, r):
    """M x = r with more equations than unknowns, known to be consistent: pivot rows by elimination; the residual is recorded"""
    m, n = len(M), len(M[0]); A = []
    for i in range(m):
        s = max([size(x) for x in M[i]]); A.append([x/s if (not exact(ONE) and s) else x for x in list(M[i])+[r[i]]])
    for k in range(n):
        p = max(range(k, m), key=lambda i: size(A[i][k]))
        if size(A[p][k]) == 0: raise ZeroDivisionError
        A[k], A[p] = A[p], A[k]; q = ONE/A[k][k]; A[k] = [x*q for x in A[k]]
        for i in range(m):
            if i != k and size(A[i][k]): f = A[i][k]; A[i] = [x-f*y for x, y in zip(A[i], A[k])]
    CONS.append(max([size(A[i][n]) for i in range(n, m)]+[0])); return [A[i][n] for i in range(n)]
# polynomials: coefficient lists
def mul(f, g):
    r = [0*ONE]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): r[i+j] = r[i+j]+x*y
    return r
def J(f): return [0*ONE]+[x/(i+1) for i, x in enumerate(f)]
def sh(f, x): return mul([-x, ONE], f)
def ev(f, x):
    r = f[-1]
    for a in reversed(f[:-1]): r = r*x+a
    return r
def lin(*T):
    n = max(len(f) for c, f in T); return [sum((c*f[k] for c, f in T if k < len(f)), 0*ONE) for k in range(n)]
def ap(nu, f): return sum((n*a for n, a in zip(nu, f)), 0*ONE)
def pw(x, n):
    r = [ONE]
    for _ in range(n): r.append(r[-1]*x)
    return r
def pair(g, f): return sum((a*sum((b*BE[i][j] for j, b in enumerate(f)), 0*ONE) for i, a in enumerate(g)), 0*ONE)   # int g(1-t) f(t)
mon = lambda k: [0*ONE]*k+[ONE]
TOP = 10
E_ = lambda x: pw(x, TOP)
I_ = lambda x: [p/(k+1) for k, p in enumerate(pw(x, TOP+1)[1:])]
def der(x, i):
    p = pw(x, TOP); return [0*ONE if k < i else factorial(k)//factorial(k-i)*p[k-i] for k in range(TOP+1)]
der0 = lambda i: [factorial(i)*ONE if k == i else 0*ONE for k in range(TOP+1)]
def functional(kill, fixed, n):
    free = [k for k in range(1, n+1) if k not in fixed]; assert len(kill) == len(free); at = lambda f, k: f[k] if k < len(f) else 0*ONE
    s = solve([[at(f, k) for k in free] for f in kill], [[-sum((at(f, k)*v for k, v in fixed.items()), 0*ONE)] for f in kill]); nu = [0*ONE]*(n+1)
    for k, v in fixed.items(): nu[k] = v
    for k, x in zip(free, s): nu[k] = x[0]
    return nu
def kernel(nus, n):
    """basis of the common kernel in tP_(n-1), pivots chosen by size"""
    A = [list(nu[1:n+1]) for nu in nus]; piv = []
    for k in range(len(A)):
        best = max(((size(A[k][j]), j) for j in range(n)), key=lambda q: q[0])
        if best[0] == 0: raise ZeroDivisionError
        j = best[1]; piv.append(j); q = ONE/A[k][j]; A[k] = [x*q for x in A[k]]
        for i in range(len(A)):
            if i != k: f = A[i][j]; A[i] = [x-f*y for x, y in zip(A[i], A[k])]
    out = []
    for l in range(n):
        if l in piv: continue
        v = [0*ONE]*(n+1); v[l+1] = ONE
        for k, j in enumerate(piv): v[j+1] = -A[k][l]
        out.append(v)
    return out
# ---------- left functionals ----------
def left_fun(X):
    """X = x, Y, w3, w4, a4, w5, a5, b5 ; nodes y = Y x, w = W x with 10 Y W - 5 Y - 5 W + 2 = 0"""
    x, Y, w3, w4, a4, w5, a5, b5 = X; W = (5*Y-2)/(10*Y-5); y, w = Y*x, W*x; g = -(1-Y)*(1-W)/(Y*W); q = mul([0*ONE, 0*ONE, ONE], mul([-x, ONE], [-x, ONE]))
    P = [(sh([ONE], y), w), ]; F5 = mul(q, mul([-y, ONE], [-w, ONE])); F4 = mul(q, [-x, 1+g]); a, b = J(F5), J(F4)
    s = solve([[ev(a, x), ev(a, y)], [ev(b, x), ev(b, y)]], [[ev(a, w)], [ev(b, w)]]); al, be = s[0][0], s[1][0]
    ze = lin((ONE, I_(w)), (-al, I_(x)), (-be, I_(y))); Ex, Ey = E_(x), E_(y); n12 = lin((ONE, E_(w)), (-al, Ex), (-be, Ey))
    B6 = kernel([Ex, Ey, E_(w), ze], 6); a, b = J(B6[0]), J(B6[1])
    s = solve([[ev(a, x), ev(a, y)], [ev(b, x), ev(b, y)]], [[ev(a, w3)], [ev(b, w3)]]); a3, b3 = s[0][0], s[1][0]
    u, v = ev(B6[0], w3), ev(B6[1], w3); f6 = lin((v, B6[0]), (-u, B6[1])); a = J(f6); b4 = (ev(a, w4)-a4*ev(a, x))/ev(a, y)
    nus = [n12]+[lin((ONE, E_(n)), (-p, Ex), (-r, Ey)) for n, p, r in ((w3, a3, b3), (w4, a4, b4), (w5, a5, b5))]
    return dict(x=x, y=y, w=w, g=g, al=al, be=be, ze=ze, nus=nus, live=[(x, ONE, 0*ONE), (y, 0*ONE, ONE), (w, al, be), (w3, a3, b3), (w4, a4, b4), (w5, a5, b5)], U7=kernel(nus, 7), F4=F4, q=q)
# ---------- right functionals ----------
def right_fun(Y):
    """Y = C, p3, p4, p5, e, ka.  In the variable s/C: f = s + p2 s^2 + ... + p5 s^5 with f''(1) = 0, q = s^2(s-1)^2, U_6(12') = <Jf, (s-e)f + ka JJq>."""
    C, p3, p4, p5, e, ka = Y; f = [0*ONE, ONE, -(3*p3+6*p4+10*p5), p3, p4, p5]; q = [0*ONE, 0*ONE, ONE, -2*ONE, ONE]; Jf = J(f); JJq = J(J(q)); r = lin((ONE, sh(f, e)), (ka, JJq))
    sc = lambda g: [a/b for a, b in zip(g, pw(C, len(g)-1))]                  # polynomial in s/C -> polynomial in s (J is multiplied by C, which does not matter for the spans)
    n12 = functional([Jf, r, J(Jf), J(r), [0*ONE]+Jf, [0*ONE]+r], {6: ONE}, 7)  # functional in the variable s/C, modulo scaling
    nu12 = [a*b for a, b in zip(n12, pw(C, 7))]
    return dict(C=C, e=e, ka=ka, f1=f, r1=r, Jf1=Jf, n12s=n12, nu12=nu12, U6=[sc(Jf), sc(r)])
def mm(A, B): return [[sum((A[i][k]*B[k][j] for k in range(len(B))), 0*ONE) for j in range(len(B[0]))] for i in range(len(A))]
tr = lambda A: sum((A[i][i] for i in range(len(A))), 0*ONE)
def weight(nu):
    """g in V_7 with B(s^k, g) = nu(s^k), k = 1..7"""
    g = [0*ONE]+[x[0] for x in solve([[BE[i][j] for j in range(1, 8)] for i in range(1, 8)], [[nu[i]] for i in range(1, 8)])]
    if exact(ONE): return g
    m = max(map(abs, g)); return [x/m for x in g]
def joinmats(L, R):
    """g = weight of nu_12'; 2 x 2 matrices of J and s on U_6(12') in the basis dual to U_7^L / g"""
    g = weight(R['nu12']); G = L['U7']; X = R['U6']; free = [max(range(8), key=lambda k: size(x[k]) if all(size(y[k]) == 0 for y in G if y is not x) else -1) for x in G]
    k = max(range(3), key=lambda i: size(g[free[i]])); H = [G[i] for i in range(3) if i != k]
    P0 = [[pair(x, h) for x in X] for h in H]; PJ = [[pair(J(x), h) for x in X] for h in H]; PT = [[pair([0*ONE]+x, h) for x in X] for h in H]; return g, H, P0, solve(P0, PJ), solve(P0, PT)
def joineq(L, R):
    g, H, P0, j, t = joinmats(L, R); return [ap(nu, g) for nu in L['nus']]+[tr(j), j[0][0]*j[1][1]-j[0][1]*j[1][0], tr(mm(j, t))]
