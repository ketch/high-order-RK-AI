"""Stage by stage construction of the two halves with Lemma A of ../order15_28/CHECK.md, written from the text (CHECK.md, Section 3).
The same code runs over balls (ring Balls, FLINT through ../orders20_23_exact/ballc.py) and over a prime field (ring Fp).
Over a prime field every overdetermined linear system is tested for exact solvability; over balls the solution comes from a certified regular minor.
Polynomials: coefficient lists. Functionals on P_j: lists of the values on 1, t, ..., t^j. Stages are numbered from 0 in the code."""
import os, sys
from fractions import Fraction as Fr
from math import factorial
here = os.path.dirname(os.path.abspath(__file__))

class Fp:
    """numbers modulo a prime; every test is exact modulo the prime"""
    def __init__(s, P): s.P = P; s.name = 'mod %d' % P
    def num(s, x): return El(x, s.P)
    def solve(s, M, B):
        X, piv = s.over(M, B, full=False); assert len(piv) == len(M), 'singular'; return X
    def over(s, M, B, full=True):
        """exact solution of M X = B with independent columns; fails if there is none"""
        P = s.P; n, m = len(M), len(M[0]); T = [[s.num(x).v for x in r]+[s.num(x).v for x in q] for r, q in zip(M, B)]; piv = []
        for c in range(m):
            k = next((i for i in range(len(piv), n) if T[i][c]), None); assert k is not None, 'dependent columns'
            r = len(piv); T[r], T[k] = T[k], T[r]; i_ = pow(T[r][c], -1, P); T[r] = [x*i_ % P for x in T[r]]
            for i in range(n):
                if i != r and T[i][c]: q = T[i][c]; T[i] = [(x-q*y) % P for x, y in zip(T[i], T[r])]
            piv.append(c)
        assert all(x == 0 for r in T[m:] for x in r), 'INCONSISTENT'
        return [[El(x, P) for x in r[m:]] for r in T[:m]], piv
    def lin(s, M, B): return s.over(M, B)[0]
    def is0(s, x): return s.num(x).v == 0
    def rank(s, M):
        P = s.P; T = [[s.num(x).v for x in r] for r in M]; r = 0
        for c in range(len(T[0])):
            k = next((i for i in range(r, len(T)) if T[i][c]), None)
            if k is None: continue
            T[r], T[k] = T[k], T[r]; i_ = pow(T[r][c], -1, P)
            for i in range(r+1, len(T)):
                if T[i][c]: q = T[i][c]*i_ % P; T[i] = [(x-q*y) % P for x, y in zip(T[i], T[r])]
            r += 1
        return r
class El:
    __slots__ = ('v', 'P')
    def __init__(s, x, P):
        if isinstance(x, El): x = x.v
        if isinstance(x, Fr): x = x.numerator*pow(x.denominator, -1, P)
        s.v, s.P = x % P, P
    def c(s, o): return o.v if isinstance(o, El) else El(o, s.P).v
    def __add__(s, o): return El(s.v+s.c(o), s.P)
    __radd__ = __add__
    def __sub__(s, o): return El(s.v-s.c(o), s.P)
    def __rsub__(s, o): return El(s.c(o)-s.v, s.P)
    def __mul__(s, o): return El(s.v*s.c(o), s.P)
    __rmul__ = __mul__
    def __neg__(s): return El(-s.v, s.P)
    def __truediv__(s, o): return El(s.v*pow(s.c(o), -1, s.P), s.P)      # ValueError if the divisor is 0
    def __rtruediv__(s, o): return El(s.c(o)*pow(s.v, -1, s.P), s.P)

class Balls:
    name = 'balls'
    def __init__(s):
        os.environ.setdefault('BALLC', os.path.join(here, 'tmp', 'ballc.so')); sys.path.insert(0, os.path.join(here, '..', 'orders20_23_exact')); import ballc; s.b = ballc; s.same = []; s.systems = []; s.worst = ballc.R(0)
    def num(s, x): return s.b.R(x)
    def solve(s, M, B): return s.b.solve(M, B)
    def minor(s, M, m):
        """m rows of M (m columns), chosen with the midpoints"""
        W = [[s.b.mid(x) for x in r] for r in M]; left = list(range(len(M))); rows = []
        for r in W: pass
        scale = [s.b.biggest(r) for r in W]
        for c in range(m):
            best = None
            for i in left:
                if scale[i].is0(): continue
                q = abs(W[i][c]/scale[i].mid())
                if best is None or q > best[0]: best = (q, i)
            i = best[1]; rows.append(i); left.remove(i)
            for l in left:
                q = (W[l][c]/W[i][c]).mid(); W[l] = [(x-q*y).mid() for x, y in zip(W[l], W[i])]
        return rows
    def lin(s, M, B):
        """The columns of M are certified independent. If a solution exists (proved by hand), the enclosure contains it. The other rows are only compared."""
        m = len(M[0]); rows = s.minor(M, m) if len(M) > m else list(range(m)); X = s.solve([M[i] for i in rows], [B[i] for i in rows]); s.systems.append((len(M), m))
        for i in range(len(M)):
            if i not in rows:
                for k in range(len(B[0])):
                    d = s.b.dot(M[i], [x[k] for x in X])-B[i][k]; assert s.b.val(d).has0(), 'the residual excludes 0'; a = s.b.val(d).mag()
                    if a > s.worst: s.worst = a
        return X
    def is0(s, x): return s.b.val(x).has0()
    def rank_ge(s, M, n):
        """certifies rank >= n"""
        M = [r for r in M if not all(s.b.val(x).has0() for x in r)]; W = [[s.b.mid(x) for x in r] for r in M]; sc = [s.b.biggest(r).mid() for r in W]; W = [[(x/q).mid() for x in r] for r, q in zip(W, sc)]; rows, cols = [], []
        for _ in range(n):
            best = None
            for i in range(len(W)):
                if i in rows: continue
                for j in range(len(W[0])):
                    if j in cols: continue
                    q = abs(W[i][j])
                    if best is None or q > best[0]: best = (q, i, j)
            q, i, j = best; rows.append(i); cols.append(j)
            for l in range(len(W)):
                if l not in rows: f = (W[l][j]/W[i][j]).mid(); W[l] = [(x-f*y).mid() for x, y in zip(W[l], W[i])]
        s.solve([[M[i][j] for j in cols] for i in rows], [[1] for _ in rows]); return rows, cols      # ZeroDivisionError if a pivot contains 0

# ---------- polynomials over any ring ----------
def mul(f, g):
    r = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = a*b+r[i+j]
    return r
def J(f): return [0*f[0]]+[a*Fr(1, i+1) for i, a in enumerate(f)]
def sh(f, k=1): return [0*f[0]]*k+list(f)
def com(*S):
    n = max(len(f) for c, f in S); r = [0]*n
    for c, f in S:
        for i, a in enumerate(f): r[i] = a*c+r[i]
    return r
def tm(f, x): return com((1, sh(f)), (-x, f))                                   # (t-x) f
def ev(f, x):
    r = f[-1]
    for a in reversed(f[:-1]): r = r*x+a
    return r
def pw(x, n):
    r = [x*0+1]
    for _ in range(n): r.append(r[-1]*x)
    return r
def ap(nu, f):
    assert len(f) <= len(nu), (len(f), len(nu)); s = 0
    for a, b in zip(nu, f): s = a*b+s
    return s
def by_values(K, pol, v):
    """functional on P_n that is 0 at the constant 1 and takes the values v on the n polynomials pol, a basis of t P_(n-1) (certified by the solver)"""
    n = len(pol); M = [[f[i] if i < len(f) else 0 for i in range(1, n+1)] for f in pol]; assert all(len(f) <= n+1 for f in pol); return [K.num(0)]+[r[0] for r in K.solve(M, [[x] for x in v])]

# ---------- Lemma A ----------
class Half:
    def __init__(s, K, c, A, rows): s.K, s.c, s.A, s.rows, s.zeta = K, c, A, rows, []           # rows: (order, row, functional)
    def stage(s, j, x, nu):
        K = s.K; n = len(s.c); use = [r for r in s.rows if r[0] >= j-1]; assert len(nu) >= j+1
        S = K.lin([[r[2][k] for r in use] for k in range(j)], [[nu[k+1]-x*nu[k], nu[k+1]*Fr(1, k+1)] for k in range(j)])
        sg, g = [[sum((S[l][q]*use[l][1][i] for l in range(len(use)) if i < len(use[l][1])), K.num(0)) for i in range(n)] for q in (0, 1)]; tau = []
        for i in range(n):
            if K.is0(x-s.c[i]):
                assert K.is0(sg[i]), 'sigma is not 0 at an equal node'; tau.append(K.num(0))     # balls: 0 by the proof; see the list `same`
                if K.name == 'balls': K.same.append((n+1, i+1))
            else: tau.append(sg[i]/(x-s.c[i]))
        z = nu[0]+sum(tau, K.num(0)); s.zeta.append(z); s.A.append([(g[i]+sum((tau[k]*s.A[k][i] for k in range(i+1, n)), K.num(0)))/z for i in range(n)])
        s.c.append(x); s.rows.append((j, [-a for a in tau]+[z], nu))
    def mix45(s, th):
        """stage 5 := (1-th) stage 5 + th stage 4 (equal nodes)"""
        u = 1/(1-th); col = lambda r: r if len(r) < 5 else r[:3]+[r[3]-th*u*r[4], u*r[4]]+r[5:]; A = s.A; new5 = [(1-th)*p+th*q for p, q in zip(A[4][:3], A[3])]+[(1-th)*A[4][3]]
        s.A = A[:4]+[new5]+[col(r) for r in A[5:]]; s.rows = [(o, col(r), f) for o, r, f in s.rows]
    def powers(s, k): return [pw(x, k) for x in s.c]
    def words(s, k):
        """list of (column, polynomial): c^0..c^k and spanning sets of F_2..F_k (polynomial 0)"""
        K = s.K; n = len(s.c); W = [pw(x, k) for x in s.c]; out = [([w[j] for w in W], [int(i == j) for i in range(k+1)]) for j in range(k+1)]; A = lambda v: [sum((a*b for a, b in zip(r, v)), K.num(0)) for r in s.A]; prev = []; s.F = {}
        for j in range(2, k+1):
            a = A([w[j-1] for w in W]); new = [[p-w[j]*Fr(1, j) for p, w in zip(a, W)]]
            for v in prev: new += [A(v), [x*y for x, y in zip(s.c, v)]]
            s.F[j] = s.F.get(j-1, [])+new; prev = new; out += [(v, [0]*(k+1)) for v in new]
        return out

# ---------- left half ----------
def v0_parts(k):
    """u = t(t-1)(t-1/2)(t-k), h = Ju, w = sum_(j>=2) h_j t^j/(j-1); v0 = t + e w"""
    one = k*0+1; u = mul(mul([0*one, one], [-one, one]), mul([-one*Fr(1, 2), one], [-k, one])); h = J(u); return u, h, [0*one, 0*one]+[h[j]*Fr(1, j-1) for j in range(2, 6)]
def nu7(k, n): a = ev([0, 0, 0, 10, -15, 6], k); return [p-a for p in pw(k, n)]
def opening(K, k, e, x8, x10):
    """stages 1 to 11, endpoint of the classical part 1"""
    one = K.num(1); q = lambda a, b=1: K.num(Fr(a, b)); al = q(1, 3); u, h, w_ = v0_parts(k); v = com((1, [0*one, one]), (e, w_)); om = J(v); N = 10
    A = [[], [al], [q(1, 2)-1/(8*al), 1/(8*al)], [-1+1/(2*al), -1/(2*al), q(2)], [q(1, 6), q(0), q(2, 3), q(1, 6)]]
    H = Half(K, [q(0), al, q(1, 2), one, one], A, [(99, [one], pw(q(0), N)), (4, [q(0)]*4+[one], pw(one, N)), (3, A[4], [q(1, i+1) for i in range(N+1)])])
    H.stage(4, k, [q(0), 1/k]+[q(i) for i in range(2, N+1)]); H.stage(5, k, nu7(k, N)); be = ev(h, x8)/ev(h, one); H.stage(5, x8, [p-be for p in pw(x8, N)])
    w = tm(u, x8); f = by_values(K, [h, sh(h), v, sh(v), om, w], [0, 0, 0, 0, 0, 1]); H.stage(6, ap(f, sh(w)), f)
    g = tm(h, x10); H.stage(6, x10, by_values(K, [v, sh(v), om, g, w, h], [0, 0, 0, 0, 0, 1]))
    t7 = [K.num(int(i == 7)) for i in range(8)]; B7 = [v, sh(v), sh(v, 2), om, sh(om), J(om), t7]; f = by_values(K, B7, [0]*6+[1]); H.stage(7, ap(f, sh(g))/ap(f, g), f); H.v, H.om, H.B7 = v, om, B7; return H
def spec18(K, v, om, x1, x2, x3):
    """f = t^2 v + q1 t v + q0 v + r0 om + r1 t om + r2 Jom with f(x1) = f(x2) = 0 = (Jf)(x1) = (Jf)(x2) = (Jf)(x3)"""
    P = [v, sh(v), om, sh(om), J(om)]; T = lambda f: [ev(f, x1), ev(f, x2)]+[ev(J(f), x) for x in (x1, x2, x3)]; M = list(zip(*map(T, P))); return [r[0] for r in K.solve(M, [[-a] for a in T(sh(v, 2))])]
def left18(K, k, e, x8, x10, xs, c14, sqrt):
    H = opening(K, k, e, x8, x10); q0, q1, r0, r1, r2 = spec18(K, H.v, H.om, *xs[:3]); s = sqrt(q1*q1-4*q0)
    for x in ((s-q1)*Fr(1, 2), (-s-q1)*Fr(1, 2)): H.stage(7, x, by_values(K, H.B7, [1, x, x*x, 0, 0, 0, 0]))
    H.stage(7, c14, by_values(K, H.B7, [0, 0, -(r0+r1*c14), 1, c14, 0, 0]))
    for x in xs: H.stage(8, x, pw(x, 10))
    return H
def data19(K, v, om, xs):
    """s_2..s_5 and the polynomials g1, g2 (CHECK.md, Section 3), opening units"""
    x1, x2, x3, x4, x5 = xs; j = J(om); G = J(j); KK = J(G); I = lambda f, x: ev(J(f), x); s = [K.num(1), ev(KK, x2)/ev(KK, x1), ev(KK, x3)/ev(KK, x1)]; P = [om, sh(om), j, sh(j), G]
    T = lambda f: [ev(f, x1), ev(f, x2), ev(f, x3), I(f, x2)-s[1]*I(f, x1), I(f, x3)-s[2]*I(f, x1)]; M = list(zip(*map(T, P))); R = [sh(om, 2), v, sh(v)]; S = K.solve(M, [list(r) for r in zip(*[[-a for a in T(f)] for f in R])])
    g1, ha, hb = [com((1, f), *[(S[i][l], P[i]) for i in range(5)]) for l, f in enumerate(R)]; s.append(I(g1, x4)/I(g1, x1)); wa, wb = [I(f, x4)-s[3]*I(f, x1) for f in (ha, hb)]; g2 = com((wb, ha), (-wa, hb))
    f = com((ev(g2, x4), g1), (-ev(g1, x4), g2)); s.append(I(f, x5)/I(f, x1)); return dict(s=s, q0=S[0][0], q1=S[1][0], g1=g1, g2=g2, wa=wa, wb=wb)
def left19(K, k, e, x8, x10, w12, w13, xs, D, sqrt, y5=None, rho=None, last='v'):
    H = opening(K, k, e, x8, x10); v, om = H.v, H.om; j = J(om)
    for x in (w12, w13): H.stage(7, x, by_values(K, H.B7, [1, x, x*x, 0, 0, 0, 0]))
    B8 = [om, sh(om), sh(om, 2), j, sh(j), J(j), D['g2'], v if last == 'v' else sh(v)]; f = by_values(K, B8, [0]*7+[1]); y = tm(tm(v, w12), w13); H.stage(8, ap(f, sh(y))/ap(f, y), f); s = sqrt(D['q1']*D['q1']-4*D['q0'])
    for x in ((s-D['q1'])*Fr(1, 2), (-s-D['q1'])*Fr(1, 2)): H.stage(8, x, by_values(K, B8, [1, x, x*x, 0, 0, 0, 0, 0]))
    p1 = pw(xs[0], 10); H.stage(8, xs[0], p1)
    for x, s in zip(xs[1:], D['s'][1:]): H.stage(9, x, [a-s*b for a, b in zip(pw(x, 10), p1)])
    if y5 is not None: H.stage(10, y5, [a+sum((r*pw(x, 10)[i] for r, x in zip(rho, xs)), K.num(0)) for i, a in enumerate(pw(y5, 10))])
    return H

# ---------- right half, variable z = (1-t)/c ----------
def right_pol(D): o = D*0+1; v = [0*o, o, 0*o, -2*(D+1), 2*(D+1), (D+1)*Fr(-3, 5)]; return v, J(v)
def right17(K, D, hid, X, r3, r4, sqrt, upto=17, swap=False):
    """r3 = (a,b,k): (z^2+bz+a)om + k Jom; r4 = (c0,c1,c2,b4): zv + b4 v + (c0+c1 z)om + c2 Jom; kernel after 17': J^2 om, (z-X)Jom and these two"""
    r2, r3_, x6, x8, x10, w1, w2 = hid[:7]; N = 9; q = lambda a, b=1: K.num(Fr(a, b)); g = 6*r2*r3_-4*(r2+r3_)+3; b2 = (2*r3_-1)/(12*r2*(r3_-r2)*(1-r2)); b3 = (1-2*r2)/(12*r3_*(r3_-r2)*(1-r3_)); b4 = g/(12*(1-r2)*(1-r3_))
    a32 = r3_*(r3_-r2)/(2*r2*(1-2*r2)); a42 = (1-r2)*(r2+r3_-1-(2*r3_-1)*(2*r3_-1))/(2*r2*(r3_-r2)*g); a43 = (1-2*r2)*(1-r2)*(1-r3_)/(r3_*(r3_-r2)*g); A = [[], [r2], [r3_-a32, a32], [1-a42-a43, a42, a43], [1-b2-b3-b4, b2, b3, b4]]
    H = Half(K, [q(0), r2, r3_, q(1), q(1)], A, [(99, [q(1)], pw(q(0), N)), (4, [q(0)]*4+[q(1)], pw(q(1), N)), (3, A[4], [q(1, i+1) for i in range(N+1)])])
    d1 = lambda i: [q(factorial(k)//factorial(k-i)) if k >= i else q(0) for k in range(N+1)]; d0 = lambda i: [q(factorial(i)) if k == i else q(0) for k in range(N+1)]; pa = lambda x: (1-x)/(1-(1+D)*x); x7, x9, x11 = pa(x6), pa(x8), pa(x10); ga = 12*D*(D+1)
    H.stage(4, x6, com((1, d1(1)), ((1-x6)/x6, d0(1)))); H.stage(5, x7, com((1, d1(1)), (D, d0(1)))); H.stage(5, x8, com((1-x9, d1(2)), (-x9*D, d0(2)))); H.stage(6, x9, com((1, d1(2)), (D, d0(2))))
    H.stage(6, x10, com((1-x11, d1(3)), (-x11*D, d0(3)), (-x11*ga, d0(1)))); H.stage(7, x11, com((1, d1(3)), (D, d0(3)), (ga, d0(1)))); v, om = right_pol(D); Jo = J(om); t7 = [q(int(i == 7)) for i in range(8)]
    for x in (w1, w2): H.stage(7, x, by_values(K, [v, sh(v), sh(v, 2), om, sh(om), Jo, t7], [1, x, x*x, 0, 0, 0, 0]))
    if upto == 13: return H
    a, b, k = r3; c0, c1, c2, b4_ = r4; B8 = [om, sh(om), sh(om, 2), Jo, sh(Jo), J(Jo), v, sh(v)]; f = by_values(K, B8, [0, 0, 0, 0, 0, 0, 1, -b4_]); pp = tm(tm(v, w1), w2); H.stage(8, ap(f, sh(pp))/ap(f, pp), f); s = sqrt(b*b-4*a); nd = [(-b-s)*Fr(1, 2), (-b+s)*Fr(1, 2)]; nd = nd[::-1] if swap else nd
    for x in nd: H.stage(8, x, by_values(K, B8, [1, x, x*x, 0, 0, 0, 0, -(c0+c1*x)]))
    H.stage(8, X, by_values(K, B8, [0, 0, -k, 1, X, 0, 0, -c2])); return H
BETA = [[Fr(factorial(i)*factorial(j), factorial(i+j+1)) for j in range(24)] for i in range(24)]
def moments(f, c, n):
    """B(z^k, f) = int_0^1 ((1-t)/c)^k f(t) dt, k = 0..n"""
    r = []; q = c*0+1
    for k in range(n+1): r.append(sum((a*BETA[k][j] for j, a in enumerate(f)), 0*q)/q); q = q*c
    return r
