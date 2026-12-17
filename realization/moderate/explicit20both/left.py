"""left.py: the space L = U_9 after the left end S'' (21 stages), port of ../explicit19two/leftS.jl to mpmath, and the middle
stages as moves of order 10 from the left (Lemma A of ../../growth_measure/NOTES.md, distinct nodes).
Polynomials: coefficient lists in t (index = power), in the unit d = 1; scaled to the true unit by t -> t/d."""
import mpmath as mp
from mpmath import mpf
def pmul(a, b):
    r = [mpf(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i+j] += x*y
    return r
def J(f): return [mpf(0)]+[a/(i+1) for i, a in enumerate(f)]
def tm(f): return [mpf(0)]+list(f)
def ev(f, x): return mp.polyval(list(reversed(f)), x) if f else mpf(0)
def add(f, g, a=1, b=1):
    n = max(len(f), len(g)); return [a*(f[i] if i < len(f) else 0)+b*(g[i] if i < len(g) else 0) for i in range(n)]
def rroots(co):
    """real roots, sorted (coefficients by increasing power)"""
    while abs(co[-1]) < mpf(10)**-(mp.mp.dps//2)*max(abs(c) for c in co): co = co[:-1]
    r = mp.polyroots(list(reversed(co)), maxsteps=400, extraprec=4*mp.mp.dps)
    return sorted([mp.re(z) for z in r if abs(mp.im(z)) < mpf(10)**-(mp.mp.dps//3)*(1+abs(z))])
def v0k(k):
    p3 = pmul([mpf(0), mpf(1)], pmul([mpf(-1), mpf(1)], [mpf(-1)/2, mpf(1)])); u4 = pmul([-k, mpf(1)], p3); h = J(u4)
    e = (72*k**3-108*k**2+12*k+12)/(6*k**4-10*k**3+3*k**2); return [mpf(0), mpf(1)]+[e*h[j]/(j-1) for j in range(2, 6)]
def Groots(v0): return rroots(J(J(J(v0)))[4:])
def leftS(k, i1, i2, x3, x4, x5):
    """live nodes x1..x5 and values s1..s5 (unit d = 1); i1, i2: 1-based indices of the zeros of G as in leftS.jl"""
    v0 = v0k(k); om = J(v0); r = Groots(v0); x1, x2 = r[i1-1], r[i2-1]; G = J(J(om)); K = J(G); s2, s3 = ev(K, x2)/ev(K, x1), ev(K, x3)/ev(K, x1)
    I = lambda f, x: ev(J(f), x)
    Ls = [lambda f: ev(f, x1), lambda f: ev(f, x2), lambda f: I(f, x2)-s2*I(f, x1), lambda f: I(f, x3)-s3*I(f, x1), lambda f: ev(f, x3)]
    J1 = J(om); bs = [tm(om), om, J1, tm(J1), G]
    M = mp.matrix([[l(g) for g in bs] for l in Ls])
    def sol(f0):
        c = mp.lu_solve(M, mp.matrix([-l(f0) for l in Ls])); f = list(f0)
        for i, g in enumerate(bs): f = add(f, g, 1, c[i])
        return f
    g1 = sol(tm(tm(om))); hA, hB = sol(v0), sol(tm(v0)); s4 = I(g1, x4)/I(g1, x1); w = lambda f: I(f, x4)-s4*I(f, x1)
    g2 = add(hA, hB, w(hB), -w(hA)); fs = add(g1, g2, ev(g2, x4), -ev(g1, x4)); s5 = I(fs, x5)/I(fs, x1)
    return [x1, x2, x3, x4, x5], [mpf(1), s2, s3, s4, s5]
def Lspace(x, s, d):
    """basis of L = p P_3 + <T> in V_9 (true unit: nodes d x), p = t prod (t - d x_j), T(d x_j) = s_j, deg T <= 5, T(0) = 0"""
    X = [d*t for t in x]; p = [mpf(0), mpf(1)]
    for t in X: p = pmul(p, [-t, mpf(1)])
    B = [p, tm(p), tm(tm(p)), tm(tm(tm(p)))]
    c = mp.lu_solve(mp.matrix([[t**j for j in range(1, 6)] for t in X]), mp.matrix(s)); T = [mpf(0)]+[c[i] for i in range(5)]
    return [pad(f, 11) for f in B+[T]]
def pad(f, n): return list(f[:n])+[mpf(0)]*(n-len(f))
def nullsp(rows, n):
    """basis of {v in R^n : r . v = 0 for all rows} (SVD)"""
    if not rows: return [[mpf(1) if i == j else mpf(0) for j in range(n)] for i in range(n)]
    A = mp.matrix(rows); U, S, V = mp.svd_r(A, full_matrices=True); k = sum(1 for t in S if t > mpf(10)**-(mp.mp.dps//2)*S[0])
    return [[V[i, j] for j in range(n)] for i in range(k, n)]
def span_basis(vecs, n):
    A = mp.matrix([pad(v, n) for v in vecs]); U, S, V = mp.svd_r(A, full_matrices=True); k = sum(1 for t in S if t > mpf(10)**-(mp.mp.dps//2)*S[0])
    return [[V[i, j] for j in range(n)] for i in range(k)]
N = 11      # coefficient vectors of length 11: V_10 (index 0 is the constant term, always 0 here)
def W(U9, y): return [pad(J(f), N) for f in U9]+[pad(add(tm(f), f, 1, -y), N) for f in U9]
def detW(L, y):
    """for dim L = 5: determinant of the 10 vectors J L, (t-y) L in V_10 (coefficients 1..10)"""
    return mp.det(mp.matrix([v[1:] for v in W(L, y)]))
def first_nodes(L):
    """nodes y with J L + (t-y) L of dimension < 10 (det is a polynomial of degree <= 5 in y)"""
    ys = [mpf(t) for t in ('-1.3', '-0.9', '-0.45', '0.21', '0.6', '1.1', '1.7')]; vals = [detW(L, y) for y in ys]
    co = mp.lu_solve(mp.matrix([[y**j for j in range(6)] for y in ys[:6]]), mp.matrix(vals[:6])); chk = abs(mp.polyval(list(reversed([co[i] for i in range(6)])), ys[6])-vals[6])/max(abs(v) for v in vals)
    assert chk < mpf(10)**-(mp.mp.dps//3), "det not of degree 5"
    return rroots([co[i] for i in range(6)])
def move(U9, U10, y, a):
    """move of order 10, node y: hyperplane K of U10 containing W = J U9 + (t-y) U9; a: coordinates (length dim U10/W - 1, first coordinate 1)
    of the normal of K within the annihilator of W in U10.  Returns new U9, U10 (bases)."""
    Wb = span_basis(W(U9, y), N); B10 = U10
    # coordinates of W in the basis B10, annihilator of W in U10 (as functionals on coordinates)
    G = mp.matrix([[mp.fsum(u[i]*v[i] for i in range(N)) for v in B10] for u in B10]); Ws = [mp.lu_solve(G, mp.matrix([mp.fsum(w[i]*v[i] for i in range(N)) for v in B10])) for w in Wb]
    Ann = nullsp([[w[j] for j in range(len(B10))] for w in Ws], len(B10)); assert len(Ann) == len(a)+1, (len(Ann), len(a))
    nu = [Ann[0][j]+mp.fsum(a[i]*Ann[i+1][j] for i in range(len(a))) for j in range(len(B10))]
    K = nullsp([nu], len(B10)); U10n = [[mp.fsum(z[j]*B10[j][i] for j in range(len(B10))) for i in range(N)] for z in K]
    # U9 cap K: coordinates of U9 in B10, then the kernel of nu
    C9 = [mp.lu_solve(G, mp.matrix([mp.fsum(f[i]*v[i] for i in range(N)) for v in B10])) for f in U9]
    z = nullsp([[mp.fsum(nu[j]*C9[r][j] for j in range(len(B10))) for r in range(len(U9))]], len(U9))
    U9n = [[mp.fsum(c[r]*U9[r][i] for r in range(len(U9))) for i in range(N)] for c in z]
    return U9n, U10n
def V10(): return [[mpf(1) if i == j else mpf(0) for i in range(N)] for j in range(1, N)]
def left_checks(k, i1, i2, x3, x4, x5):
    """reality conditions of the left end (leftS.jl, find43b.jl): di = e1^2 - 4 e2 > 0 (nodes of stages 15, 16 real) and
    a real x8 (zero of v0(x) h(1) - h(x) v0(1) other than 0, 1, k)"""
    v0 = v0k(k); om = J(v0); r = Groots(v0); x1, x2 = r[i1-1], r[i2-1]; G = J(J(om)); K = J(G); s2, s3 = ev(K, x2)/ev(K, x1), ev(K, x3)/ev(K, x1)
    I = lambda f, x: ev(J(f), x)
    Ls = [lambda f: ev(f, x1), lambda f: ev(f, x2), lambda f: I(f, x2)-s2*I(f, x1), lambda f: I(f, x3)-s3*I(f, x1), lambda f: ev(f, x3)]
    J1 = J(om); bs = [tm(om), om, J1, tm(J1), G]; M = mp.matrix([[l(g) for g in bs] for l in Ls]); c = mp.lu_solve(M, mp.matrix([-l(tm(tm(om))) for l in Ls]))
    p3 = pmul([mpf(0), mpf(1)], pmul([mpf(-1), mpf(1)], [mpf(-1)/2, mpf(1)])); h = J(pmul([-k, mpf(1)], p3))
    q = add(v0, h, ev(h, 1), -ev(v0, 1)); x8 = [x for x in rroots(q[1:]) if abs(x-1) > 1e-6 and abs(x-k) > 1e-6]
    return c[0]**2-4*c[1], x8
