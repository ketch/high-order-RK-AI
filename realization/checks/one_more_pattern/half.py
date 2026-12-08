"""The spaces of CHECK.md, Section 3, as functions of the parameters, and the equations of the reduced systems.
Polynomials f with f(0) = 0 are lists of the coefficients of t^1, t^2, ...; functionals are lists of their values at t^1, t^2, ...
x = (c, x6, x7, x8, s8, x9, x10, x11, s11) for order 13, and one more node x12 for order 14."""
from math import factorial
from ivl import *
class Piv:
    """pivot positions: recorded in the first run (at the center), reused afterwards, so that all runs evaluate the same rational functions"""
    def __init__(s): s.rec, s.log, s.k = True, [], 0
    def start(s): s.k = 0
    def freeze(s): s.rec = False
    def get(s, f):
        if s.rec: s.log.append(f())
        r = s.log[s.k] if not s.rec else s.log[-1]; s.k += 1; return r
def dot(a, b):
    r = 0
    for x, y in zip(a, b): r = x*y+r
    return r
def J(f): return [0*f[0]]+[x/(i+2) if not isinstance(x, int) else Q(x, i+2) for i, x in enumerate(f)]
def T(f, x): n = len(f); return [(f[i-1] if i else 0)-(x*f[i] if i < n else 0) for i in range(n+1)]
def pad(f, n): return list(f)+[Q(0)]*(n-len(f))
def annul(rows, n, pv):
    """rows: n-1 vectors of length n.  Returns the functional that vanishes on all of them (one coordinate is 1).
    The n-1 pivots are divided by, so a successful run proves that the rows are linearly independent."""
    M = [pad(r, n) for r in rows]; assert len(M) == n-1; done = []; cols = []
    for _ in range(n-1):
        i, j = pv.get(lambda: max(((i, j) for i in range(len(M)) for j in range(n) if j not in cols), key=lambda t: abs(flt(I.of(val(M[t[0]][t[1]]))))))
        r = M.pop(i); p = r[j]; r = [x/p for x in r]
        M = [[x-m[j]*y for x, y in zip(m, r)] for m in M]; done = [[x-m[j]*y for x, y in zip(m, r)] for m in done]+[r]; cols.append(j)
    free = next(j for j in range(n) if j not in cols); nu = [Q(0)]*n; nu[free] = Q(1)
    for r, j in zip(done, cols): nu[j] = -r[free]
    return nu
def B(f, g):
    """<f(1-t) g(t)>"""
    r = 0
    for i, a in enumerate(f):
        for j, b in enumerate(g): r = a*b*Q(factorial(i+1)*factorial(j+1), factorial(i+j+3))+r
    return r
def unit(n, k): return [Q(int(i == k)) for i in range(n)]
def big(v): return max(range(len(v)), key=lambda i: abs(flt(val(v[i]))))
def spaces(x, p, pv, want=False):
    """returns the stages (order, node, functional) from stage 6 on, the equations, and quantities that must be nonzero"""
    pv.start(); c, x6, x7, x8, s8, x9, x10, x11, s11 = x[:9]; st = []; eq = []; nz = []
    # stage 5: f(0) = f(c) = 0 on U_4;  U_3 is spanned by p3 = t(t-c)(t-c/2), and J p3 = t^2(t-c)^2/4
    p3 = [c*c/2, c*Q(-3, 2), Q(1)]; u = [J(p3), T(p3, x6)]
    nu = annul(u+[[Q(1)]], 4, pv); st.append((4, x6, nu)); nz.append(('nu6 on t^2(t-c)', nu[2]-c*nu[1]))             # U_4 = span u
    # stage 7: U_5 = V7
    V7 = [J(u[0]), J(u[1]), T(u[0], x7), T(u[1], x7)]; nu = annul(V7, 5, pv); st.append((5, x7, nu)); n = [dot(nu, f) for f in u]
    k = pv.get(lambda: big(n)); nz.append(('nu7 on U_4', n[k])); f4 = [a-n[1-k]/n[k]*b for a, b in zip(u[1-k], u[k])]; e = unit(5, pv.get(lambda: big(nu))); nz.append(('nu7(e)', dot(nu, e)))
    # stage 8
    V8 = [J(f4), T(f4, x8), [a+s8*b for a, b in zip(V7[1], V7[3])]]; nu = annul(V8+[e], 5, pv); st.append((5, x8, nu))
    # stage 9: the six vectors of M9 must be dependent
    M9 = [J(f) for f in V8]+[T(f, x9) for f in V8]
    if not hasattr(pv, 'drop'): pv.drop = 3
    nu9 = annul([f for i, f in enumerate(M9) if i != pv.drop], 6, pv); st.append((6, x9, nu9)); eq.append(dot(nu9, M9[pv.drop]))
    n = [dot(nu9, f) for f in V8]; k = pv.get(lambda: big(n)); nz.append(('nu9 on V8', n[k]))
    g = [[a-n[i]/n[k]*b for a, b in zip(V8[i], V8[k])] for i in range(3) if i != k]; e = unit(6, pv.get(lambda: big(nu9))); nz.append(('nu9(e)', dot(nu9, e)))
    # stage 10
    V10 = [J(g[0]), J(g[1]), T(g[0], x10), T(g[1], x10)]; nu = annul(V10+[e], 6, pv); st.append((6, x10, nu)); n = [dot(nu, f) for f in g]
    k = pv.get(lambda: big(n)); nz.append(('nu10 on U_5', n[k])); f5 = [a-n[1-k]/n[k]*b for a, b in zip(g[1-k], g[k])]; e2 = unit(6, pv.get(lambda: big(nu))); nz.append(('nu10(e2)', dot(nu, e2)))
    if want: return V7, V10
    # stage 11
    V11 = [J(f5), T(f5, x11), [a+s11*b for a, b in zip(V10[1], V10[3])]]; nu = annul(V11+[e, e2], 6, pv); st.append((6, x11, nu)); nz.append(('nu11(f5), so U_5 = 0', dot(nu, f5)))
    if p == 13: return st, eq+[B(V11[i], V11[j]) for i in range(3) for j in range(i+1)], nz, V11
    # order 14: stage 12 and the stage with node 1/2
    x12 = x[9]; V12 = [J(f) for f in V11]+[T(f, x12) for f in V11]; nu12 = annul(V12, 7, pv); st.append((7, x12, nu12)); n = [dot(nu12, f) for f in V11]; k = pv.get(lambda: big(n)); nz.append(('nu12 on V11', n[k]))
    u = [[a-n[i]/n[k]*b for a, b in zip(V11[i], V11[k])] for i in range(3) if i != k]
    S0 = [[B(a, b) for b in u] for a in u]; S1 = lambda a, b: B(u[a], T(u[b], Q(0)))
    eq += [S0[0][0]*S0[1][1]-S0[0][1]*S0[1][0], S1(0, 1)-S1(1, 0), B(u[0], J(u[0])), B(u[0], J(u[1])), B(u[1], J(u[1]))]
    k = pv.get(lambda: big([S0[0][0], S0[1][1]])); v = u[k]; nz.append(('S0[k][k]', S0[k][k]))
    st.append((7, Q(1, 2), [dot(v, [Q(factorial(i+1)*factorial(j), factorial(i+j+2)) for i in range(6)]) for j in range(1, 8)]))     # f -> <v(1-t) f>
    e = unit(7, pv.get(lambda: big(nu12))); annul(u+[J(f) for f in u]+[T(f, Q(1, 2)) for f in u], 7, pv)                             # these six are independent
    return st, eq, nz, u
