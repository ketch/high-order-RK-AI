"""Stages, join and equations of CHECK.md, Sections 3 to 7, for numbers of type Num (intervals, with or without gradients).
A polynomial f with f(0) = 0 is the list [0, f_1, .., f_n] of its coefficients.  A functional is the list of its values on 1, t, t^2, ..; its value on 1 is 0 except for the first stage.
Every choice of coordinates is made once (at the center, in floating point) and kept in CHOICE; solve() then proves that the chosen matrix is regular."""
from fractions import Fraction as Fr
from math import factorial
from interval import *

CHOICE = {}


def choose(name, M):
    """M has k rows and at least k columns: returns k columns with a regular k x k matrix (complete pivoting on the floating point midpoints)"""
    if name not in CHOICE:
        T = [[float(num(x)) for x in r] for r in M]; T = [[x/max(map(abs, r)) for x in r] for r in T]; left = list(range(len(T))); out = []
        while left:
            i, j = max(((i, j) for i in left for j in range(len(T[0])) if j not in out), key=lambda q: abs(T[q[0]][q[1]]))
            if abs(T[i][j]) < 1e-11: raise ArithmeticError('no regular minor found: '+name)
            out.append(j); left.remove(i)
            for k in left: f = T[k][j]/T[i][j]; T[k] = [x-f*y for x, y in zip(T[k], T[i])]
        CHOICE[name] = sorted(out)
    return CHOICE[name]


def largest(name, v):
    if name not in CHOICE: CHOICE[name] = max(range(len(v)), key=lambda i: abs(v[i].m))
    return CHOICE[name]


# ---------------------------------------------------------------- polynomials and functionals
def pad(f, n): assert len(f) <= n+1; return list(f)+[ZERO]*(n+1-len(f))
def comb(cs, fs): n = max(map(len, fs))-1; fs = [pad(f, n) for f in fs]; return [total(c*f[k] for c, f in zip(cs, fs)) for k in range(n+1)]
def integ(f): return [ZERO]+[x*Fr(1, i+1) for i, x in enumerate(f)]             # J f
def up(f): return [ZERO]+list(f)                                                # t f
def J_(f, k): return comb([UNIT, -k], [integ(f), f])                            # (J - k) f
def T_(f, x): return comb([UNIT, -x], [up(f), f])                               # (t - x) f
def apply(nu, f): assert len(f) <= len(nu), 'degree'; return total(a*b for a, b in zip(nu, f))
def value(f, x):
    s = ZERO
    for a in reversed(f): s = s*x+a
    return s
def power(x, n):
    r = [UNIT]
    for _ in range(n): r.append(r[-1]*x)
    return r
MOMENT = {(i, j): Fr(factorial(i)*factorial(j), factorial(i+j+1)) for i in range(18) for j in range(18)}                # int_0^1 t^i (1-t)^j dt
def B(f, g): return total(a*b*MOMENT[i, j] for i, a in enumerate(f) if not a.is0() for j, b in enumerate(g) if not b.is0())    # int f(t) g(1-t) dt


def kernel(name, nus, n):
    """basis of {f in <t, .., t^n> : nu(f) = 0 for nu in nus}; proves that the nus are independent there, so the dimension is n - len(nus)"""
    M = [[nu[k] for k in range(1, n+1)] for nu in nus]; p = choose(name, M); free = [k for k in range(n) if k not in p]
    S = solve([[r[k] for k in p] for r in M], [[-r[k] for k in free] for r in M]); out = []
    for a, k in enumerate(free):
        f = [ZERO]*(n+1); f[k+1] = UNIT
        for b, l in enumerate(p): f[l+1] = S[b][a]
        out.append(f)
    return out, [k+1 for k in free]


def killer(name, vs, n, older=()):
    """functional on <t, .., t^n>, not in the span of `older`, that kills the n-1-len(older) polynomials vs (proved independent).  It has value 0 on len(older)
    powers on which `older` is regular, and value 1 on one further power."""
    vs = [pad(v, n) for v in vs]; assert len(vs) == n-1-len(older); zero = []
    if older:
        M = [[o[k] for k in range(1, n+1)] for o in older]; q = choose(name+' older', M); solve([[r[k] for k in q] for r in M], [[ZERO]]*len(older)); zero = [k+1 for k in q]
    rest = [k for k in range(1, n+1) if k not in zero]; p = [rest[j] for j in choose(name, [[v[k] for k in rest] for v in vs])]; u, = [k for k in rest if k not in p]
    S = solve([[v[k] for k in p] for v in vs], [[-v[u]] for v in vs]); nu = [ZERO]*(n+1); nu[u] = UNIT
    for k, s in zip(p, S): nu[k] = s[0]
    return nu


# ---------------------------------------------------------------- stages 1 to 8 (both ends) and 9, 10 of the right end
class Half:
    def __init__(self, side): self.side = side; self.nu = []; self.x = []; self.k = []; self.order = []; self.r = []; self.A = []; self.nonzero = {}
    def add(self, order, nu, x, k): self.order.append(order); self.nu.append(nu); self.x.append(x); self.k.append(k)


def end8(side, xi, th, k3, k4, k6, x6, x7, k8, x8):
    """returns the half with 8 stages and the equation E6"""
    H = Half(side); a = [None, UNIT]
    for j in range(1, 5): a.append(xi*a[j]/(j+1-th))                            # a_j = nu_5(t^j/j!)
    n5 = [ZERO]+[a[j]*factorial(j) for j in range(1, 6)]; n4 = [ZERO]+[a[j+1]*factorial(j) for j in range(1, 5)]
    low = lambda nu, k: [ZERO]+[nu[j+1]*Fr(1, j+1)-k*nu[j] for j in range(1, len(nu)-1)]        # nu o (J - k)
    n3 = low(n4, k4); n2 = low(n3, k3); k2 = n2[2]*Fr(1, 2)/n2[1]
    x3 = solve([[n3[j], n2[j]] for j in (1, 2)], [[n3[j+1]] for j in (1, 2)])[0][0]             # nu_3(t f) = x_3 nu_3(f) + const nu_2(f)
    H.add(99, [UNIT]+[ZERO]*8, ZERO, ZERO); H.add(2, n2, 2*k2, k2); H.add(3, n3, x3, k3); H.add(4, n4, xi+(th-1)*k4, k4); H.add(5, n5, xi, ZERO)
    U, _ = kernel(side+' U4 after 5', [n4, n5], 4); v = [J_(f, k6) for f in U]+[T_(f, x6) for f in U]
    n6 = killer(side+' nu6', v[:3], 5, [n5]); E6 = apply(n6, v[3]); H.add(5, n6, x6, k6)
    (u,), _ = kernel(side+' U4 after 6', [n4, n5, n6], 4); U, free = kernel(side+' U5 after 6', [n5, n6], 5); Ju = integ(u)
    d = largest(side+' left out 7', [Ju[k] for k in free]); H.nonzero['coordinate of Ju left out at stage 7'] = Ju[free[d]]
    n7 = killer(side+' nu7', [integ(f) for f in U]+[T_(f, x7) for i, f in enumerate(U) if i != d], 6); H.add(6, n7, x7, ZERO)
    U, _ = kernel(side+' U5 after 7', [n5, n6, n7], 5); n8 = killer(side+' nu8', [J_(f, k8) for f in U]+[T_(f, x8) for f in U], 6, [n7]); H.add(6, n8, x8, k8)
    return H, E6


def right_end(p):
    """ten stages, p = (xi, th, k3, k4, k6, h6, h7, k8, h8, h9, k10, h10) in the variable s = 1-t.  Returns the half, E6, E9, E10 and g1, g2 (basis of V6), p, r with Jp + s r + q = 0"""
    H, E6 = end8('R', *p[:9]); h9, k10, h10 = p[9:]; n7, n8 = H.nu[6:8]
    (u,), _ = kernel('R U5 after 8', H.nu[4:8], 5); U, free = kernel('R U6 after 8', [n7, n8], 6); Ju = integ(u)
    d = largest('R left out 9', [Ju[k] for k in free]); H.nonzero['coordinate of Ju left out at stage 9'] = Ju[free[d]]
    v = [integ(f) for f in U]+[T_(f, h9) for i, f in enumerate(U) if i != d]; n9 = killer('R nu9', v[:6], 7); E9 = apply(n9, v[6]); H.add(7, n9, h9, ZERO)
    U, _ = kernel('R U6 after 9', [n7, n8, n9], 6); v = [J_(f, k10) for f in U]+[T_(f, h10) for f in U]; n10 = killer('R nu10', v[:5], 7, [n9]); E10 = apply(n10, v[5]); H.add(7, n10, h10, k10)
    V6, _ = kernel('R V6', H.nu[6:10], 6); six = [pad(f, 7) for g in V6 for f in (integ(g), up(g), g)]             # J g1, s g1, g1, J g2, s g2, g2: rank 5
    if 'R relation' not in CHOICE:
        best = None
        for o in (0, 1, 3, 4):                                                # the coefficient that is set to 1
            M = [[x[k] for k in range(1, 8)] for i, x in enumerate(six) if i != o]; CHOICE.pop('try', None); q = choose('try', M); d_ = abs(float(determinant([[r[k] for k in q] for r in M])))
            if best is None or d_ > best[0]: best = (d_, o, q)
        CHOICE['R relation'] = best[1:]
    o, q = CHOICE['R relation']; rest = [i for i in range(6) if i != o]; S = solve([[six[i][k+1] for i in rest] for k in q], [[-six[o][k+1]] for k in q]); co = [None]*6; co[o] = UNIT
    for i, s in zip(rest, S): co[i] = s[0]
    H.nonzero['independence of p, r'] = co[0]*co[4]-co[1]*co[3]
    return H, [E6, E9, E10], V6, comb([co[0], co[3]], V6), comb([co[1], co[4]], V6)


# ---------------------------------------------------------------- live stages 9 to 14 of the left half
def orth_poly():
    """K = polynomial of degree 8 with K(0) = 0 and int K(t) (1-t)^j dt = 0, j = 1..7 (exact)"""
    M = [[MOMENT[i, j] for i in range(1, 8)]+[-MOMENT[8, j]] for j in range(1, 8)]
    for c in range(7):
        k = next(i for i in range(c, 7) if M[i][c]); M[c], M[k] = M[k], M[c]; M[c] = [x/M[c][c] for x in M[c]]
        M = [r if i == c else [x-r[c]*y for x, y in zip(r, M[c])] for i, r in enumerate(M)]
    K = [Fr(0)]+[r[7] for r in M]+[Fr(1)]; assert all(sum(a*MOMENT[i, j] for i, a in enumerate(K)) == 0 for j in range(1, 8)); return [num(x) for x in K]
KPOL = orth_poly()


def left_live(c, k14, x14, y1):
    """c = (c_9, .., c_13).  Returns a dictionary; 'eq' = the six equations of this part"""
    D = dict(c=c); nz = D['nonzero'] = {}; A, Bq = [], []
    for i in range(4):
        w = c[i]*c[i]; s = 2/c[i]
        for j in range(4):
            if j != i: e = c[i]-c[j]; w = w*e*e; s = s+2/e
        A.append(1/w); Bq.append(-(s/w))
    S = solve([[q[i] for i in (1, 2, 3)] for q in (A, Bq, [b*x for b, x in zip(Bq, c)])], [[-A[0]], [-Bq[0]], [-Bq[0]*c[0]]]); t = [UNIT]+[s[0] for s in S]
    d = [c[i]-c[4] for i in range(4)]; e1 = total(a*u/z for a, u, z in zip(A, t, d)); w = c[4]*c[4]
    for z in d: w = w*z*z
    B12 = Bq+[ZERO]; B13 = [b/z-a/(z*z) for a, b, z in zip(A, Bq, d)]+[1/w]; t.append(-total(b*u for b, u in zip(B13, t))*w)
    pw = [power(x, 8) for x in c]; mom = lambda b: [ZERO]+[total(b[i]*pw[i][j] for i in range(5)) for j in range(1, 9)]
    n12, n13 = mom(B12), mom(B13); nz['B_12 (z of stage 12)'] = Bq[3]; nz['B13_13 (z of stage 13)'] = B13[4]; nz['t_10'] = t[1]
    N = [UNIT]
    for x in c: N = T_(N, x)
    g1 = up(N); g2 = up(g1); g3 = [ZERO]*6                                       # g3 of degree <= 5: g3(0) = 0, g3(c_i) = t_i
    for i in range(5):
        L = [UNIT]; q = c[i]
        for j in range(5):
            if j != i: L = T_(L, c[j]); q = q*(c[i]-c[j])
        g3 = comb([UNIT, t[i]/q], [g3, up(L)])
    G = [g1, g2, g3]; v = [pad(KPOL, 8)]+[pad(J_(g, k14), 8) for g in G]+[pad(T_(g, x14), 8) for g in G]
    if 'mid' not in CHOICE: CHOICE['mid'] = choose_rows(v, [n12, n13])
    use = CHOICE['mid']; n14 = killer('L nu14', [v[i] for i in use], 8, [n12, n13]); mid = [apply(n14, v[i]) for i in range(7) if i not in use]
    val = [apply(n14, g) for g in G]; p = largest('L pivot of nu14', val); nz['nu_14 on U(7)'] = val[p]; U = [pad(comb([UNIT, -(val[i]/val[p])], [G[i], G[p]]), 7) for i in range(3) if i != p]
    nz['nu_14 on the polynomial t prod(t-c_i) (U(6) = 0)'] = val[0]
    five = [pad(f, 8) for f in (U[0], U[1], integ(U[0]), integ(U[1]), KPOL)]; q = choose('L U8', [f[1:] for f in five]); tu = [pad(up(u), 8) for u in U]
    S = solve([[f[k+1] for f in five] for k in q], [[f[k+1] for f in tu] for k in q]); a = [[S[j][i] for j in range(2)] for i in range(2)]        # t u_i = sum_j a_ij u_j + ..
    tr = a[0][0]+a[1][1]; y2 = tr-y1; eig = y1*y1-tr*y1+a[0][0]*a[1][1]-a[0][1]*a[1][0]; nz['a_21'] = a[1][0]; nz['y_1 - y_2'] = y1-y2
    D.update(t=t, A4=A, n12=n12, n13=n13, n14=n14, B12=B12, B13=B13, k12=-(A[3]/Bq[3]), k14=k14, x14=x14, U=U, y=[y1, y2], v=[comb([a[1][0], y-a[0][0]], U) for y in (y1, y2)],
             eq=[e1, apply(n12, KPOL), apply(n13, KPOL)]+mid+[eig], relation=[total([S[j][i]*five[j][k] for j in range(5)]+[-tu[i][k]]) for i in range(2) for k in range(1, 9)])
    # row of stage 14 on the live stages 9..14: m' = combination of the rows of order 7 with the functional -nu_14((t-x) f)
    t10, t11 = t[1], t[2]; rows = [[-t10, UNIT, ZERO, ZERO, ZERO], [-t11, ZERO, UNIT, ZERO, ZERO], B12, B13]; fun = [mom(r) for r in rows]
    q = choose('L row 14', [f[1:8] for f in fun]); S = solve([[f[k+1] for f in fun] for k in q], [[x14*n14[k+1]-n14[k+2]] for k in q]); ga = [s[0] for s in S]
    mp = [total(g*r[i] for g, r in zip(ga, rows)) for i in range(5)]; mp1 = -n14[1]-total(mp)      # entry at stage 1: row sum of m' = -nu_14(t)
    m = [a_/(x-x14) for a_, x in zip(mp, c)]; m1 = -(mp1/x14); z = total(m)+m1; nz['z of stage 14'] = z; D['r14'] = [-m1]+[-x for x in m]+[z]
    D['live rows'] = [[-total(b)]+list(b)+[ZERO] for b in (B12, B13)]+[D['r14']]                   # on the stages 1, 9, .., 14
    D['t live'] = [ZERO]+t+[-(total(a_*b for a_, b in zip(D['r14'][1:6], t))/z)]
    y = [ZERO, ZERO, ZERO, UNIT]; y.append(-(Bq[2]/Bq[3])); y.append(-(total(B13[i]*y[i+1] for i in range(4))/B13[4])); y.append(-(total(D['r14'][i]*y[i] for i in range(6))/z)); D['y live'] = y
    return D


def choose_rows(v, older):
    """5 of the 7 polynomials that are independent and on which a functional modulo `older` is determined (floating point choice)"""
    import itertools; best = None
    M = [[float(num(o[k])) for k in range(1, 9)] for o in older]; F = [[float(x) for x in f[1:9]] for f in v]; nr = lambda r: [x/max(map(abs, r)) for x in r]
    for use in itertools.combinations(range(7), 5):
        T = [nr(F[i]) for i in use]; q = 1.0; left = list(range(8))
        for s in range(5):
            i, j = max(((i, j) for i in range(s, 5) for j in left), key=lambda e: abs(T[e[0]][e[1]])); q = min(q, abs(T[i][j])); left.remove(j)
            T[s], T[i] = T[i], T[s]
            if q < 1e-12: break
            for k in range(s+1, 5): f = T[k][j]/T[s][j]; T[k] = [x-f*y for x, y in zip(T[k], T[s])]
        if best is None or q > best[0]: best = (q, use)
    return best[1]


# ---------------------------------------------------------------- rows r_s and the matrix A of a half (CHECK.md, Lemma A)
def span_row(H, s, target, at1, available):
    """row of order ORDER(s)-1 with the given values on t, t^2, .. and the value at1 on 1"""
    j = H.order[s]; co = [at1]; M = [[H.nu[i][q] for q in range(1, j)] for i in available]
    if available: q = choose('%s row %d' % (H.side, s+1), M); co += [x[0] for x in solve([[r[k] for r in M] for k in q], [[target[k]] for k in q])]
    return [total(a*H.r[i][l] for a, i in zip(co, [0]+available) if l <= i) for l in range(s)]


def build_row(H, s, matrix, mp=None):
    """appends r_s = (-m, z) and the row of A; mp: m' if it is known explicitly"""
    nu, x, k, j = H.nu[s], H.x[s], H.k[s], H.order[s]; av = [i for i in range(1, s) if H.order[i] >= j-1]
    if mp is None: mp = span_row(H, s, [x*nu[q]-nu[q+1] for q in range(1, j)], -nu[1], av)
    m = [ZERO if a.is0() else a/(H.x[l]-x) for l, a in enumerate(mp)]; z = total(m); H.nonzero['z of stage %d' % (s+1)] = z; H.r.append([-a for a in m]+[z])
    if matrix:
        g = span_row(H, s, [nu[q+1]*Fr(1, q+1)-k*nu[q] for q in range(1, j)], nu[1], av); zi = z.inv()
        H.A.append([(g[l]+total(m[i]*H.A[i][l] for i in range(l, s))-k*m[l])*zi for l in range(s)]+[k])


def rows(H, matrix=False, upto=None):
    H.r, H.A = [[UNIT]], [[ZERO]]
    for s in range(1, upto or len(H.nu)): build_row(H, s, matrix)


def finish_right(H, L):
    """stages 11, 12 of the right half: functionals B(v_i, .), explicit, nodes 1 - y_i"""
    for v, y in zip(L['v'], L['y']): H.add(8, [ZERO]+[B(v, [ZERO]*k+[UNIT]) for k in range(1, 9)], 1-y, ZERO)


# ---------------------------------------------------------------- join
TOP = [0, 6, 7, 8, 9, 10, 11]                                                  # rows of order >= 6 of the right half
def join(L, R):
    """rho, eta, b on the stages W = (1, 9, .., 14) of the left half, t and y at the right stages"""
    cW = [ZERO]+L['c']+[L['x14']]; M = [R.nu[s][:7] for s in TOP]; G = solve(M, [[UNIT if i == j else ZERO for j in range(7)] for i in range(7)])        # column k: g_k in P_6
    f = [[total(R.r[s][i]*G[q][k] for k, s in enumerate(TOP) if i <= s) for q in range(7)] for i in range(12)]; y = [1-h for h in R.x]
    mo = [[B([ZERO]*k+[UNIT], fi) for k in range(8)] for fi in f]                # int t^k f_i(1-t) dt
    pw = [power(x, 6) for x in cW]; V = [[pw[j][k] for j in range(7)] for k in range(7)]
    S = solve(V, [[mo[i][k+1]-y[i]*mo[i][k] for i in range(12)]+[Fr(1, k+1)-total(mo[i][k] for i in range(12))] for k in range(7)])
    rho = [[S[j][i]/(cW[j]-y[i]) for j in range(7)] for i in range(12)]; eta = [mo[i][0]-total(rho[i]) for i in range(12)]; b = [S[j][12]+total(rho[i][j] for i in range(12)) for j in range(7)]
    ext = lambda v: [-total(a*x for a, x in zip(r, v)) for r in rho]
    return dict(cW=cW, V=V, pw=pw, f=f, y=y, rho=rho, eta=eta, b=b, tR=ext(L['t live']), yR=ext(L['y live']))


def tree_equations(L, S):
    """(T): sum b t^2, sum b c t^2, sum b t y"""
    w = [a/e for a, e in zip(S['tR'], S['eta'])]; tl, yl = L['t live'], L['y live']
    return [total(b*a*a for b, a in zip(S['b'], tl))+total(u*a for u, a in zip(w, S['tR'])),
            total(b*c*a*a for b, c, a in zip(S['b'], S['cW'], tl))+total(u*y*a for u, y, a in zip(w, S['y'], S['tR'])),
            total(b*a*e for b, a, e in zip(S['b'], tl, yl))+total(u*a for u, a in zip(w, S['yR']))]


def live_system(z, full=False):
    """20 numbers: c_9..c_13, k_14, x_14, y_1 | xi, th, k3, k4, k6, h6, h7, k8, h8, h9, k10, h10.   18 equations"""
    L = left_live(z[:5], z[5], z[6], z[7]); R, E, V6, p, r = right_end(z[8:]); Ju = [integ(u) for u in L['U']]; JJu = [integ(u) for u in Ju]
    J6 = [B(f, g) for f in Ju for g in V6]+[B(f, r) for f in JJu]; finish_right(R, L); rows(R, full); S = join(L, R); eq = L['eq']+E+J6+tree_equations(L, S)
    if full: S['consequence'] = [B(f, g) for f in JJu for g in (V6+[p])]
    return (eq, L, R, S) if full else eq


# ---------------------------------------------------------------- stages 2 to 8 of the left half
def zero_weight_system(p, live, full=False):
    """p = (xi, th, k3, k4, k6, x6, x7, k8, x8, k10, k11); live = (c_9, c_10, c_11, t_10, t_11).  8 equations: E6, three of stage 10, two of stage 11, (M)"""
    H, E6 = end8('L', *p[:9]); k10, k11 = p[9:]; c9, c10, c11, t10, t11 = live; d9, d10 = [[ZERO]+power(x, 6)[1:] for x in (c9, c10)]; n7, n8 = H.nu[6:8]
    U, _ = kernel('L U6 after 9', [n7, n8, d9], 6); e10 = [value(integ(f), c10)-t10*value(integ(f), c9)-k10*value(f, c10) for f in U]
    U, _ = kernel('L U6 after 10', [n7, n8, d9, d10], 6); e11 = [value(integ(f), c11)-t11*value(integ(f), c9)-k11*value(f, c11) for f in U]
    rows(H, False, 8); m = [ZERO, UNIT]                                        # spans the columns killed by r_1, r_3, .., r_8
    for s in range(2, 8): m.append(-(total(H.r[s][l]*m[l] for l in range(s))/H.r[s][s]))
    M = [total(H.r[s][l]*m[l]*m[l] for l in range(s+1)) for s in (6, 7)]; eq = [E6]+e10+e11+M
    return (eq, H) if full else eq


def complete_left(H, L, k10, k11):
    """stages 9 to 14 with the explicit rows r_9, .., r_14 and the matrix of the left half"""
    c = L['c']; t = L['t']; (u,), _ = kernel('L U5 after 8', H.nu[4:8], 5); H.nonzero['u_5 at c_9'] = value(u, c[0]); k9 = value(integ(u), c[0])/value(u, c[0])
    pw = [power(x, 8) for x in c]; d = lambda i: [ZERO]+pw[i][1:]; O = ZERO
    H.add(6, d(0), c[0], k9); H.add(7, comb([UNIT, -t[1]], [d(1), d(0)]), c[1], k10); H.add(7, comb([UNIT, -t[2]], [d(2), d(0)]), c[2], k11)
    H.add(8, L['n12'], c[3], L['k12']); H.add(8, L['n13'], c[4], O); H.add(8, L['n14'], L['x14'], L['k14'])
    R5 = [[-t[1], UNIT, O, O, O], [-t[2], O, UNIT, O, O], L['B12'], L['B13']]; want = [[-UNIT, UNIT]]+[[-total(b)]+[x for x in b] for b in R5]+[L['r14']]
    H.r, H.A = [[UNIT]], [[O]]
    for s in range(1, 14):
        if s < 8: build_row(H, s, True); continue
        w = want[s-8][:s-6]; full = [w[0]]+[O]*7+w[1:]; assert len(full) == s+1  # r_s on the stages 1..s
        build_row(H, s, True, [-(a*(H.x[l]-H.x[s])) if not a.is0() else O for l, a in enumerate(full[:s])])
