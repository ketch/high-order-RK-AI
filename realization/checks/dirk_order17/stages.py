"""Stages, join and equations of CHECK.md, Sections 3 to 7, for numbers of type Num (intervals, with or without gradients).
Copied from ../dirk_order16/stages.py: choose() to right_end() and the rows (span_row, build_row with a new option for equal nodes).  New: the live stages 9 to 14, the
stages 11' to 15' of the right half, the join and the tree equations.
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


# ---------------------------------------------------------------- live stages 9 to 14 of the left half (CHECK.md, Section 4)
def legendre_type():
    """f* = polynomial of degree 9 with f*(0) = 0, leading coefficient 1 and int f*(t) (1-t)^j dt = 0, j = 0..7 (exact)"""
    M = [[MOMENT[i, j] for i in range(1, 9)]+[-MOMENT[9, j]] for j in range(8)]
    for c in range(8):
        k = next(i for i in range(c, 8) if M[i][c]); M[c], M[k] = M[k], M[c]; M[c] = [x/M[c][c] for x in M[c]]
        M = [r if i == c else [x-r[c]*y for x, y in zip(r, M[c])] for i, r in enumerate(M)]
    f = [Fr(0)]+[r[8] for r in M]+[Fr(1)]; assert all(sum(a*MOMENT[i, j] for i, a in enumerate(f)) == 0 for j in range(8)); return [num(x) for x in f]
FSTAR = legendre_type()


def left_live(c, a, a1, be, ga, c14, c15, c16):
    """c = (c_9, .., c_13).  Returns a dictionary; 'eq' = e and the seven numbers B(R, s^j)"""
    D = dict(c=c, x14=c14, a=a, a1=a1, c15=c15, c16=c16); nz = D['nonzero'] = {}; p4 = [ZERO, UNIT]
    for x in c[:4]: p4 = T_(p4, x)
    p5 = T_(p4, c[4]); p6 = T_(p5, c14); p7 = T_(p6, c15); p8 = T_(p7, c16); F = integ(p5); JF = integ(F); G = T_(F, a); JG = integ(G); JJF = integ(JF)
    t = [value(F, x) for x in c]; y = [value(JF, x) for x in c]; A, Bq = [], []
    for i in range(4):                                                        # residue weights
        w = c[i]*c[i]; s = 2/c[i]
        for j in range(4):
            if j != i: d = c[i]-c[j]; w = w*d*d; s = s+2/d
        A.append(1/w); Bq.append(-(s/w))
    e = total(x*u for x, u in zip(A, t)); R = comb([UNIT, -be, -ga], [T_(G, a1), JG, JJF])
    M = [[v[i] for i in range(3)] for v in (t, [x*u for x, u in zip(c, t)], y)]  # regular: t, ct, y are independent on the stages 9, 10, 11
    S = solve(M, [[-t[4]], [-(c[4]*t[4])], [-y[4]]]); B12 = Bq+[ZERO]; B13 = [s[0] for s in S]+[ZERO, UNIT]; nz['t_9'] = t[0]; nz['B_12'] = Bq[3]
    pw = [power(x, 8) for x in c]; mom = lambda b: [ZERO]+[total(b[i]*pw[i][j] for i in range(5)) for j in range(1, 9)]; n12, n13 = mom(B12), mom(B13)
    nz['p_4(c_13)'] = value(p4, c[4]); k13 = apply(n13, integ(p4))/nz['p_4(c_13)']
    five = [F, up(F), JF, p6, up(p6)]; n14 = killer('L nu14', five, 8, [n12, n13]); nz['nu_14(p_5)'] = apply(n14, p5)
    # row of stage 14 on the live stages: m' = combination of r_10, .., r_13 (and r_1) with the functional -nu_14((t-c_14) f)
    u10, u11 = t[1]/t[0], t[2]/t[0]; rows5 = [[-u10, UNIT, ZERO, ZERO, ZERO], [-u11, ZERO, UNIT, ZERO, ZERO], B12, B13]; fun = [mom(r) for r in rows5]
    q = choose('L row 14', [f[1:8] for f in fun]); S = solve([[f[k+1] for f in fun] for k in q], [[c14*n14[k+1]-n14[k+2]] for k in q]); co = [s[0] for s in S]
    mp = [total(g*r[i] for g, r in zip(co, rows5)) for i in range(5)]; mp1 = -n14[1]-total(mp); m = [x/(u-c14) for x, u in zip(mp, c)]; m1 = -(mp1/c14); z = total(m)+m1
    D.update(F=F, JF=JF, G=G, JG=JG, JJF=JJF, p6=p6, p7=p7, p8=p8, R=R, t=t, y=y, A4=A, B12=B12, B13=B13, n12=n12, n13=n13, n14=n14, k12=-(A[3]/Bq[3]), k13=k13, u10=u10, u11=u11,
             r14=[-m1]+[-x for x in m]+[z], eq=[e]+[B(R, [ZERO]*j+[UNIT]) for j in range(1, 8)])
    D['t live'] = [ZERO]+t+[value(F, c14)]; D['y live'] = [ZERO]+y+[value(JF, c14)]; return D


# ---------------------------------------------------------------- rows r_s and the matrix A of a half (CHECK.md, Lemma A)
def span_row(H, s, target, at1, available):
    """row of order ORDER(s)-1 with the given values on t, t^2, .. and the value at1 on 1"""
    j = H.order[s]; co = [at1]; M = [[H.nu[i][q] for q in range(1, j)] for i in available]
    if available: q = choose('%s row %d' % (H.side, s+1), M); co += [x[0] for x in solve([[r[k] for r in M] for k in q], [[target[k]] for k in q])]
    return [total(a*H.r[i][l] for a, i in zip(co, [0]+available) if l <= i) for l in range(s)]


def build_row(H, s, matrix, mp=None, equal={}):
    """appends r_s = (-m, z) and the row of A; mp: m' if it is known explicitly; equal = {l: value of m_l} for an old stage l with the same node, where m'_l must be exactly 0"""
    nu, x, k, j = H.nu[s], H.x[s], H.k[s], H.order[s]; av = [i for i in range(1, s) if H.order[i] >= j-1]
    if mp is None: mp = span_row(H, s, [x*nu[q]-nu[q+1] for q in range(1, j)], -nu[1], av)
    m = [ZERO if a.is0() else a/(H.x[l]-x) for l, a in enumerate(mp)]
    for l, v in equal.items(): assert mp[l].is0(); m[l] = v
    z = total(m); H.nonzero['z of stage %d' % (s+1)] = z; H.r.append([-a for a in m]+[z])
    if matrix:
        g = span_row(H, s, [nu[q+1]*Fr(1, q+1)-k*nu[q] for q in range(1, j)], nu[1], av); zi = z.inv()
        H.A.append([(g[l]+total(m[i]*H.A[i][l] for i in range(l, s))-k*m[l])*zi for l in range(s)]+[k])


def rows(H, matrix=False, upto=None):
    H.r, H.A = [[UNIT]], [[ZERO]]
    for s in range(1, upto or len(H.nu)): build_row(H, s, matrix)


def finish_right(H, L):
    """stages 11' to 15': explicit, functionals B(G,.), B(JF,.), B(F,.), B(p_7,.), B(p_6,.)"""
    for f, j, node in ((L['G'], 8, L['a1']), (L['JF'], 8, L['a']), (L['F'], 9, L['a']), (L['p7'], 8, L['c16']), (L['p6'], 9, L['c15'])):
        H.add(j, [ZERO]+[B(f, [ZERO]*k+[UNIT]) for k in range(1, j+1)], 1-node, ZERO)


def right_rows(H, mix, matrix):
    """m' of stage 13' is r_11' - nu_13'(s) r_1' (CHECK.md, Section 5), so its entry at stage 12', which has the same node, is exactly 0; the entry of m there is the number mix"""
    H.r, H.A = [[UNIT]], [[ZERO]]
    for s in range(1, 15):
        if s == 12: mp = H.r[10]+[ZERO]; mp[0] = mp[0]-H.nu[12][1]; build_row(H, s, matrix, mp, {11: mix})
        else: build_row(H, s, matrix)


# ---------------------------------------------------------------- join (CHECK.md, Section 6)
TOP = [0, 8, 9, 10, 11, 12, 13, 14]; NR = 15                                   # rows of order >= 7 of the right half
def join(L, R):
    """rho, eta, b on the stages W = (1, 9, .., 14) of the left half, t and y at the right stages"""
    cW = [ZERO]+L['c']+[L['x14']]; M = [R.nu[s][:8] for s in TOP]; G = solve(M, [[UNIT if i == j else ZERO for j in range(8)] for i in range(8)])        # column k: g_k in P_7
    f = [[total(R.r[s][i]*G[q][k] for k, s in enumerate(TOP) if i <= s) for q in range(8)] for i in range(NR)]; y = [1-h for h in R.x]
    mo = [[B([ZERO]*k+[UNIT], fi) for k in range(8)] for fi in f]                # int t^k f_i(1-t) dt
    pw = [power(x, 6) for x in cW]; V = [[pw[j][k] for j in range(7)] for k in range(7)]
    S = solve(V, [[mo[i][k+1]-y[i]*mo[i][k] for i in range(NR)]+[Fr(1, k+1)-total(mo[i][k] for i in range(NR))] for k in range(7)])
    rho = [[S[j][i]/(cW[j]-y[i]) for j in range(7)] for i in range(NR)]; eta = [mo[i][0]-total(rho[i]) for i in range(NR)]; b = [S[j][NR]+total(rho[i][j] for i in range(NR)) for j in range(7)]
    ext = lambda v: [-total(a*x for a, x in zip(r, v)) for r in rho]
    return dict(cW=cW, V=V, pw=pw, f=f, y=y, rho=rho, eta=eta, b=b, tR=ext(L['t live']), yR=ext(L['y live']))


def tree_numbers(L, S):
    """E_j = sum b t x for the column x = (e_j, -rho e_j), j = 9..14; H = sum b y^2"""
    w = [a/e for a, e in zip(S['tR'], S['eta'])]
    return ([S['b'][j]*L['t live'][j]-total(w[i]*S['rho'][i][j] for i in range(NR)) for j in range(1, 7)], total(b*v*v for b, v in zip(S['b'], L['y live']))+total(v*v/e for v, e in zip(S['yR'], S['eta'])))


ZN = "c9 c10 c11 c12 c13 a a' beta gamma c14 c15 c16 xi' th' k3' k4' k6' h6' h7' k8' h8' h9' k10' h10' mix".split()
EN = ['e']+['B(R,s^%d)' % j for j in range(1, 8)]+["E6'", "E9'", "E10'", 'B(JG,g1)', 'B(JG,g2)', 'B(JJF,g1)', 'B(JJF,g2)', 'B(JJG,r)', 'B(JJJF,r)', 'B(p8,v1)', 'B(p8,v2)']+['E_j (%d)' % i for i in range(1, 6)]+['H']
def live_system(z, full=False):
    """25 numbers ZN, 25 equations EN"""
    L = left_live(z[:5], *z[5:12]); R, E, V6, p, r = right_end(z[12:24]); JG, JJF = L['JG'], L['JJF']
    six = [B(f, g) for f in (JG, JJF) for g in V6]+[B(integ(f), r) for f in (JG, JJF)]; fun = [[ZERO]+[B(f, [ZERO]*k+[UNIT]) for k in range(1, 8)] for f in (JG, JJF, L['G'], L['JF'], L['F'])]
    V2, _ = kernel('R V2', fun, 7); two = [B(L['p8'], v) for v in V2]; finish_right(R, L); right_rows(R, z[24], full); S = join(L, R); Ej, Hh = tree_numbers(L, S)
    fs = [value(FSTAR, x) for x in S['cW'][1:]]; o = largest('omitted E_j', fs); L['nonzero']['f*(c_j), j = %d (the omitted E_j)' % (o+9)] = fs[o]
    eq = L['eq']+E+six+two+[v for i, v in enumerate(Ej) if i != o]+[Hh]
    if full:
        S['consequence'] = {'omitted E_j': [Ej[o]], 'V7 orthogonal to JG, JJF': [B(f, h) for f in (JG, JJF) for g in V6 for h in (integ(g), up(g))],
            'V7 orthogonal to (t-a\')G, (t-a)JF': [B(f, h) for f in (T_(L['G'], L['a1']), T_(L['JF'], L['a'])) for g in V6 for h in (g, integ(g), up(g))], 'J p_7, J p_6 orthogonal to V2': [B(integ(f), v) for f in (L['p7'], L['p6']) for v in V2],
            'nu_12 on tF, JF': [apply(L['n12'], up(L['F'])), apply(L['n12'], L['JF'])], 'sum E_j f*(c_j)': [total(u*v for u, v in zip(Ej, fs))]}
    return (eq, L, R, S) if full else eq


# ---------------------------------------------------------------- stages 2 to 8 of the left half
def zero_weight_system(p, live, full=False):
    """p = (xi, th, k3, k4, k6, x6, x7, k8, x8, k10, k11); live = (c_9, c_10, c_11, t_10/t_9, t_11/t_9).  8 equations: E6, three of stage 10, two of stage 11, (M)"""
    H, E6 = end8('L', *p[:9]); k10, k11 = p[9:]; c9, c10, c11, t10, t11 = live; d9, d10 = [[ZERO]+power(x, 6)[1:] for x in (c9, c10)]; n7, n8 = H.nu[6:8]
    U, _ = kernel('L U6 after 9', [n7, n8, d9], 6); e10 = [value(integ(f), c10)-t10*value(integ(f), c9)-k10*value(f, c10) for f in U]
    U, _ = kernel('L U6 after 10', [n7, n8, d9, d10], 6); e11 = [value(integ(f), c11)-t11*value(integ(f), c9)-k11*value(f, c11) for f in U]
    rows(H, False, 8); m = [ZERO, UNIT]                                        # spans the columns killed by r_1, r_3, .., r_8
    for s in range(2, 8): m.append(-(total(H.r[s][l]*m[l] for l in range(s))/H.r[s][s]))
    M = [total(H.r[s][l]*m[l]*m[l] for l in range(s+1)) for s in (6, 7)]; eq = [E6]+e10+e11+M
    return (eq, H) if full else eq


def complete_left(H, L, k10, k11):
    """stages 9 to 14 with the explicit rows r_9, .., r_14 and the matrix of the left half"""
    c = L['c']; t = [UNIT, L['u10'], L['u11']]; (u,), _ = kernel('L U5 after 8', H.nu[4:8], 5); H.nonzero['u_5 at c_9'] = value(u, c[0]); k9 = value(integ(u), c[0])/value(u, c[0])
    pw = [power(x, 8) for x in c]; d = lambda i: [ZERO]+pw[i][1:]; O = ZERO
    H.add(6, d(0), c[0], k9); H.add(7, comb([UNIT, -t[1]], [d(1), d(0)]), c[1], k10); H.add(7, comb([UNIT, -t[2]], [d(2), d(0)]), c[2], k11)
    H.add(8, L['n12'], c[3], L['k12']); H.add(8, L['n13'], c[4], L['k13']); H.add(8, L['n14'], L['x14'], O)
    R5 = [[-t[1], UNIT, O, O, O], [-t[2], O, UNIT, O, O], L['B12'], L['B13']]; want = [[-UNIT, UNIT]]+[[-total(b)]+[x for x in b] for b in R5]+[L['r14']]
    H.r, H.A = [[UNIT]], [[O]]
    for s in range(1, 14):
        if s < 8: build_row(H, s, True); continue
        w = want[s-8][:s-6]; full = [w[0]]+[O]*7+w[1:]; assert len(full) == s+1  # r_s on the stages 1..s
        build_row(H, s, True, [-(a*(H.x[l]-H.x[s])) if not a.is0() else O for l, a in enumerate(full[:s])])
