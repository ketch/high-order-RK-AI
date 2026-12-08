"""The two halves and the join for lower triangular A (CHECK.md, Sections 2 to 4).  Works for balls (B) and balls with gradients (D).
All choices of pivots are made once, at the center, and kept in PICK; that a choice is legitimate is verified by solve() (regular matrix)."""
from fractions import Fraction as Fr
from math import factorial
from ball import *
z0, one = Q(0), Q(1)
def exact0(x): return all(g.m == 0 == g.r for g in ([x.v]+x.g if isinstance(x, D) else [x]))
# ---------- polynomials: coefficient lists (index = power) ----------
def mul(f, g):
    r = [z0]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): r[i+j] = r[i+j]+x*y
    return r
def J(f): return [z0]+[x*Fr(1, i+1) for i, x in enumerate(f)]
def lin(a, f, b, g):
    n = max(len(f), len(g)); f = f+[z0]*(n-len(f)); g = g+[z0]*(n-len(g)); return [a*x+b*y for x, y in zip(f, g)]
def T(f, x): return lin(one, [z0]+f, -x, f)                                 # (t-x) f
def JK(f, k): return lin(one, J(f), -k, f)                                  # (J-k) f
def mon(k): return [z0]*k+[one]
def ev(f, x):
    r = f[-1]
    for a in reversed(f[:-1]): r = r*x+a
    return r
def ap(nu, f):                                                             # functional (list of moments) on a polynomial
    assert len(f) <= len(nu), 'degree too high for this functional'
    return sum((n*a for n, a in zip(nu, f)), z0)
def powers(x, n):
    r = [one]
    for _ in range(n): r.append(r[-1]*x)
    return r
beta = lambda i, j: Fr(factorial(i)*factorial(j), factorial(i+j+1))          # int (1-t)^i t^j
def pair(g, f): return sum((a*b*beta(i, j) for i, a in enumerate(g) for j, b in enumerate(f)), z0)      # int g(1-t) f(t)
def pad(f, n): return f+[z0]*(n+1-len(f))
# K = t L, L = derivative of the shifted Legendre polynomial of degree 7
KP = [z0]+[Q((-1)**(7+k)*factorial(7+k)//(factorial(k)**2*factorial(7-k))*k) for k in range(1, 8)]
# ---------- choices ----------
PICK = {}
def cols(name, M):
    """independent columns (as many as rows) of M, by elimination with midpoints; stored"""
    if name not in PICK:
        M = [[Fr(val(x).m, ONE) for x in r] for r in M]; M = [[Fr(int(x*10**120), 10**120) if x else Fr(0) for x in r] for r in M]; out = []
        M = [list(r) for r in M]; left = list(range(len(M)))
        while left:
            def rel(i, j): s = max(abs(x) for x in M[i]); return abs(M[i][j])/s if s else 0
            i, j = max(((i, j) for i in left for j in range(len(M[0])) if j not in out), key=lambda p: rel(*p)); assert rel(i, j) > Fr(1, 10**25), name
            out.append(j); left.remove(i)
            for k in left:
                q = M[k][j]/M[i][j]; M[k] = [Fr(int((x-q*y)*10**120), 10**120) for x, y in zip(M[k], M[i])]
        PICK[name] = sorted(out)
    return PICK[name]
def kernel(name, F, n):
    """basis of {f in span(t..t^n): nu(f) = 0 for nu in F}"""
    M = [[nu[k] for k in range(1, n+1)] for nu in F]; p = cols(name, M); fr = [k for k in range(n) if k not in p]
    s = solve([[r[k] for k in p] for r in M], [[-r[k] for k in fr] for r in M]); out = []
    for a, k in enumerate(fr):
        f = [z0]*(n+1); f[k+1] = one
        for b, l in enumerate(p): f[l+1] = s[b][a]
        out.append(f)
    return out
def functional(name, kill, n, prev=None):
    """moments 0..n (moment 0 := 0) of the functional on span(t..t^n) that kills the polynomials in `kill`; if prev is given (it kills
    them too): the one with one more moment 0"""
    kill = [pad(f, n) for f in kill]; assert len(kill) == n-1-(prev is not None)
    if prev is not None:
        if name+'z' not in PICK: PICK[name+'z'] = max(range(1, n+1), key=lambda k: abs(val(prev[k]).m))
        zero = PICK[name+'z']
    else: zero = None
    cand = [k for k in range(1, n+1) if k != zero]; p = [cand[j] for j in cols(name, [[f[k] for k in cand] for f in kill])]
    u, = [k for k in cand if k not in p]
    s = solve([[f[k] for k in p] for f in kill], [[-f[u]] for f in kill]); nu = [z0]*(n+1); nu[u] = one
    for k, x in zip(p, s): nu[k] = x[0]
    return nu
ORD = [99, 2, 3, 4, 5, 5, 6, 6, 7, 7]                                        # orders of the rows r_1..r_10
def opening(xi, th, k3, k4, scale):
    """stages 1..5: functionals (moments), nodes, diagonal entries"""
    a = [None, scale]
    for j in range(1, 5): a.append(xi*a[j]/(Q(j+1)-th))
    n5 = [z0]+[a[j]*factorial(j) for j in range(1, 6)]
    n4 = [z0]+[a[j+1]*factorial(j) for j in range(1, 5)]
    n3 = [z0]+[n4[j+1]*Fr(1, j+1)-k4*n4[j] for j in range(1, 4)]
    n2 = [z0]+[n3[j+1]*Fr(1, j+1)-k3*n3[j] for j in range(1, 3)]
    s = solve([[n3[j], n2[j]] for j in (1, 2)], [[n3[j+1]] for j in (1, 2)]); k2 = n2[2]*Fr(1, 2)/n2[1]
    return [[one]+[z0]*7, n2, n3, n4, n5], [z0, 2*k2, s[0][0], xi+(th-1)*k4, xi], [z0, k2, k3, k4, z0]
def tail(side, nu, xs, ks, x9, k10, x10, info):
    """nu: functionals 1..8.  Adds stages 9, 10; returns two equations and U(6) = kernel of nu_7..nu_10 in span(t..t^6)"""
    u, = kernel(side+'U5', nu[4:8], 5); Ju = J(u); G = kernel(side+'U6a', nu[6:8], 6)
    free = [k+1 for k in range(6) if k not in PICK[side+'U6a']]                # the coordinates of Ju in the basis G are its coefficients there
    if side+'d' not in PICK: PICK[side+'d'] = max(range(4), key=lambda i: abs(val(Ju[free[i]]).m))
    d = PICK[side+'d']; info['coefficient of Ju (stage 9)'] = Ju[free[d]]; H = [g for i, g in enumerate(G) if i != d]
    V = [J(g) for g in G]+[T(g, x9) for g in H]; n9 = functional(side+'n9', V[:6], 7); E9 = ap(n9, V[6])
    info['nu_9 on U(5)'] = ap(n9, u)
    B = kernel(side+'U6b', nu[6:8]+[n9], 6); V = [JK(g, k10) for g in B]+[T(g, x10) for g in B]
    n10 = functional(side+'n10', V[:5], 7, n9); E10 = ap(n10, V[5])
    nu += [n9, n10]; xs += [x9, x10]; ks += [z0, k10]
    return [E9, E10], kernel(side+'U6', nu[6:10], 6)
def left(p, k3, k4):
    """p = (a, x7, x8, x9, k10, x10).  Stage 5 is an evaluation (theta = 0)."""
    a, x, y, x9, k10, x10 = p; info = {}; nu, xs, ks = opening(a, z0, k3, k4, a)
    U4 = kernel('LU4', [nu[3], nu[4]], 4); J1 = [J(f) for f in U4]; J2 = [J(f) for f in J1]
    s = solve([[ev(h, a), ev(g, x)] for g, h in zip(J1, J2)], [[ev(h, x)] for h in J2]); s7, k6 = s[0][0], s[1][0]
    pa, px, py = powers(a, 6), powers(x, 6), powers(y, 6)
    nu.append([z0]+[(px[j+1]-s7*pa[j+1])*Fr(1, j+1) for j in range(1, 6)])      # J_x - s7 J_a
    nu.append([z0]+[px[j]-s7*pa[j] for j in range(1, 7)]); xs += [x-k6, x]; ks += [k6, z0]
    B = kernel('LU5a', nu[4:7], 5); s = solve([[ev(J(f), a), ev(f, y)] for f in B], [[ev(J(f), y)] for f in B]); s8, k8 = s[0][0], s[1][0]
    nu.append([z0]+[py[j]-s8*pa[j] for j in range(1, 7)]); xs.append(y); ks.append(k8); info.update(s7=s7, s8=s8)
    E, U = tail('L', nu, xs, ks, x9, k10, x10, info); return dict(nu=nu, x=xs, k=ks, U=U, info=info), E
def right(p):
    """p = (xi, th, k3, k4, k6, x6, x7, k8, x8, x9, k10, x10), all in the reflected variable"""
    xi, th, k3, k4, k6, x6, x7, k8, x8, x9, k10, x10 = p; info = {}; nu, xs, ks = opening(xi, th, k3, k4, one)
    B = kernel('RU4', [nu[3], nu[4]], 4); V = [JK(f, k6) for f in B]+[T(f, x6) for f in B]
    n6 = functional('Rn6', V[:3], 5, nu[4]); E6 = ap(n6, V[3]); nu.append(n6)
    u, = kernel('RU4b', [nu[3], nu[4], n6], 4); Ju = J(u); G = kernel('RU5a', [nu[4], n6], 5)
    free = [k+1 for k in range(5) if k not in PICK['RU5a']]
    if 'Re' not in PICK: PICK['Re'] = max(range(3), key=lambda i: abs(val(Ju[free[i]]).m))
    d = PICK['Re']; info['coefficient of Ju (stage 7)'] = Ju[free[d]]
    n7 = functional('Rn7', [J(g) for g in G]+[T(g, x7) for i, g in enumerate(G) if i != d], 6); nu.append(n7)
    B = kernel('RU5b', [nu[4], n6, n7], 5); nu.append(functional('Rn8', [JK(g, k8) for g in B]+[T(g, x8) for g in B], 6, n7))
    xs += [x6, x7, x8]; ks += [k6, z0, k8]
    E, U = tail('R', nu, xs, ks, x9, k10, x10, info); return dict(nu=nu, x=xs, k=ks, U=U, info=info), [E6]+E
def pairings(L, R):
    """X, Y, Z: the 12 numbers B(v,u), B(v,Ju), B(v,tu)"""
    return [pair(v, w(u)) for w in (lambda u: u, J, lambda u: [z0]+u) for v in R['U'] for u in L['U']]
# ---------- rows r_s of a half with entry 1 in every stage (UPPER, Lemma 2') ----------
def rows(side, H, matrix=False):
    nu, x, k = H['nu'], H['x'], H['k']; r = [[one]]; A = [[z0]]; H['z'] = []
    for s in range(1, 10):
        j = ORD[s]; av = [i for i in range(1, s) if ORD[i] >= j-1]             # besides r_1
        def comb(sign_first, target):                                        # target: values on t^1..t^(j-1)
            c = [z0]*s; c[0] = sign_first
            if av:
                M = [[nu[i][q] for q in range(1, j)] for i in av]; p = cols('%sr%d' % (side, s), M)
                for i, v in zip(av, solve([[M[a][q] for a in range(len(av))] for q in p], [[target[q]] for q in p])): c[i] = v[0]
            return [sum((c[i]*r[i][l] for i in range(l, s) if i == 0 or i in av), z0) for l in range(s)]
        if side == 'L' and s in (4, 6, 7):                                   # explicit: -nu((t-x)f) = 0 for nu_5, sg (a-x) f(a) for nu_7, nu_8 (f in tP)
            co = z0 if s == 4 else H['info'][{6: 's7', 7: 's8'}[s]]*(x[4]-x[s])
            mp = [-nu[s][1]]+[z0]*(s-1)
            if s > 4: mp = [u+co*v if l in (0, 4) else u for l, (u, v) in enumerate(zip(mp, r[4]+[z0]*s))]; assert all(exact0(r[4][l]) for l in (1, 2, 3))
        else: mp = comb(-nu[s][1], [x[s]*nu[s][q]-nu[s][q+1] for q in range(1, j)])
        m = [z0 if exact0(a) else a/(x[l]-x[s]) for l, a in enumerate(mp)]; z = sum(m, z0); H['z'].append(z)
        if matrix:
            g = comb(nu[s][1], [nu[s][q+1]*Fr(1, q+1)-k[s]*nu[s][q] for q in range(1, j)])
            A.append([(g[l]+sum((m[i]*A[i][l] for i in range(l, s)), z0)-k[s]*m[l])/z for l in range(s)]+[k[s]])
        r.append([-a for a in m]+[z])
    H['r'] = [a+[z0]*(10-len(a)) for a in r]; H['A'] = [a+[z0]*(10-len(a)) for a in A] if matrix else None
ZS = [1, 2, 3, 5]; WL = [0, 4, 6, 7, 8, 9]; TOP = [0, 6, 7, 8, 9]              # stages 2,3,4,6 / 1,5,7,8,9,10 / rows of order >= 6
def join(L, R):
    """Needs rows().  u_i in W_6 with b u_i = (rho_i, e_i), polynomial f_i(1-t)"""
    for i in TOP: assert all(exact0(L['r'][i][j]) for j in ZS), 'a row of order >= 6 is not 0 on Z'
    t = [z0]*10; t[4] = one
    for s in TOP[1:]: t[s] = -sum((L['r'][s][l]*t[l] for l in range(s)), z0)/L['r'][s][s]
    M = [pad(R['nu'][s], 7)[:7] for s in TOP]; p = cols('f', M); f = solve([[r[k] for k in p] for r in M], [R['r'][s] for s in TOP]); fi = []
    for i in range(10):
        g = [z0]*7
        for a, k in enumerate(p): g[k] = f[a][i]
        fi.append(g)
    y = [1-h for h in R['x']]; pw = [powers(c, 6) for c in L['x']]; full = [[pw[j][k] for j in WL] for k in range(7)]
    if 'V' not in PICK:                                                      # 5 monomials that together with t' are a basis on W
        tw = [t[j] for j in WL]; PICK['V'] = cols('V0', [[full[k][a]-full[k][1]*tw[a]/tw[1] for k in range(7)] for a in range(6) if a != 1])
    ks = PICK['V']; V = [full[k] for k in ks]+[[t[j] for j in WL]]
    u0 = [one]+[z0]*6
    for g in fi: u0 = lin(one, u0, Q(-1), g)
    rhs = [[pair(fi[i], mon(k+1))-y[i]*pair(fi[i], mon(k)) for i in range(10)]+[pair(u0, mon(k))] for k in ks]+[[z0]*11]
    G = solve(V, rhs); rho = []
    for i in range(10):
        r = [z0]*10
        for a, j in enumerate(WL): r[j] = G[a][i]/(L['x'][j]-y[i])
        rho.append(r)
    b1 = [z0]*10
    for a, j in enumerate(WL): b1[j] = G[a][10]+sum((rho[i][j] for i in range(10)), z0)
    eta = [pair(fi[i], mon(0))-sum(rho[i], z0) for i in range(10)]; tr = [-sum((rho[i][j]*t[j] for j in WL), z0) for i in range(10)]
    return dict(t=t, rho=rho, eta=eta, tr=tr, f=fi, b1=b1, y=y, V=V, ks=ks)
def trees3(L, S):
    s = lambda w: sum((S['b1'][j]*S['t'][j]*S['t'][j]*w(L['x'][j]) for j in WL), z0)+sum((S['tr'][i]*S['tr'][i]/S['eta'][i]*w(S['y'][i]) for i in range(10)), z0)
    return [S['tr'][0], s(lambda c: one), s(lambda c: c)]
