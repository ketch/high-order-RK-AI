"""The order-14 seed with 25 stages (type F2), own formulation: one system of 60 equations in 60 unknowns (the authors have 12, then 6). No polynomial identity in m and no kernel enters the equations.
Right half (variable s, stages 4 and 5 at s = 1): unknown nodes and all moments of the functionals of the stages 6 to 13, c_2, c_3, and the scale c. Left half: d, k, f_6, the functionals E_k - a E_d, E_w0, E_w0', E_w1 - u0 E_w0 - u1 E_w0', E_w2 - s0 E_w0 - s1 E_w0', and w3.
Equations: the predecessor functionals f(J .), f((s-y) .) of every stage are combinations of the rows that may be used (39 right, 16 left; stage 12 of the left half has the functional int om(1-t) f(t), om = generator of the common kernel of the right rows of order >= 6 in P_6);
K is killed by the right rows 11, 12, 13; six tree conditions of the joined tableau: b (u_i u_j) = k_i k_j/13, b (c u_i u_j) = k_i k_j/14, u_1 = A c^5, u_2 = A A c^4, k = 1/6, 1/30.
64 equations; four depend on the others. They are found by a pivoted QR, left out, and evaluated on the enclosure.
usage: seedown.py search/solutions/s25_p14_realization_minerr.txt AUTHORS_SEED.json OUT.json BITS [controls]"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'orders20_23_exact'))
from ballc import *
from opening import pick
import numpy as np
from scipy.linalg import qr
Fr = Fraction; DEG = 8; fl = lambda x: float(mid(x).str(17, radius=False))
KP = [0, 1, -27, 225, -825, 1485, -1287, 429]
for g in range(7): assert sum(Fr(c, i+g+1) for i, c in enumerate(KP)) == Fr(1, 56)                    # int K t^g = 1/56 for g <= 6
def Ex(x): return pows(x, DEG-1)
def Ix(x): p = pows(x, DEG); return [p[i+1]/(i+1) for i in range(DEG)]
class Half:
    def __init__(s, al, be, top, ids, name):
        """classical methods of order 4 with nodes 0, al, be, 1 (times top); stage 5: the weights. Solved from the order conditions with sum b_i a_ij = b_j (1-c_j)"""
        one = R(1); b = solve1([[R(1)]*4, [0, al, be, one], [0, al*al, be*be, one], [0, al**3, be**3, one]], [R(1), R(Fr(1, 2)), R(Fr(1, 3)), R(Fr(1, 4))]); a32 = (Fr(1, 8)-al*b[1]*(1-al)-be*b[2]*(1-be))/(b[2]*al*(be-1)); a43 = b[2]*(1-be)/b[3]; a42 = (b[1]*(1-al)-b[2]*a32)/b[3]
        s.A = [[top*x for x in r] for r in ([], [al], [be-a32, a32], [1-a42-a43, a42, a43], b)]; s.c = [R(0), al*top, be*top, top, top]; s.rows = [(99, [R(1)]+[R(0)]*(DEG-1), [R(1)]), (4, Ex(top), [R(0)]*4+[R(1)]), (3, Ix(top), list(s.A[4]))]; s.ids = ids; s.n = 0; s.eq = []; s.nm = []; s.z = []; s.name = name
    def combo(s, use, j, t, label):
        M = [[q[1][i] for q in use] for i in range(j+1)]
        if s.n == len(s.ids): s.ids.append(sorted(pick(M, len(use))))
        I = s.ids[s.n]; s.n += 1; w = solve1([M[i] for i in I], [t[i] for i in I]); rest = [i for i in range(j+1) if i not in I]; s.eq += [dot(w, M[i])-t[i] for i in rest]; s.nm += ['%s stage %d %s s^%d' % (s.name, len(s.c)+1, label, i) for i in rest]; n = len(s.c)
        return [sum((a*q[2][i] for a, q in zip(w, use) if i < len(q[2])), R(0)) for i in range(n)]
    def stage(s, o, y, f, mult=None, integ=None, m=None):
        """mult, integ: numbers of the rows that may be used (None: all of order >= o-1). m: entries given by hand"""
        n = len(s.c); allr = [i for i, q in enumerate(s.rows) if q[0] >= o-1]; g = s.combo([s.rows[i] for i in (allr if integ is None else integ)], o-1, [f[i+1]/(i+1) for i in range(o)], 'J')
        if m is None:
            use = [s.rows[i] for i in (allr if mult is None else mult)]; assert all(q[0] >= o-1 for q in use); e = s.combo(use, o-1, [f[i+1]-y*f[i] for i in range(o)], 'mult'); L = max(len(q[2]) for q in use); m = [e[i]/(y-s.c[i]) if i < L else R(0) for i in range(n)]
        else: m = [m.get(i, R(0)) for i in range(n)]
        z = f[0]+sum(m, R(0)); chk(z); s.z.append(z); s.A.append([(g[i]+dot([m[l] for l in range(i+1, n)], [s.A[l][i] for l in range(i+1, n)]) if i+1 < n else g[i])/z for i in range(n)]); s.c.append(y); s.rows.append((o, list(f)+[R(0)]*(DEG-len(f)), [-t for t in m]+[z]))
    def full(s): n = len(s.c); s.A = [r+[R(0)]*(n-len(r)) for r in s.A]; s.rows = [(o, f, list(r)+[R(0)]*(n-len(r))) for o, f, r in s.rows]
    def mix(s, i, h):
        """stage i+1 := (1-h) stage i+1 + h stage i (numbers from 0: i, i-1); rows with S^-1"""
        q = 1/(1-h); col = lambda v: v[:i-1]+[v[i-1]-h*q*v[i], q*v[i]]+v[i+1:]; A = [col(r) for r in s.A]; A[i] = [(1-h)*a+h*b for a, b in zip(A[i], A[i-1])]; s.A = A; s.rows = [(o, f, col(r)) for o, f, r in s.rows]
def kernel1(F, n):
    """generator of the common kernel of n functionals in P_n, coefficient of the highest power = 1"""
    w = solve1([[f[i] for i in range(n)] for f in F], [-f[n] for f in F]); return w+[R(1)]
beta = [[R(Fr(factorial(i)*factorial(j), factorial(i+j+1))) for j in range(9)] for i in range(8)]
def Bf(g, k): return dot(g, [beta[i][k] for i in range(len(g))])                                        # int g(1-t) t^k
OR = [4, 5, 5, 6, 6, 7, 7, 7]; NM = []; LN = 'd k w0 wp w1 u0 u1 w2 s0 s1 w3 a'.split()
def unpack(v):
    v = list(v); u2, u3, c = v[:3]; v = v[3:]; st = []
    for k, o in enumerate(OR):
        y = st[4][0] if k == 5 else v.pop(0); f = [GG[k][i] if i in GG[k] else v.pop(0) for i in range(o+1)]; st.append((y, f))
    L = dict(zip(LN, v[:12])); v = v[12:]; f6 = [G6[i] if i in G6 else v.pop(0) for i in range(5)]; assert len(v) == 2; return u2, u3, c, st, L, f6, v
def halves(v):
    u2, u3, c, st, l, f6, mx = unpack(v); H = Half(u2, u3, R(1), IDR, 'right')
    for k, (y, f) in enumerate(st):
        # rows: 0 E_0, 1 E_1, 2 int, 3.. stages 6..; stage 11 has the node of stage 10: its multiplication row uses E_0 and row 9 only; stage 13 does not use stage 12
        if k == 5: H.stage(7, y, f, mult=[0, 6])
        elif k == 7: H.stage(7, y, f, mult=[0, 6, 7, 8], integ=[0, 6, 7, 8])
        else: H.stage(OR[k], y, f)
    for i in (8, 9, 10): H.eq.append(dot(H.rows[i][1], [a*b for a, b in zip(KP, pows(c, 7))])); H.nm.append('right row %d on K' % (i+3))
    H.A = [[c*t for t in r] for r in H.A]; H.c = [c*t for t in H.c]; H.rows = [(o, [a*b for a, b in zip(f, pows(c, 7))], r) for o, f, r in H.rows]; H.full(); H.mix(10, mx[0]); H.mix(4, mx[1]); R6 = [q for q in H.rows if q[0] >= 6 ]; assert len(R6) == 6; om = kernel1([f for o, f, r in R6], 6); H.om = om; H.R6 = R6
    d, k = l['d'], l['k']; G = Half(R(Fr(399, 1000)), R(Fr(1, 2)), d, IDL, 'left'); G.stage(4, k, f6); e = lambda n: Ex(l[n]); c3 = lambda p, q, r, x, y: [a-x*b-y*g for a, b, g in zip(p, q, r)]
    G.stage(5, k, c3(e('k'), e('d'), e('d'), l['a'], R(0)), m={4: l['a']}); G.stage(5, l['w0'], e('w0'), m={}); G.n += 0; G.stage(5, l['wp'], e('wp'), m={}); G.stage(6, l['w1'], c3(e('w1'), e('w0'), e('wp'), l['u0'], l['u1']), m={7: l['u0'], 8: l['u1']}); G.stage(6, l['w2'], c3(e('w2'), e('w0'), e('wp'), l['s0'], l['s1']), m={7: l['s0'], 8: l['s1']}); G.stage(7, l['w3'], [Bf(om, i) for i in range(8)]); G.full(); return G, H
W = [0, 7, 8, 9, 10, 11]; Zd = range(1, 7)
def join(G, H):
    """lower left block, weights and z-entries from moments (cited proof, Section 4), then division by the z-entries"""
    n = 13; R6 = H.R6; inv = solve([[f[k] for k in range(6)] for o, f, r in R6], [[R(int(i == j)) for j in range(6)] for i in range(6)]); g = [[inv[k][l] for k in range(6)] for l in range(6)]       # dual basis without s^6 (defined modulo om)
    F = [[dot([q[2][i] for q in R6], [g[l][k] for l in range(6)]) for k in range(6)] for i in range(n)]; y = [1-t for t in H.c]; mo = [[Bf(F[i], k) for k in range(8)] for i in range(n)]; V = [[G.c[j]**k for j in W] for k in range(6)]
    X = solve(V, [[mo[i][k+1]-y[i]*mo[i][k] for i in range(n)] for k in range(6)]); rho = [[R(0)]*12 for _ in range(n)]
    for i in range(n):
        for a, j in enumerate(W): rho[i][j] = X[a][i]/(G.c[j]-y[i])
    eta = [mo[i][0]-sum(rho[i], R(0)) for i in range(n)]; rA = [[dot(rho[i], [G.A[l][j] for l in range(12)]) for j in range(12)] for i in range(n)]; A2 = [[H.A[j][i] for j in range(n)] for i in range(n)]                                 # A2: transposed right half
    rhs = [[mo[i][k+1]/(k+1)-dot([rA[i][j] for j in W], [G.c[j]**k for j in W])-dot([A2[i][j]*eta[j] for j in range(n)], [y[j]**k for j in range(n)]) for i in range(n)] for k in range(6)]; Y = solve(V, rhs); A21 = [[-rA[i][j] for j in range(12)] for i in range(n)]
    for i in range(n):
        for a, j in enumerate(W): A21[i][j] = Y[a][i]
    b1 = solve1(V, [Fr(1, k+1)-dot(eta, [y[j]**k for j in range(n)]) for k in range(6)]); A = [G.A[i][:i] for i in range(12)]; b = [R(0)]*25
    for a, j in enumerate(W): b[j] = b1[a]
    for p in range(n): i = n-1-p; A.append([t/eta[i] for t in A21[i]]+[A2[i][n-1-q]*eta[n-1-q]/eta[i] for q in range(p)]); b[12+p] = eta[i]
    return A, b, eta, y, rho
def Av(A, v): return [dot(r, v[:len(r)]) if r else R(0) for r in A]
def system(v, full=False):
    G, H = halves(v); A, b, eta, y, rho = join(G, H); c = G.c+y[::-1]; u = [Av(A, [t**5 for t in c]), Av(A, Av(A, [t**4 for t in c]))]; k = [Fr(1, 6), Fr(1, 30)]; eq = []; live = [i for i in range(25) if i not in Zd]
    for q in (0, 1):
        for i, j in ((0, 0), (0, 1), (1, 1)): eq.append((dot([b[l] for l in live], [u[i][l]*u[j][l]*(c[l] if q else 1) for l in live])-k[i]*k[j]/(13+q))*SCQ)
    eq = H.eq+G.eq+eq
    if full: return eq, G, H, A, b, eta, c
    return eq
SCQ = 10**6; GG, G6, IDR, IDL = [], {}, [], []
def start(fn):
    """starting values from the 40-digit parameters in the header of the stored file, with formulas for the functionals (starting values only)"""
    ln = open(fn).read().splitlines(); m, c, w3, w0, wp, w1, w2, d, k = [R(t) for t in ln[2].split(' = ')[-1].split()]; u2, u3, x6, x9, t10, th = [R(t) for t in ln[3].split(' = ')[-1].split()]; a0 = {}
    for l in ln:
        t = l.split()
        if t[0] == 'a': a0.setdefault(int(t[1]), []).append(R(t[3]))
    w, wb = [(1-sum(a0[i], R(0)))/c for i in (14, 13)]; b = (12*m**3-6*m*m-54*m+36)/(11*m*m-25*m+12); a = m*b; v0 = [R(0), R(1), -b, 2*a/3+b, -5*a/6-b/3, 3*a/10]; om = J(v0); h = J([R(0), R(0), R(1), R(-2), R(1)]); D1 = lambda x, i: [R(0) if j < i else R(factorial(j)//factorial(j-i))*x**(j-i) for j in range(8)]; at = lambda f, g: dot(f, g)
    dd = -at(D1(R(1), 1), v0); Z = -at(D1(R(1), 2), v0)-2*dd*v0[2]; prt = lambda x: (1-x)/(1-(1+dd)*x); n6 = comb((R(1), D1(R(1), 1)), ((1-x6)/x6, D1(R(0), 1))); n7 = comb((R(1), D1(R(1), 1)), (dd, D1(R(0), 1))); n9 = comb((R(1), D1(R(1), 2)), (dd, D1(R(0), 2)), (Z, D1(R(0), 1))); n8 = comb((R(1), D1(R(1), 2)), (-x9, n9))
    P = lambda f, n: [f[i] if i < len(f) else R(0) for i in range(1, n+1)]; L = [h, v0, shift(v0), om]; T = [[f[i] if i < len(f) else R(0) for f in L] for i in (1, 2, 3, 4)]; g = solve1(T, [shift(h)[i] for i in (1, 2, 3, 4)])[0]
    def fun(kill, n, gauge): M = [P(f, n) for f in kill]+[[R((7*i+3*j*j+i*i*j) % 11+1) for i in range(1, n+1)] if j else [R(i) for i in range(1, n+1)] for j in range(gauge)]; return [R(0)]+solve1(M, [R(0)]*(n-1)+[R(1)])+[R(0)]*(7-n)
    n10 = fun([om, J(h), sh(v0, g), sh(h, g)], 6, 2); n11 = fun([v0, shift(v0), shift(shift(v0)), om, shift(om), J(om)], 7, 1); Kc = [p*q for p, q in zip(KP, pows(c, 7))]; nw = [fun([om, J(om), shift(om), Kc, sh(v0, x)], 7, 2) for x in (w, wb)]; y7, y8 = prt(x6), prt(x9)
    F = [n6, n7, n8, n9, n10, n11]+nw; old = [[Ex(R(1))], [], [n7], [], [n9], [], [n11], [n11]]; ys = [x6, y7, y8, x9, g, g, w, wb]; v = [u2, u3, c]; NM.extend(['c2', 'c3', 'c'])
    for j, o in enumerate(OR):
        f, G = [t/1 for t in F[j][:o+1]], {}
        f = [t-f[0]*int(i == 0) for i, t in enumerate(f)]; G[0] = R(0)
        for q in old[j]: i = max(range(1, o+1), key=lambda i: abs(fl(q[i]))); f = [s-f[i]/q[i]*(t if l else 0) for l, (s, t) in enumerate(zip(f, q))]; G[i] = R(0)
        i = max((i for i in range(1, o+1) if i not in G), key=lambda i: abs(fl(f[i]))); f = [t/f[i] for t in f]; G[i] = R(1); GG.append(G)
        if j != 5: v.append(ys[j]); NM.append('y%d' % (j+6))
        v += [f[i] for i in range(o+1) if i not in G]; NM.extend('f%d[%d]' % (j+6, i) for i in range(o+1) if i not in G)
    r = k/d; aa = r**3*(6*r*r-15*r+10); fe = lambda p, x: ev(p, x); n7l = [p-aa*q for p, q in zip(Ex(k), Ex(d))]; M = [n7l, Ex(w0), Ex(wp)]; s = solve([[f[i] for i in (1, 2, 3)] for f in M], [[-f[4], -f[5]] for f in M]); g1, g2 = [[R(0)]+[q[j] for q in s]+[R(int(j == 0)), R(int(j == 1))] for j in (0, 1)]; a1, a2 = J(g1), J(g2); u0, u1 = solve1([[ev(q, w0), ev(q, wp)] for q in (a1, a2)], [ev(q, w1) for q in (a1, a2)]); e1, e2 = ev(g1, w1), ev(g2, w1); a5 = J([e2*p-e1*q for p, q in zip(g1, g2)])
    omc = [p/q for p, q in zip(om, pows(c, 6))]; nu = [Bf(omc, i) for i in range(8)]; q = [R(0), w0, wp, w1, w2]; S = solve([[x**i for x in q] for i in range(5)], [[nu[i+1]-w3*nu[i], nu[i+1]/(i+1)] for i in range(5)]); p = [S[3][1]*t[0]-S[3][0]*t[1] for t in S]; s0 = -p[1]/p[4]; s1 = (ev(a5, w2)-s0*ev(a5, w0))/ev(a5, wp); v += [d, k, w0, wp, w1, u0, u1, w2, s0, s1, w3, aa]; NM.extend(LN)
    n6 = comb((R(1), D1(d, 1)), ((d-k)/k, D1(R(0), 1)))[:5]; q = Ex(d); f = [s-n6[4]/q[4]*(t if i else 0) for i, (s, t) in enumerate(zip(n6, q))]; i = max((1, 2, 3), key=lambda i: abs(fl(f[i]))); f = [t/f[i] for t in f]; G6.update({0: R(0), 4: R(0), i: R(1)}); v += [f[j] for j in range(5) if j not in G6]; NM.extend('left f6[%d]' % j for j in range(5) if j not in G6); v += [t10, th]; NM.extend(['mix10', 'mix4']); return [mid(t) for t in v]
def forests(top):
    F = [[()]]
    for k in range(1, top+1):
        out = []
        def rec(left, big, acc):
            if left == 0: out.append(tuple(acc)); return
            for i in range(min(left, big[0]), 0, -1):
                for j in range(len(F[i-1]) if i < big[0] else min(len(F[i-1]), big[1]+1)): rec(left-i, (i, j), acc+[(i, j)])
        rec(k, (k, 10**9), []); F.append(out)
    return F
def count(A, b, tol='1e-60'):
    """[N] trees of orders 1 to 14 that fail, by class. Class of Lemma C: subtrees with {6,6}, {6,6,1}, {6,7} vertices at the root, or one subtree whose root has {6,6}"""
    F = forests(13); T = {}; P_ = {}; tol = R(tol); r = dict(cat=[0, 0], lemmaC=[0, 0], other=[0, 0])
    for k, fs in enumerate(F):
        for j, fo in enumerate(fs):
            if not fo: phi, ka, cat = [R(1)]*25, R(1), True
            else:
                p, q, ct = T[fo[0]]; rest = fo[1:]
                if rest: s, t, _ = P_[rest]; phi, ka = [mid(x*y) for x, y in zip(p, s)], mid(q*t)
                else: phi, ka = p, q
                cat = sum(t[0] > 1 for t in fo) <= 1 and all(T[t][2] for t in fo)
            P_[fo] = (phi, ka, cat); big = sorted(t[0] for t in fo if t[0] > 1); C_ = big in ([6, 6], [6, 7]) or (len(fo) == 1 and fo[0][0] == 13 and sorted(t[0] for t in F[12][fo[0][1]]) == [6, 6]); e = abs(mid(dot(b, phi)*(k+1)/ka-1)); key = 'cat' if cat else 'lemmaC' if C_ else 'other'; r[key][1] += 1; r[key][0] += e > tol
            if k < 13: T[(k+1, j)] = ([mid(dot(q, phi[:len(q)])) if q else R(0) for q in A], mid(ka/(k+1)), cat)
    return 'failing caterpillars %d of %d, trees that use the six equations %d of %d, other trees %d of %d' % (*r['cat'], *r['lemmaC'], *r['other'])
if __name__ == '__main__':
    setprec(int(sys.argv[4])); v = start(sys.argv[1]); f0, G, H, *_ = system(v, True); names = H.nm+G.nm+['b(%s)' % t for t in ('u1 u1', 'u1 u2', 'u2 u2', 'c u1 u1', 'c u1 u2', 'c u2 u2')]; print('   unknowns %d, equations %d; start: max|F| %s' % (len(v), len(f0), small(biggest(f0))), flush=True)
    _, Jf = jac(system, v); M = np.array([[fl(t) for t in r] for r in Jf]); M /= np.abs(M).max(axis=1)[:, None]; M /= np.abs(M).max(axis=0)[None, :]; q = qr(M.T, pivoting=True, mode='r'); dg = np.abs(np.diag(q[0])); keep = sorted(int(i) for i in q[1][:len(v)]); drop = [i for i in range(len(f0)) if i not in keep]; print('   diagonal of the pivoted QR: largest %.1e, last %.1e; left out: %s' % (dg[0], dg[-1], '; '.join(names[i] for i in drop))); assert len(keep) == len(v) == 60
    F = lambda w: [t for i, t in enumerate(system(w)) if i not in drop]; n1 = len(IDR)+len(IDL); v = newton(F, v, 6)
    if sys.argv[5:] == ['controls']:
        eps = R('1e-40')
        def attempt(name, f):
            try: f(); print('   CONTROL', name, ': PASSED')
            except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e)
        attempt('unchanged', lambda: krawczyk(F, v, '1e-100'))
        for i in (0, 2, 20, 45, 59): attempt('center, unknown %s + 1e-40' % NM[i], lambda: krawczyk(F, v[:i]+[v[i]+eps]+v[i+1:], '1e-100'))
        for i in range(0, 60, 6): attempt('1e-40 added to the equation "%s"' % names[keep[i]], lambda: krawczyk(lambda w: [t+eps if k == i else t for k, t in enumerate(F(w))], v, '1e-100'))
        lab = names[-6:]; e2 = R('1e-20')
        for q in range(6):
            k = 54+q; assert names[keep[k]] == lab[q]; y = [mid(t) for t in newton(lambda w: [t-e2 if l == k else t for l, t in enumerate(F(w))], v, 8, log=lambda *a, **k: 0)]; A, b = system(y, True)[3:5]; print('   CONTROL %s violated by 1e-26, the other 59 equations solved again: %s' % (lab[q], count([[mid(t) for t in r] for r in A], [mid(t) for t in b])), flush=True)
        y = v[:-1]+[v[-1]+e2]; A, b = system(y, True)[3:5]; print('   CONTROL mixing of the right stages 4, 5 changed by 1e-20: %s' % count([[mid(t) for t in r] for r in A], [mid(t) for t in b]), flush=True)
        sys.exit()
    krawczyk(F, v, '1e-100'); V = krawczyk(F, v, '1e-200'); assert n1 == len(IDR)+len(IDL); eq, G, H, A, b, eta, c = system(V, True); print('   the four equations left out, on the enclosure:', ' '.join(eq[i].str(3) for i in drop)); assert all(eq[i].has0() for i in drop)
    for t in eta: chk(t)
    bad = [(i+1, j+1) for i in range(25) for j in range(i) if (c[i]-c[j]).has0()]; print('   equal nodes %s; smallest other difference %s; smallest |z| %s; smallest |eta| %s; max|a| %s' % (bad, small(least([c[i]-c[j] for i in range(25) for j in range(i) if (i+1, j+1) not in bad])), small(least(G.z+H.z)), small(least(eta)), small(biggest([t for r in A for t in r]))))
    for i, tau in ((4, Fr(19, 1000)), (6, Fr(97, 1000))):
        A = [r+[R(0)]*(25-len(r)) for r in A]; A[i] = [(1-tau)*p+tau*q for p, q in zip(A[i], A[i-1])]; A = [r[:i-1]+[r[i-1]-r[i]*tau/(1-tau), r[i]/(1-tau)]+r[i+1:] for r in A]; A = [r[:k] for k, r in enumerate(A)]
    am, bm, tm = json.load(open(sys.argv[2])); g = lambda e: R(0) if e == [0, 0] else dyadic(*e, 1600); pr = [(p, g(q)) for r, s in zip(A+[b], am+bm) for p, q in zip(r, s)]; assert all(e == [0, 0] for i, r in enumerate(am) for e in r[i:]); print("   coefficients against the authors' intervals: %d of %d inside, %d disjoint, largest distance of the midpoints %s; my largest radius %s" % (sum(p.inside(q) or (p-q).is0() for p, q in pr), len(pr), sum(not (p-q).has0() for p, q in pr), small(biggest([mid(p)-mid(q) for p, q in pr])), small(biggest([p.rad() for p, q in pr]))))
    en = lambda x: (x.mid().str(700, radius=False), x.rad().mag().str(10, radius=False)); json.dump([[[en(t) for t in r] for r in A], [en(t) for t in b]], open(sys.argv[3], 'w'))
