"""Is the last arithmetic step of the proof really needed, and are Lemmas 1-5 and Step 5 true at 12 stages?
The two quadratics at the end of Step 6 have resultant 291900 = 2^2 3 5^2 7 139, so they have a common root modulo 139.  There c'^2 = -5, c = 1+c', z = -11c'-69
(elimination.py), and -5 is not a square mod 139.  This script constructs an explicit 12-stage tableau over F_{139^2} and checks all 256 conditions directly.
Construction: E_4 = P_4 + F_4 with F_4 = K^3 (stages 2,3,4 of a four-stage order-4 method on [0,c]); T_4 likewise from the reflected end; the stage evaluations on E_4 and T_4
lie in two-dimensional spaces L(node); the pairing T_4 x E_4 is a linear system for the node tensors; then A solves a linear system.   Run: python3 -B char139.py"""
import random
from own import *
PP = 139; K = Fq(PP, (-5) % PP); o, e1 = K.el(0), K.el(1); r = FqEl(0, 1, K); rng = random.Random(5)
inv = lambda n: K.el(Fr(1, n))
def solve(rows, n):
    """rows (coefficients | rhs): (particular solution, kernel) or None"""
    B, pc, rest = ech(K, rows, n)
    if any(not K.zero(x[n]) for x in rest): return None
    x = [o]*n
    for b, j in zip(B, pc): x[j] = b[n]
    return x, ker(K, [b[:n] for b in B], n)
def rk4(c, u, v):
    """4 stages, nodes 0,u,v,c, weights p with p f = int_0^c f (deg <= 3), order 4 on [0,c]"""
    N = [o, u, v, c]; pw = lambda x, k: e1 if k == 0 else x*pw(x, k - 1)
    p = solve([[pw(x, k) for x in N] + [pw(c, k + 1)*inv(k + 1)] for k in range(4)], 4)[0]
    # unknown a32, a42, a43:  pA = p(c-C) at stages 2,3;  p C A c = c^4/8
    a = solve([[p[2], p[3], o, p[1]*(c - u)], [o, o, p[3], p[2]*(c - v)], [p[2]*v*u, p[3]*c*u, p[3]*c*v, pw(c, 4)*inv(8)]], 3); assert not a[1]; a = a[0]
    return N, [[o]*3, [a[0], o, o], [a[1], a[2], o]], p[1:]             # A on stages 2,3,4
class Side:
    """E_4 = {(P, f)}: 5 coefficients of P and f in K^3 (values at stages 2,3,4 of the defect)"""
    def __init__(S, c, u, v):
        S.N, S.A, S.p = rk4(c, u, v); S.c = S.N[1:]
        F2 = [x - y*inv(2) for x, y in zip(S.mA(S.c), [x*x for x in S.c])]
        F3 = bas(K, [F2, S.mA(F2), S.mC(F2), [x - y*inv(3) for x, y in zip(S.mA([x*x for x in S.c]), [x*x*x for x in S.c])]]); assert len(F3) == 2
        assert all(K.zero(dot(S.p, f)) for f in F3); S.F3 = F3
        S.E3 = [[K.el(i == j) for j in range(5)] + [o]*3 for i in range(4)] + [[o]*5 + f for f in F3]
        S.E4 = [[K.el(i == j) for j in range(8)] for i in range(8)]
    def mA(S, f): return [sum((a*x for a, x in zip(R, f)), o) for R in S.A]
    def mC(S, f): return [a*x for a, x in zip(S.c, f)]
    def opC(S, y): assert K.zero(y[4]); return [o] + y[:4] + S.mC(y[5:])
    def opA(S, y):
        assert K.zero(y[4]); q = [o] + [y[i]*inv(i + 1) for i in range(4)]; f = S.mA(y[5:]); P = S.c
        for k in range(1, 4):
            ck = [e1]*3
            for _ in range(k): ck = [x*y_ for x, y_ in zip(ck, S.c)]
            f = [a + y[k]*(b - x*z*inv(k + 1)) for a, b, x, z in zip(f, S.mA(ck), ck, S.c)]
        return q + f
    def L(S, x):
        """basis (evaluation of P at x ; phi on the defect) of the functionals with lam (C-x) = 0 on E_3"""
        ev = [e1]
        for _ in range(4): ev.append(ev[-1]*x)
        ph = ker(K, [[(a - x)*b for a, b in zip(S.c, f)] for f in S.F3], 3); assert len(ph) == 1; ph = ph[0]
        j = next((i for i in range(3) if K.zero(S.c[i] - x)), None)
        if j is not None: assert sum(not K.zero(a) for a in ph) == 1; ph = [a/ph[j] for a in ph]
        B = [ev + [o]*3, [o]*5 + ph]
        for y in S.E3:
            Cy = S.opC(y); assert all(K.zero(dot(b, Cy) - x*dot(b, y)) for b in B)
        return B
d = r; c = 1 + d; z = -11*d - 69
def attempt():
    el = lambda: FqEl(rng.randrange(PP), rng.randrange(PP), K)
    n = [el() for _ in range(4)]; nodes = [o, n[0], n[1], c, z, d, n[2], n[3], e1]
    if any(K.zero(a - b) for i, a in enumerate(nodes) for b in nodes[:i]): return None
    S, Q = Side(c, n[0], n[1]), Side(1 - d, 1 - n[3], 1 - n[2])        # Q: reflected side, stages 12,11,10,9
    Lx, Ly = [S.L(x) for x in nodes], [Q.L(1 - x) for x in nodes]
    # pairing <P'(1-t) P(t)>
    def H(y, w):                                                       # y in E_4 (variable t), w in T_4 (variable 1-t): int t^i (1-t)^j = i! j!/(i+j+1)!
        f = lambda k: 1 if k < 2 else k*f(k - 1)
        return sum((y[i]*w[j]*K.el(Fr(f(i)*f(j), f(i + j + 1))) for i in range(5) for j in range(5)), o)
    rows = []
    for w in Q.E4:
        for y in S.E4: rows.append([dot(Ly[k][a], w)*dot(Lx[k][b], y) for k in range(9) for a in (0, 1) for b in (0, 1)] + [H(y, w)])
    ix = lambda k, a, b: 4*k + 2*a + b
    def lin(*t): v = [o]*37; [v.__setitem__(i, K.el(s)) for i, s in t]; rows.append(v)
    for a in (0, 1): lin((ix(0, a, 1), 1)); lin((ix(8, 1, a), 1))      # stage 1 has no defect part; stage 12 has no row-defect part
    for k in (1, 2): [lin((ix(k, a, 0), 1), (ix(k, a, 1), -1)) for a in (0, 1)]      # ev_2, ev_3 = (1;1)
    for k in (6, 7): [lin((ix(k, 0, b), 1), (ix(k, 1, b), -1)) for b in (0, 1)]      # coev_10, coev_11 proportional to (1;1)
    sol = solve(rows, 36); 
    if sol is None: return 'pairing inconsistent'
    M, N = sol; info = f'pairing system: {len(N)} free parameters'
    for v in N: t = el(); M = [a + t*b for a, b in zip(M, v)]
    M = [[[M[ix(k, a, b)] for b in (0, 1)] for a in (0, 1)] for k in range(9)]
    # stage evaluations: ev[i] on E_4, co[i] on T_4
    comb = lambda B, v: [v[0]*a + v[1]*b for a, b in zip(*B)]
    ev, co = [None]*12, [None]*12; node = [0, 1, 2, 3, 3, 4, 4, 5, 5, 6, 7, 8]
    def split(Mk, p0, p1): # Mk = q0 (x) p0 + q1 (x) p1, p's independent rows
        D = p0[0]*p1[1] - p0[1]*p1[0]; i = [[p1[1]/D, -p0[1]/D], [-p1[0]/D, p0[0]/D]]
        q = [[Mk[a][0]*i[0][j] + Mk[a][1]*i[1][j] for a in (0, 1)] for j in (0, 1)]
        return q
    one = [e1, e1]; E, Cc = [None]*12, [None]*12
    E[0] = [e1, o]; Cc[0] = [M[0][0][0], M[0][1][0]]
    for i in (1, 2): E[i] = one; Cc[i] = [M[i][0][0], M[i][1][0]]
    E[3], E[4] = one, [e1, el()]; Cc[3], Cc[4] = split(M[3], E[3], E[4])
    E[11] = [e1, M[8][0][1]/M[8][0][0]]; Cc[11] = [M[8][0][0], o]
    for i, k in ((9, 6), (10, 7)):
        if K.zero(M[k][0][0]): return 'b=0'
        Cc[i] = [M[k][0][0], M[k][1][0]]; E[i] = [e1, M[k][0][1]/M[k][0][0]]
    # stages 8, 9 (node c'): coev_9 proportional to (1;1), eta = 1
    mu = el(); bb = el(); tr = lambda m: [[m[0][0], m[1][0]], [m[0][1], m[1][1]]]
    q = split(tr(M[5]), one, [e1, mu]); E[8], Cc[8] = [e1, q[0][1]/q[0][0]], [q[0][0], q[0][0]]; E[7], Cc[7] = [e1, q[1][1]/q[1][0]], [q[1][0], q[1][0]*mu]
    for i in range(12):
        if E[i]: ev[i] = comb(Lx[node[i]], E[i]); co[i] = comb(Ly[node[i]], Cc[i])
    # x in E_3 killed by stages 1..5; stage 6 must kill A x
    def kill(S_, fs):
        G = ker(K, [[dot(f, y) for y in S_.E3] for f in fs], 6); assert len(G) == 1
        return [sum((a*y[i] for a, y in zip(G[0], S_.E3)), o) for i in range(8)]
    x = kill(S, ev[:5]); Ax = S.opA(x); v = kill(Q, co[7:]); Av = Q.opA(v)
    E[5] = [e1, -dot(Lx[4][0], Ax)/dot(Lx[4][1], Ax)]                   # ev_6 (A x) = 0
    f7 = [e1, -dot(Ly[4][0], Av)/dot(Ly[4][1], Av)]                     # coev_7 (v A) = 0
    nn = [E[5][1], -e1]; Mn = [M[4][a][0]*nn[0] + M[4][a][1]*nn[1] for a in (0, 1)]
    ok = K.zero(Mn[0]*f7[1] - Mn[1]*f7[0]); info += f'; tensor at z compatible with ev_6, coev_7: {ok}'
    if not ok: return info
    # M_z = coev_6 (x) ev_6 + beta f7 (x) (1; m7), beta free
    beta = el(); m7 = E[5][1] - Mn[0]/beta; E[6] = [e1, m7]; Cc[6] = [beta*f for f in f7]
    Cc[5] = [M[4][a][0] - Cc[6][a] for a in (0, 1)]; assert all(K.zero(M[4][a][b] - Cc[5][a]*E[5][b] - Cc[6][a]*E[6][b]) for a in (0, 1) for b in (0, 1))
    for i in (5, 6): ev[i] = comb(Lx[4], E[i]); co[i] = comb(Ly[4], Cc[i])
    # A: strictly lower triangular with A ev(y) = ev(Ay) on E_3 and co(w) A = co(wA) on T_3
    var = {(i, j): t for t, (i, j) in enumerate((i, j) for i in range(12) for j in range(i))}; rows = []
    for y in S.E3:
        Y, AY = [dot(f, y) for f in ev], None; ay = S.opA(y)
        for i in range(12): v_ = [o]*67; [v_.__setitem__(var[i, j], Y[j]) for j in range(i)]; v_[66] = dot(ev[i], ay); rows.append(v_)
    for w in Q.E3:
        W = [dot(f, w) for f in co]; aw = Q.opA(w)
        for j in range(12): v_ = [o]*67; [v_.__setitem__(var[i, j], W[i]) for i in range(j + 1, 12)]; v_[66] = dot(co[j], aw); rows.append(v_)
    sol = solve(rows, 66)
    if sol is None: return info + '; system for A inconsistent'
    a, N = sol; info += f'; system for A: {len(N)} free parameters'
    for v_ in N: t = el(); a = [p + t*q_ for p, q_ in zip(a, v_)]
    A = [[a[var[i, j]] if j < i else o for j in range(12)] for i in range(12)]
    b = [Cc[i][0] for i in range(12)]; return info, A, b
if __name__ == '__main__':
    res = None
    for t in range(60):
        try: res = attempt()
        except ZeroDivisionError: continue
        except ValueError as ex:
            if 'not invertible' in str(ex): continue                    # a random parameter hit a degenerate value; draw again
            raise
        print(t, res if isinstance(res, str) else res and res[0])
        if isinstance(res, tuple): break
    assert isinstance(res, tuple); info, A, b = res
    D = Datum(K, A, [sum(x, o) for x in A], [e1]*12, b); print('c =', D.c); print('b =', b)
    print('violation of the 256 conditions (0 = none):', D.residual(9), '; order 10 violated:', D.residual(10))
    import methods                                                      # every statement of Steps 1-5 on this datum and its reflection
    methods.both('F_{139^2}', K, A, b, 9); Z = K.zero
    for nm, X in (('tableau', D), ('reflection', D.reflect())):
        F, T, s = X.Fs(5), X.T(4), 12; G = X.reflect().Fs(5); c_, z_, d_ = X.c[4], X.c[5], X.c[7]
        assert [len(f) for f in F[1:]] == [0, 1, 2, 3, 5] and [len(ech(K, t, s)[0]) for t in T] == [1, 2, 4, 6, 8]
        assert rk(K, [t[:s] for t in T[3]] + [[K.el(i == 0) for i in range(s)]]) == 7                 # e_1^T not in T_3
        x = X.S_elem_vanishing(F, 3, 5)[0][0]; v = X.reflect().S_elem_vanishing(G, 3, 5)[0][0][::-1]
        assert all(Z(a) for a in v[7:]) and not Z(v[6]) and not Z(x[5]) and Z((X.c[6] - X.c[5])*X.A[6][5])
        assert Z(dot(v, X.Ax(X.Ax(x)))) and Z(X.c[3] - c_) and Z(X.c[6] - z_) and Z(X.c[8] - d_) and Z(X.c[11] - 1) and Z(c_ - 1 - d_)
        u = ker(K, [f[1:5] for f in F[4]], 4)[0]; w = [a - z_*b_ for a, b_ in zip(X.xC(v), v)]
        assert Z(w[5]) and Z(w[6]) and rk(K, [u, w[1:5]]) == 1                                        # v(C-z) = rho u
        Q1 = [e1]
        for q in (c_, d_, z_, (1 + d_)*inv(2)): Q1 = methods.pmul(K, Q1, [-q, e1])
        for k in range(3): assert Z(methods.I01(K, methods.pmul(K, methods.pmul(K, Q1, [o, e1, -e1]), [o]*k + [e1])))
        print(f'{nm}: dims 0,1,2,3,5 and 1,2,4,6,8; v_7, x_6 != 0; a_76 = {X.A[6][5]}; c_6 = c_7; v A^2 x = 0; v(C-z) = rho u; Q_1 orthogonal to P_2: OK')
    with open('tableau_F139sq.txt', 'w') as fo:
        fo.write('# 12-stage tableau over F_{139^2} = F_139[r]/(r^2+5) satisfying all 256 caterpillar conditions through order 9 (char139.py).  x y means x + y r.\n')
        for i in range(12):
            for j in range(i): fo.write(f'a {i+1} {j+1} {A[i][j].x} {A[i][j].y}\n')
        for i in range(12): fo.write(f'b {i+1} {b[i].x} {b[i].y}\n')
    print('OK')
