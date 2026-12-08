"""The tableau of NOTES.md (Sections 2 to 4) over any number type of arith.py: intervals or a prime field.
Every linear system is solved from a square subsystem with certified nonzero pivots; that the remaining equations hold is proved in NOTES.md
(here they are only checked: the interval contains 0, or the residue is 0). Every condition 'nonzero' is recorded in Rec.nz.
Polynomials: coefficient lists. Functionals: lists of values on 1, t, t^2, ...  Rows: lists over the stages."""
from fractions import Fraction as Q

class Rec:
    """records the certified inequalities (name, lower bound of the absolute value) and the sizes of the remaining equations"""
    def __init__(s, show): s.nz = []; s.rest = []; s.show = show
    def nonzero(s, name, x):
        if x.has0(): raise ArithmeticError('not certified nonzero: ' + name)
        s.nz.append((name, x)); return x
    def zero(s, name, x):
        if not x.has0(): raise ArithmeticError('should be 0: %s %s' % (name, s.show(x)))
        s.rest.append((name, x))

def zero(x):
    """structural zero: the integer 0 (never an interval); such entries are not in the support of a row"""
    return isinstance(x, int) and x == 0
def pmul(u, v):
    r = [0] * (len(u) + len(v) - 1)
    for i, a in enumerate(u):
        for j, b in enumerate(v): r[i + j] = r[i + j] + a * b
    return r
def padd(u, v, c=1):
    n = max(len(u), len(v)); return [(u[i] if i < len(u) else 0) + (c * v[i] if i < len(v) else 0) for i in range(n)]
def J(u): return [0] + [a * Q(1, i + 1) for i, a in enumerate(u)]
def val(u, x):
    r = u[-1]
    for c in u[-2::-1]: r = r * x + c
    return r
def ap(f, u):
    r = 0
    for k, c in enumerate(u):
        if not zero(c): r = r + f[k] * c
    return r
def fJ(f): return [f[k + 1] * Q(1, k + 1) for k in range(len(f) - 1)]
def fx(f, x): return [f[k + 1] - x * f[k] for k in range(len(f) - 1)]
def ev(F, x, n):
    r = [F.of(1)]
    while len(r) < n: r.append(r[-1] * x)
    return r
def integral(F, x, n): e = ev(F, x, n + 1); return [e[k + 1] * Q(1, k + 1) for k in range(n)]
def comb(cs, rows):
    n = max(map(len, rows)); r = [0] * n
    for c, v in zip(cs, rows):
        for i, a in enumerate(v):
            if not zero(a): r[i] = r[i] + c * a
    return r

def solve(F, rec, name, cols, f):
    """coefficients y with sum y_i cols_i = f, where cols are independent and f is in their span (proved elsewhere)"""
    m, n = len(f), len(cols); M = [[F.of(c[k]) for c in cols] + [F.of(f[k])] for k in range(m)]; assert n <= m
    for j in range(n):
        k = max(range(j, m), key=lambda i: M[i][j].size()); M[j], M[k] = M[k], M[j]; pv = rec.nonzero('pivot ' + name, M[j][j])
        for i in range(m):
            if i != j: c = M[i][j] / pv; M[i] = [M[i][l] if l < j else (F.of(0) if l == j else M[i][l] - c * M[j][l]) for l in range(n + 1)]
    for i in range(n, m): rec.zero('consistency ' + name, M[i][n])
    return [M[j][n] / M[j][j] for j in range(n)]

class Sys:
    """stages with A, c, zeta; rows = dict name -> (functional, row). nonlinear: zeta = 1 and the new row is divided by z"""
    def __init__(s, F, rec, A, b, nl, tag):
        n = len(b); s.F, s.rec, s.nl, s.tag = F, rec, nl, tag; s.n = n + 1; s.A = [[F.of(x) for x in r] + [F.of(0)] * (n + 1 - len(r)) for r in list(A) + [b]]
        s.c = []
        for r in s.A:
            t = F.of(0)
            for x in r: t = t + x
            s.c.append(t)
        s.zeta = [F.of(1)] * s.n; s.rows = {}
    def unit(s, i): return [s.F.of(int(k == i)) for k in range(s.n)]
    def span(s, name, basis, f):
        """row with the functional f, as a combination of the named rows"""
        N = len(f); y = solve(s.F, s.rec, s.tag + name, [s.rows[b][0][:N] for b in basis], f); r = comb(y, [s.rows[b][1] for b in basis]); return r + [0] * (s.n - len(r))
    def stage(s, name, x, nu, g, mr):
        """new stage: node x, functional nu, rows g for nu(J.) and mr for -nu((t-x).) (mr None: zero)"""
        F = s.F; g = [F.of(v) for v in g] + [F.of(0)] * (s.n - len(g)); m = [0] * s.n
        if mr is not None:
            for k, v in enumerate(mr):
                if not zero(v): m[k] = v / s.rec.nonzero('%snode of %s minus node %d' % (s.tag, name, k + 1), s.c[k] - x)
        z = F.of(nu[0]); row = g
        for k in range(s.n):
            if not zero(m[k]):
                z = z + m[k] * s.zeta[k]; row = [a + m[k] * b for a, b in zip(row, s.A[k])]
        if s.nl: s.rec.nonzero(s.tag + 'z of ' + name, z); row = [v / z for v in row]; ze = F.of(1); co = z
        else: ze = z; co = F.of(1)
        t = -(x * ze)
        for a, b in zip(row, s.zeta): t = t + a * b
        s.rec.zero(s.tag + 'row sum of ' + name, t)
        for r in s.A: r.append(F.of(0))
        s.A.append(row + [F.of(0)]); s.c.append(F.of(x)); s.zeta.append(ze); s.n += 1; r = [-v for v in m] + [co]; s.rows[name] = (nu, r); return r

def rk4(u, v):
    """Kutta's two-parameter family of 4-stage methods of order 4, nodes 0, u, v, 1"""
    D = 6 * u * v - 4 * (u + v) + 3; b = [Q(1, 2) + (1 - 2 * (u + v)) / (12 * u * v), (2 * v - 1) / (12 * u * (v - u) * (1 - u)), (1 - 2 * u) / (12 * v * (v - u) * (1 - v)), Q(1, 2) + (2 * (u + v) - 3) / (12 * (1 - u) * (1 - v))]
    a32 = v * (v - u) / (2 * u * (1 - 2 * u)); a42 = (1 - u) * (u + v - 1 - (2 * v - 1) ** 2) / (2 * u * (v - u) * D); a43 = (1 - 2 * u) * (1 - u) * (1 - v) / (v * (v - u) * D)
    A = [[], [u], [v - a32, a32], [1 - a42 - a43, a42, a43]]
    for w in range(16):                                                      # all words of length <= 3: b w(A,C)1 = <w(J,t)1>
        for L in range(4):
            if w >> L: continue
            x = [Q(1)] * 4; f = Q(1); c = [Q(0), u, v, Q(1)]
            for i in range(L):
                if w >> i & 1: x = [sum((a * y for a, y in zip(r, x)), Q(0)) for r in A]; f /= i + 1
                else: x = [a * y for a, y in zip(c, x)]
            assert sum(p * y for p, y in zip(b, x)) == f / (L + 1)
    assert all(b); return A, b

def cv8(s):
    """Cooper and Verner's method of order 8 with 11 stages; s = square root of 21 (cv_check.py verifies it exactly)"""
    q = Q
    A = [[], [q(1, 2)], [q(1, 4), q(1, 4)], [q(1, 7), (-7 - 3 * s) * q(1, 98), (21 + 5 * s) * q(1, 49)], [(11 + s) * q(1, 84), 0, (18 + 4 * s) * q(1, 63), (21 - s) * q(1, 252)],
         [(5 + s) * q(1, 48), 0, (9 + s) * q(1, 36), (-231 + 14 * s) * q(1, 360), (63 - 7 * s) * q(1, 80)],
         [(10 - s) * q(1, 42), 0, (-432 + 92 * s) * q(1, 315), (633 - 145 * s) * q(1, 90), (-504 + 115 * s) * q(1, 70), (63 - 13 * s) * q(1, 35)],
         [q(1, 14), 0, 0, 0, (14 - 3 * s) * q(1, 126), (13 - 3 * s) * q(1, 63), q(1, 9)], [q(1, 32), 0, 0, 0, (91 - 21 * s) * q(1, 576), q(11, 72), (-385 - 75 * s) * q(1, 1152), (63 + 13 * s) * q(1, 128)],
         [q(1, 14), 0, 0, 0, q(1, 9), (-733 - 147 * s) * q(1, 2205), (515 + 111 * s) * q(1, 504), (-51 - 11 * s) * q(1, 56), (132 + 28 * s) * q(1, 245)],
         [0, 0, 0, 0, (-42 + 7 * s) * q(1, 18), (-18 + 28 * s) * q(1, 45), (-273 - 53 * s) * q(1, 72), (301 + 53 * s) * q(1, 72), (28 - 28 * s) * q(1, 45), (49 - 7 * s) * q(1, 18)]]
    return A, [q(1, 20)] + [0] * 6 + [q(49, 180), q(16, 45), q(49, 180), q(1, 20)]

def first_part(F, rec, sq21, X1, X2, W, s1, nuS):
    """Section 3: 18 stages, seed Cooper-Verner on [0,1]. nuS: values of the functional of S on 1, t, t^2, t^3"""
    A, b = cv8(sq21); S = Sys(F, rec, A, b, True, 'first part: '); n = 9; R = S.rows; sc = S.c
    R['E0'] = (ev(F, F.of(0), n), S.unit(0)); R['E1'] = (ev(F, F.of(1), n), S.unit(11))
    for i in range(3):                                                       # mu t^i; the stages 2 to 7 have weight 0
        R['mu%d' % i] = ([F.of(Q(1, k + i + 1)) for k in range(n)], [0 if k in range(1, 7) or k == 11 or (k == 0 and i) else F.of(b[k]) * (1 if i == 0 else sc[k] if i == 1 else sc[k] * sc[k]) for k in range(12)])
    for k in 'E0', 'E1': R[k] = (R[k][0], [x if x.size() else 0 for x in R[k][1]])
    q = pmul([0, 1, -1], pmul([-1, 2], [1, -7, 7])); Jq = J(q); tq = [0] + q; g = padd(tq, q, -s1)
    K = [[F.of(x[k] if k < len(x) else 0) for x in ([1], [0, 1], [0, 0, 1], [0, 0, 0, 1], q, tq, Jq)] for k in range(7)]   # nu from its values: transpose system
    want = [F.of(x) for x in nuS] + [F.of(1), F.of(s1), F.of(0)]             # nu(q) = 1, nu(tq) = s1, nu(Jq) = 0
    nu = solve(F, rec, 'functional of S', [[K[k][i] for i in range(7)] for k in range(7)], want)
    B5 = ['E0', 'E1', 'mu0', 'mu1', 'mu2']; S.stage('S', F.of(s1), nu, S.span('g of S', B5, fJ(nu)), S.span('m of S', B5, [-v for v in fx(nu, s1)]))
    E = lambda x: ev(F, x, n); In = lambda x: integral(F, x, n); B6 = ['E0', 'E1', 'mu0', 'mu1', 'S']
    co = solve(F, rec, 'coefficients of T', [[ap(f, u) for u in (Jq, J(Jq), J(tq))] for f in (E(X1), In(X1), E(W))], [ap(In(X2), u) for u in (Jq, J(Jq), J(tq))])
    T = comb([1] + [-c for c in co], [In(X2), E(X1), In(X1), E(W)])[:8]; s2 = ap(T, [0] + g) / rec.nonzero('first part: T((t-s1)q)', ap(T, g)); S.stage('T', s2, T, S.span('g of T', B6, fJ(T)), S.span('m of T', B6, [-v for v in fx(T, s2)]))
    cH = ap(In(X1), J(Jq)) / rec.nonzero('first part: E_W(JJq)', ap(E(W), J(Jq))); H = comb([1, -cH], [In(X1), E(W)])[:8]; s3 = ap(H, [0] + Jq) / rec.nonzero('first part: H(Jq)', ap(H, Jq)); B6 = B6 + ['T']
    S.stage('H', s3, H, S.span('g of H', B6, fJ(H)), S.span('m of H', B6, [-v for v in fx(H, s3)]))
    S.stage('W', W, E(W)[:8], S.span('g of W', B6 + ['H'], In(W)[:7]), None); IX1 = comb([1, cH], [R['H'][1], R['W'][1]])
    S.stage('X1', X1, E(X1), IX1, None); S.stage('X2', X2, E(X2), comb([1] + co, [R['T'][1], R['X1'][1], IX1, R['W'][1]]), None); assert S.n == 18
    B7 = ['E0', 'E1', 'mu0', 'T', 'H', 'W', 'X1', 'X2']; B = [S.span('coefficient row %d' % d, B7, [F.of(int(k == d)) for k in range(8)]) for d in range(8)]
    return S, B, (s2, s3)

def second_part(F, rec, seed, d, w, m, X, sig1):
    """Section 4: linear system with 13 stages in the variable s = 1 - t. X = [X1..X4]; X5 = 1 - w. psi(f) = integral over [0,1] of pi(1-s) f(s)"""
    A0, b0 = seed; S = Sys(F, rec, [[d * x for x in r] for r in A0], [d * x for x in b0], False, 'second part: '); R = S.rows; X = list(X) + [1 - w]; n = 12
    p = pmul([F.of(1), F.of(-1)], [F.of(1)])                                 # pi(1-s) = (1-s)(1-m1-s)(1-m2-s)(1-m3-s)
    for x in m: p = pmul(p, [1 - x, F.of(-1)])
    psi = [None] * 6
    for i in range(5, -1, -1):
        psi[i] = [ap([F.of(Q(1, k + l + 1)) for l in range(len(p))], p) for k in range(n)]
        if i: p = pmul(p, [-X[i - 1], F.of(1)])
    R['E0'] = (ev(F, F.of(0), n), S.unit(0)); R['Ed'] = (ev(F, d, n), S.unit(4)); R['mu'] = (integral(F, d, n), [d * x for x in b0] + [0])
    for k in 'E0', 'Ed': R[k] = (R[k][0], [x if x.size() else 0 for x in R[k][1]])
    q = pmul([0, -d, F.of(1)], [-d, F.of(2)]); Jq = J(q); sq = [0] + q; g = padd(sq, q, -sig1); rec.nonzero('second part: d', d)
    cols = [[F.of(x[k] if k < len(x) else 0) for x in ([1], [0, 1], q, sq, Jq)] for k in range(5)]; nu = solve(F, rec, 'functional of Sigma', cols, [F.of(0), F.of(0), F.of(1), F.of(sig1), F.of(0)])
    B3 = ['E0', 'Ed', 'mu']; S.stage('S', F.of(sig1), nu, S.span('g of S', B3, fJ(nu)), S.span('m of S', B3, [-v for v in fx(nu, sig1)]))
    T = fJ(psi[1])[:6]; H = psi[0][:6]; B4 = ['E0', 'Ed', 'S']; s2 = ap(T, [0] + g) / rec.nonzero('second part: T((s-sigma1)q)', ap(T, g)); S.stage('T', s2, T, S.span('g of T', B4, fJ(T)), S.span('m of T', B4, [-v for v in fx(T, s2)]))
    B4 = B4 + ['T']; s3 = ap(H, [0] + Jq) / rec.nonzero('second part: H(Jq)', ap(H, Jq)); r = S.stage('H', s3, H, S.span('g of H', B4, fJ(H)), S.span('m of H', B4, [-v for v in fx(H, s3)])); B5 = ['E0', 'T', 'H']
    for i in range(1, 6):
        gi = R['T'][1] if i == 1 else S.span('g of chain stage %d' % i, B5[:6], fJ(psi[i])[:6]); r = S.stage('P%d' % i, X[i - 1], psi[i][:7], gi, [-v for v in r]); B5.append('P%d' % i)
    assert S.n == 13; B = [S.span('coefficient row %d' % k, B5[:6], [F.of(int(k == l)) for l in range(6)]) for k in range(6)]; rho = r
    al = solve(F, rec, 'null row of order 6', [psi[i][:7] for i in range(1, 6)], [F.of(int(k == 0)) for k in range(7)]); eps = comb([F.of(1)] + [-a for a in al], [R['E0'][1]] + [R['P%d' % i][1] for i in range(1, 6)])
    rec.nonzero('second part: last entry of the null row', eps[12]); return S, B, rho, eps, psi, (s2, s3)

def join(F, rec, S1, B1, a, marks, iW, w, S2, B2, rho, eps):
    """Section 2, Theorem F: n = 8, e = 5. marks: list of (node, stage) including (0, stage 1). Stage iW of the first part is the first stage of the second part"""
    n1, n2 = S1.n, S2.n; N = n1 + n2 - 1; zero = [F.of(0)] * N; unit = lambda i: [F.of(int(j == i)) for j in range(N)]; add = lambda u, v, c=1: [x + c * y for x, y in zip(u, v)]; ext = lambda r: [F.of(x) for x in r] + [F.of(0)] * (N - len(r))
    def at(Y, t):
        r = list(Y[-1])
        for c in Y[-2::-1]: r = [x * t + y for x, y in zip(r, c)]
        return r
    A = [ext([a * x for x in r]) for r in S1.A]; Y = [list(zero)]; ia = F.of(1)
    for k in range(8): Y.append(ext([x * ia * Q(1, k + 1) for x in B1[k]])); ia = ia / a
    L = []
    for i, (x, _) in enumerate(marks):
        p = [F.of(1)]
        for j, (y, _) in enumerate(marks):
            if j != i: f = rec.nonzero('difference of the marks %d, %d' % (i, j), x - y); p = pmul(p, [-y / f, F.of(1) / f])
        L.append(p)
    cor = [add(A[s], at(Y, x), -1) for x, s in marks]
    for i in range(1, len(marks)):
        for k, c in enumerate(L[i]): Y[k] = add(Y[k], cor[i], c)
    dY = [[x * k for x in Y[k]] for k in range(1, 9)]; Fm = [add(unit(s), at(dY, x), -1) for x, s in marks]; Fp = [list(zero) for _ in marks]
    for i in range(len(marks)):
        for k, c in enumerate(L[i]): Fp[k] = add(Fp[k], Fm[i], c)
    beta = lambda i, k: Q(_fact(i) * _fact(k), _fact(i + k + 1)); mom = []     # mom[i] = integral of (1-t)^i J F_pi
    for i in range(6):
        u = list(zero)
        for k in range(len(marks)): u = add(u, Fp[k], beta(i, k + 1) * Q(1, k + 1))
        mom.append(u)
    b = at(Y, F.of(1)); G = []; zs = []; st = []
    for k in range(len(marks)): b = add(b, Fp[k], Q(1, k + 1))
    for f in range(n2):
        r = n2 - 1 - f; x = 1 - S2.c[r]; pi = F.of(1)
        for y, _ in marks: pi = pi * (x - y)
        z = rec.nonzero('rho at stage %d of the second part' % (r + 1), rho[r]) / rec.nonzero('pi at the node of stage %d of the second part' % (r + 1), pi); zs.append(z); v = list(zero)
        for i in range(6): v = add(v, mom[i], B2[i][r])
        if f == 0:
            rec.zero('node of the common stage', x - w); eta = add([z * y for y in add(A[iW], at(Y, w), -1)], v, -1); U = A[iW]; me = iW
        else:
            v = add(v, eta, eps[r] / eps[n2 - 1])
            for j in range(f): v = add(v, G[j], S2.A[n2 - 1 - j][r])
            U = add(at(Y, x), [y / z for y in v]); me = n1 + f - 1; t = -x
            for y in U: t = t + y
            rec.zero('row sum', t)
            for j in range(me, N): rec.zero('explicit', U[j])
            U = U[:me] + [F.of(0)] * (N - me); A.append(U)
        st.append(me); G.append([z * y for y in add(add(unit(me), at(dY, x), -1), at(Fp, x), -1)]); b = add(b, G[-1], S2.zeta[r])
    return A, b, zs

def _fact(n): return 1 if n < 2 else n * _fact(n - 1)

def method(F, rec, sq21, sol, par):
    """sol = d, w, m1, m2, m3, X2, X3, X4 (solution of the equations); par: free parameters"""
    d, w = sol[0], sol[1]; m = list(sol[2:5]); i, j, k = par['roles']; a = m[i]; rec.nonzero('a', a)
    S1, B1, n1 = first_part(F, rec, sq21, m[j] / a, m[k] / a, w / a, F.of(par['s1']), par['nuS']); S2, B2, rho, eps, psi, n2 = second_part(F, rec, rk4(*par['seed']), d, w, m, [F.of(par['X1'])] + list(sol[5:8]), F.of(par['sigma1']))
    if par.get('null5'):                                                     # negative control: a null row of order 5 only
        r5 = S2.span('control', ['E0', 'T', 'H', 'P1', 'P2', 'P3'], psi[5][:6]); eps = [x - y for x, y in zip(S2.rows['P5'][1], r5)]
    marks = [(F.of(0), 0), (a, 11), (m[j], 16), (m[k], 17)]; return join(F, rec, S1, B1, a, marks, 15, w, S2, B2, rho, eps) + (S1, S2, rho, eps)
