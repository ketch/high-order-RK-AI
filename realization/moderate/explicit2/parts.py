"""Stage-by-stage construction of both parts, tests of each part alone, and the joining (Theorem E of ../../nonlinear/build/NOTES.md)."""
from first import *
from real import trees

def functional(conds, j):
    """functional on P_j of least norm with nu(u) = value for the pairs (u, value) in conds"""
    M = [[u[d] if d < len(u) else mpf(0) for d in range(j + 1)] for u, _ in conds]; b = [mpf(v) for _, v in conds]; m = len(M); G = mp.matrix(m, m)
    for i in range(m):
        for k in range(m): G[i, k] = dot(M[i], M[k])
    y = mp.lu_solve(G, mp.matrix(b)); return [mp.fsum(y[i] * M[i][d] for i in range(m)) for d in range(j + 1)]

def dims(S, js): return {j: len(S.U(j)) for j in js}

def build_first(K, w, seed, last=None, verbose=True):
    """w = x1, x2, s, h1, h2. seed = (A, b) of order QSEED[K]. Returns the system (unscaled, seed on [0,1]) and the stage numbers of the marks 1, x1, x2, (x3)"""
    x1, x2, s, h1, h2 = w; Q = QSEED[K]; q = seedU(Q, K - 2)[0]; S = Sys(seed[0], seed[1], Q, True); n = 20; marks = [(mpf(1), S.n - 1)]; js = range(K - 3, K + 2)
    if verbose: print(" first part, dimensions of U(j):", dims(S, js))
    nu = functional([(J(q), 0), (tx(q, s), 0), (q, 1)], K - 1); S.stage(s, K - 1, nu)
    T = lin((1, I_(x2, n)), (-h1, I_(x1, n)), (-h2, E_(x1, n))); S.stage(s, K, T); S.stage(x1, K, I_(x1, n))
    if verbose: print("  after S, T, H:", dims(S, js))
    S.stage(x1, K + 1, E_(x1, n)); marks.append((x1, S.n - 1)); S.stage(x2, K + 1, E_(x2, n)); marks.append((x2, S.n - 1))
    U = S.U(K); assert len(U) == 1; x3 = None
    if K == 8:
        if verbose: print("  after the marks x1, x2:", dims(S, js))
        g = J(U[0]); z = mp.polyroots([c for c in g[::-1]][0:], maxsteps=500, extraprec=400)
        good = [mp.re(r) for r in z if abs(mp.im(r)) < TOL() and min(abs(r - y) for y in (0, 1, x1, x2)) > mpf('1e-8')]; print("  roots of J u:", [mp.nstr(r, 8) for r in z]); assert good
        x3 = min(good, key=lambda r: abs(r - last)) if last is not None else good[0]; S.stage(x3, K + 1, E_(x3, n)); marks.append((x3, S.n - 1))
    else: S.stage(last, K, E_(last, n))
    if verbose: print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r in S.A for v in r), 4))
    assert not S.U(K); return S, marks

def test_first(S, K, marks):
    """all trees through order K+1: marks have errors O(h^(K+2)); the rows B_d give y' modulo h^(K+2)"""
    n = S.n; A = S.A; N = K + 1; B = [S.row(K, [mpf(1) if i == d else mpf(0) for i in range(K + 1)]) for d in range(K + 1)]; U = {}; g = {}; we = wm = mpf(0); v = [99] * n; cnt = 0
    for k in range(1, N + 1):
        U[k] = []; g[k] = []
        for t in trees(k):
            X = [mpf(1)] * n; ga = mpf(k)
            for a, i in t: X = [x * y for x, y in zip(X, U[a][i])]; ga *= g[a][i]
            cnt += 1
            for d in range(K + 1): we = max(we, abs(dot(B[d], X) - (mpf(k) / ga if d == k - 1 else 0)))
            u = [mp.fsum(r[j] * X[j] for j in range(n) if r[j]) for r in A]; U[k].append(u); g[k].append(ga)
            for s in range(n):
                if v[s] == 99 and abs(u[s] - S.c[s] ** k / ga) > TOL(): v[s] = k
            for x, s in marks: wm = max(wm, abs(u[s] - x ** k / ga))
    print(" TEST first part: %d trees through order %d; dense output defect %s, defect at the marks %s" % (cnt, N, mp.nstr(we, 3), mp.nstr(wm, 3))); print("  valuations of the stage errors (99: more than %d):" % N, v)
    assert we < TOL() and wm < TOL(); return B

def build_second(P, T1, T2, T3, s6, seed, e, verbose=True):
    """seed (A, b): order SEED[e] for linear problems. Returns the system (time tau) and the row rho of the last stage"""
    Q = SEED[e]; q = seedU(Q, e - 3)[0]; s = P.s; S = Sys(seed[0], seed[1], Q, False); js = range(e - 4, e + 2); Jq = J(q); b = tx(q, s[0])
    if verbose: print(" second part, dimensions of U(j):", dims(S, js))
    S.stage(s[0], e - 2, functional([(Jq, 0), (b, 0), (q, 1)], e - 2))
    S.stage(s[1], e - 1, functional([(Jq, 0), (J(Jq), 0), (J(b), 0), (tx(b, s[1]), 0), (b, 1)] if independent([Jq, J(Jq), J(b), tx(b, s[1]), b]) else None, e - 1))
    S.stage(s[2], e - 1, functional([(J(Jq), 0), (tx(Jq, s[2]), 0), (padd(tx(b, s[1]), Jq, P.h), 0), (Jq, 1)], e - 1))
    if verbose: print("  after S, T6, H6:", dims(S, js))
    S.stage(s[3], e, T1); S.stage(s[4], e, T2); r = S.stage(s6, e, T3)
    if verbose: print("  after T1, T2, T3:", dims(S, js))
    if P.br == 1: r = S.rows[-2][2]                              # the row for P0 belongs to T2
    for i in range(1, P.I + 1):
        r = S.stage(P.x[i - 1], e + 1, P.psi[i], mp_row=[-c for c in r])
    if verbose: print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r_ in S.A for v in r_), 4))
    assert not S.U(e); return S, r

def independent(L):
    n = max(map(len, L)); return len(rref([u + [mpf(0)] * (n - len(u)) for u in L])[1]) == len(L)

def test_second(S, P, rho, e):
    """(H1), (H2) for all words: rho C^i w(A,C) z = psi(t^i w(J,t)1), |w| <= e+1 for i < I, |w| <= e for i = I; and the coefficient rows of order e"""
    n = S.n; W = [(list(S.z), mpf(1))]; worst = mpf(0); wb = mpf(0); B = [S.row(e, [mpf(1) if i == d else mpf(0) for i in range(e + 1)]) for d in range(e + 1)]; cnt = 0; ctrl = mpf(0)
    for k in range(e + 2):
        if k:
            X = []
            for x, g in W: X += [([mp.fsum(r[j] * x[j] for j in range(n) if r[j]) for r in S.A], g / k), ([a * b for a, b in zip(S.c, x)], g)]
            W = X
        for x, g in W:
            cnt += 1
            for i in range(P.I + 1):
                d = abs(mp.fsum(rho[s] * S.c[s] ** i * x[s] for s in range(n)) - g * P.psi[P.I][k + i])
                if k <= e or i < P.I: worst = max(worst, d)
                else: ctrl = max(ctrl, d)
            if k <= e:
                for d in range(e + 1): wb = max(wb, abs(dot(B[d], x) - (g if d == k else 0)))
    print(" TEST second part: %d words; defect of (H1), (H2) %s; coefficient rows %s; control (i = I, one letter more) %s" % (cnt, mp.nstr(worst, 3), mp.nstr(wb, 3), mp.nstr(ctrl, 3))); assert worst < TOL() and wb < TOL(); return B

def join(S1, a, marks, B1, K, S2, rho, B2, P, e):
    """Theorem E with all marks existing (g' = 0). Returns A, b"""
    n1, n2 = S1.n, S2.n; n = n1 + n2; zero = [mpf(0)] * n; d = P.d; unit = lambda i: [mpf(1) if j == i else mpf(0) for j in range(n)]
    ext = lambda r: list(r) + [mpf(0)] * (n - len(r)); add = lambda u, w, c=1: [x + c * y if y else x for x, y in zip(u, w)]; val = lambda Y, t: [mp.fsum(Y[k][j] * t ** k for k in range(len(Y))) for j in range(n)]
    A1 = [ext([a * v for v in r]) for r in S1.A]; N = K + 1; X = [mpf(0)] + [a * x for x, _ in marks]; st = [0] + [s for _, s in marks]; g = len(X)
    for x, m in zip(X, P.marks): assert abs(x - m) < TOL(), "marks of the two parts differ"
    Y = [list(zero)] + [ext([v / a ** k / (k + 1) for v in B1[k]]) for k in range(N)]                        # coefficients of t^0..t^N
    Lg = []
    for i in range(g):
        p = [mpf(1)]
        for j in range(g):
            if j != i: p = pmul(p, [-X[j] / (X[i] - X[j]), 1 / (X[i] - X[j])])
        Lg.append(p)
    corr = [add(A1[st[i]], val(Y, X[i]), -1) for i in range(g)]
    for i in range(1, g):
        for k, c in enumerate(Lg[i]): Y[k] = add(Y[k], corr[i], c)
    for i in range(g): assert max(map(abs, add(A1[st[i]], val(Y, X[i]), -1))) < TOL()
    dY = [[k * v for v in Y[k]] for k in range(1, N + 1)]; Fx = [add(unit(st[i]), val(dY, X[i]), -1) for i in range(g)]; Fp = [list(zero) for _ in range(g)]
    for i in range(g):
        for k, c in enumerate(Lg[i]): Fp[k] = add(Fp[k], Fx[i], c)
    JF = [list(zero)] + [[v / (k + 1) for v in Fp[k]] for k in range(g)]
    bt = lambda i, k: mp.beta(i + 1, k + 1)                                                                # integral of (1-t)^i t^k
    mom = []
    for i in range(e + 1):
        u = list(zero)
        for k in range(1, g + 1): u = add(u, JF[k], bt(i, k))
        mom.append(u)
    rev = [n2 - 1 - s for s in range(n2)]; A = list(A1); G = []; b = val(Y, mpf(1)); zs = []; bad = []
    for k in range(g): b = add(b, Fp[k], mpf(1) / (k + 1))
    for s in range(n2):
        q = rev[s]; x = 1 - d * S2.c[q]; pi = mp.fprod(x - m for m in X); r = d * rho[q]; z = r / pi if abs(pi) > TOL() else (mpf(1) if abs(r) < TOL() else None)
        assert z is not None and abs(z) > TOL(), ("(H3) fails at stage", q + 1, mp.nstr(r, 5), mp.nstr(pi, 5)); zs.append(z); w = list(zero)
        for i in range(e + 1): w = add(w, mom[i], B2[i][q] / d ** i)
        for j in range(s):
            c = d * S2.A[rev[j]][q]
            if c: w = add(w, G[j], c)
        U = add(val(Y, x), w, 1 / z); assert all(abs(U[j]) < TOL() for j in range(n1 + s, n)); assert abs(mp.fsum(U) - x) < TOL() * max(1, max(map(abs, U))), "row sum"; A.append(U)
        kY = add(add(unit(n1 + s), val(dY, x), -1), val(Fp, x), -1); G.append([z * v for v in kY]); b = add(b, G[-1], S2.z[q])
    print(" joined:", n, "stages; scalings z from %s to %s; max|a| %s, max|b| %s" % (mp.nstr(min(map(abs, zs)), 3), mp.nstr(max(map(abs, zs)), 3), mp.nstr(max(abs(v) for r in A for v in r), 4), mp.nstr(max(map(abs, b)), 4)))
    print(" nodes of the second part:", [mp.nstr(1 - d * S2.c[q], 5) for q in rev]); assert abs(mp.fsum(b) - 1) < TOL() * max(map(abs, b)); return A, b

def write(fn, A, b, header, digits=80):
    n = len(b)
    with open(fn, 'x') as f:
        for h in header: f.write('# ' + h + '\n')
        for i in range(n):
            for j in range(i):
                if abs(A[i][j]) > mpf(10) ** (-digits): f.write("a %d %d %s\n" % (i + 1, j + 1, mp.nstr(A[i][j], digits)))
        for i in range(n): f.write("b %d %s\n" % (i + 1, mp.nstr(b[i], digits)))
