"""Order 15 with 30 stages (K = 7, e = 5; marks 0, m1, m2, m3 of order 8 and w of order 7; chain of 4; ../explicit/NOTES.md, Sections 6 and 8).
python3 build15.py line seeds4.jsonl seedline out.txt [a_index s_first s_second x1]
line: of candidates/red3b_br0_1.jsonl. Both parts are built and tested alone; the joining is solved as a linear system (joinlin.py)."""
import json
from parts import *
from seedlin import hp_refine
import numpy as np, gmpy2
from gmpy2 import mpfr
from joinlin import join_linear

def leg01(n):
    """orthonormal Legendre polynomials on [0,1], degrees 0..n, as coefficient lists"""
    L = [[mpf(1)], [mpf(-1), mpf(2)]]
    for k in range(1, n): L.append(padd([c * (2 * k + 1) / (k + 1) for c in pmul(L[k], [mpf(-1), mpf(2)])], L[k - 1], -mpf(k) / (k + 1)))
    return [[c * mp.sqrt(2 * k + 1) for c in p] for k, p in enumerate(L)]

class Par15:
    def __init__(s, v, I=4):
        s.d, s.w, s.al = v[:3]; s.m = list(v[3:6]); s.x = list(v[6:]); s.I = I; s.marks = [mpf(0), s.w] + s.m; w = [mpf(1)]
        for m in s.marks: w = pmul(w, [1 - m, -s.d])
        R = 1 / s.d; s.psi = [None] * (I + 1)
        for i in range(I, -1, -1):
            s.psi[i] = [mp.fsum(c * R ** (k + j + 1) / (k + j + 1) for j, c in enumerate(w)) for k in range(LN)]
            if i: w = pmul(w, [-s.x[i - 1], mpf(1)])
        s.P0 = s.psi[0]; s.P1 = fJ(s.psi[1])

def res15(v, q, U0, LG):
    P = Par15(v); val = lambda p, t: mp.polyval(p[::-1], t); c = [mp.sqrt(2 * k + 1) for k in range(7)] + [mpf(0), P.al]; c[7] = -mp.fsum(c[k] * LG[k][0] for k in range(9)) / LG[7][0]
    Pm = [mpf(0)]
    for k in range(9): Pm = padd(Pm, LG[k], c[k])
    r = [val(Pm, m) for m in P.m]; Jq = J(q); T = P.P1; r += [app(T, Jq), app(T, J(Jq)), app(T, J([mpf(0)] + q))]; L = U0
    for f in (P.P1, P.P0, P.psi[1]): L = cut(L, f)
    f = fJ(P.psi[2]); r += [app(f, L[0]), app(f, L[1])]; L = cut(L, P.psi[2]); r.append(app(fJ(P.psi[3]), L[0])); return r

def first15(a, X1, X2, W, s1):
    """seed: Cooper and Verner; marks divided by a"""
    K = 7; q = seedU(8, 5)[0]; A, b = cv8(); S = Sys(A, b, 8, True); n = 20; I = lambda x: I_(x, n); E = lambda x: E_(x, n); Jq = J(q); g = tx(q, s1); js = range(4, 9)
    S.stage(s1, 6, functional([(Jq, 0), (g, 0), (q, 1)], 6)); rest = [E(X1), I(X1), E(W)]; C = [Jq, J(Jq), J([mpf(0)] + q)]; c, _ = solve([[app(f, u) for f in rest] for u in C], [app(I(X2), u) for u in C])
    T = lin((1, I(X2)), *[(-y, f) for y, f in zip(c, rest)]); s2 = app(T, [mpf(0)] + g) / app(T, g); S.stage(s2, 7, T)
    H = lin((1, I(X1)), (-app(I(X1), J(Jq)) / app(E(W), J(Jq)), E(W))); s3 = app(H, [mpf(0)] + Jq) / app(H, Jq); S.stage(s3, 7, H); print("  nodes s1, s2, s3 of the first part:", [mp.nstr(x, 8) for x in (s1, s2, s3)], dims(S, js))
    S.stage(W, 7, E(W)); S.stage(X1, 8, E(X1)); S.stage(X2, 8, E(X2)); print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r in S.A for v in r), 4)); assert not S.U(K)
    return S, [(mpf(1), 11), (X1, S.n - 2), (X2, S.n - 1)], S.n - 3

def second15(P, seed, s1):
    e = 5; q = seedU(4, 3)[0]; S = Sys(seed[0], seed[1], 4, False); Jq = J(q); g = tx(q, s1); js = range(2, 7); S.stage(s1, 4, functional([(Jq, 0), (g, 0), (q, 1)], 4))
    T = P.P1; s2 = app(T, [mpf(0)] + g) / app(T, g); S.stage(s2, 5, T); H = P.P0; s3 = app(H, [mpf(0)] + Jq) / app(H, Jq); r = S.stage(s3, 5, H); print("  nodes s1, s2, s3 of the second part:", [mp.nstr(x, 8) for x in (s1, s2, s3)], dims(S, js))
    for i in range(1, P.I + 1): r = S.stage(P.x[i - 1], 6, P.psi[i], mp_row=[-c for c in r])
    print("  front complete:", dims(S, js), "stages", S.n); assert not S.U(e); return S, r

if __name__ == '__main__':
    mp.mp.dps = 140; gmpy2.get_context().precision = 466; ln = int(sys.argv[1]); o = sys.argv[5:]; ai = int(o[0]) if o else 2; sf = mpf(o[1]) if len(o) > 1 else mpf('0.3'); ss = mpf(o[2]) if len(o) > 2 else mpf('0.6')
    c = json.loads(open('candidates/red3b_br0_1.jsonl').read().splitlines()[ln - 1]); v = [mpf(x) for x in c['v']]; q = seedU(4, 3)[0]; U0 = seedU(4, 5); LG = leg01(8); assert len(U0) == 5
    if len(o) > 3: v[6] = mpf(o[3])
    v = newton(lambda u: res15(u, q, U0, LG), v, fixed=(6,)); P = Par15(v); print("d", mp.nstr(P.d, 12), "marks", [mp.nstr(x, 12) for x in P.marks], "chain", [mp.nstr(x, 12) for x in P.x])
    a = P.m[ai]; X = [m / a for i, m in enumerate(P.m) if i != ai]; S1, marks, sw = first15(a, X[0], X[1], P.w / a, sf); test_first(S1, 7, marks)
    L = json.loads(open(sys.argv[2]).read().splitlines()[int(sys.argv[3]) - 1]); assert L['Q'] == 4; seed = hp_refine(np.array(L['v']), 4, 4, []); print(" seed nodes", [mp.nstr(mp.fsum(r), 6) for r in seed[0]], "weights", [mp.nstr(x, 5) for x in seed[1]])
    S2, rho = second15(P, seed, ss); test_second(S2, P, rho, 5); print(" rho", [mp.nstr(x, 4) for x in rho]); print(" nodes 1 - d tau", [mp.nstr(1 - P.d * x, 6) for x in S2.c])
    g = lambda x: mpfr(mp.nstr(x, 139)); n2 = S2.n; A1 = np.array([[g(a * x) for x in r] for r in S1.A], object); A2 = np.array([[g(P.d * S2.A[n2 - 1 - j][n2 - 1 - i]) for j in range(n2)] for i in range(n2)], object)
    X2 = np.array([g(1 - P.d * x) for x in S2.c[::-1]], object); b2 = np.array([g(x) for x in S2.z[::-1]], object)
    for ex in (8, 7):
        R = join_linear(A1, A2, X2, b2, 15, ex)
        if R is None: print(" ex", ex, ": no solution"); continue
        A, b, info = R; Am = [[mpf(str(x)) for x in r] for r in A]; bm = [mpf(str(x)) for x in b]; print(" joined: %d stages, max|a| %s max|b| %s" % (len(bm), mp.nstr(max(abs(x) for r in Am for x in r), 4), mp.nstr(max(map(abs, bm)), 4)))
        write(sys.argv[4], Am, bm, ["explicit Runge-Kutta method, %d stages, constructed for classical order 15; numerical, 80 digits" % len(bm), "layout: a i j value, b i value (1-based)",
              "first part: dense order 8 with 18 stages, seed: Cooper and Verner, order 8; second part after M. Moenius, doi:10.5281/zenodo.24887326", "structure suggested by D. K. Zhang's methods (dzhang314/RKResearch); candidate red3b_br0_1.jsonl line %d" % ln]); break
