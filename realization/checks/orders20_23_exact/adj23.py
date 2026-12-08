"""Order 23, second part: 38 equations in 38 unknowns, the conditions themselves (the authors eliminate to seven equations), uniform in the marks of p23.py. Unit s of the opening.
Unknowns: d, a, x3..x6, y2 (x1, x2 fixed at the stored decimals); node y1 of W1;
W2 = psi2 J + p.(psi1 J, psi0, psi1); W3 = psi3 J + q.(psi2 J, psi1 J, psi0, psi1, psi2); n' = psi4 J + r.(psi2 J, psi1 J, psi0, psi1, psi2, psi3); psi5 J = w.(T4, psi4) on s P_9 (nine coefficients);
g = J^2 b + ka J^2 u; h in U(9) of the opening modulo g, one coefficient 1 (six coefficients).
Equations: W3 = 0 on JG (5); W2 = 0 on J^2 F, (s-y2)JF, g (5); W1 = psi1 J is 0 on Jg, Jh, (s-y1)g, (s-y1)h (4); W2, W3 = 0 on h, sh, Jh (6); n' = 0 on JG, Jh, h, sh (8); psi5 J (10).
usage: adj23.py CHAIN.json PRED.pkl OUT.pkl BITS [controls]"""
import sys, pickle
from opening import *
NM = 'd a x3 x4 x5 x6 y2 y1 p1 p2 p3 q1 q2 q3 q4 q5 r1 r2 r3 r4 r5 r6 w1 w2 w3 w4 w5 w6 w7 w8 w9 ka h1 h2 h3 h4 h5 h6'.split()
def loadx(t): m, r = R(t[0]), R(t[1]); return blow(m, r*R('1.0001')+R('1e-1240')*abs(m))
def setup(chain, pred):
    global u, b, F2, G, U9, us, bs, dat, ratios, PR, K, HI
    K = root_k(); u, b, *_ = polynomials(K); F2 = [J(u), J(b)]; G = [J(J(u)), J(J(b)), J(u), J(b), shift(J(u))]; U9 = G+[u, shift(u), shift(shift(u)), b, shift(shift(b))]; dat = json.load(open(chain)); PR = [[[loadx(t) for t in r] for r in M] for M in pickle.load(open(pred, 'rb'))]; ratios = PR[2][0]
    # a basis of U(9): G and three more of u, su, s^2 u, b, s^2 b (dimension 8 is exact, exact_opening.py); certified by a regular minor
    for c in ((5, 6, 8), (5, 6, 7), (6, 7, 8), (5, 8, 9)):
        B = U9[:5]+[U9[i] for i in c]; M = [[coef(p, i) for p in B] for i in range(1, 10)]
        try: ids = pick(M, 8); solve([M[i] for i in ids], [[int(i == 0)] for i in range(8)]); U9 = B; break
        except ZeroDivisionError: continue
    else: raise ArithmeticError
def psi(d, a, xs):
    """psi_0..psi_6 on monomials of s (common factor: int over [0,1] instead of [0,1/d])"""
    pi = prod(*[[1-m, R(-1)] for m in [R(0), a]+[a*t for t in ratios]]); dp = pows(1/d, 19); f = [[dot(pi, [Fr(1, i+j+1) for j in range(len(pi))])*dp[i] for i in range(19)]]
    for x in reversed(xs): f.insert(0, ns(f[0], x))
    return f
def objects(v):
    d, a, x3, x4, x5, x6, y2, y1 = v[:8]; f = [t[:12] for t in psi(d, a, [X1, X2, x3, x4, x5, x6])]; i = [None]+[nJ(t) for t in f[1:]]; P_ = lambda c, *B: comb(*zip([R(1)]+list(c), B)); W2 = P_(v[8:11], i[2], i[1], f[0], f[1]); W3 = P_(v[11:16], i[3], i[2], i[1], f[0], f[1], f[2]); n = P_(v[16:22], i[4], i[2], i[1], f[0], f[1], f[2], f[3])
    g = comb((R(1), J(J(b))), (v[31], J(J(u)))); o = ORD; h = comb((R(1), U9[o[0]]), *zip(v[32:38], [U9[k] for k in o[1:]])); return f, i, [t[:11] for t in (W2, W3, n)], g, h
def system(v):
    y2, y1 = v[6:8]; f, i, (W2, W3, n), g, h = objects(v); W1 = i[1][:11]; JG = [J(t) for t in G]; JF = [J(t) for t in F2]; eq = [ap(W3, t) for t in JG]+[ap(W2, J(t)) for t in JF]+[ap(W2, sh(t, y2)) for t in JF]+[ap(W2, g)]+[ap(W1, t) for t in (J(g), J(h), sh(g, y1), sh(h, y1))]+[ap(W, t) for W in (W2, W3) for t in (h, shift(h), J(h))]+[ap(n, t) for t in JG+[J(h), h, shift(h)]]
    T = [f[0], f[1], f[2], f[3], i[1], i[2], i[3], i[4], f[4]]; return eq+[(i[5][k]-dot(v[22:31], [t[k] for t in T]))*SC for k in range(1, 11)]
ORD = [5, 6, 7, 2, 3, 4, 0]; SC = 1                         # h: coefficients on U9[ORD]; U9[1] = J^2 b is left out (modulo g)
def ls(M, b):
    """solution of a consistent overdetermined system, midpoints"""
    M = [[mid(x) for x in r] for r in M]; b = [mid(x) for x in b]; ids = pick(M, len(M[0])); return [x.mid() for x in solve1([M[i] for i in ids], [b[i] for i in ids])]
def start():
    global X1, X2, ORD
    xs = list(map(R, dat['x'])); X1, X2 = xs[:2]; d, a = R(dat['d']), R(dat['marks'][0]); y2 = R(dat['stages'][6][1]); z = [R(0)]; f = [t[:12] for t in psi(d, a, xs)]; i = [None]+[nJ(t) for t in f[1:]]; JG = [J(t) for t in G]; JF = [J(t) for t in F2]; v = [d, a]+xs[2:]+[y2]+z*31
    fit = lambda top, B, ps: ls([[ap(t[:11], p) for t in B] for p in ps], [-ap(top[:11], p) for p in ps]); v[8:11] = fit(i[2], [i[1], f[0], f[1]], [J(t) for t in JF]+[sh(t, y2) for t in JF]); v[11:16] = fit(i[3], [i[2], i[1], f[0], f[1], f[2]], JG); W2, W3, _ = objects(v)[2]; v[31] = -ap(W2, JF[1])/ap(W2, JF[0]); B = [U9[k] for k in ORD]; laws = [(W, op) for W in (W2, W3) for op in (lambda p: p, shift, J)]
    C = [[ap(W, op(p)) for p in B] for W, op in laws]; v[32:38] = solve1([r[1:] for r in C], [-r[0] for r in C]); g, h = objects(v)[3:]; W1 = i[1][:11]; v[7] = ap(W1, shift(h))/ap(W1, h); v[16:22] = fit(i[4], [i[2], i[1], f[0], f[1], f[2], f[3]], JG+[J(h), h, shift(h)]); T = [f[0], f[1], f[2], f[3], i[1], i[2], i[3], i[4], f[4]]; v[22:31] = ls([[t[k] for t in T] for k in range(1, 11)], [i[5][k] for k in range(1, 11)]); return [mid(x) for x in v]
def dumpx(x): x = val(x); return x.mid().str(1250, radius=False), x.rad().mag().str(10, radius=False)
if __name__ == '__main__':
    setprec(int(sys.argv[4])); setup(*sys.argv[1:3]); v = start(); f0 = system(v); print('   38 equations, start: max|F|', small(biggest(f0)), '; numbers', len(f0), len(v), '; distance of the marks from the stored ones', small(biggest([r-R(m)/R(dat['marks'][0]) for r, m in zip(ratios, dat['marks'][1:])]))); v = newton(system, v, 5)
    if sys.argv[5:] == ['controls']:
        eps = R('1e-40')
        def attempt(name, f):
            try: f(); print('   CONTROL', name, ': PASSED')
            except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e)
        attempt('unchanged', lambda: krawczyk(system, v, '1e-85'))
        for i in (0, 5, 6, 10, 30, 37): attempt('center, unknown %s + 1e-40' % NM[i], lambda: krawczyk(system, v[:i]+[v[i]+eps]+v[i+1:], '1e-85'))
        for i in (0, 7, 9, 10, 11, 13, 14, 20, 26, 27, 37): attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda w: [x+eps if k == i else x for k, x in enumerate(system(w))], v, '1e-85'))
        for i in range(4): old = ratios[i]; ratios[i] = old+eps; attempt('mark %d + 1e-40' % (i+3), lambda: krawczyk(system, v, '1e-85')); ratios[i] = blow(old, '1e-75'); attempt('mark %d known only to 1e-75' % (i+3), lambda: krawczyk(system, v, '1e-85')); ratios[i] = old
        sys.exit()
    krawczyk(system, v, '1e-85'); V = krawczyk(system, v, '1e-160')
    for n_, x in zip(NM, V): print('     %-4s %s' % (n_, x.str(30)))
    pickle.dump([dumpx(x) for x in V], open(sys.argv[3], 'wb'))
