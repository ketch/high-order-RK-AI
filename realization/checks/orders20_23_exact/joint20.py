"""Order 20, the joint system for the marks: 40 equations in 40 unknowns, the conditions of the stages themselves (the authors eliminate to 13 equations).
Left (17 unknowns, 16 equations): s; alpha (q = alpha B0 + B1 in U6); marks x1, x2, x3; h1, h2 (h3 fixed); M1 = I_x1, M2 = I_x2 + h1 E_x1, M3 = I_x3 + h2 E_x1 + h3 E_x2;
T = M3 + t1 M1 + t2 M2; H1 = M2 + sg M1 (node n1); H2 = M1 (node n2); f, g in U7: after T the kernel U(7) is <f,g>, after H1 it is <f>.
Right (23 unknowns, 24 equations): d, a, x2..x5 (first chain node fixed) and 17 more as in ../order22_exact/b22.py, with the marks 0, a, a x1, a x2, a x3 of the left part.
usage: joint20.py FIRST.json CHAIN.json OUT.pkl BITS [controls]"""
import sys, pickle
from opening import *
def null(M):
    """rational null space, reduced"""
    T = [list(map(Fr, r)) for r in M]; n = len(T[0]); piv = []
    for j in range(n):
        i = next((i for i in range(len(piv), len(T)) if T[i][j]), None)
        if i is None: continue
        r = len(piv); T[r], T[i] = T[i], T[r]; T[r] = [x/T[r][j] for x in T[r]]
        for k in range(len(T)):
            if k != r and T[k][j]: T[k] = [x-T[k][j]*y for x, y in zip(T[k], T[r])]
        piv.append(j)
    out = []
    for j in range(n):
        if j not in piv: v = [Fr(0)]*n; v[j] = Fr(1); out.append(v); [v.__setitem__(p, -T[r][j]) for r, p in enumerate(piv)]
    return out
def Uq(j): return [[R(x) for x in v] for v in null([[int(i == 0) for i in range(j+1)], [1]*(j+1)]+[[Fr(1, i+k+1) for i in range(j+1)] for k in range(9-j)])]
U6, U7, U8 = map(Uq, (6, 7, 8)); assert (len(U6), len(U7), len(U8)) == (2, 4, 6)
E_ = lambda x: pows(x, 8); I_ = lambda x: [t/(i+1) for i, t in enumerate(pows(x, 9)[1:])]
NL = 's alpha x1 x2 x3 h1 h2 t1 t2 sg n1 n2 f1 f2 f3 g1 g2'.split(); NR = 'd a c2 c3 c4 c5 y1 y2 b1 rh th al be X k1 k3 k4 z21 z31 z32 z41 z42 z43'.split()
def marksf(v): x1, x2, x3, h1, h2 = v[2:7]; return I_(x1), comb((R(1), I_(x2)), (h1, E_(x1))), comb((R(1), I_(x3)), (h2, E_(x1)), (h3, E_(x2)))
def left_objects(v):
    t1, t2, sg = v[7:10]; M1, M2, M3 = marksf(v); T = comb((R(1), M3), (t1, M1), (t2, M2)); H1 = comb((R(1), M2), (sg, M1)); q = comb((v[1], U6[0]), (R(1), U6[1])); o = ORD
    f = comb((R(1), U7[o[0]]), (v[12], U7[o[1]]), (v[13], U7[o[2]]), (v[14], U7[o[3]])); g = comb((R(1), U7[o[1]]), (v[15], U7[o[2]]), (v[16], U7[o[3]])); return M1, M2, M3, T, H1, q, f, g
def left(v):
    s, n1, n2 = v[0], v[10], v[11]; M1, M2, M3, T, H1, q, f, g = left_objects(v)
    return [ap(T, sh(u, s)) for u in U7]+[ap(T, J(J(q)))]+[ap(T, f), ap(T, J(f)), ap(T, g), ap(T, J(g)), ap(H1, f), ap(H1, J(f)), ap(H1, J(g)), ap(H1, shift(f)), ap(H1, sh(g, n1)), ap(M1, J(f)), ap(M1, sh(f, n2))]
ORD = [0, 1, 2, 3]
def functionals(a, xs, ratios, n=22):
    pi = prod(*[[1-m, R(-1)] for m in [R(0), a]+[a*t for t in ratios]]); fs = [[dot(pi, [Fr(1, i+j+1) for j in range(len(pi))]) for i in range(n)]]
    for x in reversed(xs): fs.insert(0, ns(fs[0], x))
    return fs                                             # fs[0..5]: f_0..f_5
def polys(v):
    d, b1, rh, th, al, be, X_, k1, k3, k4 = v[0], *v[8:17]; p = pows(1/d, 8); un = lambda f: [c*t*d*d for c, t in zip(f, p)]; u, b = un(us), un(bs); N = J(u); Jb = J(b)
    c = comb((R(1), b), (rh, u), (th, shift(u)), (al, N), (be, Jb)); E = J(comb((R(1), b), (-b1, u))); U = [J(c), sh(c, X_), comb((R(1), J(E)), (-k1, c)), comb((R(1), J(N)), (-k3, E), (-k4, c))]; return u, b, N, E, c, U
def right(v, ratios):
    d, a, c2, c3, c4, c5, y1, y2, b1, rh, th, al, be, X_, k1, k3, k4, z21, z31, z32, z41, z42, z43 = v; fs = functionals(a, [x1c, c2, c3, c4, c5], ratios); u, b, N, E, c, U = polys(v); Z = {1: [], 2: [z21], 3: [z31, z32], 4: [z41, z42, z43]}
    eq = [b1+rh+th*y1, 2*b1+L2+(al+be*b1)*y1, y1*(b1-L1)-d*L0, th*y1*y2-d*L0]
    for f in U:
        g = J(f); F_ = [ap(fs[j], f) for j in range(5)]; eq.append(F_[0]); eq += [ap(fs[i], g)+(dot(Z[i], F_[1:1+len(Z[i])]) if Z[i] else 0) for i in (1, 2, 3, 4)]
    return eq
def system(v): return left(v[:17])+right(v[17:], v[2:5])
def start(A_, D_):
    global ORD, h3
    x = list(map(R, A_['x'])); h3 = x[5]; q = list(map(R, A_['q'])); M = [[u[i] for u in U6] for i in range(7)]; ids = pick(M, 2); w = solve1([M[i] for i in ids], [q[i] for i in ids]); print('   stored q lies in U6 to', small(biggest([dot(w, r)-t for r, t in zip(M, q)]))); s = R(A_['s']); v = [s, w[0]/w[1]]+x[:5]
    M1, M2, M3 = marksf(v); t1, t2 = solve1([[ap(m, sh(u, s)) for m in (M1, M2)] for u in U7[:2]], [-ap(M3, sh(u, s)) for u in U7[:2]]); T = comb((R(1), M3), (t1, M1), (t2, M2)); B = [[ap(T, u), ap(T, J(u))] for u in U7]; C = solve([[B[0][0], B[1][0]], [B[0][1], B[1][1]]], [[-B[2][0], -B[3][0]], [-B[2][1], -B[3][1]]]); F_ = [comb((R(1), U7[2+k]), (C[0][k], U7[0]), (C[1][k], U7[1])) for k in (0, 1)]
    jm = solve([[ap(m, f) for f in F_] for m in (M1, M2)], [[ap(m, J(f)) for f in F_] for m in (M1, M2)]); col = [jm[0][0], jm[1][0]] if abs(jm[0][0])+abs(jm[1][0]) > abs(jm[0][1])+abs(jm[1][1]) else [jm[0][1], jm[1][1]]; f = [C[0][0]*col[0]+C[0][1]*col[1], C[1][0]*col[0]+C[1][1]*col[1], col[0], col[1]]
    print('   det of J on U(7) after T:', small(jm[0][0]*jm[1][1]-jm[0][1]*jm[1][0]), ', trace', small(jm[0][0]+jm[1][1])); ORD = [2, 3, 0, 1] if abs(f[2]) > abs(f[3]) else [3, 2, 0, 1]; o = ORD; fv = [f[i]/f[o[0]] for i in o[1:]]; g = [C[0][o[1]-2], C[1][o[1]-2]]
    v += [t1, t2, R(0), R(0), R(0)]+fv+g; f, g = left_objects(v)[-2:]; v[9] = -ap(M2, f)/ap(M1, f); H1 = left_objects(v)[4]; v[10] = ap(H1, shift(g))/ap(H1, g); v[11] = ap(M1, shift(f))/ap(M1, f); ratios = v[2:5]
    d, a = R(D_['d']), R(D_['marks'][0]); xs = [R(t)*d for t in D_['x']]; fs = functionals(a, xs, ratios); z = R(0); r = [d, a]+xs[1:]+[z]*11; u, b, N, E, c, U = polys(r); G = lambda i, f, k=1: (G(i, J(f), k-1) if k else ap(fs[i], f))
    B_ = [u, shift(u), N, J(b)]; fn = [lambda t: G(0, t), lambda t: G(1, t), lambda t: G(1, t, 2), lambda t: G(2, t, 2)]; rh, th, al, be = solve1([[f(t) for t in B_] for f in fn], [-f(b) for f in fn]); b1 = G(1, b, 3)/G(1, u, 3); y1 = d*L0/(b1-L1); y2 = d*L0/(th*y1); r = [d, a]+xs[1:]+[y1, y2, b1, rh, th, al, be]; E, c = polys(r+[z]*4)[3:5]
    X_ = G(0, shift(c), 0)/G(0, c, 0); k1 = G(0, E)/G(0, c, 0); JN = J(N); k3, k4 = solve1([[G(0, E, 0), G(0, c, 0)], [G(1, E), G(1, c)]], [G(0, JN, 0), G(1, JN)]); r += [X_, k1, k3, k4]; U = polys(r)[5]; F_ = [[G(i, f, 0) for f in U] for i in range(5)]; GG = [[G(i, f) for f in U] for i in range(5)]
    for i, cols in ((2, [1]), (3, [0, 1]), (4, [0, 1, 2])): r += solve1([[F_[j+1][q] for j in range(len(cols))] for q in cols], [-GG[i][q] for q in cols])
    return [mid(t) for t in v+r]
def setup(first, chain):
    global us, bs, L0, L1, L2, x1c; K = root_k(); us, bs, L0, L1, L2 = polynomials(K); A_, D_ = json.load(open(first)), json.load(open(chain)); x1c = R(Fr(D_['x'][0])*Fr(D_['d'])); return K, A_, D_
def dumpx(x): x = val(x); return x.mid().str(1250, radius=False), x.rad().mag().str(10, radius=False)
def loadx(t): m, r = R(t[0]), R(t[1]); return blow(m, r*R('1.0001')+R('1e-1240')*abs(m))
if __name__ == '__main__':
    setprec(int(sys.argv[4])); K, A_, D_ = setup(*sys.argv[1:3]); v = start(A_, D_); F0 = system(v); print('   40 equations, start: max|F|', small(biggest(F0)), '; number', len(F0), len(v)); v = newton(system, v, 5)
    if len(sys.argv) > 5:
        eps = R('1e-40'); N_ = NL+NR
        def attempt(name, f):
            try: f(); print('   CONTROL', name, ': PASSED')
            except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e)
        attempt('unchanged', lambda: krawczyk(system, v, '1e-87'))
        for i in (0, 4, 13, 17, 22, 39): attempt('center, unknown %s + 1e-40' % N_[i], lambda: krawczyk(system, v[:i]+[v[i]+eps]+v[i+1:], '1e-87'))
        for i in (0, 4, 10, 15, 16, 25, 39): attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda w: [x+eps if k == i else x for k, x in enumerate(system(w))], v, '1e-87'))
        sys.exit()
    krawczyk(system, v, '1e-87'); V = krawczyk(system, v, '1e-400')
    for n_, t in zip(NL+NR, V): print('     %-5s %s' % (n_, t.str(30)))
    M1, M2, M3, T, H1, q, f, g = left_objects(V[:17]); nz = {'H1(g)': ap(H1, g), 'H2(f) = I_x1(f)': ap(M1, f)}
    for k_, t in nz.items(): chk(t); print('   nonzero: %s = %s' % (k_, t.str(8)))
    solve([[ap(T, u)] for u in U8 if not ap(T, u).has0()][:1], [[1]]); print('   T is not 0 on U(8)'); pickle.dump([dumpx(t) for t in V], open(sys.argv[3], 'wb'))
