"""From the enclosures of a17.py: left half by Lemma A, join by linear equations on 18 word columns (it uses neither rho = 0 nor b = 0 on Z), certified nonzero
numbers and ranks [I], comparison with the stored decimals, defect spaces and products [N]. usage: b17.py A17.pkl METHODFILE OUTTABLEAU"""
import sys, pickle
import numpy as np
from a17 import *
import spans17 as sp
Z0 = [1, 2, 3, 4, 5, 6, 7, 9, 10]
def left(G, out=print):
    """18 stages in the unit d, c_2 = 1/3"""
    g = G['g']; O = opening(g); N = 8; z = ZERO; one = ONE; r = q_(1, 3); A = [[], [r], [q_(1, 2)-1/(8*r), 1/(8*r)], [1/(2*r)-1, -1/(2*r), R(2)], [q_(1, 6), z, q_(2, 3), q_(1, 6)]]; xi, k, z1, w1 = (g[s] for s in ('xi', 'k', 'z1', 'w1')); pad = lambda f, n: [(f[i] if i < len(f) else z) for i in range(1, n+1)]
    L = Sys([z, r, q_(1, 2), one, one], A, [[99, [one]+[z]*N, [one]+[z]*4], [4, [one]*(N+1), [z]*4+[one]], [3, I_(one, N), A[4]+[z]]]); unit = lambda i, n: [int(j == i-1) for j in range(n)]
    L.add(4, k, comb((one, dr(one, 1, N)), ((1-k)/k, dr(z, 1, N)))); L.add(5, k, comb((one, delta(k, N)), (-O['a'], [one]*(N+1))), {4: O['a']}); L.add(5, xi, I_(xi, N)); L.add(6, xi, delta(xi, N), {})
    # 10: kills K6; 11: kills ps-images and f3; the other values are normalizations (they do not change the stage)
    L.add(6, z1, [z]+solve1([pad(f, 6) for f in O['K6']]+[unit(2, 6), unit(5, 6)], [z]*4+[one, one])); L.add(6, w1, [z]+solve1([pad(f, 6) for f in O['f']]+[unit(1, 6), unit(3, 6), unit(5, 6)], [z]*3+[one, -one, one]))
    nn, t = G['n'], G['t']
    for i in (1, 2, 3): L.add(7, nn[i], comb((one, delta(nn[i], N)), (-t[i], delta(xi, N))), {8: t[i]})
    ix = [8, 11, 12, 13]
    for j in range(4): y = g['y%d' % (15+j)]; L.add(8, y, comb((one, delta(y, N)), *[(-p, delta(nn[l], N)) for p, l in zip(G['P'][j], G['lv'])]), {ix[l]: p for p, l in zip(G['P'][j], G['lv'])})
    n = [z, z]+[L.A[i][1] for i in range(2, 18)]; R10, R11 = [r_ for o, f, r_ in L.rows if o == 6][1:3]; pr = ((3, 4), (5, 6)); th = solve1([[r_[j]*(n[i]-n[j])*(n[i]-n[j]) for i, j in pr] for r_ in (R10, R11)], [dot(r_, [s*s for s in n]) for r_ in (R10, R11)])
    L.mix(th[0], 3); L.mix(th[1], 5); n = [z, z]+[L.A[i][1] for i in range(2, 18)]; R10, R11 = [r_ for o, f, r_ in L.rows if o == 6][1:3]
    if out:
        out('   mixings of 4,5 and 6,7: %s ; %s ; [N] r_10 n^2, r_11 n^2 after mixing: %s' % (th[0], th[1], [dec(dot(r_, [s*s for s in n]).up()) for r_ in (R10, R11)]))
        for nm, x in (('1-th4', 1-th[0]), ('1-th6', 1-th[1]), ('a_32', L.A[2][1]), ('la_0', O['la'][0]), ('(Ju4)(xi)', ev(J(O['u4']), xi)), ('r_10 at 10', R10[9]), ('r_11 at 11', R11[10])): chk(x); out('   nonzero: %-11s %s' % (nm, x))
        out('   certified minors: g1, g2 independent:', rank_ge([pad(O['g1'], 5), pad(O['g2'], 5)], 2), '; K6 has dimension 4:', rank_ge([pad(f, 6) for f in O['K6']], 4), '; J ps, (t-w1)ps, ps, J g1 independent:', rank_ge([pad(f, 6) for f in (O['f'][0], O['f'][1], O['ps'], J(O['g1']))], 4))
    return L
def wcols(A, c, kmax):
    out = {0: [([ONE]*len(c), ONE)]}; mA = lambda v: [dot(r, v) for r in A]
    for h in range(1, kmax+1): out[h] = [x for v, q in out[h-1] for x in ((mA(v), q*q_(1, h)), ([a*b for a, b in zip(c, v)], q))]
    return out
def defs(C, c, km): return [[a-q*b for a, b in zip(v, [pows(t, h)[h] for t in c])] for h in range(2, km+1) for v, q in C[h]]
def build(G, H, out=print):
    d, c = G['g']['d'], G['c']; L = left(G, out); cL = [d*x for x in L.c]; full = lambda A, n, s: [[s*x for x in r]+[ZERO]*(n-len(r)) for r in A]; AL = full(L.A, 18, d); _, S, eta, U, y = hidden(G, H, True, 'A'); AR = full(S.A, 17, c); C = wcols(AL, cL, 7); N = range(17)
    rows7 = [(f, r) for o, f, r in S.rows if o >= 7]; pc = pows(c, 8); fi = solve([[f[j]*pc[j] for j in range(8)] for f, r in rows7], [r for f, r in rows7]); fi = [[fi[j][i] for j in range(8)] for i in N]      # f_i in P_7 with functional_k(f_i) = (row_k)_i
    cand = [(v, [ZERO]*h+[q]) for h in range(8) for v, q in C[h]]; T = [[x.mid() for x in v] for v, q in cand]; T = [(lambda e: [x/e for x in v])(max(v, key=lambda x: abs(x.m))) for v in T]; sel, pcs = [], []
    for _ in range(18):
        i, j = max(((i, j) for i in range(len(T)) for j in range(18) if j not in pcs), key=lambda p: abs(T[p[0]][p[1]].m)); sel.append(i); pcs.append(j); pv = T[i]; ip = 1/pv[j]; T = [(lambda e: [(a-e*b).mid() for a, b in zip(v, pv)])(v[j]*ip) for v in T]
    vs = [cand[i] for i in sel]; inv = solve([v for v, p in vs], [[int(i == j) for j in range(18)] for i in range(18)]); rs = lambda rhs: [[dot(inv[k], r) for k in range(18)] for r in rhs]               # X with X phi(v) = rhs(v)
    Bf = lambda i, p: B(fi[i], p); rho = rs([[Bf(i, mul(lin(y[i]), p)) for v, p in vs] for i in N]); rho = [[a/(l-y[i]) for a, l in zip(rho[i], cL)] for i in N]; b1 = rs([[B([ONE], p)-dot([ONE]*17, [Bf(i, p) for i in N]) for v, p in vs]])[0]; b1 = [a+dot([ONE]*17, [r[j] for r in rho]) for j, a in enumerate(b1)]
    eta2 = [Bf(i, [ONE])-dot([ONE]*18, rho[i]) for i in N]; vr = [[Bf(l, p)-dot(rho[l], v) for l in N] for v, p in vs]; A2 = [[AR[l][i] for l in N] for i in N]; rA = [[dot(rho[i], [AL[l][j] for l in range(18)]) for j in range(18)] for i in N]
    A21 = rs([[Bf(i, J(p))-dot(rA[i], v)-dot(A2[i], vr[q]) for q, (v, p) in enumerate(vs)] for i in N]); o = list(range(16, -1, -1)); ie = [1/e for e in eta]; AA = [r+[ZERO]*17 for r in AL]+[[t*ie[i] for t in A21[i]]+[A2[i][l]*eta[l]*ie[i] for l in o] for i in o]
    return dict(A=AA, b=b1+[eta[i] for i in o], c=cL+[y[i] for i in o], L=L, S=S, AL=AL, AR=AR, C=C, cL=cL, y=y, eta=eta, eta2=eta2, rho=rho, b1=b1, rows7=rows7, U=U)
def fixed(M): f = lambda x: sp.fx(x, P); return np.array([[f(x) for x in r] for r in M['A']], dtype=object), np.array([f(x) for x in M['b']], dtype=object)
if __name__ == '__main__':
    de, v, P0 = pickle.load(open(sys.argv[1], 'rb')); assert P0 == P; v = [Ball(*x) for x in v]; V, H = v[:66], v[66:]; G = visdata(V, de); dead = 10+de; Z = Z0+[dead]; M = build(G, H); L, S, cL, y, eta, rho, b1 = (M[k] for k in ('L', 'S', 'cL', 'y', 'eta', 'rho', 'b1')); sm = lambda X: min(X, key=lambda x: x.low())
    for x in L.zeta+S.zeta+eta: chk(x)
    print('   all zeta (13 left, 12 right) and eta (17) nonzero; smallest abs eta', sm(eta)); D_ = [l-r for l in cL for r in y]; [chk(x) for x in D_]; print('   all 18*17 distances left node - right node nonzero; smallest', sm(D_))
    same = [(i+1, j+1) for i in range(18) for j in range(i) if (cL[i]-cL[j]).has0()]; D_ = [cL[i]-cL[j] for i in range(18) for j in range(i) if (i+1, j+1) not in same]; print('   equal left nodes:', same, '; smallest other distance', sm(D_)); D_ = [chk(S.c[i]-S.c[j]) for i in range(17) for j in range(i) if (i, j) != (4, 3)]; print("   right nodes different except 4', 5'; smallest distance (unit c)", sm(D_))
    C = M['C']; CR = wcols([[x for x in r]+[ZERO]*(17-len(r)) for r in S.A], S.c, 7); c8 = wcols(L_ := M['AL'], cL, 8); print('   certified minors: F_6(L) >= 7:', rank_ge(defs(C, cL, 6), 7), '; F_7(L) >= 10:', rank_ge(defs(C, cL, 7), 10), '; F_8(L) >= 13:', rank_ge(defs(c8, cL, 8), 13), '; F_7(R) >= 9:', rank_ge(defs(CR, S.c, 7), 9), flush=True)
    print('   functionals on P_7: left order >= 7:', rank_ge([f[:8] for o, f, r in L.rows if o >= 7], 8), '; right order >= 7:', rank_ge([f[:8] for f, r in M['rows7']], 8), '; numbers of rows', sum(o >= 7 for o, f, r in L.rows), len(M['rows7']))
    lv = G['lv']; print('   t, ct, u independent:', rank_ge([[p[l+1] for l in lv] for p in G['prof']], 3))
    L4 = G['L']; m9 = [[dot(h, BETA[i]) for i in range(8)] for h in L4+[shift(h) for h in L4]]+[[ONE]+[ZERO]*7]; print("   degree-nine step: h, t h (h in <Pi, T_t, T_ct, T_u>) and the value at 1' on P_7, rank 8:", rank_ge(m9, 8))
    for q in range(9):
        try: rank_ge(m9[:q]+m9[q+1:], 8); e = 'rank 8'
        except (ZeroDivisionError, ValueError) as x: e = 'rank 8 not certified'
        print('      without row %d (%s): %s' % (q, (['h%d' % i for i in range(4)]+['t h%d' % i for i in range(4)]+["1'"])[q], e))
    print('   [N] rho = 0 and b = 0 on Z = %s: %s, %s; eta from moments - eta from R^Pi: %s; strictly lower triangular: %s' % ([i+1 for i in Z], dec(max(rho[i][j].up() for i in range(17) for j in Z)), dec(max(b1[j].up() for j in Z)), dec(max((a-b).up() for a, b in zip(eta, M['eta2']))), all(M['A'][i][j].m == 0 == M['A'][i][j].r for i in range(35) for j in range(i, 35))))
    dl = [dot(r, S.c)-x*x/2 for r, x in zip(S.A, S.c)]; print('   [N] defect Ac - c^2/2 of the right half, recursion - tableau:', dec(max((a-b).up() for a, b in zip(dl, S.delta))))
    A, b, c = M['A'], M['b'], M['c']; print('   [N] row sums - nodes:', dec(max((dot([ONE]*35, r)-x).up() for r, x in zip(A, c))), '; largest radius in A, b:', dec(max(x.r for r in A+[b] for x in r)), '; max |a|, |b|:', dec(max(x.up() for r in A for x in r)), dec(max(x.up() for x in b)))
    T = read(sys.argv[2])[3]; df = [((A[i][j] if i < 35 else b[j])-x, x) for (i, j), x in T.items()]; print('   stored decimals: %d entries, largest abs difference %s, divided by max(1, abs value) %s; entries not in the file: %s' % (len(T), dec(max(a.up() for a, x in df)), dec(max((a/max(ONE, x if x.m > 0 else -x, key=lambda s: s.m)).up() for a, x in df)), dec(max([0]+[(A[i][j] if i < 35 else b[j]).up() for i in range(36) for j in range(min(i, 35)) if (i, j) not in T]))))
    e18 = 18*dot(b, [pows(x, 17)[17] for x in c])-1; chk(e18); print('   order 18, bush: 18 b c^17 - 1 =', e18, '(nonzero: the order is exactly 17)')
    An, bn = fixed(M); cn = An.sum(axis=1); tol = 1 << (sp.Q-500); Fk = sp.defects(An, cn, 9, tol)
    for h in range(2, 10): Bk_, hi, lo = Fk[h]; s = [i+1 for i in range(35) if (abs(Bk_[:, i]) > tol).any()]; print('   dim F_%d = %d, rank gap %s / %s, not 0 at the stages %s' % (h, len(Bk_), hi, lo, s if len(s) < 19 else '(%d stages)' % len(s)))
    mx = lambda X: sp.sh(max(abs(X).ravel())); print('   [N] bA - b(1-C):', mx(sp.mm(bn, An)-(bn*((1 << sp.Q)-cn) >> sp.Q)), '; b F_7 F_9:', mx(sp.mm(Fk[7][0]*bn >> sp.Q, Fk[9][0].T)), '; b F_8 F_8:', mx(sp.mm(Fk[8][0]*bn >> sp.Q, Fk[8][0].T)), '; b F_8 F_9 (not needed):', mx(sp.mm(Fk[8][0]*bn >> sp.Q, Fk[9][0].T)))
    F7 = Fk[7][0]; sq = (F7[:, None, :]*F7[None, :, :] >> sp.Q).reshape(-1, 35); bC = bn*cn >> sp.Q; print('   [N] bCA F_7 F_7:', mx(sp.mm(sq, sp.mm(bC, An))), "; bCCA F_7 F_7 (not needed):", mx(sp.mm(sq, sp.mm(bC*cn >> sp.Q, An))))
    with open(sys.argv[3], 'w') as f:
        for i in range(35): [f.write('a %d %d %s\n' % (i+1, j+1, decimals(A[i][j], 300))) for j in range(i)]
        for i in range(35): f.write('b %d %s\n' % (i+1, decimals(b[i], 300)))
