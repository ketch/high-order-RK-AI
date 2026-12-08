"""Claim (A), second part: from the enclosures of a16.py the tableau, certified nonzero numbers and ranks [I], structure of F_k and all trees [N].
usage: b16.py A16.pkl METHODFILE BITS OUTTABLEAU"""
import sys, pickle
from a16 import *
from itertools import product as words_
import spans
def rank_ge(M, n):
    """certified: the matrix (list of vectors) has rank >= n. Picks a minor with the midpoints, certifies its determinant."""
    V = [[mid(x) for x in r] for r in M]; V = [[x/max(abs(a) for a in r).mid() for x in r] for r in V if max(abs(a) for a in r) > arb('1e-200')]; keep = [[R(x) for x in r] for r in M if max(abs(mid(a)) for a in r) > arb('1e-200')]
    rows, cols, W = [], [], [list(r) for r in V]
    for _ in range(n):
        i, j = max(((i, j) for i in range(len(W)) if i not in rows for j in range(len(W[0])) if j not in cols), key=lambda p: abs(W[p[0]][p[1]])); rows.append(i); cols.append(j); p = W[i][j]
        for k in range(len(W)):
            if k not in rows: q = W[k][j]/p; W[k] = [(a-q*b).mid() for a, b in zip(W[k], W[i])]
    m = arb_mat([[val(keep[i][j])/max(abs(mid(a)) for a in keep[i]) for j in cols] for i in rows]).det(); chk(m); return m.str(3)
def wcols(A, c, kmax):
    """columns of words: {h: [(column, coefficient of t^h, word)]}, all 2^h words for h <= 3, then a spanning choice by midpoints"""
    out = {0: [([R(1)]*len(c), R(1), '')]}; mA = lambda v: [dot(r, v) for r in A]
    for h in range(1, kmax+1): out[h] = [x for v, q, w in out[h-1] for x in ((mA(v), q/h, 'X'+w), ([a*b for a, b in zip(c, v)], q, 'Y'+w))]
    return out
if __name__ == '__main__':
    setprec(int(sys.argv[3])); v = [arb(m, e) for m, e in pickle.load(open(sys.argv[1], 'rb'))]; V, H = v[:19], v[19:]; G = visdata(V); names = dict(zip(VN, V))
    d, x, k, y, w, al, be, w3, a3, b3, w4, a4, b4, c = V[:14]; N = 7
    # ---------- left half, c_2 = d/3 ----------
    r = R(1)/3; z = R(0); one = R(1); A = [[], [r*d], [d/2-d/(8*r), d/(8*r)], [d/(2*r)-d, -d/(2*r), 2*d], [d/6, z, 2*d/3, d/6]]
    L = Sys([z, r*d, d/2, d, d], A, [[99, [one]+[z]*N, [one]+[z]*4], [4, delta(d, N), [z]*4+[one]], [3, I_(d, N), [d/6, z, 2*d/3, d/6, z]]])
    q, qq, q2, a, lam, F5, ze, g1, g2, f6 = leftpolys(d, x, k, y, w, al, be, w3); mono = lambda f: [f([z]*j+[one]) for j in range(N+1)]
    L.add(4, k, comb((one, dr(d, 1, N)), ((d-k)/k, dr(z, 1, N)))); L.add(5, k, comb((one, delta(k, N)), (-a, delta(d, N))), {4: a}); L.add(5, x, I_(x, N)); L.add(6, x, delta(x, N), {}); L.add(6, y, delta(y, N), {}); L.add(6, w, mono(ze))
    live = [(w, al, be), (w3, a3, b3), (w4, a4, b4)]
    for n_, p_, q_ in live: L.add(7, n_, comb((one, delta(n_, N)), (-p_, delta(x, N)), (-q_, delta(y, N))), {8: p_, 9: q_})
    r11 = L.rows[-4][2]; n = [z, z]+[L.A[i][1] for i in range(2, 14)]; thL = dot(r11, [s*s for s in n])/(r11[4]*n[3]*n[3]); print('   n_5 before mixing (exact 0 expected):', n[4].str(3)); L.mix(thL); r11 = L.rows[-4][2]; n = [z, z]+[L.A[i][1] for i in range(2, 14)]
    for nm, t in (('1-thL', 1-thL), ('a_32', L.A[2][1]), ('lam_0', lam[0]), ('F5(w)', ev(F5, w)), ('(Ju4)(x)', ev(J(mul(lin(k), qq)), x)), ('f6(w4)', ev(f6, w4))): chk(t); print('   nonzero: %-9s %s' % (nm, t.str(4)))
    print('   r_11 n^2 after mixing [N]:', dot(r11, [s*s for s in n]).str(3)); Z = [1, 2, 3, 4, 5, 6, 7, 10]; Wl = [0, 8, 9, 11, 12, 13]
    # ---------- right half ----------
    S = right(G, H, True); eta = hidden_eq(G, H)[2]; nR = 17; ch = [G['c']*t for t in S.c]; AR = [[G['c']*t for t in row] for row in S.A]; rows7 = [(f, r_) for o, f, r_ in S.rows if o >= 7]
    for t in S.zeta+L.zeta+eta: chk(t)
    print('   all zeta (9+12) and eta (17) nonzero; smallest abs eta', min(abs(t) for t in eta).str(5)); m = min((abs(1-t-l) for t in ch for l in L.c), key=lambda t: t.mid()); chk(m); [chk(1-t-l) for t in ch for l in L.c]; print('   left and right nodes are disjoint; smallest distance', m.str(5))
    mR = min(abs(S.c[i]-S.c[j]) for i in range(17) for j in range(i) if (i, j) != (4, 3)); chk(mR); print('   17 right nodes different except 4\',5\'; smallest distance (unit c)', mR.str(5))
    fullA = lambda A_, n_: [list(r_)+[z]*(n_-len(r_)) for r_ in A_]
    def defs(A_, c_, km):
        """elements of F_km by words: (word column) - coefficient * c^h"""
        C = wcols(A_, c_, km); return [[a_-q_*b_ for a_, b_ in zip(v_, [pows(t, h)[h] for t in c_])] for h in range(2, km+1) for v_, q_, w_ in C[h]]
    AL = fullA(L.A, 14); AR_ = fullA(S.A, 17); dl = defs(AL, L.c, 7); n6 = len(defs(AL, L.c, 6))
    print('   certified minors: F_6(L) >= 7:', rank_ge(dl[:n6], 7), ' F_7(L) >= 10:', rank_ge(dl, 10), ' F_7(R) >= 9:', rank_ge(defs(AR_, S.c, 7), 9), flush=True)
    print('   functionals: left order >= 6 on P_6:', rank_ge([f[:7] for o, f, r_ in L.rows if o >= 6], 7), ' right order >= 7 on P_7:', rank_ge([f[:8] for f, r_ in rows7], 8), len(rows7))
    # K in V_8 with int (1-t)^i K = 0, i = 1..7, for the sufficiency of T_p = 0 (CHECK.md)
    s_ = solve([[F(factorial(i)*factorial(j), factorial(i+j+1)) for j in range(1, 8)] for i in range(1, 8)], [[-F(factorial(i)*factorial(8), factorial(i+9))] for i in range(1, 8)]); K = [z]+[q_[0] for q_ in s_]+[one]; nd = G['nodes'][1:]; t1, t2 = (t[1:] for t in G['t'])
    chk(B([one], K)); print('   int K != 0; t1, t2, ct1, ct2, K(c) on the five live left stages, determinant:', rank_ge([t1, t2, [a_*b_ for a_, b_ in zip(nd, t1)], [a_*b_ for a_, b_ in zip(nd, t2)], [ev(K, t) for t in nd]], 5)); print('   same with the last unit vector (README):', rank_ge([t1, t2, [a_*b_ for a_, b_ in zip(nd, t1)], [a_*b_ for a_, b_ in zip(nd, t2)], [0, 0, 0, 0, 1]], 5))
    # ---------- join: f_i in P_7 with functional_k(f_i) = (R_k)_i; 14 words v with independent columns ----------
    pc = pows(G['c'], 8); fi = solve([[f[j]*pc[j] for j in range(8)] for f, r_ in rows7], [r_ for f, r_ in rows7]); fi = [[fi[j][i] for j in range(8)] for i in range(17)]; yR = [1-t for t in ch]
    C = wcols(AL, L.c, 7); cand = [(v_, [z]*h+[q_]) for h in range(8) for v_, q_, w_ in C[h]]; sel, T_ = [], [[mid(a_) for a_ in v_] for v_, q_ in cand]; pc_ = []
    for _ in range(14):
        i, j = max(((i, j) for i in range(len(T_)) for j in range(14) if j not in pc_), key=lambda p: abs(T_[p[0]][p[1]])); sel.append(i); pc_.append(j); piv = list(T_[i])
        for k_ in range(len(T_)): e = T_[k_][j]/piv[j]; T_[k_] = [(a_-e*b_).mid() for a_, b_ in zip(T_[k_], piv)]
    vs = [cand[i] for i in sel]; Phi = [v_ for v_, q_ in vs]
    def rowsolve(rhs): return [list(t) for t in zip(*solve(Phi, [list(t) for t in zip(*rhs)]))]            # rows X with X phi(v) = rhs(v)
    rho = rowsolve([[None]*0 or [B(fi[i], mul(lin(yR[i]), p_)) for v_, p_ in vs] for i in range(17)]); rho = [[a_/(l-yR[i]) for a_, l in zip(rho[i], L.c)] for i in range(17)]
    b1 = rowsolve([[B([one], p_)-sum((B(fi[i], p_) for i in range(17)), z) for v_, p_ in vs]])[0]; b1 = [a_+sum((rho[i][j] for i in range(17)), z) for j, a_ in enumerate(b1)]
    eta2 = [B(fi[i], [one])-sum(rho[i], z) for i in range(17)]; print('   [N] rho = 0 and b = 0 on Z:', max(abs(rho[i][j]) for i in range(17) for j in Z).str(2), max(abs(b1[j]) for j in Z).str(2), '; eta from moments - eta from R^P0:', max(abs(a_-b_) for a_, b_ in zip(eta, eta2)).str(2))
    vr = [[B(fi[l], p_)-dot(rho[l], v_) for l in range(17)] for v_, p_ in vs]                                # right entries (unscaled) of v eta
    A2 = [[AR[l][i] if l > i else z for l in range(17)] for i in range(17)]                                  # A2 = transpose (stage order still 1'..17')
    rA = [[dot(rho[i], [AL[l][j] for l in range(14)]) for j in range(14)] for i in range(17)]; A21 = rowsolve([[B(fi[i], J(p_))-dot(rA[i], v_)-dot(A2[i], vr[q_]) for q_, (v_, p_) in enumerate(vs)] for i in range(17)])
    o = list(range(16, -1, -1)); AA = [r_+[z]*17 for r_ in AL]+[[t/eta[i] for t in A21[i]]+[A2[i][l]*eta[l]/eta[i] for l in o] for i in o]; bb = b1+[eta[i] for i in o]; cc = L.c+[yR[i] for i in o]
    assert all(val(AA[i][j]).is_zero() for i in range(31) for j in range(i, 31)); print('   strictly lower triangular; [N] row sums - nodes:', max(abs(sum(r_, z)-t) for r_, t in zip(AA, cc)).str(2)); print('   largest radius of a_ij, b_i:', max(t.rad() for r_ in AA+[bb] for t in r_).str(2))
    st = {}
    for line in open(sys.argv[2]):
        t = line.split()
        if t and t[0] in 'ab' and t[0] != '#': st[(int(t[1])-1, int(t[2])-1) if t[0] == 'a' else (31, int(t[1])-1)] = R(t[-1])
    print('   stored decimals: largest abs difference', max(abs(AA[i][j]-st.get((i, j), z)) for i in range(31) for j in range(i)).str(3), 'in A,', max(abs(bb[i]-st.get((31, i), z)) for i in range(31)).str(3), 'in b;  max|a|', max(abs(t) for r_ in AA for t in r_).str(6))
    e17 = 17*dot(bb, [pows(t, 16)[16] for t in cc])-1; chk(e17); print('   order 17, bush: 17 b c^16 - 1 =', e17.str(10), '(nonzero, so the order is exactly 16)')
    # ---------- numerical tests at the midpoints ----------
    Am = [[mid(t) for t in r_] for r_ in AA]; bm = [mid(t) for t in bb]; cm = [sum(r_, z).mid() for r_ in Am]; tol = arb('1e-150'); Fk = spans.defects(Am, cm, 9, tol)
    for h in range(2, 10):
        Bk, hi, lo = Fk[h]; sup = [i+1 for i in range(31) if any(abs(u[i]) > tol for u in Bk)]; print('   dim F_%d = %d, gap %s / %s, stages where F_%d is not 0: %s' % (h, len(Bk), hi, lo, h, sup if len(sup) < 20 else len(sup)))
    print('   [N] b(A-1+C):', small(max(abs(dot(bm, [Am[i][j] for i in range(31)])-bm[j]*(1-cm[j])) for j in range(31)))) if (small := spans.small) else None
    tt = [[r_ for r_ in u] for u in Fk[7][0]]; print('   [N] max |sum b u v|, u in F_7, v in F_8 (normalized bases):', small(max(abs(dot([p*q for p, q in zip(bm, u)], v_)) for u in tt for v_ in Fk[8][0])), '; u in F_7, v in F_9:', small(max(abs(dot([p*q for p, q in zip(bm, u)], v_)) for u in tt for v_ in Fk[9][0])))
    print('   all rooted trees by spans:'); spans.trees(Am, bm, 17, tol)
    with open(sys.argv[4], 'w') as f:
        for i in range(31):
            for j in range(i): f.write('a %d %d %s\n' % (i+1, j+1, Am[i][j].str(320, radius=False)))
        for i in range(31): f.write('b %d %s\n' % (i+1, bm[i].str(320, radius=False)))
