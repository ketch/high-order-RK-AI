"""Intermediate statements of order9/PROOF.md and order9/SHARED.md on existing methods and their reflections, with the checker's own code (own.py).
Readers only are imported from ../lib.py.   Run: python3 -B methods.py"""
import sys, glob, re, os
sys.path.insert(0, '..')
import lib
from own import *
R = '../../../'
tally = {}
def note(k): tally[k] = tally.get(k, 0) + 1
def I01(K, f): return sum((x*K.el(Fr(1, i + 1)) for i, x in enumerate(f)), K.el(0))
def pmul(K, f, g):
    h = [K.el(0)]*(len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): h[i+j] = h[i+j] + x*y
    return h

def one(name, D, p):
    """all statements about one datum; returns (minimal opening?, x, g, F)"""
    K, s, z = D.K, D.s, D.K.zero; q = p//2
    r = D.residual(p); assert (r == 0 if K.exact else r < K.tol), (name, r)
    assert not z(D.b[-1])
    n = min(6, p - 1); F = D.Fs(n); f = [len(x) for x in F]
    assert D.spandim() == s; note('words span K^s')
    # Lemma 1: separation, growth, the count
    for k in range(1, q + 1): assert D.sep(F, k)
    assert all(f[k] < f[k+1] for k in range(1, q)); note('separation and strict growth')
    h = all(z(x) for x in D.h1()); H = int(not h)
    assert s >= -(-3*p//2) - 2 + f[q] - (q - 1); note('count')
    # V_j inside the weight-zero rows of T_{j+1}, dim V_j >= j + [h1 != 0]; weights are well defined
    m = min(4, (p - 2)//2 + (p % 2)); T = D.T(m); td = []
    for j in range(m + 1):
        B, pc, rest = ech(K, T[j], s); assert not rest or all(z(x) for r_ in rest for x in r_), 'zero row with nonzero weight'
        td.append(len(B))
    Y = lambda u: [x - y for x, y in zip(u, D.xC(u))]; bY = Y(D.b); h2 = [2*x - y for x, y in zip(D.xA(bY), Y(bY))]
    V = [bas(K, [D.h1()] if H else [])]
    for j in range(m - 1): V.append(bas(K, V[-1] + [D.xA(v) for v in V[-1]] + [Y(v) for v in V[-1]] + [h2]))
    for j, v in enumerate(V):
        assert len(v) >= j + H
        assert rk(K, [t_[:s] for t_ in T[j+1]] + v) == td[j+1]                              # V_j in T_{j+1}
        assert td[j+1] >= j + 2 + len(v)
    note('weights, V_j in T_{j+1}, dim V_j')
    # Lemma C in general: j + k = p-1, k > j
    e1 = [K.el(i == 0) for i in range(s)]; C = []
    for j in range(1, m + 1):
        k = p - 1 - j
        if j < k <= n:
            rows = [t_[:s] for t_ in T[j]]; assert all(z(dot(a, x)) for a in rows for x in F[k])
            assert rk(K, rows + [e1]) == td[j] + 1; bound = s - 1 - 2*j - H; assert f[k] <= bound; C.append(f'F_{k}:{f[k]}<={bound}'); note('Lemma C')
    # Lemma 2 (F_r onto stages 2..r, every r)
    for r_ in range(2, min(n, s) + 1): assert rk(K, [x[1:r_] for x in F[r_]]) == r_ - 1
    note('Lemma 2, r <= %d' % n)
    mini = p >= 8 and f[1:5] == [0, 1, 2, 3]; res = None
    if mini:
        c = D.c[4]; assert z(D.c[3] - c) and not z(c)
        ww, pp, uu = [ker(K, [x[1:r_] for x in F[r_-1]], r_ - 1) for r_ in (3, 4, 5)]; assert len(ww) == len(pp) == len(uu) == 1
        w, P, u = ww[0], pp[0], uu[0]; assert not (z(w[-1]) or z(P[-1]) or z(u[-1]))
        M = lambda v, k: dot(v, D.pw(k)[1:len(v) + 1])
        ms, ss = [M(u, k) for k in range(1, 5)], [M(P, k) for k in range(1, 4)]
        assert not z(ms[0]) and all(z(ms[k]*c - ms[k+1]) for k in range(3)) and all(z(u[i]*(D.c[i+1] - c)) for i in range(4))
        assert not z(ss[0]) and all(z((k + 2)*ss[k] - (k + 1)*c*ss[k-1]) for k in (1, 2)); note('Lemma 3')
        assert rk(K, [x[1:6] for x in F[5]]) == 5; note('Lemma 4')
        X = D.S_elem_vanishing(F, 3, 5); assert len(X) == 1; x, g = X[0]; l = g[3]*K.el(Fr(1, 4)); assert not z(l)
        assert all(z(a - l*b_) for a, b_ in zip(g, [K.el(0), 2*c*c, -6*c, K.el(4)])); note('g = (theta^2)\''); res = ([a/l for a in x], c)
    if p >= 8: assert f[5] >= 5; note('dim F_5 >= 5 (p >= 8)')
    print(f'{name}: p={p} s={s} h1=0:{h} dim F_1..={f[1:]} dim T_0..={td} {" ".join(C)}{"  Lemmas 3,4,g hold" if mini else ""}', flush=True)
    return mini, res, F, f

def both(name, K, A, b, p):
    A = [[K.el(x) if not isinstance(x, (FpEl, FqEl, mp.mpf)) else x for x in r] for r in A]; b = [K.el(x) if not isinstance(x, (FpEl, FqEl, mp.mpf)) else x for x in b]
    s = len(A); c = [sum(r, K.el(0)) for r in A]; D = Datum(K, A, c, [K.el(1)]*s, b); z = K.zero
    m1, r1, F, f = one(name, D, p)
    if not all(z(x) for x in D.h1()): print('   h1 != 0: no reflection'); return
    Dr = D.reflect(); m2, r2, Fr_, fr = one('   reflected (zero entries of eta: %d)' % sum(z(x) for x in b), Dr, p); note(f'openings ({p},{s}): minimal on {int(m1)+int(m2)} side(s)')
    for (mi, re_, E) in ((m1, r1, D), (m2, r2, Dr)):                                       # x is not supported on the last six stages, and R = CA-AC-A^2
        if mi and 3 + 5 <= p - 1: assert any(not z(a) for a in re_[0][:s-6]); note('x not supported on the last 6 stages')
    if p >= 6:                                                                              # commutator pairing for T_j, E_k with j+k+2 <= p-1, any j,k
        j = k = (p - 3)//2; k = p - 3 - j
        for v in D.T(j)[j]:
            for i in range(k + 1):
                y = D.pw(i); Ay = D.Ax(y); assert z(dot(v[:s], [a_ - b_ - c_ for a_, b_, c_ in zip(D.Cx(Ay), D.Ax(D.Cx(y)), D.Ax(Ay))]))
            for y in F[k] if k < len(F) else []:
                Ay = D.Ax(y); assert z(dot(v[:s], [a_ - b_ - c_ for a_, b_, c_ in zip(D.Cx(Ay), D.Ax(D.Cx(y)), D.Ax(Ay))]))
        note('v(CA-AC-A^2)x = 0')
    if m1 and m2 and p >= 9:
        x, c_ = r1; v, d_ = r2; v = v[::-1]; d_ = 1 - d_; e = K.el(1)                       # v has weight (si^2)' up to sign: in s = 1-t it is d/ds (s^2(s-1+d)^2) = -(si^2)'
        th = [K.el(0), -c_, e]; si = [-d_, 1 + d_, -e]; sq = pmul(K, pmul(K, th, th), pmul(K, si, si))
        A2x = D.Ax(D.Ax(x)); assert z(dot(v, A2x) - I01(K, sq)); note('v A^2 x = +-<si^2 th^2>')
        print('   both sides minimal: v A^2 x =', mp.nstr(dot(v, A2x), 12) if not K.exact else dot(v, A2x), '; supports of v, x overlap in', s - 10, 'stages')
        note('both sides minimal')

if __name__ == '__main__':
    P = 2**61 - 1; both('Butcher(5,6)', Fp(P), *lib.butcher56(), 5); both('Butcher(6,7)', Fp(P), *lib.butcher67(), 6)
    while not (P % 4 == 3 and mp.libmp.isprime(P) and lib.sqrt_mod(21, P)): P -= 2
    M = lib.Mod(P); both('Cooper-Verner(8,11)', Fp(P), *lib.cooper_verner(lib.sqrt_mod(21, P), lambda n, d: M.conv(Fr(n, d))), 8)
    mp.mp.dps = 95
    for fn in sorted(glob.glob('../points/*.txt')):
        p, s = map(int, re.search(r'cat(\d+)_(\d+)', fn).groups()); both(os.path.basename(fn), MPF('1e-45'), *lib.load(fn, s), p)
    for fn in sorted(glob.glob('../../cat10_search/generated811/*.txt')):
        r = float(open(fn).readline().split()[-1])                                          # final residual recorded in the file header
        if r > 1e-60: print(f'SKIPPED {os.path.basename(fn)}: not a solution, the header records residual {r}'); note('files skipped: header residual > 1e-60'); continue
        both(os.path.basename(fn), MPF('1e-40'), *lib.load(fn, 11), 8)
    L = [(R + 'search/solutions/s13_p9_reduced_seed2_57_mp150.txt', 13, 9, 140), (R + 'search/solutions/s13_p9_typeA_fixed_mp1500.txt', 13, 9, 200), (R + 'data/khashin13_order9_refined_S1.txt', 13, 9, 110)]
    L += [(x, 13, 9, 75) for x in sorted(glob.glob(R + 'search/solutions/s13_p9_hpproj_*.txt'))]
    L += [(R + 'data/zhang16_order10_A1.txt', 16, 10, 65), (R + 'data/zhang16_order10_A2.txt', 16, 10, 65), (R + 'search/solutions/s17_p11_zhang_rkresearch.txt', 17, 11, 34)]  # data/zhang16_order10_A1.txt, A2.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    for fn, s, p, dg in L:
        mp.mp.dps = dg + 15; K = MPF(mp.mpf(10)**(-int(dg*.6))); both(os.path.basename(fn), K, *lib.load(fn, s), p); print('     pivots: smallest accepted', mp.nstr(K.lo, 3), 'largest rejected', mp.nstr(K.hi, 3))
    P, A, b = lib.stepanov_mod(R + 'data/stepanov15_order10.txt'); both('Stepanov(10,15)', Fp(P), A, b, 10)
    P, A, b = lib.exact18_mod(R + 'analysis/certify18/s18_p11_exact_lob18_k156A.txt'); both('(11,18) exact', Fp(P), A, b, 11)  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    print('\n'.join(f'{v:4d}  {k}' for k, v in tally.items())); print('OK')
