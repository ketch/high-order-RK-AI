"""Dimensions and every inequality of the three-halves note on real methods.
usage: python3 check_methods.py exact | hp | f64 FILE... | cat FILE...     (run from realization/checks)
For each (A, L, m, p): s = last nonzero index of L (tableau truncated there).  All assertions are the claims of the note.
Output line:  name p s m irr | dimE_k | dimF_k | dimN_k | dimV_j | h1=0? c_s | surplus of the count (1)"""
import sys, re, glob
from lib import *
ROOT = '../../'


def check(name, K, A, L, m, p, full=True):
    T = Tab(K, A, L, m)
    while K.iszero(T.L[-1]):
        s = T.s - 1; T = Tab(K, [r[:s] for r in T.A[:s]], T.L[:s], m)
    s, q = T.s, p // 2
    if isinstance(K, MP): K.reset()
    res = T.residual(p); assert res == 0 if isinstance(K, Mod) else res < K.tol, res
    km = p - 1
    E, F, N = T.EFN(km); V = T.V(p - 2)
    e, f, n, v = ([len(x) for x in X] for X in (E, F, N, V))
    h1, h2 = T.h12(); h10 = all(K.iszero(x) for x in h1)
    for k in range(km + 1):
        assert e[k] + n[k] == k + 1 + f[k]
        if 2 * k <= p: assert n[k] == 0                                   # separation
    for k in range(1, q + 1): assert f[k] >= k - 1
    assert f[0] == f[1] == 0
    for j in range(1, km): assert f[j + 1] > f[j], ('F plateau', j)        # strict growth; holds through p-1, see report
    for j in range(p - 2): assert v[j + 1] > v[j]
    for j in range(p - 1): assert v[j] >= j + (not h10)
    for j in range(p - 1):                                                # V_j E_k = 0 for j+k+2 <= p
        k = p - 2 - j
        assert all(K.iszero(T.dot(r, x)) for r in V[j] for x in E[k]), ('VE', j, k)
        assert e[k] + v[j] <= s
    one = [K.conv(1)] * s
    assert not K.iszero(T.dot(T.rowY(T.L), one))
    es = [K.conv(0)] * (s - 1) + [K.conv(1)]; extra = 0
    if h10:
        assert K.iszero(T.c[-1] - 1)
        assert all(K.iszero(r[-1]) for B in V for r in B)
        inE = [T.contains(E[k], es) for k in range(km + 1)]
        if p % 2: assert not inE[q]; extra = 1
    bound = -(-3 * p // 2) - 2 + f[q] - (q - 1); assert s >= bound          # inequality (1)
    if p >= 5: assert s >= -(-3 * p // 2) - 2
    irr = T.irreducible()
    if p >= 10:
        assert s >= -(-3 * p // 2) - 1
        if irr: assert f[5] >= 5
    cf = [all(T.contains(F[k], T.mulC(x)) for x in F[k]) for k in range(2, q + 1)]   # C F_k in F_k ?
    if q >= 5: assert not (f[5] == f[4] + 1 and cf[4 - 2])                 # lemma "abscissae"
    print(f'{name}: p={p} s={s} m={m} irr={irr} | E {e} | F {f} | N {n} | V {v} | h1=0:{h10} c_s=1:{K.iszero(T.c[-1]-1)}'
          + (f' first k with e_s in E_k: {inE.index(True)}' if h10 and True in inE else '')
          + f' | s-(1) = {s-bound} | CF_k in F_k, k=2..{q}: {cf} {K.info}', flush=True)
    return T, E, F, N, V


def taps(name, K, A, b, p):
    """m >= 1: rows b A^m, exact for ell_m through word length p-m-1"""
    T = Tab(K, A, b); L = T.L
    check(name, K, A, b, 0, p)
    for m in range(1, p - 4):
        L = T.rowA(L); check(f'{name} tap', K, A, L, m, p - m)


if __name__ == '__main__':
    mode, files = sys.argv[1], sys.argv[2:]
    if mode == 'exact':
        P = 2 ** 61 - 1
        taps('Butcher(5,6) exact mod P', Mod(P), *butcher56(), 5)
        taps('Butcher(6,7) exact mod P', Mod(P), *butcher67(), 6)
        while True:
            P -= 2
            if P % 4 == 3 and mp.libmp.isprime(P) and sqrt_mod(21, P): break
        K = Mod(P); taps('Cooper-Verner(8,11) exact mod P', K, *cooper_verner(sqrt_mod(21, P), lambda n, d: K.conv(Fraction(n, d))), 8)
        P, A, b = stepanov_mod(ROOT + 'data/stepanov15_order10.txt'); taps('Stepanov(10,15) exact mod P', Mod(P), A, b, 10)
        P, A, b = exact18_mod(ROOT + 'analysis/certify18/s18_p11_exact_lob18_k156A.txt'); taps('(11,18) exact mod P', Mod(P), A, b, 11)  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    elif mode == 'hp':
        for f, s, p, dig in [('search/solutions/s13_p9_reduced_seed2_57_mp150.txt', 13, 9, 140), ('search/solutions/s13_p9_typeA_fixed_mp1500.txt', 13, 9, 200),
                        ('search/solutions/s13_p9_hpproj_khashin_j1.txt', 13, 9, 75), ('search/solutions/s13_p9_hpproj_moenius0_j4.txt', 13, 9, 75),
                        ('data/khashin13_order9_refined_S1.txt', 13, 9, 120), ('data/zhang16_order10_A1.txt', 16, 10, 65), ('data/zhang16_order10_A2.txt', 16, 10, 65),  # data/zhang16_order10_A1.txt, A2.txt removed 2026-12-12; see realization/cleanup/METHODS.md
                        ('search/solutions/s17_p11_zhang_rkresearch.txt', 17, 11, 34), ('search/solutions/s20_p11_rad20_k10_hp130.txt', 20, 11, 125),  # s20_p11_rad20_k10_hp130.txt removed 2026-12-12; see realization/cleanup/METHODS.md
                        ('search/solutions/s21_p11_rad21_k23_hp130.txt', 21, 11, 125)]:  # s21_p11_rad21_k23_hp130.txt removed 2026-12-12; see realization/cleanup/METHODS.md
            mp.mp.dps = dig + 15; A, b = load(ROOT + f, s); K = MP(mp.mpf(10) ** (-int(dig * .62)))
            taps(f.split('/')[-1], K, A, b, p) if dig > 100 else check(f.split('/')[-1], K, A, b, 0, p)
    elif mode == 'f64':
        from solve_cat import refine
        for f in files:
            s, p = map(int, re.search(r's(\d+)_p(\d+)', f).groups()); mp.mp.dps = 90; A, b = load(f, s)
            (A, b), res, rk, gap, dx = refine(A, b, p, mp.mpf('1e-75'), rtol=1e-8)
            check(f"{f.split('/')[-1]} (refined: residual {mp.nstr(res,2)}, change {mp.nstr(dx,2)}, rank {rk})", MP('1e-45'), A, b, 0, p)
    elif mode == 'cat':
        for f in files:
            p, s = map(int, re.search(r'cat(\d+)_(\d+)', f).groups()); mp.mp.dps = 95; A, b = load(f, s)
            taps(f.split('/')[-1], MP('1e-50'), A, b, p)
    else: raise SystemExit('unknown mode')
