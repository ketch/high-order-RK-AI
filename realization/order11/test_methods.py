"""Test of the statements of PROOF.md on existing methods.   Run from realization/order11: python3 test_methods.py exact | cat | hp
Both sides are computed from the definitions: left datum (A, C, 1), shift 0; right datum (A^T, I-C, L^T) in reversed order, shift m.
For each output row L (b, and the rows b A^m, exact for (1-t)^m/m! through order p-m):
 dims f_k = dim F_k, f'_k = dim F'_k; types eL, eR (1: first relation holds, 0: not); pairing F'_k E_l = 0 for k+l <= p-1; separation; growth;
 Theorem 2 (f_5 >= 5 for type 1, f_4 >= 5 for type 0 unless an exceptional vector exists); Proposition 3: s >= q+1+f_q+f'_q+[exceptional column not in E_q] (p odd), and s >= ceil(3p/2) if p >= 11."""
import sys, glob, re
sys.path.insert(0, '../checks')
from lib import *
ROOT = '../../'

def datum(K, opA, opD, z, m, kmax):
    """returns lists E[k], F[k], N[k] (bases) for S_k = span{(w z, w^ 1)}, A x^i = x^{i+1}/(m+i+1), D x^i = x^{i+1}"""
    s = len(z); o = K.conv(0); cur = [list(z)+[K.conv(1)]+[o]*kmax]; st, po = range(s), range(s, s+kmax+1); E, F, N = [], [], []
    for k in range(kmax+1):
        if k:
            new = list(cur)
            for r in cur:
                v, f = r[:s], r[s:]
                new.append(opA(v)+[o]+[K.red(f[i]*K.conv(Fraction(1, m+i+1))) for i in range(kmax)]); new.append(opD(v)+[o]+f[:kmax])
            cur = basis(K, new)
        a, b = elim(K, cur, [st, po]); E.append([r[:s] for r in a]); N.append([r[s:] for r in b])
        a, b = elim(K, cur, [po, st]); F.append([r[:s] for r in b])
    return E, F, N

def closure_dim(K, ops, z):
    cur = basis(K, [z])
    while True:
        new = basis(K, cur+[f(v) for v in cur for f in ops])
        if len(new) == len(cur): return cur
        cur = new

def run(name, K, A, L, m, p):
    T = Tab(K, A, L, m)
    while K.iszero(T.L[-1]): s = T.s-1; T = Tab(K, [r[:s] for r in T.A[:s]], T.L[:s], m)
    if isinstance(K, MP): K.reset()
    res = T.residual(p); assert res == 0 if isinstance(K, Mod) else res < K.tol, res
    s, q = T.s, p//2; kk = p//2
    E, F, N = datum(K, T.mulA, T.mulC, [K.conv(1)]*s, 0, kk); Er, Fr, Nr = datum(K, T.rowA, T.rowY, T.L, m, kk)
    f, fr = [len(x) for x in F], [len(x) for x in Fr]; eR = 1-fr[1]; assert f[1] == 0 and fr[1] in (0, 1)
    for k in range(kk+1):
        l = min(p-1-k, kk); assert all(K.iszero(T.dot(r, x)) for r in Fr[k] for x in E[l])
        if 2*k <= p: assert not N[k]
        if 2*k <= p-1: assert not Nr[k]
    for j in range(1, kk): assert f[j+1] > f[j] and (2*j > p-1 or fr[j+1] > fr[j])
    # columns u with A u = 0, C u = u, modulo the kernel of all rows L w; only L u matters: solve on the span of the rows L w
    T8 = closure_dim(K, [T.rowA, T.rowY], T.L)                         # basis of rows; a functional u on T8 kills T8 A, T8 Y
    im = basis(K, [g(r) for r in T8 for g in (T.rowA, T.rowY)]); exc = rank(K, im+[T.L]) > rank(K, im)
    note = ''
    if eR: assert exc and K.iszero(T.c[-1]-1)                          # e_s
    if p >= 11 or (p >= 10 and eR == 0): assert len(Fr[4+eR]) >= 5 or exc
    if p >= 9 and eR == 0: assert fr[4] >= 5 or exc
    if p >= 10: assert f[5] >= 5
    if p % 2:
        es = [K.conv(0)]*(s-1)+[K.conv(1)]; add = 0
        if eR: assert not T.contains(E[q], es) and all(K.iszero(r[-1]) for r in Fr[q]); add = 1
        cnt = q+1+f[q]+fr[q]+add; assert s >= cnt
        if p >= 11: assert cnt >= 3*q+2
    else: cnt = q+1+f[q]+fr[q-1]; assert s >= cnt; assert p < 12 or cnt >= 3*q
    print(f'{name}: p={p} m={m} s={s} right type {eR} exceptional column {exc} | f {f} | f\' {fr} | dim T_inf {len(T8)} | count {cnt} {K.info}', flush=True)

def taps(name, K, A, b, p, mmax=99):
    T = Tab(K, A, b); L = T.L
    for m in range(0, min(p-4, mmax+1)):
        if m: L = T.rowA(L)
        run(name, K, A, L, m, p-m)

if sys.argv[1] == 'exact':
    P = 2**61-1; taps('Butcher(5,6)', Mod(P), *butcher56(), 5); taps('Butcher(6,7)', Mod(P), *butcher67(), 6)
    while True:
        P -= 2
        if P % 4 == 3 and mp.libmp.isprime(P) and sqrt_mod(21, P): break
    K = Mod(P); taps('Cooper-Verner(8,11)', K, *cooper_verner(sqrt_mod(21, P), lambda n, d: K.conv(Fraction(n, d))), 8)
    P, A, b = stepanov_mod(ROOT+'data/stepanov15_order10.txt'); taps('Stepanov(10,15)', Mod(P), A, b, 10)
    P, A, b = exact18_mod(ROOT+'analysis/certify18/s18_p11_exact_lob18_k156A.txt'); taps('(11,18)', Mod(P), A, b, 11)  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
elif sys.argv[1] == 'cat':
    for g in sorted(glob.glob('../checks/points/cat*.txt')):
        p, s = map(int, re.search(r'cat(\d+)_(\d+)', g).groups()); mp.mp.dps = 95; A, b = load(g, s); taps(g.split('/')[-1], MP('1e-50'), A, b, p)
else:
    for g, s, p, dig in [('search/solutions/s17_p11_zhang_rkresearch.txt', 17, 11, 34), ('search/solutions/s13_p9_reduced_seed2_57_mp150.txt', 13, 9, 140), ('search/solutions/s13_p9_typeA_fixed_mp1500.txt', 13, 9, 200),
                         ('data/zhang16_order10_A1.txt', 16, 10, 65), ('search/solutions/s20_p11_rad20_k10_hp130.txt', 20, 11, 125), ('search/solutions/s21_p11_rad21_k23_hp130.txt', 21, 11, 125)]:  # data/zhang16_order10_A1.txt, s20_p11_rad20_k10_hp130.txt, s21_p11_rad21_k23_hp130.txt removed 2026-12-12; see realization/cleanup/METHODS.md
        mp.mp.dps = dig+15; A, b = load(ROOT+g, s); taps(g.split('/')[-1], MP(mp.mpf(10)**(-int(dig*.62))), A, b, p, 99 if dig > 100 else 0)
print('ALL ASSERTIONS PASSED', sys.argv[1])
