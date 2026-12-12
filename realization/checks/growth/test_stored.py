"""Stored tableaux: 14 stages, order 10 over prime fields; stored real methods in high precision.
Run: python3 test_stored.py [ff | hp | float [order]]"""
import sys, glob, os, re, time
from core import *
R = '../../..'; here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)

def load_ff(fn):
    P = int(re.search(r'_F(\d+)_', fn).group(1)); D = {}
    for l in open(fn):
        if l[0] != '#' and l.strip():
            t = l.split(); D[(t[0],)+tuple(map(int, t[1:-1]))] = int(t[-1])
    n = max(k[1] for k in D); K = Mod(P)
    A = K.arr([[D.get(('a', i, j), 0) for j in range(1, n+1)] for i in range(1, n+1)])
    g = lambda s: K.arr([D.get((s, i), 0) for i in range(1, n+1)])
    return K, A, g('c'), g('eta'), g('b')

def load_real(fn, s, K):
    L = [l.split() for l in open(fn) if l.strip() and l[0] != '#']
    A = K.arr([[0]*s for _ in range(s)]); b = K.arr([0]*s)
    if len(L[0]) == 9:                       # Stepanov: layout described in verify_stepanov15.py
        q = mp.sqrt; al = q((7+2*q(7))/21); be = q((7-2*q(7))/21); B = [1, q(3), q(7), q(21), al, be, q(7)*al, q(7)*be]
        v = [sum(int(x)*y for x, y in zip(t, B))/int(t[8]) for t in L]; assert len(v) == 2*s+s*(s-1)//2
        b[:] = v[s:2*s]; k = 2*s
        for i in range(s):
            for j in range(i): A[i, j] = v[k]; k += 1
        assert max(abs(x-y) for x, y in zip(A.dot(K.arr([1]*s)), v[:s])) < K.tol
    elif L[0][0] in 'ac':
        for t in L:
            if t[0] == 'a': A[int(t[1])-1, int(t[2])-1] = mp.mpf(t[3])
            elif t[0] == 'b': b[int(t[1])-1] = mp.mpf(t[2])
    else:
        v = [mp.mpf(t[0]) for t in L]; assert len(v) == s*(s+1)//2, (fn, len(v)); k = 0
        for i in range(s):
            for j in range(i): A[i, j] = v[k]; k += 1
        for i in range(s): b[i] = v[k]; k += 1
    one = K.arr([1]*s); return A, A.dot(one), one, b

if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'ff'; t0 = time.time()
    if what == 'ff':
        for f in sorted(glob.glob('../order10_short/*_F*.txt')):
            K, *T = load_ff(f); analyze(K, *T, 10, os.path.basename(f))
    S = R+'/search/solutions/'
    if what == 'hp':
        for f, s, p, dps, tol in (('s13_p9_reduced_seed2_57_mp150.txt', 13, 9, 150, '1e-60'), ('s13_p9_typeA_fixed_mp1500.txt', 13, 9, 300, '1e-100'),
                  ('s17_p11_zhang_rkresearch.txt', 17, 11, 40, '1e-14'), ('s18_p11_exact_lob18_k156A.txt', 18, 11, 64, '1e-25'),  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
                  ('s20_p11_rad20_k10_hp130.txt', 20, 11, 130, '1e-50'), ('s21_p11_rad21_k23_hp130.txt', 21, 11, 130, '1e-50')):  # s20_p11_rad20_k10_hp130.txt, s21_p11_rad21_k23_hp130.txt removed 2026-12-12; see realization/cleanup/METHODS.md
            K = Real(dps, tol); analyze(K, *load_real(S+f, s, K), p, f)
        for f, s, p, dps, tol in (('zhang16_order10_A1.txt', 16, 10, 67, '1e-20'), ('zhang16_order10_A2.txt', 16, 10, 67, '1e-20'),  # zhang16_order10_A1.txt, A2.txt removed 2026-12-12; see realization/cleanup/METHODS.md
                  ('stepanov15_order10.txt', 15, 10, 60, '1e-12'), ('khashin13_order9_refined_S1.txt', 13, 9, 60, '1e-12')):
            K = Real(dps, tol); analyze(K, *load_real(R+'/data/'+f, s, K), p, f)
    if what == 'float':                      # double precision; only results with a clear gap are counted
        stat = {}; bad = []
        for f in sorted(os.listdir(S)):
            m = re.match(r's(\d+)_p(\d+)_', f); s, p = int(m[1]), int(m[2])
            if len(sys.argv) > 2 and p != int(sys.argv[2]): continue
            if 'mp1' in f or 'hp130' in f: continue
            if f == 's18_p11_nsgeo_lob18_k.txt': print('skipped (header only, no coefficients):', f); continue
            K = Real(30, '1e-5')
            T = load_real(S+f, s, K)
            try: n, res = analyze(K, *T, p, f, verbose=False)
            except AssertionError as e: bad.append((f, str(e)[:60], mp.nstr(K.big0, 2), mp.nstr(K.small1, 2))); continue
            if K.small1 < 100*K.big0: bad.append((f, 'no clear gap', mp.nstr(K.big0, 2), mp.nstr(K.small1, 2))); continue
            key = (s, n, p)+tuple((res[x][0], tuple(res[x][1])) for x in ('columns', 'rows')); stat[key] = stat.get(key, 0)+1
        for k, v in sorted(stat.items()): print(v, 'methods: stages %d (minimal %d), order %d;' % k[:3], 'columns', *k[3], 'rows', *k[4])
        print(len(bad), 'not decided in double precision:'); [print('  ', *t) for t in bad]
    print('all assertions passed, %.0f s' % (time.time()-t0))
