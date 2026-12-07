"""Where dim F_4 = 4: rank of F_4 on stages 2..5 (rank 4 means that no row u on stages 2..5 kills F_4).   Run: python3 -B rank_F4.py"""
import sys, glob, collections
sys.path.insert(0, '..')
import lib
from own import *
R = '../../../'; tab = collections.Counter()
def go(K, A, b, key):
    el = lambda x: x if isinstance(x, (FpEl, mp.mpf)) else K.el(x)
    A = [[el(x) for x in r] for r in A]; D = Datum(K, A, [sum(r, K.el(0)) for r in A], [K.el(1)]*len(A), [el(x) for x in b])
    for nm, X in (('direct', D), ('reflected', D.reflect())):
        F = X.Fs(4); tab[key, nm, 'dim F_4 = %d' % len(F[4]), 'rank on 2..5 = %d' % rk(K, [f[1:5] for f in F[4]])] += 1
mp.mp.dps = 95
for fn in sorted(glob.glob('../points/cat7_9*.txt')): go(MPF('1e-45'), *lib.load(fn, 9), '(7,9)')
for fn in sorted(glob.glob('../../cat10_search/generated811/*.txt')):
    if float(open(fn).readline().split()[-1]) < 1e-60: go(MPF('1e-40'), *lib.load(fn, 11), '(8,11)')
P = 2**61 - 1
while not (P % 4 == 3 and mp.libmp.isprime(P) and lib.sqrt_mod(21, P)): P -= 2
M = lib.Mod(P); go(Fp(P), *lib.cooper_verner(lib.sqrt_mod(21, P), lambda n, d: M.conv(Fr(n, d))), '(8,11) Cooper-Verner')
mp.mp.dps = 90
for fn in sorted(glob.glob(R + 'search/solutions/s13_p9_hpproj_*.txt')): go(MPF('1e-42'), *lib.load(fn, 13), '(9,13) hpproj')
mp.mp.dps = 150
for fn in ('search/solutions/s13_p9_reduced_seed2_57_mp150.txt', 'search/solutions/s13_p9_typeA_fixed_mp1500.txt', 'data/khashin13_order9_refined_S1.txt'): go(MPF('1e-70'), *lib.load(R + fn, 13), '(9,13) ' + fn.split('/')[-1])
for k, v in tab.items(): print(v, *k)
