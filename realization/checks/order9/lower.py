"""Steps 5-6 adapted to (5,6), (6,7), (7,9), (8,11), (9,13): the column x in E_k (zero on the first dim E_k - 1 stages) and the row v in T_k (zero on the last
dim T_k - 1 stages) exist there too.  Prints the overlap of the supports, the budget left for letters between them, and the pairings; asserts that every
pairing agrees with its polynomial value, i.e. that the adapted argument gives true statements and no contradiction.   Run: python3 -B lower.py"""
import sys, glob, re, os
sys.path.insert(0, '..')
import lib
from own import *
from methods import I01, pmul
R = '../../../'
def Jp(K, f): return [K.el(0)] + [x*K.el(Fr(1, i + 1)) for i, x in enumerate(f)]
def flip(K, f):                                                     # f(1-t)
    out = [K.el(0)]; pw = [K.el(1)]
    for a in f: out = [x + y for x, y in zip(out + [K.el(0)]*(len(pw) - len(out)), [a*q for q in pw])]; pw = pmul(K, pw, [K.el(1), K.el(-1)])
    return out
seen = {}
def go(name, K, A, b, p, k):
    el = lambda x: x if isinstance(x, (FpEl, mp.mpf)) else K.el(x)
    A = [[el(x) for x in r] for r in A]; b = [el(x) for x in b]; s = len(A); D = Datum(K, A, [sum(r, K.el(0)) for r in A], [K.el(1)]*s, b); z = K.zero
    if not all(z(x) for x in D.h1()): return
    Dr = D.reflect(); F, G = D.Fs(5 if p > 5 else 4), Dr.Fs(5 if p > 5 else 4); de, dt = k + 1 + len(F[k]), k + 1 + len(G[k])
    X, V = D.S_elem_vanishing(F, k, de - 1), Dr.S_elem_vanishing(G, k, dt - 1); assert X and V
    x, g = X[0]; v, om = V[0]; v = v[::-1]; om = flip(K, om)
    fx = next(i for i in range(s) if not z(x[i])) + 1; lv = max(i for i in range(s) if not z(v[i])) + 1
    left = p - 1 - 2*k; y, gy, vals = x, g, []
    sh = lambda a: (str(a)[:6] if K.exact else mp.nstr(a, 4)) if not z(a) else '0'
    for m in range(left + 1):
        l, r = dot(v, y), I01(K, pmul(K, om, gy)); assert z(l - r); vals.append(f'v A^{m} x = {sh(l)}'); 
        if lv - fx < m: assert z(l)
        if m < left: l2, r2 = dot(v, D.Cx(y)), I01(K, pmul(K, om, [K.el(0)] + gy)); assert z(l2 - r2)
        y, gy = D.Ax(y), Jp(K, gy)
    key = (p, s); txt = f'k={k}: x on stages {fx}..{s}, v on 1..{lv}, overlap {max(0, lv-fx+1)}, letters left {left}; dim F_4, F\'_4 = {len(F[4])},{len(G[4])}; ' + ', '.join(vals)
    print(f'({p},{s}) {name}: {txt}')
P = 2**61 - 1; go('Butcher', Fp(P), *lib.butcher56(), 5, 1); go('Butcher', Fp(P), *lib.butcher67(), 6, 2)
mp.mp.dps = 95
for fn in sorted(glob.glob('../points/*.txt')):
    p, s = map(int, re.search(r'cat(\d+)_(\d+)', fn).groups()); go(os.path.basename(fn), MPF('1e-45'), *lib.load(fn, s), p, (p - 1)//2 if p == 6 else (p - 3)//2)
while not (P % 4 == 3 and mp.libmp.isprime(P) and lib.sqrt_mod(21, P)): P -= 2
M = lib.Mod(P); go('Cooper-Verner', Fp(P), *lib.cooper_verner(lib.sqrt_mod(21, P), lambda n, d: M.conv(Fr(n, d))), 8, 3)
for fn in sorted(glob.glob('../../cat10_search/generated811/*.txt')):
    if float(open(fn).readline().split()[-1]) < 1e-60: go(os.path.basename(fn), MPF('1e-40'), *lib.load(fn, 11), 8, 3)
mp.mp.dps = 90
for fn in sorted(glob.glob(R + 'search/solutions/s13_p9_hpproj_*.txt')): go(os.path.basename(fn), MPF('1e-42'), *lib.load(fn, 13), 9, 3)
mp.mp.dps = 150; go('reduced', MPF('1e-80'), *lib.load(R + 'search/solutions/s13_p9_reduced_seed2_57_mp150.txt', 13), 9, 3)
print('OK')
