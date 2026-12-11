"""Checker B: write a refined solution (output of refine.py, 100-digit values) as a method file with 80 significant
digits and a header giving the source and the residual of all order-p conditions recomputed here (mpmath, 120 digits).
Refuses to overwrite.  Usage: python3 store_method.py sol.txt p out.txt "source description"
"""
import sys
import mpmath as mp
from rknlib import read, conditions, residuals

mp.mp.dps = 120
src, p, out, desc = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
A, c, d, b = read(src)
f = lambda x: mp.mpf(x.numerator) / x.denominator
Am = [[f(x) for x in row] for row in A]
cm, dm, bm = [f(x) for x in c], [f(x) for x in d], [f(x) for x in b]
s = len(c)


def fmt(x):
    return '0' if x == 0 else mp.nstr(x, 80, min_fixed=-5, max_fixed=5)


# round to the stored digits first, then recompute the residual of the stored values
Am = [[mp.mpf(fmt(x)) for x in row] for row in Am]
cm, dm, bm = [mp.mpf(fmt(x)) for x in cm], [mp.mpf(fmt(x)) for x in dm], [mp.mpf(fmt(x)) for x in bm]
conds = conditions(p)
r = residuals(Am, cm, dm, bm, [(t, k, mp.mpf(ex.numerator) / ex.denominator) for (t, k, ex) in conds], mp.mpf(0))
res = max(abs(x) for x in r)
with open(out, 'x') as fo:
    fo.write(f"# explicit RKN method for y'' = f(t, y), order {p} (all {len(conds)} SN-tree conditions), {s} stages\n")
    fo.write(f'# source: {desc}\n')
    fo.write(f'# max residual of the order-{p} conditions of the stored 80-digit values: {mp.nstr(res, 3)} '
             f'(checks/rkn_order10_b/rknlib.py, mpmath 120 digits)\n')
    fo.write('# lines: "a i j value" (abar), "c i value", "d i value" (weights of y\'), "b i value" (weights of y = bbar)\n')
    for i in range(s):
        for j in range(i):
            fo.write(f'a {i+1} {j+1} {fmt(Am[i][j])}\n')
    for nm, v in (('c', cm), ('d', dm), ('b', bm)):
        for i in range(s):
            fo.write(f'{nm} {i+1} {fmt(v[i])}\n')
print(out, 'residual', mp.nstr(res, 3))
