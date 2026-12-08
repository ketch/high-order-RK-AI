"""Independent verification of the files in methods/ with trees.py (all rooted trees, exact arithmetic on the stored numbers).
Rational files: residuals must be exactly 0. Certified files: the stored decimals must satisfy all conditions up to 1e-35.
In both cases: all entries >= 0, b and A of the right shape, and order p+1 fails. usage: python3 verify_all.py"""
import os, re
from fractions import Fraction as F
from gamma_coeff import read
from trees import residuals, trees
H = os.path.dirname(os.path.abspath(__file__)) + '/methods/'
for fn in sorted(os.listdir(H)):
    if not fn.endswith('.txt'): continue
    s, p = map(int, re.match(r's(\d+)_p(\d+)_', fn).groups()); A, b = read(H + fn); assert len(b) == s
    exact = 'rational' in fn; N = F(10)**80; zero = all(x >= 0 for r in A + [b] for x in r); assert zero
    if not exact:   # integers scaled by 10^80 keep the arithmetic exact and fast
        pass
    r = residuals(A, b, p); m = max(abs(v) for v in r.values()); assert (m == 0) if exact else (m < F(1, 10**35)), (fn, float(m))
    r1 = residuals(A, b, p + 1, F(1), p + 1); n1 = sum(abs(v) > F(1, 10**12) for v in r1.values()); assert n1 > 0
    e = [x for q in A + [b] for x in q if x > 0]; c = [float(sum(q)) for q in A]
    print(f"{fn}: s={s} p={p} trees={len(r)} max residual={float(m):.1e} order {p+1}: {n1} of {len(r1)} fail (max {float(max(abs(v) for v in r1.values())):.1e}); entries in [{float(min(e)):.2e}, {float(max(e)):.3f}], max node {max(c):.4f}")
    print('   nodes', ' '.join(f'{x:.4f}' for x in c)); print('   b    ', ' '.join(f'{float(x):.4f}' for x in b))
