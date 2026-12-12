"""Exact checks on the four new exports (laptop, exact rationals): layout (strictly lower triangular, every entry once),
largest |new - archive| / max(1, |archive|) over all entries, the header claims, sum b - 1, and (p+1) b c^p - 1 in
exact rational arithmetic on the printed midpoints (with c = A1 of the printed entries) for k = 0..p+1.
usage: python3 -B files_check.py REPO_ROOT"""
import sys, re
from fractions import Fraction as F
from pathlib import Path
root = Path(sys.argv[1])
def read(fn):
    A, b, head = {}, {}, []
    for l in open(fn):
        w = l.split()
        if not w: continue
        if w[0].startswith('#'): head.append(l.strip()); continue
        if w[0] == 'a':
            k = (int(w[1]), int(w[2])); assert k not in A; A[k] = F(w[3])
        elif w[0] == 'b':
            k = int(w[1]); assert k not in b; b[k] = F(w[2])
    return A, b, head
T = 'cgpt/certify-records-28-32/tableaux/'
cases = [('s88_p28_exactb28w_1', 'realization/moderate/explicit13/methods/erk28_88_a.txt', 88, 28),
         ('s107_p31_exactj31P_94', 'realization/moderate/explicit13/methods/erk31_107_a.txt', 107, 31),
         ('s115_p32_exactZ32s_120', 'realization/diag32/methods/erk32_115_Z32s_120d.txt', 115, 32),
         ('s115_p32_exactZ32s_231', 'realization/diag32/methods/erk32_115_Z32s_231d.txt', 115, 32)]
for new, old, s, p in cases:
    An, bn, hn = read(root/T/(new+'.txt')); Ao, bo, ho = read(root/old)
    assert set(An) == {(i, j) for i in range(2, s+1) for j in range(1, i)}, 'layout'
    assert set(bn) == set(range(1, s+1))
    keysA = set(An) | set(Ao)
    worst = max(max(abs(An.get(k, 0)-Ao.get(k, 0))/max(1, abs(Ao.get(k, 0))) for k in keysA),
                max(abs(bn[k]-bo.get(k, 0))/max(1, abs(bo.get(k, 0))) for k in bn))
    e1, e2 = [int(re.search(r'1e-(\d+)', h).group(1)) for h in hn[1:3]]
    c = [sum(An.get((i, j), 0) for j in range(1, i)) for i in range(1, s+1)]
    bb = [bn[i] for i in range(1, s+1)]
    bush = [(k+1)*sum(x*ci**k for x, ci in zip(bb, c))-1 for k in range(p+2)]
    print('%-24s %d stages; layout complete; max rel. distance to archive %.3e (header: < 1e-%d) ; header export bound 1e-%d' % (new, s, float(worst), e1, e2))
    print('   max|a| %.3e, max|b| %.3e; on the printed midpoints: max_k<=p |(k+1) b c^k - 1| = %.2e; (p+1) b c^p - 1 = %.11e; (p+2) b c^(p+1) - 1 = %.3e'
          % (float(max(abs(v) for v in An.values())), float(max(abs(v) for v in bb)), float(max(abs(t) for t in bush[:p])), float(bush[p]), float(bush[p+1])))
    assert worst < F(1, 10**e1)
