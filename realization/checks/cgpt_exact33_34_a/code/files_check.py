"""Quick exact checks on the five new exports (laptop): layout (strictly lower triangular, every entry present once),
largest |new - archive| / max(1, |archive|) over all entries (exact rationals), a21, and the exact residual of sum b - 1 in the
archived decimals and in the exports. usage: python3 -B files_check.py REPO_ROOT"""
import sys
from fractions import Fraction as F
from pathlib import Path
root = Path(sys.argv[1])
def read(fn):
    A, b = {}, {}
    for l in open(fn):
        w = l.split()
        if not w or w[0] not in ('a', 'b'): continue
        if w[0] == 'a':
            k = (int(w[1]), int(w[2])); assert k not in A; A[k] = F(w[3])
        else:
            k = int(w[1]); assert k not in b; b[k] = F(w[2])
    return A, b
pairs = [('s122_p33_exactA33t_1', '../search/solutions/s122_p33_exactA33t_1', 122), ('s122_p33_exactA33t_2', '../search/solutions/s122_p33_exactA33t_2', 122),
         ('s122_p33_exactA33u_1', '../search/solutions/s122_p33_exactA33u_1', 122), ('s131_p34_exactB34a_1', '../search/solutions/s131_p34_exactB34a_1', 131),
         ('s131_p34_exactB34a_59', '../search/solutions/s131_p34_exactB34a_59', 131)]
for new, old, s in pairs:
    An, bn = read(root/'search/solutions'/(new+'.txt')); Ao, bo = read(root/'realization'/(old+'.txt'))
    assert set(An) == {(i, j) for i in range(2, s+1) for j in range(1, i)}, 'layout'
    assert set(bn) == set(range(1, s+1))
    keysA = set(An) | set(Ao)
    worst = max(max(abs(An.get(k, 0)-Ao.get(k, 0))/max(1, abs(Ao.get(k, 0))) for k in keysA),
                max(abs(bn[k]-bo.get(k, 0))/max(1, abs(bo.get(k, 0))) for k in bn))
    print('%-24s stages %d; strictly lower triangular, complete; max rel. distance to archive %.3e; a21 = %.10f; sum b - 1: export %.2e, archive %.2e'
          % (new, s, float(worst), float(An[(2, 1)]), float(sum(bn.values())-1), float(sum(bo.values())-1)))
