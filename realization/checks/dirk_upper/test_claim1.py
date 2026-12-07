"""python3 test_claim1.py trees|series|Q  p0 p1 [gamma] [P]"""
import sys, time
from fractions import Fraction
from fld import Field
from build import method
from order import tree_test, series_test, linear_test
mode, p0, p1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
g = Fraction(sys.argv[4]) if len(sys.argv) > 4 else Fraction(1, 4)
P = int(sys.argv[5]) if len(sys.argv) > 5 else 2147483647
for p in range(p0, p1 + 1):
    t = time.time(); F = Field(0 if mode == 'Q' else P, seed=p); gam = F.num(g)
    A, b, info = method(F, gam, p); N = len(b)
    assert all(A[i, i] == gam for i in range(N)) and all(A[i, k] == 0 for i in range(N) for k in range(i + 1, N))
    assert 8 * N <= p * p + 17 * p and 8 * N >= p * (p + 2)
    bd = p * p / 8 + 17 * p / 8
    if mode == 'series':
        o = series_test(F, A, b, p + 1); o2 = series_test(F, A, b, p + 1, seed=5); assert o == o2 == p, (p, o, o2); res = f'series order {o}'
        if p <= 24: l = linear_test(F, A, b, p + 1); res += f', linear order {l}'; assert l == p
    else:
        bad = tree_test(F, A, b, p + 1); assert all(bad[i][0] == 0 for i in range(1, p + 1)) and bad[p + 1][0] > 0, (p, bad)
        res = f'all {sum(bad[i][1] for i in range(1, p+1))} trees of order <= p hold; order p+1: {bad[p+1][0]} of {bad[p+1][1]} fail'
    print(f'{mode} gamma={g} p={p} n={info["n"]} e={info["e"]} stages={N}={info["s0"]}+{info["n"]+1}+{info["n2"]} bound={bd:.1f}; {res}; {time.time()-t:.1f}s', flush=True)
