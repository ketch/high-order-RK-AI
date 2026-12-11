"""Controls for the exact solver used in build_truncgbs.py (function copied by exec of its source up to the GBS part).
(a) negative: the first 3 stages of classical RK4 (levels 0..2) admit no weights of order 3 -> inconsistent;
(b) positive: the 4 stages of RK4 at order 4 -> unique b = (1/6, 1/3, 1/3, 1/6)."""
from fractions import Fraction as Fr
from rkx import trees_by_order, Weights, gamma
src = open('build_truncgbs.py').read()
start = src.index('def solve_exact'); end = src.index('# --- 1. GBS tableau')
exec(src[start:end])
T = trees_by_order(4)
A = {1: {0: Fr(1, 2)}, 2: {1: Fr(1, 2)}, 3: {2: Fr(1)}}
for s, q in [(3, 3), (4, 4)]:
    W = Weights(s, {i: r for i, r in A.items() if i < s})
    rows = [W.G(t) for n in range(1, q + 1) for t in T[n]]
    rhs = [Fr(1, gamma(t)) for n in range(1, q + 1) for t in T[n]]
    rank, cons, sol = solve_exact(rows, rhs)
    print(f'RK4, first {s} stages, order {q}: rank {rank}, consistent {cons}, solution {sol and [str(x) for x in sol]}')
