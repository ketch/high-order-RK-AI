"""controls of kx.closure: killable sharp examples, the two h1_next examples, an algebraic-node control, ctrl b = 2"""
import random, time, sys
import sympy as sp
from fractions import Fraction as Fr
import kx, spaces
rng = random.Random(1)
def show(name, Wp):
    t0 = time.time()
    S = kx.Space(Wp)
    dims, V, infos = S.closure(rng)
    print('%-40s x=%d b=%d mono=%s levels=%s closure=%d/%d rkW(levels)=%s  (%.1fs)' % (name, S.x, S.b, kx.has_monomial(Wp), dims,
          dims[-1] if dims else 0, S.m, [None] if not dims else '?', time.time() - t0))
    for i, inf in enumerate(infos): print('     level %d nodes: %s' % (i + 1, inf))
    return S, dims
# sharp6: (J^2 w)(3) = (J^2 w)(7) = 0 on V_6
show('sharp6-type k=6 (3,2),(7,2)', spaces.node_space(6, [(3, 2), (7, 2)]))
show('k=4 w(1)=0,(J^2w)(1)=0 (check A, x=2)', spaces.node_space(4, [(1, 0), (1, 2)]))
show('h1_next ex_b3x4_pm', spaces.load('../../h1_next/ex/ex_b3x4_pm.json'))
show('h1_next ex_b3x3_sparse', spaces.load('../../h1_next/ex/ex_b3x3_sparse.json'))
# algebraic control: chains at the roots of c^2 - 2, k=6, (J^2 w)(theta) = 0 for both conjugates -> rational rows
c = sp.Symbol('c'); k = 6
rows = []
for part in range(2):
    rows.append([Fr(0)] * k)
for n in range(1, k + 1):
    e = sp.rem(sp.expand(sp.Rational(1, (n + 1) * (n + 2)) * c ** (n + 2)), c ** 2 - 2, c)
    pe = sp.Poly(e, c)
    for (pw,), co in pe.terms():
        rows[pw][n - 1] = Fr(int(sp.Rational(co).p), int(sp.Rational(co).q))
N = kx.nullspace(rows, k)
show('alg control k=6, J^2 at roots of c^2-2', [[Fr(0)] + v for v in N])
