"""positive controls for 'U killable' with x' = 2, b'' = 2 (the case T2 is about): planes {w in V_3 : (J^j w)(xi) = 0}"""
import random
from fractions import Fraction as Fr
import kx, spaces
rng = random.Random(2)
for xi in [1, 2, -1, Fr(1, 2)]:
    for j in [0, 1, 2, 3]:
        Wp = spaces.node_space(3, [(xi, j)])
        S = kx.Space(Wp); dims, V, inf = S.closure(rng)
        print('xi=%s j=%d x=%d b=%d mono=%s levels=%s killable=%s' % (xi, j, S.x, S.b, kx.has_monomial(Wp), dims, dims[-1] == S.m))
