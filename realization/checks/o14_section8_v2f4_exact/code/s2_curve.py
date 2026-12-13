"""Step 2: the curve P_2(b,k) and the cofactor vectors of the middle matrix.

 * P_2: the README's 5x5 determinant (rows (0,1),(1,1),(0,2),(1,2),(0,3)), factored; also the gcd of all six
   5x5 minors of the 6x5 middle matrix M (each minor times g_1 = 1 is in the ideal: det(M_5) w = adj(M_5) M_5 w).
 * For every 4-row subset R: the signed 4x4 cofactor vector v_R (M_R v_R = 0 identically), its content
   gamma_R (gcd of the five entries) and the factored gamma_R.
Writes curve.pkl. Usage: python3 s2_curve.py
"""
import itertools, pickle
import sympy as S
from v2lib import middle_matrix, b, k

M = middle_matrix()
# clear denominators row by row (row scaling does not change kernels)
Mi = []
for r in range(6):
    den = S.ilcm(*[S.Poly(M[r, j], b, k).clear_denoms()[0] for j in range(5)])
    Mi.append([S.expand(M[r, j] * den) for j in range(5)])
Mi = S.Matrix(Mi)
print('row degrees (total):', [max(S.Poly(Mi[r, j], b, k).total_degree() for j in range(5)) for r in range(6)])

minors5 = []
for drop in range(6):
    rows = [r for r in range(6) if r != drop]
    d = S.expand(Mi.extract(rows, list(range(5))).det(method='berkowitz'))
    minors5.append(d)
    print('5x5 minor without row', drop, ':', S.factor_list(d)[0], [(S.Poly(q, b, k).total_degree(), e) for q, e in S.factor_list(d)[1]])
readme = minors5[2]          # rows (0,1),(1,1),(0,2),(1,2),(0,3): drop row index 2 = (2,1)
fl = S.factor_list(readme)
print('README determinant factors:')
for q, e in fl[1]:
    print('  ', e, S.Poly(q, b, k).total_degree(), q if S.Poly(q, b, k).total_degree() <= 2 else '...')
P2 = [q for q, e in fl[1] if S.Poly(q, b, k).total_degree() == 5 and S.degree(q, k) == 5]
assert len(P2) == 1
P2 = S.Poly(P2[0], b, k).primitive()[1].as_expr()
print('P2 =', P2)
print('P2 irreducible over Q:', len(S.factor_list(P2)[1]) == 1 and S.factor_list(P2)[1][0][1] == 1)
g5 = S.gcd_list(minors5)
print('gcd of the six 5x5 minors:', S.factor(g5))

cof = {}
for R in itertools.combinations(range(6), 4):
    MR = Mi.extract(list(R), list(range(5)))
    v = [S.expand((-1)**j * MR.extract(list(range(4)), [i for i in range(5) if i != j]).det(method='berkowitz')) for j in range(5)]
    assert all(S.expand(sum(MR[r, j] * v[j] for j in range(5))) == 0 for r in range(4))
    gam = S.gcd_list(v)
    u = [S.cancel(x / gam) for x in v]
    cof[R] = (v, gam, u)
    print('R =', R, 'content', S.factor(gam), 'degrees of u:', [S.Poly(x, b, k).total_degree() if x != 0 else None for x in u], flush=True)
pickle.dump(dict(Mi=Mi, P2=P2, minors5=minors5, cof=cof), open('curve.pkl', 'wb'))
