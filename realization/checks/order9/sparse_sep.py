"""Each sparse opening of ../cat10/sparse_examples.py (exact, over Q): dims, irreducibility, moments, and separation of S_2, S_3 on the six stages.
Also exhibits the vector y_{j+1} = 0 of part (a) of Lemma 3.   Run: python3 sparse_sep.py"""
import io, contextlib, sys
sys.path.insert(0, '../cat10')
with contextlib.redirect_stdout(io.StringIO()): import sparse_examples as SE
from own import *
K = QQ
for nm, (c, a) in SE.ex.items():
    n = 6; C = [Fr(0)] + [Fr(x) for x in c]; A = [[Fr(0)]*6 for _ in range(6)]
    for i in range(1, 6):
        for j in range(1, i): A[i][j] = Fr(a[i-1][j-1])
        A[i][0] = C[i] - sum(A[i][1:])
    D = Datum(K, A, C, [Fr(1)]*6, [Fr(0)]*5 + [Fr(1)]); F = D.Fs(5)
    assert D.spandim() == 6 and [len(f) for f in F[1:5]] == [0, 1, 2, 3]
    p = ker(K, [f[1:4] for f in F[3]], 3); assert len(p) == 1
    s = [dot(p[0], D.pw(k)[1:4]) for k in (1, 2, 3)]; hit = []
    for j in (1, 2):
        if s[j-1] == 0 and s[j] == 0:
            Y = []
            for i in (j, j + 1):                              # y_i = C^i eta - element of F_3 equal at stages 2,3
                B, pc, _ = ech(K, [f + D.pw(i)*0 for f in F[3]], 3); y = D.pw(i)
                for r, q in zip(B, pc): y = [x - y[q]*z for x, z in zip(y, r)]
                assert not any(y[:4]); Y.append(y)
            hit.append((j, 'y_%d = 0: %s' % (j + 1, not any(Y[1])), 'C y_j = y_{j+1}: %s' % (D.Cx(Y[0]) == Y[1])))
            assert not any(Y[1])
    print(f'{nm}: c_4,c_5 = {C[3]},{C[4]}  s = {[str(x) for x in s]}  separated S_2: {D.sep(F,2)}  S_3: {D.sep(F,3)}  dim F_5 = {len(F[5])}  {hit}')
    assert hit and not D.sep(F, 3)
print('all sparse openings are non-separated: OK')
