"""[N] The structure of Sections 4 and 5 of CHECK.md, read off the tableau file alone (mpmath, 105 digits).   python3 structure.py FILE"""
import sys
from mpmath import mp, mpf, nstr
from start import reduce_, nullspace
mp.dps = 120; n = 22; A = [[mpf(0)]*n for _ in range(n)]; b = [mpf(0)]*n; tol = mpf(10)**(-60)
for l in open(sys.argv[1]):
    w = l.split()
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mpf(w[3])
    if w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
def run(A, b, name):
    c = [sum(r) for r in A]; mul = lambda v: [sum(A[i][j]*v[j] for j in range(i)) if i else mpf(0) for i in range(n)]; cm = lambda v, w: [x*y for x, y in zip(v, w)]; dot = lambda u, v: sum(x*y for x, y in zip(u, v)); sc = lambda v: [x/max(abs(e) for e in v) for x in v]
    F = {1: []}; rk = lambda V: len(reduce_([sc(v) for v in V], tol)[0]); pw = [[x**k for x in c] for k in range(9)]
    for k in range(2, 8): F[k] = reduce_([sc(v) for v in F[k-1]+[cm(c, v) for v in F[k-1]]+[mul(v) for v in F[k-1]]+[[x-y/k for x, y in zip(mul(pw[k-1]), pw[k])]]], tol)[0]
    E7 = F[7]+pw[:8]; print(name, 'dim F_1..F_7:', [len(F[k]) for k in range(1, 8)], ' dim E_7:', rk(E7)); return c, F, E7, mul, cm, dot, rk
c, F, E7, mul, cm, dot, rk = run(A, b, 'method:')
Z = (1, 2, 3, 5); e = lambda i: [mpf(int(j == i)) for j in range(n)]
print('e_2, e_3, e_4, e_6 in F_5:', rk(F[5]+[e(i) for i in Z]) == 5, '| largest entry of F_4 outside Z:', nstr(max(abs(v[i]) for v in F[4] for i in range(n) if i not in Z), 3), '| F_2 multiple of e_2:', rk(F[2]+[e(1)]) == 1)
V = [[0 if i in Z else x for i, x in enumerate(v)] for v in F[5]]; t = max(V, key=lambda v: max(map(abs, v))); t = [x/t[4] for x in t]; print('t_22 =', nstr(t[21], 3), ' t_1 =', nstr(t[0], 3))
bt = [x*y for x, y in zip(b, t)]; norm = lambda v: max(map(abs, v)); print('(E): sum b t x, x in E_7, largest:', nstr(max(abs(dot(bt, v))/norm(v) for v in E7), 3))
W6 = reduce_([[0 if i in Z else x for i, x in enumerate(v)] for v in F[6]], tol)[0]; assert len(W6) == 3                              # t, ct, h
from mpmath import matrix, lu_solve
co = lu_solve(matrix([[v[i] for v in W6] for i in (4, 6, 7)]), matrix([0, 0, 1])); h = [sum(co[k]*W6[k][i] for k in range(3)) for i in range(n)]
t2 = cm(t, t); print('(H): sum b h^2 =', nstr(dot(b, cm(h, h)), 3), ' terms up to', nstr(max(abs(x*y*y) for x, y in zip(b, h)), 3), '| (M): b C A t^2 =', nstr(dot(cm(b, c), mul(t2)), 3), ' terms up to', nstr(max(abs(x*y) for x, y in zip(cm(b, c), mul(t2))), 3))
big = max((abs(A[i][j]), i+1, j+1) for i in range(n) for j in range(i)); print('max |a_ij| = %s at (%d,%d); nodes in [%s, %s]; b_10 = %s' % (nstr(big[0], 7), big[1], big[2], nstr(min(c), 5), nstr(max(c), 5), nstr(b[9], 4)))
