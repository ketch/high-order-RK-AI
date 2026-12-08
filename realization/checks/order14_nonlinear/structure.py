"""[N] Structure of a 25-stage method, read off the tableau file alone (mpmath).   python3 structure.py FILE"""
import sys
from mpmath import mp, mpf, nstr
mp.dps = 120; n = 25; tol = mpf(10)**(-55)
def reduce_(vs):
    """reduced echelon basis of the span of vs (complete pivoting)"""
    vs = [list(v) for v in vs]; piv = []; out = []
    while vs:
        m, i = max((max(abs(e) for e in v), i) for i, v in enumerate(vs))
        if m < tol: break
        v = vs.pop(i); j = max(range(len(v)), key=lambda k: abs(v[k])); p = v[j]; v = [e/p for e in v]
        f = lambda u: [e-u[j]*g for e, g in zip(u, v)]
        vs = [f(u) for u in vs]; out = [f(u) for u in out]+[v]; piv.append(j)
    return out, piv
def spaces(A, c, top):
    N = len(c); mul = lambda v: [sum((A[i][j]*v[j] for j in range(i)), mpf(0)) for i in range(N)]; sc = lambda v: [x/max(max(abs(e) for e in v), mpf(10)**-60) for x in v]
    F = {1: []}
    for k in range(2, top+1):
        q = [x-c[i]**k/k for i, x in enumerate(mul([x**(k-1) for x in c]))]
        F[k] = reduce_([sc(v) for v in F[k-1]+[[x*y for x, y in zip(c, v)] for v in F[k-1]]+[mul(v) for v in F[k-1]]+[q]])[0]
    return F
def read(name):
    A = [[mpf(0)]*n for _ in range(n)]; b = [mpf(0)]*n
    for l in open(name):
        w = l.split()
        if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mpf(w[3])
        if w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
    return A, b, [sum(r) for r in A]
if __name__ == '__main__':
    A, b, c = read(sys.argv[1]); rk = lambda V: len(reduce_(V)[0]); e = lambda i: [mpf(int(i == j)) for j in range(n)]
    print('equal nodes:', [(i+1, j+1) for j in range(n) for i in range(j) if abs(c[i]-c[j]) < tol], ' c_3-c_4/2 = %s, c_25-1 = %s, zero weights at' % (nstr(c[2]-c[3]/2, 2), nstr(c[24]-1, 2)), [i+1 for i in range(n) if abs(b[i]) < tol])
    F = spaces(A, c, 7); pw = [[x**k for x in c] for k in range(8)]
    print('dim F_2..F_7:', [len(F[k]) for k in range(2, 8)], ' dim E_6, E_7 (with the powers of c):', rk(F[6]+pw[:7]), rk(F[7]+pw))
    for k in range(2, 8): print('  support of F_%d:' % k, [i+1 for i in range(n) if max(abs(v[i]) for v in F[k]) > tol])
    Z = range(1, 7); print('K^Z in F_5, F_6:', [rk(F[k]+[e(i) for i in Z]) == len(F[k]) for k in (5, 6)], ' largest value of F_6, F_7 outside Z at stage 25:', [nstr(max(abs(v[24]) for v in F[k]), 2) for k in (6, 7)])
    T = reduce_([[0 if i in Z else x for i, x in enumerate(v)] for v in F[6]])[0]; print('dim of F_6 on W:', len(T), '; t_i, c t_i span F_7 on W:', rk(T+[[x*y for x, y in zip(c, v)] for v in T]) == 4 == rk([[0 if i in Z else x for i, x in enumerate(v)] for v in F[7]]))
    print('largest |sum b t_i t_j|, |sum b c t_i t_j|, |sum b c^2 t_i t_j|:', [nstr(max(abs(sum(b[i]*c[i]**p*u[i]*v[i] for i in range(n))) for u in T for v in T), 3) for p in (0, 1, 2)])
    N = range(n); AR = [[b[n-1-j]*A[n-1-j][n-1-i]/b[n-1-i] if b[n-1-i] != 0 and j < i else mpf(0) for j in range(19)] for i in range(19) if abs(b[n-1-i]) > tol]; h = [1-c[n-1-i] for i in range(13)]
    print('left half (stages 1..12), dim F_2..F_7:', [len(v) for k, v in spaces([r[:12] for r in A[:12]], c[:12], 7).items() if k > 1])
    G = spaces([r[:13] for r in AR[:13]], h, 7); print('right half (13 reflected stages), dim F_2..F_7:', [len(v) for k, v in G.items() if k > 1])
    g = h[3]; D = [-(g-h[i])*(g-h[i+1])/(h[i]*h[i+1]) for i in (5, 7, 9)]; print('D from the node pairs (6,7), (8,9), (10,11) of the right half:', nstr(D[0], 20), ' differences', nstr(D[1]-D[0], 2), nstr(D[2]-D[0], 2), ' a_13,12 =', nstr(AR[12][11], 2))
    print('a_5: (1,0,4,1)/6 ?', [nstr(6*x/c[3], 5) for x in A[4][:4]], ' a_72 =', nstr(A[6][1], 2), ' a_76 =', nstr(A[6][5], 5))
