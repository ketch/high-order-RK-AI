"""Starting values of the 17 unknowns from a stored tableau (mpmath; heuristic, not part of the proof)."""
from fractions import Fraction as Fr
from mpmath import mp, mpf, matrix, lu_solve
def read(name, n=22):
    A = [[Fr(0)]*n for _ in range(n)]; b = [Fr(0)]*n
    for l in open(name):
        w = l.split()
        if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
        if w[0] == 'b': b[int(w[1])-1] = Fr(w[2])
    return A, b
def reduce_(vs, tol):
    """reduced echelon basis of the span of vs (complete pivoting)"""
    vs = [list(v) for v in vs]; piv = []; out = []
    while True:
        big = [(max(abs(e) for e in v), i) for i, v in enumerate(vs)]
        m, i = max(big) if big else (0, 0)
        if m < tol: return out, piv
        v = vs.pop(i); j = max(range(len(v)), key=lambda k: abs(v[k])); v = [e/v[j] for e in v]
        vs = [[e-u[j]*f for e, f in zip(u, v)] for u in vs]; out = [[e-u[j]*f for e, f in zip(u, v)] for u in out]+[v]; piv.append(j)
def nullspace(vs, n, tol):
    out, piv = reduce_(vs, tol); free = [j for j in range(n) if j not in piv]
    return [[mpf(int(j == k)) if j in free else -out[piv.index(j)][k] for j in range(n)] for k in free]
def span6(A, c):
    """functionals on tP_5 (moments 1..6) of the rows that annihilate F_6 of an 11-stage half"""
    n = 11; mul = lambda v: [sum((A[i][j]*v[j] for j in range(i)), mpf(0)) for i in range(n)]; cm = lambda v: [x*y for x, y in zip(c, v)]
    F = []; tol = mpf(10)**(-60)
    for k in range(2, 7):
        F = F+[cm(v) for v in F]+[mul(v) for v in F]+[[x-y/k for x, y in zip(mul([e**(k-1) for e in c]), [e**k for e in c])]]
        F, _ = reduce_([[e/max(abs(x) for x in v) for e in v] for v in F], tol); print('  dim F_%d = %d' % (k, len(F)))
    rows = nullspace(F, n, tol); assert len(rows) == 4
    mom = [[sum(r[i]*c[i]**k for i in range(n)) for k in range(7)] for r in rows]
    e = max(mom, key=lambda m: abs(m[0])); mom = [[u-m[0]/e[0]*v for u, v in zip(m, [1]+[0]*6)] for m in mom]          # subtract multiples of delta_0
    sp, _ = reduce_([m[1:] for m in mom], tol); assert len(sp) == 3; return [[0]+v for v in sp]
def param(sp):
    """moment 2 of the element with moments 6, 1, 3 = 0, 0, 1"""
    M = matrix(3, 3); r = matrix([0, 0, 1])
    for j, v in enumerate(sp):
        for i, k in enumerate((6, 1, 3)): M[i, j] = v[k]
    x = lu_solve(M, r); return sum(x[j]*sp[j][2] for j in range(3))
def start(name):
    mp.dps = 130; A, b = read(name); n = 22; c = [sum(r) for r in A]; f = lambda x: mpf(x.numerator)/x.denominator
    AL = [[f(A[i][j]) for j in range(11)] for i in range(11)]; cL = [f(x) for x in c[:11]]
    AR = [[f(b[21-j]*A[21-j][21-i]/b[21-i]) for j in range(11)] for i in range(11)]; h = [f(1-c[21-i]) for i in range(11)]; C = h[4]
    print('left half:'); sL = span6(AL, cL); print('right half (reflected):'); sR = span6(AR, h)
    h6, h7, h8, h9, h10, h11 = h[5:]; ka = -(C-h6)*(C-h7)/(h6*h7)
    # v: f''(C) + ka f''(0) + v f'(0) in the span
    d = [mpf(0), mpf(0)]+[k*(k-1)*C**(k-2) for k in range(2, 7)]; d[2] += 2*ka; M = matrix(4, 4)
    for i, k in enumerate((1, 2, 3, 4)):
        for j in range(3): M[i, j] = sR[j][k]
        M[i, 3] = -1 if k == 1 else 0
    x = lu_solve(M, matrix([d[k] for k in (1, 2, 3, 4)])); v = x[3]
    print('  test: nu_9 in the span, error %s; h_8 %s' % (mp.nstr(max(abs(sum(x[j]*sR[j][k] for j in range(3))-d[k]) for k in (5, 6)), 3), mp.nstr(h8-C*(C-h9)/(C-(1+ka)*h9), 3)))
    al, be = h[1]/C, h[2]/C; g = 6*al*be-4*(al+be)+3; th = 1-AR[4][3]/(C*g/(12*(1-al)*(1-be)))
    X = [cL[4], cL[5], cL[7], cL[8], cL[9], cL[10], param(sL), C, ka, v, h10, h11, param(sR), h6, h9, be, th]
    return [Fr(mp.nstr(e, 110)) for e in X], al, A, b
if __name__ == '__main__':
    import sys
    X, al, A, b = start(sys.argv[1]); print([float(x) for x in X], float(al))
