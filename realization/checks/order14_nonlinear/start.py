"""Starting values of the 18 unknowns from a stored tableau (mpmath; heuristic, not part of the proof)."""
from fractions import Fraction as Fr
from math import factorial
from mpmath import mp, mpf, matrix, qr_solve, nstr
def read(name, n=25):
    A = [[Fr(0)]*n for _ in range(n)]; b = [Fr(0)]*n
    for l in open(name):
        w = l.split()
        if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
        if w[0] == 'b': b[int(w[1])-1] = Fr(w[2])
    return A, b
def start(name):
    mp.dps = 130; A, b = read(name); f = lambda x: mpf(x.numerator)/x.denominator; cc = [f(sum(r)) for r in A]; h = [1-x for x in cc[::-1]]
    d, k, w0, w0p, w1, w2, w3 = cc[3], cc[5], cc[7], cc[8], cc[9], cc[10], cc[11]; c = h[3]; D = -(c-h[5])*(c-h[6])/(h[5]*h[6])
    e = -12*(D+1); om = [0, 0, mpf(1)/2, 0, e/(24*c**2), -e/(30*c**3), e/(120*c**4)]
    nu = [sum(o*mpf(factorial(i)*factorial(j))/factorial(i+j+1) for i, o in enumerate(om)) for j in range(8)]
    M = matrix(6, 4)
    for i in range(6):
        for j, x in enumerate((w0, w0p, w1, w2)): M[i, j] = x**(i+1)
    u, r1 = qr_solve(M, matrix([nu[i+2]/(i+2) for i in range(6)])); v, r2 = qr_solve(M, matrix([nu[i+2]-w3*nu[i+1] for i in range(6)]))
    q = u[2]/v[2]; s0 = -(u[0]-q*v[0])/(u[3]-q*v[3]); print('start: nu_12(J.), nu_12((t-w3).) in <values at w0, w0\', w1, w2>: errors', nstr(r1, 3), nstr(r2, 3))
    al, be = h[1]/c, h[2]/c; g = 6*al*be-4*(al+be)+3
    AR54 = f(b[24-3]*A[24-3][24-4]/b[24-4]); th = 1-AR54/(c*g/(12*(1-al)*(1-be)))
    X = [d, k, w0, w0p, w1, w2, w3, s0, c, D, h[11], h[12], al, be, h[5], h[7], h[9], th]
    return [Fr(nstr(x, 110)) for x in X], A, b
