"""Print the parameters of a stored 19-stage order-12 method in the parametrization of
realization/checks/one_more_order12_nonlinear/halves.py (refined by Newton's method).
python3 startvals.py METHOD_FILE"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../checks/one_more_order12_nonlinear'))
from fractions import Fraction as Fr
from halves import *
def dec(v, D=40):
    v = val(v); n = (v.m*10**D+ONE//2) >> P; s = str(abs(n)).rjust(D+1, '0'); return ('-' if n < 0 else '')+s[:-D]+'.'+s[-D:]
A = [[Fr(0)]*19 for _ in range(19)]; b = [Fr(0)]*19
for l in open(sys.argv[1]):
    w = l.split()
    if w[0] == '#' and 'c11 = ' in l: c11 = Fr(l.split('c11 = ')[1].split()[0])
    if w[0] == '#' and 'parameters u' in l: r2 = Fr(w[4+5]).limit_denominator(10**20)
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
    if w[0] == 'b': b[int(w[1])-1] = Fr(w[2])
c = [sum(r) for r in A]; h = [1-c[18-i] for i in range(8)]; d = h[4]; x11 = Q(c11)
x = [Q(v) for v in (c[4], c[5], c[7], c[8], c[9], d, h[7], ((d-h[5])/h[6]-1)/h[5], 0)]
f0 = linear_system(x, x11)[8]; x[8] = Q(1); f1 = linear_system(x, x11)[8]; x[8] = (-f0/(f1-f0)).mid()
F1 = lambda v: linear_system(v, x11)
x = newton(F1, x, 3, log=lambda s: None)
L = left_half(c[1], x, x11)
th = 1-(b[15]*A[15][14]/b[14])/Fr(right_half(Q(r2), Q(h[2]/d), Q(h[5]), x).A[4][3].m, ONE)
y = [Q(h[2]/d), Q(h[5]), Q(th)]
def F2(v):
    R = right_half(Q(r2), v[0], v[1], x); return nonlinear(L, R, v[2])
y = newton(F2, y, 3, log=lambda s: None)
print('c11', c11, 'c2', c[1], 'c2/a', dec(Q(c[1])/x[0]), 'r2', r2)
for n, v in zip(('a', 'x6', 'x8', 'x9', 'x10', 'd', 'h8', 'rho', 'sig'), x): print(n, dec(v))
for n, v in zip(('r3', 'h6', 'th'), y): print(n, dec(v))
