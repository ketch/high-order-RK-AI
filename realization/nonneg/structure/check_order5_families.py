"""Cross-check of Section 4: the 6-stage families with c2 = cq derived there (signs of the coefficients ignored) really are
methods of order 5, checked exactly on all 17 order conditions; and each member tried has a negative coefficient.
Run: python3 check_order5_families.py"""
from fractions import Fraction as F
import itertools
from order5_example import trees, gam
from check_structure import phi
K = lambda y: 1-4*y+5*y*y
N = lambda a, b: F(1,4)-(a+b)/3+a*b/2
def common(g, e, x):
    """e: first node of N2 that carries w (c4 for q=3, c3 for q=4), x = c5"""
    d = (F(1,5)-(e+x)/4+e*x/3)/N(e, x); w = lambda c: c*(c-g)
    be, b5, b6 = N(x, d)/(e*(e-x)*(e-d)), N(e, d)/(x*(x-e)*(x-d)), N(e, x)/(d*(d-e)*(d-x))
    r1, r2, r3, r4 = (1-2*g)/12, (8-15*g)/120, (3-5*g)/60, (2-5*g)/120
    Be, B5 = (x*r1-r3)/(w(e)*(x-e)), (r3-e*r1)/(w(x)*(x-e))
    a5e = (d*r1-r2)/(b5*(d-x)*w(e)); a65 = B5/b6; a6e = (Be-b5*a5e)/b6; G = (F(1,6)-Be*e-B5*x)/g
    s5 = (x*x/2-a5e*e)/g; s6 = (d*d/2-a6e*e-a65*x)/g
    u5 = s5*g*g+a5e*e*e-x**3/3; u6 = s6*g*g+a6e*e*e+a65*x*x-d**3/3
    return d, be, b5, b6, B5, a5e, a65, a6e, G, s5, s6, u5, u6, (r4-B5*a5e*w(e))/w(e)
def finish(A, b):
    for n in range(1, 6):
        for t in trees(n): assert sum(p*q for p, q in zip(b, phi(t, A))) == F(1, gam(t)), t
    assert min(min(r[:i]) for i, r in enumerate(A) if i) < 0 or min(b) < 0
def split(s, y, z2, zq): aq = (y-s*z2)/(zq-z2); return s-aq, aq
def q3(g, x, zq):
    e = g/(2*K(g)); d, b4, b5, b6, B5, a54, a65, a64, G, s5, s6, u5, u6, om = common(g, e, x); assert om == 0
    z2 = -g*g/2; s4 = e*e/(2*g); u4 = s4*g*g-e**3/3; A = [[F(0)]*6 for _ in range(6)]; A[1][0] = g
    A[2][1] = (zq+g*g/2)/g
    for k, s, u in ((3, s4, u4), (4, s5, u5), (5, s6, u6)): A[k][1], A[k][2] = split(s, -F(3,2)*u, z2, zq)
    A[4][3], A[5][3], A[5][4] = a54, a64, a65
    for k, c in enumerate((0, g, g, e, x, d)): A[k][0] = c-sum(A[k][1:])
    finish(A, [1-b4-b5-b6, F(0), F(0), b4, b5, b6])
def q4(e, x, zq):
    g = e/(2*K(e)); d, b3, b5, b6, B5, a53, a65, a63, G, s5, s6, u5, u6, om = common(g, e, x)
    assert G*g*g*(g-e) == om*e*e
    z2 = -g*g/2; k = -3*g/(2*(3*g-2*e)); B4 = G*g*g/(2*(zq+g*g/2)); A = [[F(0)]*6 for _ in range(6)]; A[1][0] = g
    A[2][1] = e*e/(2*g); A[3][1], A[3][2] = (G*g*g/2-om*e)/(g*B4), om/B4
    for j, s, u in ((4, s5, u5), (5, s6, u6)): A[j][1], A[j][3] = split(s, k*u, z2, zq)
    A[4][2], A[5][2], A[5][4] = a53, a63, a65
    for j, c in enumerate((0, g, e, g, x, d)): A[j][0] = c-sum(A[j][1:])
    finish(A, [1-b3-b5-b6, F(0), b3, F(0), b5, b6])
n = 0
for g, x, z in itertools.product((F(1,5), F(1,4), F(2,7), F(2,3), F(3,4), F(1), F(6,5), F(3)), (F(1,9), F(3,8), F(4,7), F(5,6), F(8,7)), (F(1,50), F(1,3))): q3(g, x, z); n += 1
for e, x, z in itertools.product((F(1,6), F(1,5), F(2,9), F(4,7), F(3,5), F(5,8)), (F(1,9), F(3,8), F(5,9), F(5,6), F(8,7)), (F(1,50), F(1,3))): q4(e, x, z); n += 1
print(n, 'members checked: order 5 exactly, always with a negative coefficient')
