"""Algebraic control on the plane and local equations of gen_bb2.py (README Sec. 9, last [X]/[M]
paragraphs; ChatGPT's bridge.py / boundary_pencil.finite_control):
z = s = 0, y a root of K/t, u = K/(t-y), f = J(u/t).  Then u = t f', P = 0, so the local identity
holds with beta = 0.  Modulo 17 with y = 13: the opposite plane (kernel of B(f,.), B(tf,.),
B(Jf,.), B(v,.) on V_6) has node operator eigenvalues 6, 9; for each assignment the opposite
g passes the mutual equations of gen_bb2.py (all 20).  This checks the local rows and the
mutual equations as encoded here (not the state relations)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as S
from math import factorial
import gen_bb2 as G
p = 17
t = S.Symbol('t')
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
y = 13
assert int(K.subs(t, y)) % p == 0
red = lambda a: int(S.Rational(a).p)*pow(int(S.Rational(a).q), -1, p) % p
uq = S.Poly(S.cancel((K - K.subs(t, y))/(t - y)), t)
uc = [red(uq.coeff_monomial(t**i)) for i in range(7)]      # u modulo 17; u(0) = K(13)/13 = 0 mod 17
assert uc[0] == 0
fc = [0] + [uc[i]*pow(i, -1, p) % p for i in range(1, 7)] + [0]   # f = J(u/t), f_i = u_i / i
# local rows with z = s = 0, y = 13, beta = 0 evaluated mod 17 via gen_bb2 helpers
R = G.R
fl = [R(c) for c in fc[:7]]
rows = G.local_rows(fl, R(0), R(y), R(0), R(0))
vals = [red(S.Rational(int(r.LC.numerator) if r else 0, int(r.LC.denominator) if r else 1)) if r else 0 for r in rows]
print('local rows at z=s=0, y=13, beta=0 (mod 17):', vals)
assert all(v == 0 for v in vals)
# Opposite plane: kernel of the four rows, then the node operator (README Sec. 9)
def pairq(a, d):
    return sum(red(S.Rational(factorial(i)*factorial(j), factorial(i+j+1)))*a[i]*d[j] for i in range(len(a)) for j in range(len(d))) % p
def Jl(a): return [0] + [a[i]*pow(i+1, -1, p) % p for i in range(len(a))]
def tl(a): return [0] + a
def dl(a): return [i*a[i] % p for i in range(1, len(a))]
Kl = [red(S.Poly(K, t).coeff_monomial(t**i)) for i in range(8)]
def D(a, zz):
    da = dl(a); out = [0]*9
    for i, x in enumerate(da):
        out[i+1] += x; out[i] -= zz*x
    for i, x in enumerate(dl(Kl)):
        out[i] += zz*da[0]*x
    return [x % p for x in out]
f7 = fc[:7]
v = D(f7, 0)
rowsP = [[pairq(a, [0]*j + [1]) for j in range(1, 7)] for a in (f7, tl(f7), Jl(f7), v)]
M = S.Matrix(rowsP)
ker = M.to_DM().convert_to(S.GF(p)).nullspace().to_Matrix()
assert ker.rows == 2
dual = [[0] + [int(ker[r, j]) % p for j in range(6)] for r in range(2)]
def HT(left, right):
    H = S.Matrix([[(pairq(dl(a), d) - dl(a)[0]*dl(d)[0]*pow(56, -1, p)) % p for d in right] for a in left])
    T = S.Matrix([[pairq(tl(dl(a)), d) for d in right] for a in left])
    return H, T
H, T = HT(dual, [f7, v])
L = (T*H.inv_mod(p)).applyfunc(lambda x: x % p)
eig = sorted(i for i in range(p) if (L - i*S.eye(2)).det() % p == 0)
print('opposite node eigenvalues mod 17:', eig)
assert eig == [6, 9]
for w in eig:
    line = (L - w*S.eye(2)).T.to_DM().convert_to(S.GF(p)).nullspace().to_Matrix()
    g = [(int(line[0])*dual[0][i] + int(line[1])*dual[1][i]) % p for i in range(7)]
    g1 = pow(g[1], -1, p); g = [x*g1 % p for x in g]
    eqs = G.mutual([R(x) for x in f7], R(0), [R(x) for x in g], R(w), 20)
    ev = [red(S.Rational(int(e.LC.numerator), int(e.LC.denominator))) if e else 0 for e in eqs]
    print('assignment w =', w, ': 20 mutual equations mod 17 ->', ev)
    assert all(x == 0 for x in ev)
print('[M] control passed')
