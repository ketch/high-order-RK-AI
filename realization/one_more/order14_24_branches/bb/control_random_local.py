"""control_random_local.py : control of the local identity (README Sec. 9) at random parameters.
Modulo p, pick random z, y, s; the local identity says f is an eigenvector of
Phi = (D_y + 1)(D_z + s) on V_6 with eigenvalue beta (README: D_y u = beta f - u, u = D_z f + s f).
For every eigenvalue in F_p: take the eigenvector f (scaled to f_1 = 1 if possible), check the six
rows of gen_bb2.local_rows vanish, build U = <f, D_z f>, the opposite plane U' = kernel of
B(f,.), B(tf,.), B(Jf,.), B(D_z f,.) on V_6, and the matrices H, T of README Sec. 9; README states
that in the basis (f, u) the operator L = T H^-1 is diag(z, y) (f has node z, u node y).  The
script reports L in the basis (f, u)."""
import random, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import factorial
import sympy as S
import gen_bb2 as G
p = 10007
rnd = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
F = S.GF(p)
Kl = [0, 1, -27, 225, -825, 1485, -1287, 429]
def md(x): return int(x) % p
def der(a): return [md(i*a[i]) for i in range(1, len(a))]
def tl(a): return [0] + a
def Jl(a): return [0] + [md(a[i]*pow(i + 1, -1, p)) for i in range(len(a))]
def D(a, lam):
    da = der(a) + [0]*9; out = [0]*9
    for i in range(8):
        out[i + 1] += da[i]; out[i] -= lam*da[i]
    for i, x in enumerate(der(Kl)):
        out[i] += lam*da[0]*x
    return [md(x) for x in out[:8]]
def pairq(a, d):
    return md(sum(md(factorial(i)*factorial(j)*pow(factorial(i + j + 1), -1, p))*a[i]*d[j]
                  for i in range(len(a)) for j in range(len(d)) if a[i] and d[j]))
def basisvec(i): return [0]*i + [1] + [0]*(7 - i)
found = 0
for trial in range(200):
    z, y, s = (rnd.randrange(1, p) for _ in range(3))
    # matrix of Phi on V_6 (basis t^1..t^6)
    cols = []
    for i in range(1, 7):
        v = D(basisvec(i), z); v = [md(a + s*b) for a, b in zip(v, basisvec(i))]
        w = D(v, y); w = [md(a + b) for a, b in zip(w, v)]
        assert w[0] == 0 and w[7] == 0
        cols.append(w[1:7])
    Phi = S.Matrix(6, 6, lambda r, c: cols[c][r])
    M = Phi.to_DM().convert_to(F)
    cp = M.charpoly()
    roots = [b for b in range(p) if sum(int(c)*pow(b, 6 - k, p) for k, c in enumerate(cp)) % p == 0]
    for be in roots:
        ker = (Phi - be*S.eye(6)).to_DM().convert_to(F).nullspace().to_Matrix()
        if ker.rows != 1 or int(ker[0, 0]) % p == 0:
            continue
        f = [0] + [md(int(ker[0, j])*pow(int(ker[0, 0]), -1, p)) for j in range(6)] + [0]
        rows = G.local_rows([G.R(x) for x in f[:7]], G.R(z), G.R(y), G.R(s), G.R(be))
        vals = [md(S.Rational(int(r.LC.numerator), int(r.LC.denominator)).p*pow(int(r.LC.denominator), -1, p)) if r else 0 for r in rows]
        assert all(v == 0 for v in vals), vals
        u = [md(a + s*b) for a, b in zip(D(f, z), f)]
        R4 = S.Matrix([[pairq(a, basisvec(j)) for j in range(1, 7)] for a in (f, tl(f), Jl(f), D(f, z))])
        K2 = R4.to_DM().convert_to(F).nullspace().to_Matrix()
        if K2.rows != 2:
            continue
        dual = [[0] + [int(K2[r, j]) for j in range(6)] + [0] for r in range(2)]
        kap = pow(56, -1, p)
        H = S.Matrix([[md(pairq(der(a), d) - der(a)[0]*der(d)[0]*kap) for d in dual] for a in (f, u)])
        T = S.Matrix([[pairq(tl(der(a)), d) for d in dual] for a in (f, u)])
        if H.det() % p == 0:
            continue
        L = (T*H.inv_mod(p)).applyfunc(md)
        print('z', z, 'y', y, 's', s, 'beta', be, '| L in basis (f,u):', list(L), '| expected diag(z, y):', L == S.diag(z, y), flush=True)
        found += 1
    if found >= 4:
        break
