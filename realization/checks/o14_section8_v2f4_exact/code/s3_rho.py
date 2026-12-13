"""Step 3: eliminate X, Y, lam exactly and write the polynomials rho_1, rho_2, rho_3 (and eps from E13) in
(b, k, c) for each cofactor chart.

Identities (all checked below as polynomial identities):
  eq_j  := n_{j+1} - X n_j - lam N7(j)  (j = 1..5)        [in the ideal I of the direct system]
  R_1..R_3 := eq_{j+2} - (c+Y) eq_{j+1} + cY eq_j,  R_4 := 6 eq_5 - 15c eq_4 + 10c^2 eq_3  (lam cancels)
  R_4 = A - X D,  E12 = Bp - Y D,  with D = 6n5 - 15c n4 + 10c^2 n3, A = 6n6 - 15c n5 + 10c^2 n4,
                                         Bp = 4n6 - 9c n5 + 5c^2 n4.
  rho_i := D H_{i+2} - (cD + Bp) H_{i+1} + c Bp H_i,  H_j := n_{j+1} D - n_j A,
  D^2 R_i - rho_i lies in the ideal (R_4, E12).   eps := D^3 E13 with Y^e -> Bp^e D^(3-e) (mod E12).
Each rho_i and eps is homogeneous of degree 3 in n (eps: degree 3) and lies in I.

Chart: n = Nmat u_R(b,k), u_R = cofactor vector of rows R divided by its content gamma_R. At a solution
(k != 0, b != 10, 11, 12) gamma_R != 0, and either u_R = 0 or rank M_R = 4 and w = (1, g2..g5) is a multiple
of u_R; hence every form homogeneous in n vanishes at n(u_R) (pointwise argument).
Writes rho_<R>.pkl with flint-free data (dicts of integer coefficients). Usage: python s3_rho.py
"""
import pickle, sys
import sympy as S
from v2lib import NS, X, Y, c, lam, b, k, N7, E12_in_n, E13, Nmat

n = NS
eq = [None] + [S.expand(n[j] - X * n[j - 1] - lam * N7(j)) for j in range(1, 6)]   # eq[1..5]
R = [None]
for j in (1, 2, 3):
    R.append(S.expand(eq[j + 2] - (c + Y) * eq[j + 1] + c * Y * eq[j]))
R4 = S.expand(6 * eq[5] - 15 * c * eq[4] + 10 * c**2 * eq[3])
for e in R[1:] + [R4]:
    assert S.expand(e).coeff(lam) == 0 or S.expand(e).has(lam) is False
D = 6 * n[4] - 15 * c * n[3] + 10 * c**2 * n[2]
A = 6 * n[5] - 15 * c * n[4] + 10 * c**2 * n[3]
Bp = 4 * n[5] - 9 * c * n[4] + 5 * c**2 * n[3]
assert S.expand(R4 - (A - X * D)) == 0
assert S.expand(E12_in_n(n) - (Bp - Y * D)) == 0
H = [None] + [S.expand(n[j] * D - n[j - 1] * A) for j in range(1, 6)]
rho = []
for i in (1, 2, 3):
    r = S.expand(D * H[i + 2] - (c * D + Bp) * H[i + 1] + c * Bp * H[i])
    # D^2 R_i - rho_i in the ideal (A - X D, Bp - Y D): substitute X = A/D, Y = Bp/D and check zero
    chk = S.simplify(S.together((D**2 * R[i]).subs({X: A / D, Y: Bp / D}) - r))
    assert chk == 0, i
    rho.append(r)
print('[X] rho_1..rho_3 satisfy D^2 R_i = rho_i modulo (R_4, E12); lam does not occur in R_1..R_4')
e13 = S.Poly(E13(), Y)
assert e13.degree() == 3
eps = S.expand(sum(cf * Bp**e[0] * D**(3 - e[0]) for e, cf in e13.terms()))
chk = S.simplify(S.together((D**3 * E13()).subs(Y, Bp / D) - eps))
assert chk == 0
print('[X] eps = D^3 E13 modulo E12')

cur = pickle.load(open('curve.pkl', 'rb'))
Nm = Nmat()
out = {}
for Rset in sorted(cur['cof']):
    v, gam, u = cur['cof'][Rset]
    u = [S.expand(x) for x in u]
    den = S.ilcm(*[S.Poly(x, b, k).clear_denoms()[0] for x in u])
    u = [S.expand(x * den) for x in u]
    nn = [S.expand(sum(Nm[j, i] * u[i] for i in range(5))) for j in range(6)]
    sub = dict(zip(n, nn))
    polys = {}
    for name, e in (('rho1', rho[0]), ('rho2', rho[1]), ('rho3', rho[2]), ('eps', eps)):
        p = S.Poly(S.expand(e.subs(sub)), b, k, c)
        p = p.clear_denoms(convert=True)[1].primitive()[1]
        polys[name] = {m: int(cf) for m, cf in p.terms()}
        print(Rset, name, 'total degree', p.total_degree(), 'deg_c', p.degree(c), 'terms', len(p.terms()), flush=True)
    out[Rset] = dict(u=[str(x) for x in u], gamma=str(gam), polys=polys)
pickle.dump(dict(P2=str(cur['P2']), charts=out), open('rho.pkl', 'wb'))
print('wrote rho.pkl')
