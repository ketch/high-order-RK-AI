# Checker B: the I-alpha source equations, derived directly from the local scalar identity
#   (D_y + 1)(D_z f + s f) = beta f,  y = 1 - c D, z = 1 - c T,
# with f in V_6 given by its physical moments m_j(f) = B(Jf, t^j) = c^j n_j, n_j = j(j-1) (j = 3..6),
# n_2 = 2(1+d), n_1 free (bb/README.md "Moments of the scalar identity" and "I-alpha" [Q] for the setting).
# E := (D_y+1)(D_z f + s f) - beta f lies in V_6, and the moment map V_6 -> Q^6 is injective, so E = 0 iff
# m_j(E) = 0 for j = 1..6.  Output: data/source_eqs.json with
#   s, beta, n2, n1 as rational functions of (D, T)  (rows j = 6, 5, 4, 3),
#   P(c) := row 2 and Q(c) := row 1 as polynomials in c with polynomial coefficients in (D, T) after clearing
#   the denominators listed.
import json
import sympy as sp
from explore_source import B, J, der, mulT, add, scal, Dop, mom, K, Kp

D, T, c, s, beta, n1, n2 = sp.symbols("D T c s beta n1 n2")
y = 1 - c * D
z = 1 - c * T
M = sp.Matrix(6, 6, lambda j, i: mom([0] * (i + 1) + [1], j + 1))
Minv = M.inv()
nn = [n1, n2, 6, 12, 20, 30]
mphys = sp.Matrix([c**(j + 1) * nn[j] for j in range(6)])
fc = list(Minv * mphys)
f = [0] + [sp.expand(a) for a in fc]
for j in range(6):
    assert sp.expand(mom(f, j + 1) - mphys[j]) == 0
u = add(Dop(z, f), scal(s, f))
E = add(Dop(y, u), u, scal(-beta, f))
assert E[0] == 0 and all(sp.expand(a) == 0 for a in E[7:])
rows = {j: sp.expand(mom(E, j)) for j in range(1, 7)}
# rows j = 2..6 divided by c^j
red = {}
for j in range(2, 7):
    r = sp.expand(sp.cancel(rows[j] / c**j))
    red[j] = r
    print(f"row {j}: free symbols {sorted(map(str, r.free_symbols))}")
# rows 5 and 6: linear in s, beta, no c
for j in (5, 6):
    assert c not in red[j].free_symbols and n1 not in red[j].free_symbols and n2 not in red[j].free_symbols
sol = sp.solve([red[5], red[6]], [s, beta], dict=True)
assert len(sol) == 1
S_, B_ = sp.factor(sol[0][s]), sp.factor(sol[0][beta])
r4 = red[4].subs({s: S_, beta: B_})
assert c not in sp.expand(sp.numer(sp.together(r4))).free_symbols
N2 = sp.factor(sp.solve(r4, n2)[0])
r3 = red[3].subs({s: S_, beta: B_, n2: N2})
N1 = sp.factor(sp.solve(r3, n1)[0])
print("s =", S_); print("beta =", B_); print("n2 =", N2); print("n1 =", N1)
sub = {s: S_, beta: B_, n2: N2, n1: N1}
Pc = sp.together(sp.expand(rows[2].subs(sub) / c**2))  # row 2 / c^2: contains theta = m_0(f) (physical) / c^2
Qc = sp.together(sp.expand(rows[1].subs(sub) / c))
Pn, Pd = sp.fraction(sp.factor(Pc))
Qn, Qd = sp.fraction(sp.factor(Qc))
print("denominator of P:", sp.factor(Pd)); print("denominator of Q:", sp.factor(Qd))
PP = sp.Poly(sp.expand(Pn), c); QQ = sp.Poly(sp.expand(Qn), c)
print("deg_c P =", PP.degree(), " deg_c Q =", QQ.degree())
# strip common content in (D, T) of each, report it
def content_DT(P):
    g = 0
    for cf in P.all_coeffs():
        g = sp.gcd(g, cf)
    return sp.factor(g)
gP, gQ = content_DT(PP), content_DT(QQ)
print("content of P in Q[D,T]:", gP, "; content of Q:", gQ)
Pcoef = [sp.expand(sp.cancel(PP.coeff_monomial(c**i) / gP)) for i in range(PP.degree() + 1)]
Qcoef = [sp.expand(sp.cancel(QQ.coeff_monomial(c**i) / gQ)) for i in range(QQ.degree() + 1)]
def polydict(e):
    P = sp.Poly(e, D, T)
    return [[int(a), int(b), str(cf)] for (a, b), cf in P.terms()]
out = {
    "note": "checker B; P = row2/c^2, Q = row1/c with s,beta,n2,n1 substituted; numerators divided by content",
    "s": str(S_), "beta": str(B_), "n2": str(N2), "n1": str(N1),
    "P_den": str(Pd), "Q_den": str(Qd), "P_content": str(gP), "Q_content": str(gQ),
    "P": [polydict(cf) for cf in Pcoef], "Q": [polydict(cf) for cf in Qcoef],
}
json.dump(out, open("data/source_eqs.json", "w"))
for nm, cfs in (("P", Pcoef), ("Q", Qcoef)):
    print(nm, "coefficient degrees in (D,T):", [sp.Poly(cf, D, T).degree(D) for cf in cfs], [sp.Poly(cf, D, T).degree(T) for cf in cfs])
