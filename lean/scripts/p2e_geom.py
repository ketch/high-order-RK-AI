"""Phase II part (e): thm:A Step 5 (geometric family), polynomial inputs, recomputed independently.

Builds psi (from eq:evaluation), h, Phi, Gamma, Theta, the (R1) eliminants Q1, Q2 with all removed
contents and denominators, the y-resultant cofactors, and the (R2)/(R3)/(R4) inputs. Saves integer
polynomials (as strings) to p2e_geom_data.json for p2e_bezout.py.
Run: python3 p2e_geom.py > p2e_geom.log
"""
import sys, os, time, json
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p2e_common import *

T0 = time.time()
DATA = {}


def check(name, cond):
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    if not cond:
        check.failed += 1
check.failed = 0


def stamp(msg):
    print(f"[{time.time()-T0:7.1f}s] {msg}", flush=True)


def cleared(expr, gens):
    """expr = num/den with den in ZZ[nu] harmless; return (num as primitive-free integer poly, den)."""
    num, den = sp.fraction(sp.factor(sp.together(expr)))
    assert not (den.free_symbols - {nu}), den
    assert harmless(den), den
    return sp.expand(num), den


# ---------- psi from <t^{j+1} psi> = x^j, j = 0..3 ----------
a = sp.symbols("a0:4")
psi_g = sum(a[i]*t**i for i in range(4))
eqs = [bracket(t**(j+1)*psi_g) - x**j for j in range(4)]
sol = sp.solve(eqs, a, dict=True)[0]
psi = sp.expand(psi_g.subs(sol))
Dpsi = sp.lcm_list([sp.denom(sp.factor(sol[a[i]])) for i in range(4)])
psiN = sp.expand(sp.cancel(psi*Dpsi))
print("psi denominator lcm:", sp.factor(Dpsi), " harmless:", harmless(Dpsi))
for i in range(4):
    print(f"  coeff of t^{i} in Dpsi*psi:", sp.factor(sp.Poly(psiN, t).coeff_monomial(t**i)))
check("eq:evaluation <t psi t^i> = x^i", all(sp.simplify(bracket(t*psi*t**i) - x**i) == 0 for i in range(4)))
# Lean certificate for psi: Dpsi * a_i = sum_j lam_ij(nu) * (cleared eq_j) + (x-part) -> record lam
Hdet = sp.factor(sp.Matrix(4, 4, lambda i, j: M(1+i+j)).det())
print("Hankel det [M_{1+i+j}]_{i,j<4} =", Hdet, " (harmless:", harmless(sp.numer(Hdet)), harmless(sp.denom(Hdet)), ")")
DATA["psiN"] = str(psiN); DATA["Dpsi"] = str(Dpsi)
stamp("psi done")

# ---------- h, J h, J^2 h ----------
h = t*(t - x)*(2*t - x)
Jh = J(h); J2h = J(Jh)
check("Jh = t^2 (t-x)^2 / 2", sp.expand(Jh - t**2*(t-x)**2/2) == 0)

# ---------- Phi ----------
cf = [sp.Poly(psiN, t).coeff_monomial(t**i) for i in range(4)]
qyN = sp.expand(sum(cf[i]*sum(t**kk*y**(i-1-kk) for kk in range(i)) for i in range(1, 4)))
check("divided difference", sp.expand(qyN*(t-y) - (psiN - psiN.subs(t, y))) == 0)
Phi_raw = bracket(qyN*J2h)                     # = Dpsi * Phi
PhiN, Phi_den = cleared(Phi_raw, [nu, x, y])
print("Phi: Dpsi*Phi = PhiN / ", Phi_den)
DATA["PhiN_raw"] = str(PhiN)
stamp("Phi done")

# ---------- B_i, Theta, I_i, Gamma ----------
B = [bracket(t**i*h) for i in range(5)]
Bden = sp.lcm_list([sp.denom(sp.factor(b)) for b in B])
BN = [sp.expand(sp.cancel(b*Bden)) for b in B]
print("B_i common denominator:", sp.factor(Bden))
for i in range(5):
    print(f"  Bden*B_{i} =", sp.factor(BN[i]))
DATA["BN"] = [str(b) for b in BN]; DATA["Bden"] = str(Bden)
ThetaN = sp.expand(sp.Matrix(3, 3, lambda i, j: BN[i+j]).det())   # = Bden^3 * Theta
IN = [sp.expand(BN[i+1] - y*BN[i]) for i in range(4)]
GammaN = sp.expand(IN[0]*IN[2] - IN[1]**2)                           # = Bden^2 * Gamma
stamp("Theta, Gamma done")

# ---------- N operations ----------
def Nop(expr, var, label):
    P = sp.Poly(expr, var)
    cont, prim = P.primitive()
    cont = sp.factor(cont.as_expr() if hasattr(cont, "as_expr") else cont)
    ok_ = harmless(cont)
    print(f"  N_{var}({label}): removed content {cont}  harmless: {ok_};  degree in {var}: {prim.degree()}")
    assert ok_
    return prim.as_expr(), cont

Q1, cQ1 = Nop(ThetaN, x, "Theta")
Gy, cGy = Nop(GammaN, y, "Gamma")
Py, cPy = Nop(PhiN, y, "Phi")
DATA.update(Q1=str(Q1), cQ1=str(cQ1), Gy=str(Gy), cGy=str(cGy), Py=str(Py), cPy=str(cPy))
for nm, e in (("Q1", Q1), ("Gy", Gy), ("Py", Py)):
    print(f"  size {nm}:", size_stats(e, [nu, x, y]))
stamp("N done")

# y-resultant with cofactors: Uy*Gy + Vy*Py = Ry (Sylvester adjugate, deg_y Uy < deg_y Py, ...)
dG = sp.Poly(Gy, y).degree(); dP = sp.Poly(Py, y).degree()
print("deg_y Gy, Py =", dG, dP)
Ry = sp.expand(sp.resultant(sp.Poly(Gy, y), sp.Poly(Py, y)).as_expr())
stamp("Res_y computed")
# cofactors via linear algebra over ZZ[nu,x]: Sylvester matrix adjugate (last column), exact
Sg = sp.Poly(Gy, y).all_coeffs(); Sp_ = sp.Poly(Py, y).all_coeffs()
nS = dG + dP
Syl = sp.zeros(nS, nS)
for r in range(dP):
    for c, co in enumerate(Sg):
        Syl[r, r+c] = co
for r in range(dG):
    for c, co in enumerate(Sp_):
        Syl[dP+r, r+c] = co
# rows: y^{dP-1-r} * Gy, y^{dG-1-r} * Py; columns y^{nS-1-c}. The adjugate column for the
# constant term gives coefficients u_r with sum_r u_r row_r = det * e_last.
adjcol = [sp.expand(Syl.cofactor(r, nS-1)) for r in range(nS)]
Uy = sp.expand(sum(adjcol[r]*y**(dP-1-r) for r in range(dP)))
Vy = sp.expand(sum(adjcol[dP+r]*y**(dG-1-r) for r in range(dG)))
detS = sp.expand(sum(adjcol[r]*Syl[r, nS-1] for r in range(nS)))
check("Sylvester det = Res_y (up to sign)", sp.expand(detS - Ry) == 0 or sp.expand(detS + Ry) == 0)
lhs = sp.expand(Uy*Gy + Vy*Py)
check("Uy*Gy + Vy*Py = det (no y)", sp.expand(lhs - detS) == 0)
stamp("y-cofactors verified")
Q2, cQ2 = Nop(detS, x, "Res_y(Gy,Py)")
print("  size Q2:", size_stats(Q2, [nu, x]), " Uy:", size_stats(Uy, [nu, x, y]), " Vy:", size_stats(Vy, [nu, x, y]))
DATA.update(Uy=str(Uy), Vy=str(Vy), Q2=str(Q2), cQ2=str(cQ2))
print("deg_x Q1 =", sp.Poly(Q1, x).degree(), " deg_x Q2 =", sp.Poly(Q2, x).degree())
print("size Q1:", size_stats(Q1, [nu, x]))
stamp("Q2 done")

# factor Q1, Q2 over QQ
for nm, e in (("Q1", Q1), ("Q2", Q2)):
    c_, fl = sp.factor_list(e)
    print(f"factorization of {nm}: constant {c_};", [(sp.Poly(fc, nu, x).degree_list(), mlt) for fc, mlt in fl])
stamp("factorizations done")

# ---------- (R2), (R3) inputs ----------
for j in (1, 2):
    U = [bracket((1-t)**i*h) for i in range(j, j+3)]
    Uden = sp.lcm_list([sp.denom(sp.factor(u)) for u in U])
    UN = [sp.expand(sp.cancel(u*Uden)) for u in U]
    print(f"(R{j+1}) Uden =", sp.factor(Uden), "; Uden*U_j..U_j+2 =", [sp.factor(u) for u in UN])
    ThjN = sp.expand(UN[0]*UN[2] - UN[1]**2)
    Thj, cThj = Nop(ThjN, x, f"Theta_{j}")
    # y = Y = 1 - U_{j+1}/U_j = (UN0 - UN1)/UN0
    Ynum = sp.expand(UN[0] - UN[1]); Yden = UN[0]
    # psi(Y) * Yden^3 and Phi(x,Y) * Yden^2 (Phi has degree 2 in y)
    psiY = sp.expand(sum(sp.Poly(psiN, t).coeff_monomial(t**i)*Ynum**i*Yden**(3-i) for i in range(4)))
    dPhi = sp.Poly(PhiN, y).degree()
    PhiY = sp.expand(sum(sp.Poly(PhiN, y).coeff_monomial(y**i)*Ynum**i*Yden**(dPhi-i) for i in range(dPhi+1)))
    Vpsi, cVpsi = Nop(psiY, x, f"psi(Y) (R{j+1})")
    Vphi, cVphi = Nop(PhiY, x, f"Phi(x,Y) (R{j+1})")
    DATA[f"R{j+1}"] = dict(UN=[str(u) for u in UN], Uden=str(Uden), Thj=str(Thj), cThj=str(cThj),
                           Vpsi=str(Vpsi), cVpsi=str(cVpsi), Vphi=str(Vphi), cVphi=str(cVphi))
    for nm, e in (("Theta_j", Thj), ("psi(Y)", Vpsi), ("Phi(x,Y)", Vphi)):
        print(f"   {nm}: deg_x {sp.Poly(e, x).degree()}, size {size_stats(e, [nu, x])}")
    stamp(f"R{j+1} inputs done")

# ---------- (R4) geometric: y = 1 ----------
psi1 = sp.expand(psiN.subs(t, 1))
c41, fl = sp.factor_list(psi1)
print("(R4) Dpsi*psi(1) factors:", c41, fl)
# G_3 = L(J^3 g), g = (t-1) h; L(J^3 g) = int (1-t)^{n+3}/(n+3)! g  (lem:calc(iv))
g1 = (t - 1)*h
G3 = bracket(g1, nu + 3)
G3N, G3den = cleared(G3, [nu, x])
print("(R4) <g>_{nu+3} =", sp.factor(G3N), "/", G3den)
ibp = sp.simplify(bracket(h, nu+4) - (nu+4)*bracket(Jh, nu+3))
check("(R4) integration by parts int (1-t)^{nu+4} h = (nu+4) int (1-t)^{nu+3} Jh", ibp == 0)
check("(R4) <(t-1)h>_{nu+3} = -<h>_{nu+4}", sp.simplify(G3 + bracket(h, nu+4)) == 0)
DATA["R4"] = dict(psi1=str(psi1), G3N=str(G3N), G3den=str(G3den))
json.dump(DATA, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "p2e_geom_data.json"), "w"))
print("FAILURES:", check.failed)
stamp("all done")
