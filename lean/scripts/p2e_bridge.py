"""Phase II part (e): small bridging certificates and remaining checks (thm:A Step 5, Scope paragraph).

1. Geometric psi: from the four moment equations sum_i p_i M_{1+i+j} = mu x^j (cleared), the linear
   combinations giving Dpsi * p_i = mu * psiN_i(nu, x)  (inverse Hankel; sizes recorded).
2. Theta/Gamma from the (R1) conditions: explicit kernel-vector / ring certificates (checked).
3. Real roots of f, g*, e (Scope paragraph), Descartes sign patterns.
Run: python3 p2e_bridge.py > p2e_bridge.log
"""
import sys, os, json
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p2e_common import *

HERE = os.path.dirname(os.path.abspath(__file__))
G = json.load(open(os.path.join(HERE, "p2e_geom_data.json")))
mu = sp.Symbol("mu")
p = sp.symbols("p0:4")
fails = 0
def check(name, cond):
    global fails
    print(("PASS " if cond else "FAIL ") + name); fails += (not cond)

# 1. psi
psiN = sp.sympify(G["psiN"], locals={"nu": nu, "x": x, "t": t}); Dpsi = sp.Integer(G["Dpsi"])
E = []
for j in range(4):
    expr = sum(p[i]*M(1+i+j) for i in range(4)) - mu*x**j
    num, den = sp.fraction(sp.together(expr))
    E.append(sp.expand(num)); print(f"moment eq {j}: cleared by", sp.factor(den))
L = sp.symbols("L0:4")
for i in range(4):
    target = sp.expand(Dpsi*p[i] - mu*sp.Poly(psiN, t).coeff_monomial(t**i))
    sol = sp.solve(sp.Poly(sp.expand(target - sum(L[j]*E[j] for j in range(4))), *p, mu, x).coeffs(), L, dict=True)
    assert len(sol) == 1
    lam = [sp.factor(sol[0][L[j]]) for j in range(4)]
    print(f"  Dpsi*p{i} - mu*psiN_{i} = sum_j lam_j E_j with lam =", lam)
    check(f"psi coefficient {i}: denominators of the lambdas are harmless (here (nu+1)(nu+2)(nu+3))", all(harmless(sp.denom(sp.together(l))) for l in lam))

# 2. Gamma, Theta from R1 equations E_i := I_{i+1} - c8 I_i (cleared: IN_{i+1} - c8 IN_i), i = 0, 1, 2
y_ = sp.Symbol("y")
BN = [sp.sympify(b, locals={"nu": nu, "x": x}) for b in G["BN"]]
IN = [BN[i+1] - y_*BN[i] for i in range(4)]
Ei = [sp.expand(IN[i+1] - c8*IN[i]) for i in range(3)]
GammaN = sp.expand(IN[0]*IN[2] - IN[1]**2)
check("GammaN = IN0*E1 - IN1*E0", sp.expand(GammaN - (IN[0]*Ei[1] - IN[1]*Ei[0])) == 0)
H = sp.Matrix(3, 3, lambda i, j: BN[i+j])
v = [y_*c8, -(y_+c8), 1]
check("kernel vector: sum_j BN_{i+j} v_j = E_i", all(sp.expand(sum(H[i, j]*v[j] for j in range(3)) - Ei[i]) == 0 for i in range(3)))
cof = [H.cofactor(i, 2) for i in range(3)]
check("det H = sum_i E_i * cofactor(i,2)", sp.expand(H.det() - sum(Ei[i]*cof[i] for i in range(3))) == 0)
check("Theta numerator = cQ1 * Q1", sp.expand(H.det() - sp.sympify(G["cQ1"], locals={"nu": nu})*sp.sympify(G["Q1"], locals={"nu": nu, "x": x})) == 0)

# 3. real roots
for name, pol in (("f", f_pol), ("g*", g_pol), ("e", e_pol)):
    rr = [r for r in sp.Poly(pol, nu).nroots(n=12) if abs(sp.im(r)) < 1e-20]
    print(f"{name}: real roots {rr}; coefficient signs {[sp.sign(c) for c in sp.Poly(pol, nu).all_coeffs()]}")
print("P10 real roots:", [r for r in sp.Poly(P10_pol, nu).nroots(n=12) if abs(sp.im(r)) < 1e-20])
print("FAILURES:", fails)

# 4. U_j != 0 by an exact certificate: if U_j = 0 then U_{j+1} = U_{j+2} = 0 too; two of these
#    quadratics in x have a resultant that is a harmless polynomial in nu.
for row, j in (("R2", 1), ("R3", 2)):
    UN = [sp.sympify(u, locals={"nu": nu, "x": x}) for u in G[row]["UN"]]
    q0 = sp.factor_list(UN[0])[1][-1][0]; q1 = sp.factor_list(UN[1])[1][-1][0]
    r01 = sp.factor(sp.resultant(q0, q1, x))
    print(f"({row}) j={j}: Res_x(U_j, U_j+1) quadratic parts = {r01}; harmless: {harmless(r01)}")
    check(f"({row}) U_j = U_j+1 = 0 impossible (harmless resultant)", harmless(r01))
print("FAILURES:", fails)
