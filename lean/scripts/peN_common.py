"""peN: shared definitions for the new Step 5 of thm:A (geometric family), proof.tex Step 5 and
appendix "Resultant identities" (route adopted 2026-12-05).

Notation (Lean conventions): c_k = catMom n k = L_n(t^k) = <t^k>_n / n!, <F>_n = int_0^1 (1-t)^n F,
F = (n+8)!, M_k = F c_k = k! prod_{l=k+2}^{8} (n+l) (k <= 7), h = t(t-x)(2t-x),
J^2 h = t^5/10 - x t^4/4 + x^2 t^3/6.

(R1)  Bt_i = F L_n(t^i h)               = 2 M_{i+3} - 3x M_{i+2} + x^2 M_{i+1}             (i = 0..4)
      Lt_i = 60 F L_n(t^i (2t-x) J^2 h) = 12 M_{i+6} - 36x M_{i+5} + 35x^2 M_{i+4} - 10x^3 M_{i+3}
      Ct_i = Lt_0 Bt_{i+1} - Lt_1 Bt_i, Gamt = Ct_0 Ct_2 - Ct_1^2 = kG * GamA,
      Thetat = det[Bt_{i+j}]_{i,j<3} = kQ * Q1a.
(R2), (R3), j = 1, 2: U_i = <(1-t)^i h>_n; RjU k = (n+j+1)...(n+j+6) U_{j+k} (k = 0, 1, 2),
      RjTh = (U0 U2 - U1^2) / (2 (n+j+1)(n+j+6)) with U = RjU;
      Et_{ik} = F L_n(t^{i+k+1}(t-x)(U0 t - U0 + U1))
              = U0 (M_{i+k+3} - x M_{i+k+2}) + (U1 - U0)(M_{i+k+2} - x M_{i+k+1})   (i, k = 0..2),
      det Et = kD * RjDl.
Every array is primitive up to the harmless factor removed (kappa = integer * prod (n+l)^e).
"""
import sympy as sp
from p2e_common import nu, x, t, bracket, split_harmless

n = nu
M = {k: sp.factorial(k)*sp.prod([n + l for l in range(k + 2, 9)]) for k in range(8)}
h = t*(t - x)*(2*t - x)
J2h = t**5/10 - x*t**4/4 + x**2*t**3/6
c = sp.symbols("c0:8")     # c_k = catMom n k


def Lsym(P):
    """L_n(P) as a linear form in the symbols c_k."""
    P = sp.Poly(sp.expand(P), t)
    return sp.expand(sum(co*c[m[0]] for m, co in P.terms()))


def clear(e):
    """F * e for e linear in the c_k (F c_k = M_k)."""
    return sp.expand(e.subs({c[k]: M[k] for k in range(8)}))


def split_content(E):
    """E in ZZ[n][x] -> (kappa, prim): E = kappa*prim, kappa = harmless part of the x-content."""
    P = sp.Poly(sp.expand(E), x)
    cont = sp.gcd_list(P.all_coeffs())
    c0, lm, rest = split_harmless(cont)
    assert not rest, rest
    kappa = sp.Integer(c0)*sp.prod([(n + l)**k for l, k in lm.items()])
    prim = sp.expand(sp.cancel(E/kappa))
    assert sp.expand(kappa*prim - E) == 0
    return kappa, prim


def compute():
    """All arrays (sympy expressions in nu, x) and the removed factors."""
    assert sp.expand(sp.integrate(sp.integrate(h, (t, 0, t)), (t, 0, t)) - J2h) == 0
    R = {}
    Bt = [sp.expand(2*M[i+3] - 3*x*M[i+2] + x**2*M[i+1]) for i in range(5)]
    Lt = [sp.expand(12*M[i+6] - 36*x*M[i+5] + 35*x**2*M[i+4] - 10*x**3*M[i+3]) for i in range(2)]
    for i in range(5):
        assert sp.expand(clear(Lsym(t**i*h)) - Bt[i]) == 0
    for i in range(2):
        assert sp.expand(clear(60*Lsym(t**i*(2*t - x)*J2h)) - Lt[i]) == 0
    R["Bt"], R["Lt"] = Bt, Lt
    R["kQ"], R["Q1a"] = split_content(sp.Matrix(3, 3, lambda i, j: Bt[i+j]).det())
    Ct = [sp.expand(Lt[0]*Bt[i+1] - Lt[1]*Bt[i]) for i in range(3)]
    R["kG"], R["GamA"] = split_content(Ct[0]*Ct[2] - Ct[1]**2)
    for row, j in (("R2", 1), ("R3", 2)):
        fac = sp.prod([n + l for l in range(j + 1, j + 7)])
        U = [sp.expand(sp.cancel(fac*bracket((1 - t)**(j + k)*h))) for k in range(3)]
        for k in range(3):
            assert sp.fraction(sp.together(U[k]))[1] == 1
            R[f"{row}U{k}"] = U[k]
        Th = sp.expand(sp.cancel((U[0]*U[2] - U[1]**2)/(2*(n + j + 1)*(n + j + 6))))
        assert sp.fraction(sp.together(Th))[1] == 1
        R[f"{row}Th"] = Th
        Et = sp.Matrix(3, 3, lambda i, k: sp.expand(U[0]*(M[i+k+3] - x*M[i+k+2]) +
                                                  (U[1] - U[0])*(M[i+k+2] - x*M[i+k+1])))
        for i in range(3):
            for k in range(3):
                assert sp.expand(Et[i, k] - clear(Lsym(t**(i+k+1)*(t - x)*(U[0]*t - U[0] + U[1])))) == 0
        R[f"k{row}"], R[f"{row}Dl"] = split_content(Et.det())
    return R
