"""Own symbolic checks of the polynomial identities used in README Section 9 (generic polynomials)."""
import sympy as S
from polyops import *
z, w, l1, l2, m1, m2 = S.symbols('z w l1 l2 m1 m2')
fs = S.symbols('f1:7'); gs = S.symbols('g1:7')
f = {i+1: fs[i] for i in range(6)}; g = {i+1: gs[i] for i in range(6)}   # generic members of V_6
kappa = B(K, mono(0)); print("[X] kappa = B(K,1) =", kappa)
Kp = deriv(K)
def Dz(p, zz): return add(mul(lin(zz), deriv(p)), scal(zz*deriv(p).get(0, 0), Kp))
print("[X] B(f',g)=B(f,g'):", S.expand(B(deriv(f), g) - B(f, deriv(g))) == 0)
print("[X] B(K',g)=kappa g'(0):", S.expand(B(Kp, g) - kappa*g[1]) == 0)
print("[X] B(tK',g)=kappa g'(0):", S.expand(B(T(Kp), g) - kappa*g[1]) == 0)
lhs = J(Dz(f, z)); rhs = add(mul(lin(z), f), scal(-1, J(f)), scal(z*f[1], K))
print("[X] J D_z f = (t-z)f - Jf + z f'(0) K:", all(S.expand(c) == 0 for c in add(lhs, scal(-1, rhs)).values()))
E = B(deriv(f), g); Fm = B(T(deriv(f)), g); h = kappa*f[1]*g[1]; H = E - h
Bfg = B(f, g)
print("[X] B(D_z f,g) = F - zH + (terms in B(f,g)):", S.expand(B(Dz(f, z), g) - (Fm - z*H)) == 0)
print("[X] B(f,D_w g) = E - F - wH - B(f,g):", S.expand(B(f, Dz(g, w)) - (E - Fm - w*H - Bfg)) == 0)
# Cauchy determinant of 1/(1-l_i-m_j)
Mc = S.Matrix([[1/(1-li-mj) for mj in (m1, m2)] for li in (l1, l2)])
print("[X] Cauchy det:", S.factor(Mc.det()))
