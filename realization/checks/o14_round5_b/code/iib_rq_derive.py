"""Check that ChatGPT's II-beta generators r = Dh h5 - S h4 + P h3 and q = AE - BG (README Section 3)
vanish on every II-beta opening, using our own parametrization of the II-beta moments:
m_{i+1} - X m_i = lam' [c^5 Y^i - c^i Y^3 (6Y^2-15cY+10c^2)] (i=1..5) and
4m6 - (9c+6Y)m5 + (5c^2+15cY)m4 - 10c^2 Y m3 = 0 (m1 solved from it)."""
import sympy as sp
X, c, Y, lam, m1 = sp.symbols('X c Y lam m1')
phi = 6*Y**2 - 15*c*Y + 10*c**2
m = {1: m1}
for i in range(1, 6):
    m[i+1] = sp.expand(X*m[i] + lam*(c**5*Y**i - c**i*Y**3*phi))
cond = 4*m[6] - (9*c+6*Y)*m[5] + (5*c**2+15*c*Y)*m[4] - 10*c**2*Y*m[3]
m1s = sp.solve(cond, m1)[0]
mm = {j: sp.together(m[j].subs(m1, m1s)) for j in m}
h = {j: sp.together(mm[j+1] - X*mm[j]) for j in range(1, 6)}
Dh = h[1]*h[3] - h[2]**2; S = h[1]*h[4] - h[2]*h[3]; P = h[2]*h[4] - h[3]**2
r = Dh*h[5] - S*h[4] + P*h[3]
A = 6*Dh*h[5] - 10*P*h[3]; B = -15*Dh*h[4] + 10*S*h[3]
G = 4*Dh*mm[6] - 6*S*mm[5] + 10*P*mm[4]; E = -3*Dh*mm[5] + 5*S*mm[4] - 10*P*mm[3]
for name, e in [('r', r), ('A+cB', A + c*B), ('G+cE', G + c*E), ('q=AE-BG', A*E - B*G)]:
    print(name, 'vanishes identically:', sp.simplify(sp.together(e)) == 0)
