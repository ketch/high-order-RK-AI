"""Task 1: first row of the inverse 6x6 pairing matrix and u_1 = -56(6 Phi - c Phi')."""
import sympy as sp
from common import Bmono, KCOEF
G = sp.Matrix(6, 6, lambda i, j: Bmono(i + 1, j + 1))
Gi = G.inv()
# u = sum u_i x^i with B(x^j, u) = psi_j  =>  G u = psi  => u = G^{-1} psi
row = list(Gi[0, :])
print('first row of inverse:', row)
print('equals -56(7-j)K_j:', row == [-56 * (7 - j) * KCOEF[j - 1] for j in range(1, 7)])
c = sp.symbols('c'); M = sp.symbols('M1:8')
psi = [M[j] * c**j for j in range(7)]
Phi = sum(KCOEF[j] * M[j] * c**j for j in range(7))
u1 = sum(row[j] * psi[j] for j in range(6))
print('u1 + 56(6 Phi - c Phi\') == 0 identically:', sp.expand(u1 + 56 * (6 * Phi - c * sp.diff(Phi, c))) == 0)
# K pairs to zero with every t^j of V_6? (B(K, x'^j) for j=1..6) -- K is the kernel of the pairing on V_7
print('B(K, t^j), j=1..6:', [sum(KCOEF[i - 1] * Bmono(i, j) for i in range(1, 8)) for j in range(1, 7)])
