"""Own symbolic check of the round-9 identities used by round 10 (check A).

Vectors are indexed by slots 1..6; slot 0 of any vector V is A.V.  Operators:
(lV)_j = j V_{j-1}, (HV)_1 = G.V, (HV)_j = j(j-1) V_{j-2} (j>1), (PV)_j = j^2 V_{j-1}, (JV)_j = j V_j.
"""
import sympy as S
A = [None, 54, -675, 3300, -7425, 7722, -3003]
Ax = A + [0]
G = [None] + [54*Ax[j] + (j+1)*Ax[j+1] for j in range(1, 7)]
B = [None] + [-j*A[j] for j in range(1, 7)]
assert G[1:] == [1566, -26550, 148500, -362340, 398970, -162162]
w, d, s, beta = S.symbols('w d s beta')
U = [None] + list(S.symbols('U1:7'))
dot = lambda a, v: sum(a[j]*v[j] for j in range(1, 7))
s0 = lambda v: dot(A, v)
def ell(v):  return [None] + [j*(v[j-1] if j > 1 else s0(v)) for j in range(1, 7)]
def H(v):    return [None, dot(G, v)] + [j*(j-1)*(v[j-2] if j > 2 else s0(v)) for j in range(2, 7)]
def P(v):    return [None] + [j*j*(v[j-1] if j > 1 else s0(v)) for j in range(1, 7)]
def J(v):    return [None] + [j*v[j] for j in range(1, 7)]
def lin(*terms):
    out = [None] + [0]*6
    for coef, v in terms:
        for j in range(1, 7): out[j] += coef*v[j]
    return out
e1 = [None, 1, 0, 0, 0, 0, 0]
zero = lambda v: all(S.expand(v[j]) == 0 for j in range(1, 7))
M = [None] + [j*w*(U[j-1] if j > 1 else s0(U)) - j*U[j] for j in range(1, 7)]
assert S.expand(s0(M) - (w*dot(G, U) + dot(B, U))) == 0;                      print('M_0 = w G.U + B.U')
assert zero(lin((1, ell(M)), (-w, H(U)), (1, J(ell(U))), (-1, ell(U)), (-dot(B, U), e1))); print('lM = wHU - (J-1)lU + (B.U)e1')
assert zero(lin((1, J(M)), (-w, P(U)), (1, J(J(U)))));                         print('JM = wPU - J^2 U')
assert zero(lin((1, J(U)), (-w, ell(U)), (1, M)));                             print('JU = wlU - M')
assert zero(lin((1, H(U)), (-1, ell(ell(U)))));                                print('HU = l(lU) with slot-0 convention (G.U = A.lU)')
# the scalar rows d lV = (J+1)V + beta U with V = M + (s-2)U; R = residual vector
V = lin((1, M), (s - 2, U))
R = lin((d, ell(V)), (-1, J(V)), (-1, V), (-beta, U))
# dHV = PV + beta lU + (A.JV) e1 + [A.R, 2R_1, ..., 6R_5]
corr = [None, s0(R)] + [j*R[j-1] for j in range(2, 7)]
assert zero(lin((d, H(V)), (-1, P(V)), (-beta, ell(U)), (-s0(J(V)), e1), (-1, corr)));  print('dHV = PV + beta lU + (A.JV)e1 + (multiples of the scalar rows)')
assert zero(lin((d, P(V)), (-1, J(J(V))), (-1, J(V)), (-beta, J(U)), (-1, J(R))));      print('dPV = J^2V + JV + beta JU + J R')
# so modulo the constraint span <U, V, lU, JV> and the rows R = 0: dHV = PV + (A.JV)e1, dPV = J^2 V
# h is unchanged by M -> V
Mt = S.Matrix
def cols(*vs): return Mt([[v[j] for v in vs] for j in range(1, 7)])
import random
random.seed(1)
sub = {x: S.Rational(random.randint(-50, 50), random.randint(1, 9)) for x in U[1:] + [w, s]}
h1 = cols(U, M, ell(U), ell(M), H(U), H(M)).subs(sub).det()
h2 = cols(U, V, ell(U), ell(V), H(U), H(V)).subs(sub).det()
assert h1 == h2 and h1 != 0; print('h(U,M) = h(U,V) at a random rational point, h != 0')
# w-pole transformation: det[U, M - w lU, lU, lM/w, wHU - (lM + (J-1)lU... ), ...] = h/w
rep1 = lin((1, P(U)), (-dot(B, U), e1))           # representative of wHU modulo lM, lU
hw = cols(U, lin((1, M), (-w, ell(U))), ell(U), lin((1/w, ell(M))), rep1, lin((1/w, H(M)))).subs(sub).det()
assert S.simplify(hw - h1/sub[w]) == 0; print('transformed determinant (w pole) = h/w')
# recurrence C: M + S U - alpha lU = n1*(Delta, 0, ..., 0) + O(perturbation of N_j)
y, wr, n1, Ssym, Dl = S.symbols('y wr n1 S Delta')
L = [None, S.Integer(1)]
for j in range(2, 7): L.append(S.cancel(j*L[j-1]/(j - Ssym)))      # j L_{j-1} = (j-S) L_j
Nv = [None] + L[1:]
N0 = sum(A[j]*y**j*Nv[j] for j in range(1, 7))
L0 = 1 - Ssym
Uc = [None] + [n1*y**(j-1)*Nv[j] for j in range(1, 7)]
# P(y) = sum A_j y^j L_j - L_0 = 0 at the centre; N_0 = L_0 + Delta, so A.U = n1 (L_0 + Delta)/y
Ac = n1*(L0 + Dl)/y
w9 = y*(1 + wr); alpha = y*wr
Mc = [None] + [j*w9*(Uc[j-1] if j > 1 else Ac) - j*Uc[j] for j in range(1, 7)]
lU = [None] + [j*(Uc[j-1] if j > 1 else Ac) for j in range(1, 7)]
res = [S.simplify(Mc[j] + Ssym*Uc[j] - alpha*lU[j]) for j in range(1, 7)]
assert S.simplify(res[0] - n1*Dl) == 0 and all(r == 0 for r in res[1:]); print('C: M + S U - alpha lU = (n1 Delta, 0, ..., 0) at N = L')
