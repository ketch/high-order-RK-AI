"""The round-9 scalar rows d*l(V) = (J+1)V + beta*U, written with the round-9 vectors
(U_j = c^(j-1) n_j, U_0 = A.U, M_j = j w U_(j-1) - j U_j, M_0 = w G.U + B.U, V = M + (s-2)U,
w = cT, d = cD), compared with the six local rows E1..E6 of the 'single' system of systems.json,
with symbolic moments n1..n6 (so the comparison is independent of the opening state)."""
import sympy as sp
from sources import single_rows, c, D, T, s, beta

n = sp.symbols('n1:7')
rows, loc = single_rows(list(n))
A = [54, -675, 3300, -7425, 7722, -3003]
B = [-(j + 1) * A[j] for j in range(6)]                    # B_j = -j A_j, j = 1..6
G = [54 * A[j] + ((j + 2) * A[j + 1] if j + 1 < 6 else 0) for j in range(6)]   # G_j = 54A_j + (j+1)A_(j+1)
w, d = c * T, c * D
U = [None] + [c ** (j - 1) * n[j - 1] for j in range(1, 7)]
U[0] = sum(A[j - 1] * U[j] for j in range(1, 7))
print('c*U_0 - theta =', sp.expand(c * U[0] - loc['theta']))
M = [None] * 7
for j in range(1, 7):
    M[j] = j * w * U[j - 1] - j * U[j]
M[0] = w * sum(G[j - 1] * U[j] for j in range(1, 7)) + sum(B[j - 1] * U[j] for j in range(1, 7))
V = [M[j] + (s - 2) * U[j] for j in range(7)]
R = [sp.expand(d * j * V[j - 1] - (j + 1) * V[j] - beta * U[j]) for j in range(1, 7)]
# E1..E5 are rows j = 2..6 (with n0 = theta); E6 is row j = 1 (special slot 0)
pairs = [(R[1], rows[0]), (R[2], rows[1]), (R[3], rows[2]), (R[4], rows[3]), (R[5], rows[4]), (R[0], rows[5])]
for k, (r9, e) in enumerate(pairs):
    q = sp.cancel(r9 / e)
    print(f'round-9 row j={[2,3,4,5,6,1][k]} / E{k+1} =', sp.factor(q))
