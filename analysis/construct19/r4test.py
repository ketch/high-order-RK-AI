"""Constructor: is R4 the solvability condition of the d_4 slack/node-sum system?
Unknowns: S_4 (node sums of d_4 over the 5 interior nodes), d4_1, beta4 (d_4 on cols 4..6 = beta4 v), d4_7, d4_8.
Equations: identities sum_j d_4j c_j^m = 0 (m=0..4); beta4 = 0; d_4.c^5 = 0; p^T S_4 = e4 (row-C consistency);
d4.u = 0.  Notation as in linsys.py; p(x) = x(x-c7)(x-c8)(x-rho) with V(p) = 0, P = int_0^x p."""
import sys
import mpmath as mp
mp.mp.dps = 50
from linsys import params_from_point, qvec, lobatto7, S, CL
par, b12, b14, x1, z, A, b = params_from_point(sys.argv[1])
c = [sum(r) for r in A]
th, w = lobatto7()
nodes = th[1:6]
q4 = qvec(A, c, 4); X = [q4[j] for j in (3, 4, 5)]; Y = [A[j][2] for j in (3, 4, 5)]
v = [X[1]*Y[2]-X[2]*Y[1], X[2]*Y[0]-X[0]*Y[2], X[0]*Y[1]-X[1]*Y[0]]
Vf = lambda f: sum(v[k] * f(c[3 + k]) for k in range(3))
c7, c8 = c[6], c[7]
rho = Vf(lambda x: x**2 * (x - c7) * (x - c8)) / Vf(lambda x: x * (x - c7) * (x - c8))
p = lambda x: x * (x - c7) * (x - c8) * (x - rho)
P = lambda y: mp.quad(p, [0, y])
print("row9 check P(1/2) =", mp.nstr(P(mp.mpf(1)/2), 3))
d4 = [sum(b[i]*c[i]**4*A[i][j] for i in range(j+1, S)) - b[j]*(1-c[j]**5)/5 for j in range(S)]
S4 = [sum(d4[j] for j in range(8, 18) if abs(c[j] - th[l]) < 1e-30) for l in range(1, 6)]
beta4 = d4[3] / v[0]
M = [Vf(lambda x, m=m: x**m) for m in range(7)]
q5 = qvec(A, c, 5); u = (q5[6], q5[7])
e4 = sum(b[i] * c[i]**4 * P(c[i]) for i in range(S) if c[i] > 0) - sum(p(nodes[l]) * w[l+1] * (1 - nodes[l]**5) / 5 for l in range(5))
rows, rhs = [], []
for m in range(5):
    rows.append([nodes[l]**m for l in range(5)] + [1 if m == 0 else 0, M[m], c7**m, c8**m]); rhs.append(0)
rows.append([0]*5 + [0, 1, 0, 0]); rhs.append(0)
rows.append([nodes[l]**5 for l in range(5)] + [0, M[5], c7**5, c8**5]); rhs.append(0)
rows.append([p(nodes[l]) for l in range(5)] + [0, 0, 0, 0]); rhs.append(e4)
rows.append([0]*5 + [0, 0, u[0], u[1]]); rhs.append(0)
Mx = mp.matrix(rows); xv = mp.matrix(S4 + [d4[0], beta4, d4[6], d4[7]])
print("residuals at the point:", [mp.nstr(r, 3) for r in (Mx * xv - mp.matrix(rhs))])
sv = mp.svd_r(Mx, compute_uv=False)
print("singular values 9x9:", " ".join(mp.nstr(sv[i], 3) for i in range(9)))
sv8 = mp.svd_r(Mx[:8, :], compute_uv=False)
print("singular values without d4.u (8x9):", " ".join(mp.nstr(sv8[i], 3) for i in range(8)))
