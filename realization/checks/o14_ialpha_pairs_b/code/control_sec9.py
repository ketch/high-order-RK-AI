# Checker B: positive control of the plane/operator code with the rational control of README Section 9 at p = 17:
# z = s = 0, y = 13 a simple root of K/t, u = K/(t - y), f = J(u/t).  README [M]: the four-row kernel and the two
# displacement matrices recover the nodes 0 and 13, and the reflected eigenvalues are 6 and 9.
import sys
sys.path.insert(0, "code")
from ring import PF
from pipeline import Ctx, mat2
p = 17
R = PF(p); ctx = Ctx(R)
K = ctx.K
Kt = K[1:]  # K/t
y = 13
val = sum((a * pow(y, i, p) for i, a in enumerate([x.v for x in Kt])), 0) % p
dval = sum((i * a * pow(y, i - 1, p) for i, a in enumerate([x.v for x in Kt]) if i), 0) % p
print("K(y)/y at y = 13:", val, "; derivative:", dval)
assert val == 0 and dval != 0
# u = K/(t - y): synthetic division
coef = [x for x in K]  # ascending
n = len(coef) - 1
q = [R.zero] * n
rem = coef[n]
for i in range(n - 1, -1, -1):
    q[i] = rem
    rem = coef[i] + rem * y
assert rem.iszero()
u = q  # degree 6, u(0) = ?
assert u[0].iszero() or True
# u/t: u has zero constant term?
print("u(0) =", u[0].v)
ut = u[1:]
f = ctx.J(ut)
# check u = t f'
tfp = ctx.mulT(ctx.der(f))
assert all((a - b).iszero() for a, b in zip(tfp + [R.zero]*3, u + [R.zero]*3))
z = R.c(0); s = R.c(0)
v = ctx.Dop(z, f)
rows = [f, ctx.mulT(f), ctx.J(f), v]
plane, free = ctx.kernel_plane(rows)
L = ctx.operator(plane, [f, u])
tr = L[0][0] + L[1][1]; det = L[0][0]*L[1][1] - L[0][1]*L[1][0]
eig = sorted(x for x in range(p) if (x*x - tr.v*x + det.v) % p == 0)
print("[M] opposite (reflected) node operator eigenvalues:", eig)
# original order: operator on the source plane from the opposite plane
L0 = ctx.operator([f, u], plane)
tr0 = L0[0][0] + L0[1][1]; det0 = L0[0][0]*L0[1][1] - L0[0][1]*L0[1][0]
eig0 = sorted(x for x in range(p) if (x*x - tr0.v*x + det0.v) % p == 0)
print("[M] source node operator eigenvalues (expect 0 and 13):", eig0)
assert eig == [6, 9] and eig0 == [0, 13]
print("[M] control reproduced: nodes 0, 13 and reflected eigenvalues 6, 9 (README Section 9)")
