"""identities.py: exact checks (sympy, rational and symbolic) of the algebraic identities used in Section 2 of
dirk/order18_30/NOTES.md and of two examples.
(1) (Z): rZ = ka^2 r + L(C-y+ka) + (L-M)A + ka M with L = r(A-ka), M = r(C-y), for symbolic A (lower triangular, any
    diagonal), C diagonal, r a symbolic row, ka, y symbols.  Entry of rZ at the last stage m of r: ka^2 r_m when ka = a_mm.
(2) Z is lower triangular with diagonal a_ii^2.
(3) The identity behind multiplying the relation by A in Lemma 3 / Lemma 3_D:
    A(a(C)x+b(C)Ax+gA^2x) = a(C)Ax+(b-a')(C)A^2x+(2a2-b1+g)A^3x + (terms in Zx, ZAx, ZCx).
(4) (Mo): if Cx = la Ax then Cy-(la+1)Ay = -la Zx for y = Cx (random exact example with a nontrivial x).
(5) Negative control of the note (Section 4, item 3): A = [[0,0],[1,1]], C = diag(0,2), x = (1,1).
(6) Zhang-review example: an origin row that is not a unit row; no reordering of the stages makes it a zero first row.
(7) The annihilator formula of Section 1(d) on random subspaces modulo a prime."""
import random
from itertools import permutations
from sympy import Matrix, symbols, zeros, eye, diag, Rational, simplify, expand
n = 5
a = {(i, j): symbols('a%d%d' % (i, j)) for i in range(n) for j in range(i+1)}
A = Matrix(n, n, lambda i, j: a[(i, j)] if j <= i else 0)
cs = symbols('c0:%d' % n); C = diag(*cs)
r = Matrix(1, n, symbols('r0:%d' % n)); ka, y = symbols('ka y')
Z = A*A - C*A + A*C
L = r*(A-ka*eye(n)); M = r*(C-y*eye(n))
d1 = (r*Z - (ka**2*r + L*(C-(y-ka)*eye(n)) + (L-M)*A + ka*M)).applyfunc(expand)
print('(1) (Z) identity holds:', d1 == zeros(1, n))
m = n-2; rr = Matrix(1, n, [symbols('s%d' % i) if i <= m else 0 for i in range(n)])
print('    entry of rZ at the last stage of r:', expand((rr*Z)[m]), ' (r_m a_mm^2 expected)')
print('(2) Z lower triangular:', all(expand(Z[i, j]) == 0 for i in range(n) for j in range(i+1, n)),
      ' diagonal a_ii^2:', all(expand(Z[i, i]-a[(i, i)]**2) == 0 for i in range(n)))
x = Matrix(n, 1, symbols('x0:%d' % n))
a0, a1, a2, b0, b1, g = symbols('a0 a1 a2 b0 b1 g')
I = eye(n)
aC = a0*I+a1*C+a2*C*C; bC = b0*I+b1*C; apC = a1*I+2*a2*C
lhs = A*(aC*x + bC*A*x + g*A*A*x)
rhs = aC*A*x + (bC-apC)*A*A*x + (2*a2-b1+g)*A**3*x
# correction: a1*Zx + a2*(ZCx - AZx - ZAx + CZx) + b1*ZAx  (derived by hand in CHECK.md)
corr = a1*Z*x + a2*(Z*C*x - A*Z*x - Z*A*x + C*Z*x) + b1*Z*A*x
print('(3) multiplication identity with the Z-terms:', (lhs - rhs - corr).applyfunc(expand) == zeros(n, 1))
# (4) random exact example: choose la, make C - la A singular at one stage, take x in its kernel
random.seed(1)
la = Rational(3, 2)
Ar = Matrix(n, n, lambda i, j: Rational(random.randint(-5, 5), random.randint(1, 4)) if j <= i else 0)
cr = [Rational(random.randint(-5, 5), random.randint(1, 3)) for _ in range(n)]
cr[2] = la*Ar[2, 2]; Cr = diag(*cr)
ker = (Cr - la*Ar).nullspace(); xr = ker[0]
Zr = Ar*Ar - Cr*Ar + Ar*Cr; yr = Cr*xr
print('(4) x != 0:', xr != zeros(n, 1), ' Cx = la Ax:', Cr*xr == la*Ar*xr,
      ' Cy-(la+1)Ay = -la Zx:', (Cr*yr - (la+1)*Ar*yr + la*Zr*xr) == zeros(n, 1))
# (5) negative control
A2 = Matrix([[0, 0], [1, 1]]); C2 = diag(0, 2); x2 = Matrix([1, 1]); Z2 = A2*A2 - C2*A2 + A2*C2
print('(5) Cx =', list(C2*x2), ' Ax =', list(A2*x2), ' Zx =', list(Z2*x2), ' ZCx =', list(Z2*C2*x2),
      ' c_2 = 2 a_22:', C2[1, 1] == 2*A2[1, 1])
# (6) origin row that is not a unit row
al = Rational(2)
A3 = Matrix([[Rational(1, 3), 0, 0], [1, -1, 0], [al, -al, 0]]); C3 = diag(*(A3*Matrix([1, 1, 1])))
u = Matrix([[0, -al, 1]])
print('(6) c =', list(C3.diagonal()), ' uA =', list(u*A3), ' uC =', list(u*C3),
      ' zero rows of A:', [i+1 for i in range(3) if A3.row(i) == zeros(1, 3)])
ok = []
for P in permutations(range(3)):
    Pm = Matrix(3, 3, lambda i, j: 1 if P[i] == j else 0); Ap = Pm*A3*Pm.T; Cp = Pm*C3*Pm.T
    lower = all(Ap[i, j] == 0 for i in range(3) for j in range(i+1, 3))
    if lower: ok.append((P, Ap.row(0) == zeros(1, 3) and Cp[0, 0] == 0))
print('    stage orders that keep A lower triangular, and whether the first row is then 0 with c_1 = 0:', ok)
# (7) annihilator formula: X = Ann(Y): dim{x in X: x = 0 on 1..s} = N-s-dim Y+dim{y in Y: y = 0 after s}
Pp = 101; N = 9
def rank_mod(rows):
    M = [list(rw) for rw in rows]; rk = 0; cols = len(M[0]) if M else 0
    for c in range(cols):
        piv = next((i for i in range(rk, len(M)) if M[i][c] % Pp), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]; inv = pow(M[rk][c], -1, Pp)
        M[rk] = [v*inv % Pp for v in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] % Pp:
                f = M[i][c]; M[i] = [(vi-f*vr) % Pp for vi, vr in zip(M[i], M[rk])]
        rk += 1
    return rk
def nullspace_mod(rows, ncols):
    # basis of {x: rows x = 0} mod Pp
    M = [list(rw) for rw in rows]; pivs = []; rk = 0
    for c in range(ncols):
        piv = next((i for i in range(rk, len(M)) if M[i][c] % Pp), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]; inv = pow(M[rk][c], -1, Pp); M[rk] = [v*inv % Pp for v in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] % Pp:
                f = M[i][c]; M[i] = [(vi-f*vr) % Pp for vi, vr in zip(M[i], M[rk])]
        pivs.append(c); rk += 1
    basis = []
    for fcol in [c for c in range(ncols) if c not in pivs]:
        v = [0]*ncols; v[fcol] = 1
        for i, pc in enumerate(pivs): v[pc] = (-M[i][fcol]) % Pp
        basis.append(v)
    return basis
bad = 0
for trial in range(200):
    dimY = random.randint(1, N-1)
    # rows with random trailing zeros, to make the "vanish after s" part nontrivial
    Y = []
    for _ in range(dimY):
        e = random.randint(1, N); Y.append([random.randint(0, Pp-1) if j < e else 0 for j in range(N)])
    dY = rank_mod(Y)
    for s in range(N+1):
        # dim{x: x = 0 on 1..s, Yx = 0} = N - rank(unit rows 1..s together with Y)
        lhs7 = N - rank_mod([[1 if j == i else 0 for j in range(N)] for i in range(s)] + Y)
        # dim{y in span Y: y = 0 after s}: rows of span(Y) supported on 1..s
        tail = [row[s:] for row in Y]
        dim_tail_zero = dY - (rank_mod(tail) if s < N else 0)
        if lhs7 != N - s - dY + dim_tail_zero: bad += 1
print('(7) annihilator formula on 200 random cases modulo 101, all s: failures =', bad)
