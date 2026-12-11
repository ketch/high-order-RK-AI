"""examples_exact.py (check B): exact tests of the examples in dirk/order18_30/NOTES.md, Sections A, 2, 3, 4.3."""
import sympy as sp
from itertools import permutations

def Zof(A, C): return A * A - C * A + A * C

print('--- (Mo) negative control, Section 4 item 3: A = [[0,0],[1,1]], C = diag(0,2), x = (1,1)')
A = sp.Matrix([[0, 0], [1, 1]]); C = sp.diag(0, 2); x = sp.Matrix([1, 1]); Z = Zof(A, C)
print('Z =', Z.tolist(), ' Ax =', (A*x).T.tolist(), ' Cx =', (C*x).T.tolist(), ' Zx =', (Z*x).T.tolist(), ' ZCx =', (Z*C*x).T.tolist())
assert C*x == A*x and C*x != sp.zeros(2, 1) and Z*x == sp.zeros(2, 1) and Z*C*x != sp.zeros(2, 1)
print('c_2 = 2 a_22:', C[1, 1] == 2 * A[1, 1])
print('Z_ii = a_ii^2:', all(Z[i, i] == A[i, i]**2 for i in range(2)))

print('--- the same inside the setting of Section 2 (stage 1 an origin stage, x_1 = 0), symbolic first column')
a21, a31, e1, e2, e3 = sp.symbols('a21 a31 e1 e2 e3')
A3 = sp.Matrix([[0, 0, 0], [a21, 0, 0], [a31, 1, 1]]); C3 = sp.diag(0, 0, 2); x3 = sp.Matrix([0, 1, 1]); Z3 = Zof(A3, C3)
print('Ax =', (A3*x3).T.tolist(), ' Cx =', (C3*x3).T.tolist(), ' Zx =', sp.simplify(Z3*x3).T.tolist(), ' ZCx =', sp.simplify(Z3*C3*x3).T.tolist())

print('--- DIRK (Mo): the two first-entry equations c = (la+1)a, c = (la+2)a force a = c = 0')
la, a, c = sp.symbols('la a c')
print(sp.solve([c - (la + 1) * a, c - (la + 2) * a], [a, c], dict=True))

print('--- (Z) row identity: rZ = ka^2 r + L(C-y+ka) + (L-M)A + ka M, L = r(A-ka), M = r(C-y); generic 4x4 lower-triangular A')
n = 4
As = sp.Matrix(n, n, lambda i, j: sp.Symbol('a%d%d' % (i, j)) if j <= i else 0)
cs = sp.symbols('c0:%d' % n); Cs = sp.diag(*cs)
r = sp.Matrix([[sp.Symbol('r%d' % i) for i in range(n)]])
ka = As[n-1, n-1]; y = cs[n-1]
L = r * (As - ka * sp.eye(n)); M = r * (Cs - y * sp.eye(n))
lhs = r * Zof(As, Cs); rhs = ka**2 * r + L * (Cs - y * sp.eye(n) + ka * sp.eye(n)) + (L - M) * As + ka * M
print('identity holds:', sp.expand(lhs - rhs) == sp.zeros(1, n))
print('entry of rZ at the last stage (r ends there):', sp.factor(sp.expand(lhs[n-1])), ' (Z diagonal:', [sp.expand(Zof(As, Cs)[i, i]) for i in range(n)], ')')

print('--- Section A, low orders: 1-stage methods')
def order1stage(a11, b1=1):
    A1 = sp.Matrix([[a11]]); Cc = A1 * sp.ones(1, 1); b = sp.Matrix([[b1]]); e = sp.ones(1, 1)
    p = 0
    # caterpillar conditions: b w(A,C) 1 = <w(J,t)1> for words of length <= p-1 ; for 1 stage use all words
    t = sp.symbols('t')
    def words(k):
        if k == 0: yield ''; return
        for w in words(k - 1): yield w + 'A'; yield w + 'C'
    for k in range(0, 4):
        ok = True
        for w in words(k):
            v = e; f = sp.Integer(1)
            for ch in reversed(w):
                if ch == 'A': v = A1 * v; f = sp.integrate(f, (t, 0, t))
                else: v = Cc * v; f = t * f
            if (b * v)[0] != sp.integrate(f, (t, 0, 1)): ok = False
        if not ok: return k
    return 4
for name, a11 in [('explicit Euler', 0), ('backward Euler', 1), ('implicit midpoint', sp.Rational(1, 2))]:
    p = order1stage(a11)
    typ = 'O' if a11 == 0 else 'N'   # origin row u (1x1): uA = u*a11 = 0 and uC = u*c1 = 0 needs a11 = 0
    print('%-18s a11 = c1 = %s: order (linear) %d, type %s' % (name, a11, p, typ))

print('--- Section 3 example: left nodes {1,1,0} on stages 15,16,17 and right nodes {0,0,1} on 16,15,14, as multisets')
sols = []
for L3 in set(permutations([1, 1, 0])):
    for R3 in set(permutations([0, 0, 1])):
        left = dict(zip([15, 16, 17], L3)); right = dict(zip([16, 15, 14], R3))
        if left[15] == right[15] and left[16] == right[16]: sols.append((left, right))
print('compatible assignments:', len(sols), sols[:2])
print('literal order (15,16,17)=(1,1,0), (16,15,14)=(0,0,1) compatible:', (1, 1) == (0, 0))
