# Eight rows in the abstract model of Lemma 6, order a, a, b, b, c, c, c, c, exact over Q: the bound 8 cannot be improved with these relations alone.
# Z = V_k(s) has the basis ph_iA^j (i = 1,2; j = 0..3) and (6.1) holds: ph_1D = x1 ph_1-be1 ph_2A, ph_2D = x2 ph_2-be2 ph_1A.  The entries e (functionals on Z) are
# constructed from the last stage of V_k(M) = <l1,l2,l1A,l2A> and then checked from the definitions.
from fractions import Fraction as F
import sympy as sp
x1, x2, a4, c4, be1 = map(sp.Rational, (1, 2, 1, 7, 3))
be2 = (x1-2*a4-c4)*(x2-2*a4-c4)/(be1*a4**2)                      # the last b-stage has the diagonal entry a4 and the node c4
# basis order: ph1, ph2, f1, f2, l1, l2, L1, L2   (f_i = ph_iA, l_i = f_iA, L_i = l_iA)
def E(i): return sp.Matrix(1, 8, lambda r, c: 1 if c == i else 0)
ph1, ph2, f1, f2, l1, l2, L1, L2 = [E(i) for i in range(8)]
A = {0: f1, 1: f2, 2: l1, 3: l2, 4: L1, 5: L2}                     # A on V_(k+1) = first six basis rows
D = {0: x1*ph1-be1*f2, 1: x2*ph2-be2*f1}
app = lambda M, r: sum((r[i]*M[i] for i in M if r[i] != 0), sp.zeros(1, 8))
# DA = AD+A^2 gives D on f_i, l_i:  (wA)D = wDA-wA^2
D[2] = app(A, D[0])-app(A, A[0]); D[3] = app(A, D[1])-app(A, A[1]); D[4] = app(A, D[2])-app(A, A[2]); D[5] = app(A, D[3])-app(A, A[3])
assert all(r[6] == r[7] == 0 for r in (D[0], D[1], D[2], D[3]))
Y = [E(i) for i in range(6)]; V2 = [E(i) for i in range(4)]
# entries: column vectors e with (yD)e = c (y e) and (yA)e = a (y e)+sum over later stages; found stage by stage from the end
stages = []                                                       # (column, node, diagonal entry), last stage first
def nxt(c, a, extra=()):
    S = [s[0] for s in stages]; u = sp.symbols('u0:8'); w = sp.symbols('w0:%d' % max(1, len(S))); e = sp.Matrix(u); eq = []
    for y in Y:
        eq.append((app(D, y)*e)[0]-c*(y*e)[0]); eq.append((app(A, y)*e)[0]-a*(y*e)[0]-sum(w[i]*(y*S[i])[0] for i in range(len(S))))
    eq += [f(e) for f in extra]
    sol = sp.linsolve(eq, *u, *w[:len(S)]); v = list(sol)[0]; fr = sorted(set().union(*[sp.sympify(q).free_symbols for q in v]), key=str)
    for seed in range(1, 40):                                      # any solution that is independent of the later entries
        sub = {q: sp.Integer((seed*(i+2)**2+i) % 7-3) for i, q in enumerate(fr)}; col = sp.Matrix([sp.sympify(q).subs(sub) for q in v[:8]])
        if sp.Matrix.hstack(*S, col).rank() == len(S)+1: stages.append((col, c, a)); return True
    return False
ok = all([nxt(x2, 0), nxt(x1, 0), nxt(x2, 0), nxt(x1, 0), nxt(c4, a4)])
assert ok
# the other b-stage: any node c3 with a suitable diagonal entry; then two a-stages
def more():
    for c3 in range(-12, 13):
        for a3n in range(-24, 25):
            if a3n and nxt(sp.Integer(c3), sp.Rational(a3n, 2)): 
                for c2 in range(-12, 13):
                    if nxt(sp.Integer(c2), 0):
                        for c1 in range(-12, 13):
                            if nxt(sp.Integer(c1), 0): return True
                        stages.pop()
                stages.pop()
    return False
print('completed:', more())
stages.reverse(); T = sp.Matrix.hstack(*[s[0] for s in stages]); assert T.rank() == 8     # rows of T: basis rows in coordinates (entries at the stages)
print('nodes', [str(s[1]) for s in stages], 'diagonal entries', [str(s[2]) for s in stages])
# verification: D is diagonal, A is lower triangular, A injective, orders
C = sp.diag(*[s[1] for s in stages]); assert all(app(D, y)*T == y*T*C for y in Y)
Ti = T.inv()
def last(row): v = row*T; return max(i for i in range(8) if v[i] != 0)
def ends(space):                                                  # last stages of the rows of a space
    M = sp.Matrix.vstack(*[r*T for r in space])[:, ::-1].rref()[0]; return sorted(7-next(j for j in range(8) if M[i, j] != 0) for i in range(M.rows) if any(M[i, :]))
print('stages of V_(k+1):', ends(Y), ' of V_(k+2):', ends(V2))
for n in range(8):                                                # rows of V_(k+1) that end at or before n are mapped to rows that end at or before n
    K = sp.Matrix.vstack(*[y*T for y in Y])[:, n+1:]; N = K.T.nullspace() if K.cols else [sp.Matrix([1 if i == j else 0 for i in range(6)]) for j in range(6)]
    for v in N:
        y = sp.Matrix(1, 8, lambda r, c: v[c] if c < 6 else 0); assert all(q == 0 for q in (app(A, y)*T)[n+1:])
assert sp.Matrix.vstack(*[A[i] for i in range(6)]).rank() == 6
for w in V2: assert app(A, app(D, w)) == app(D, app(A, w))+app(A, app(A, w))
print('all relations hold exactly over Q; rows: 8')
