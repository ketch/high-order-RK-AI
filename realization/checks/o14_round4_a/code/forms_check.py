"""(1) The eight central forms written into ChatGPT's integer-system file (central_matrix.global_forms)
agree, up to nonzero rational scalars, with the forms regenerated from the definition
B(op f, g), op in L, Lx, LJ, Lx^2, LxJ, J^2, xJ^2, J^3 (L = x - w).
(2) Reflection: the Q(w)-span of the eight forms at (w; f, g) equals the span of the eight forms
at (1-w; g, f), i.e. the central system is invariant under (w, f, g) -> (1-w, g, f).
(3) The left tail B(J^2 q,(t'-(1-w))g) and the right tail B((t-w)f, J^2 r) are exchanged by the reflection.
usage: python3 forms_check.py SRC_INTERIOR_DIR"""
import sys
import sympy as sp
sys.path.insert(0, sys.argv[1] + '/end_checks')
from central_matrix import global_forms

t, w = sp.symbols('t w')
def J(a): return sp.integrate(a, (t, 0, t))
def B(a, b): return sp.expand(sp.integrate(sp.expand(a * b.subs(t, 1 - t)), (t, 0, 1)))
L = lambda a: sp.expand((t - w) * a)
ops = [lambda a: L(a), lambda a: L(t*a), lambda a: L(J(a)), lambda a: L(t*t*a), lambda a: L(t*J(a)),
       lambda a: J(J(a)), lambda a: sp.expand(t*J(J(a))), lambda a: J(J(J(a)))]
# matrix M[k][j][i]: coefficient of f_i g_j (i, j = 1..5), f = sum f_i t^i, g = sum g_j t'^j
mine = [[[B(op(t**i), t**j) for i in range(1, 6)] for j in range(1, 6)] for op in ops]
G0, G1 = global_forms(0), global_forms(1)
ok = True
for k in range(8):
    theirs = [[G0[k][j][i] + w*(G1[k][j][i] - G0[k][j][i]) for i in range(5)] for j in range(5)]
    # proportional: all 2x2 cross products vanish
    va = [sp.expand(x) for r in mine[k] for x in r]; vb = [sp.expand(x) for r in theirs for x in r]
    i0 = next(i for i, x in enumerate(va) if x != 0)
    ratio = sp.cancel(vb[i0] / va[i0])
    same = ratio.free_symbols == set() and ratio != 0 and all(sp.expand(b - ratio*a) == 0 for a, b in zip(va, vb))
    ok &= same
    print('central form', k + 1, 'proportional' if same else 'DIFFERENT', 'ratio', ratio)
print('(1) all eight central forms match' if ok else '(1) MISMATCH')
# (2) reflection: form at (1-w; g, f) has matrix entry [j][i] = coefficient of f_i g_j = M_k(1-w)[i][j]
refl = [[[mine[k][i][j].subs(w, 1 - w) for i in range(5)] for j in range(5)] for k in range(8)]
vecs = [[x for r in m for x in r] for m in mine]
rvecs = [[x for r in m for x in r] for m in refl]
A = sp.Matrix(vecs); Bm = sp.Matrix(vecs + rvecs)
ra, rb = A.rank(simplify=True), Bm.rank(simplify=True)
# also at a random rational w, exactly
w0 = sp.Rational(7, 19)
ra0 = A.subs(w, w0).rank(); rb0 = Bm.subs(w, w0).rank()
print('(2) rank of the eight forms', ra, '; rank with the reflected eight', rb, '; at w=7/19:', ra0, rb0)
print('(2) reflection invariance holds' if ra == rb == 8 and ra0 == rb0 == 8 else '(2) REFLECTION FAILS')
# (3) tails, with f = (t-G) q and g = (t'-H) r
G, H = sp.symbols('G H'); qs = sp.symbols('q1:5'); rs = sp.symbols('r1:5')
q = sum(c*t**(i+1) for i, c in enumerate(qs)); r = sum(c*t**(i+1) for i, c in enumerate(rs))
f = sp.expand((t - G)*q); g = sp.expand((t - H)*r)
left = B(J(J(q)), sp.expand((t - (1 - w))*g))
right = B(L(f), J(J(r)))
swap = {**{qs[i]: rs[i] for i in range(4)}, **{rs[i]: qs[i] for i in range(4)}, G: H, H: G, w: 1 - w}
lr = sp.expand(left.xreplace(swap) - right)
print('(3) reflected left tail minus right tail:', lr)
