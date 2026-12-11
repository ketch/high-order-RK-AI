"""Checker A: the factor of the gcd G of the four 3x3 minors in exact.py (NOTES2 A1 step 3) that NOTES2 does not mention.

Rebuilds the state of exact.py (seed 1, play s7r2b 0) up to stage s1 = 10 exactly as exact.run() does (same random calls),
recomputes G and its factors, and for every factor that depends on X only, examines its roots alpha (in Q(alpha)):
slack of stage 11 at node alpha (level 6), the dimension of the space of functionals of stage 11, and whether the
minors vanish identically in Z there.
usage (in a copy of relaxed_games/): python3 analyze_G.py
"""
import sys
import json
import random
import itertools
sys.path.insert(0, '.')
from sympy import QQ, Poly, symbols, factor_list, CRootOf, Matrix, lcm, fraction, together
from sympy.polys.domains import AlgebraicField
import numpy as np
import exact
from exact import XS, generic_move, stage_unknown_node
from engine import State

Zs = json.load(open('logs/s7r2b_best.json'))
k, q0 = Zs['k'], Zs['q']
play = Zs['plays'][0]
S0 = State(k, q0)
pattern = []
for x, H, nu in play:
    D = S0.D()
    L = S0.apply(x, H, np.array(nu, np.int64))
    pattern.append((H, L, bool(H >= 1 and x != 0 and D[H, x] < D[H, 1:].max())))

# ---- identical to exact.run() up to stage s1 (same sequence of random calls)
rnd = random.Random(1)
sp = [i for i, (H, L, s) in enumerate(pattern) if s]
s1, s2 = sp
H1 = pattern[s1][0]
Hm, Lm = pattern[s1 - 1][:2]
S = XS(k, QQ)
S.apply(QQ(0), k, [QQ(1)] + [QQ(0)] * k)
for i in range(1, s1 - 2):
    H, L, _ = pattern[i]
    S = generic_move(S, H, L, rnd)
y = QQ(rnd.randint(61, 200), rnd.randint(1, 5))
F = S.T(H1 - 1, y)
H, L, _ = pattern[s1 - 2]
S = generic_move(S, H, L, rnd)
nu8 = S.moves[-1][2]
rows = [[S.dot(nu8, f) for f in F], [S.dot(nu8, S.Dl(f, y)) for f in F]]
Nn = S.dm(rows, len(F)).nullspace()
c1 = [Nn[0, a].element for a in range(len(F))]; c2 = [Nn[1, a].element for a in range(len(F))]
p = QQ(rnd.randint(1, 9), rnd.randint(1, 9))
h = [sum((((c1[a] + p * c2[a]) * F[a][m]) for a in range(len(F))), QQ(0)) for m in range(k + 1)]
x9, S = stage_unknown_node(S, Hm, Lm, [h, S.Dl(h, y)])
H, L, _ = pattern[s1]
S = generic_move(S, H, L, rnd, node=y)
print('nodes of stages 1..%d:' % (s1 + 1), [str(QQ.to_sympy(x)) for x in S.used])
print('u after stage %d:' % (s1 + 1), [len(b) for b in S.U])

# ---- the minors, as in exact.run()
X, Z = symbols('X Z')
B6 = S.U[H1]; U5 = S.U[H1 - 1]
tos = lambda c: S.K.to_sympy(c)
rowsx = [[tos(c) for c in S.coords(B6, S.J(u))] for u in U5] + \
        [[tos(a) - X * tos(b) for a, b in zip(S.coords(B6, S.tm(u, QQ(0))), S.coords(B6, u))] for u in U5]
Mx = Matrix(rowsx)
ns = Mx.nullspace()
n = ns[0]
den = 1
for e in n:
    den = lcm(den, fraction(together(e))[1])
n = [Poly(together(e * den), X) for e in n]
from functools import reduce
cont = reduce(lambda a, b: a.gcd(b), [e for e in n if not e.is_zero])
print('functional of stage 11 on U_6 (polynomial in X): degrees', [e.degree() for e in n], ' common factor of its entries:', cont.as_expr())
print('det of the 4x4 matrix [J u; (t-X) u] on U_6 coords:', factor_list(Mx.det()) if Mx.shape[0] == Mx.shape[1] else 'not square', Mx.shape)
pidx = max(range(len(n)), key=lambda i: n[i].degree() if not n[i].is_zero else -1)
Bp = []
for i in range(len(n)):
    if i == pidx:
        continue
    cvec = [Poly(0, X)] * len(n)
    cvec[i] = n[pidx]; cvec[pidx] = -n[i]
    Bp.append([sum((cvec[a] * Poly(tos(B6[a][m]), X) for a in range(len(n))), Poly(0, X)) for m in range(k + 1)])
Phi = S.ann(B6, H1)
Bm = Matrix([[tos(c) for c in b] for b in B6])
for cols in itertools.combinations(range(k + 1), len(B6)):
    if Bm[:, list(cols)].det() != 0:
        piv = list(cols); break
Binv = Bm[:, piv].inv()


def Dl_sym(hp):
    hh = [e.as_expr() for e in hp]
    d = [hh[i + 1] * (i + 1) for i in range(k)] + [0]
    return [hh[i] + (d[i - 1] if i else 0) - Z * d[i] for i in range(k + 1)]


imgs = [Dl_sym(b) for b in Bp]
rowsM = [[sum(tos(ph[m]) * im[m] for m in range(k + 1)) for im in imgs] for ph in Phi]
rowsM.append([sum(Matrix([[im[c] for c in piv]]) * Binv * Matrix([e.as_expr() for e in n])) for im in imgs])
M = Matrix(rowsM)
minors = [Poly(M[:, [c for c in range(4) if c != drop]].det(), X, Z) for drop in range(4)]
G = minors[0]
for mnr in minors[1:]:
    G = G.gcd(mnr)
facs = factor_list(G.as_expr())[1]
print('G: total degree', G.total_degree())
for f, e in facs:
    fp = Poly(f, X, Z)
    print('  factor: deg_X %d, deg_Z %d, multiplicity %d, total degree %d' % (fp.degree(X), fp.degree(Z), e, fp.total_degree()))

for f, e in facs:
    fp = Poly(f, X, Z)
    if fp.degree(Z) != 0 or fp.degree(X) < 1:
        continue
    gX = Poly(f, X)
    print('\nfactor in X only:', gX.as_expr(), ' discriminant sign/roots:', [r.evalf(12) for r in gX.all_roots()] if gX.degree() <= 4 else '')
    if gX.degree() == 1:
        K = QQ; al = QQ.from_sympy(-gX.all_coeffs()[1] / gX.all_coeffs()[0])
    else:
        K = AlgebraicField(QQ, CRootOf(gX.as_expr(), 0)); al = K.from_sympy(K.ext)
    T = XS(k, K)
    for (x, H, nu) in S.moves:
        T.apply(K.convert(x), H, [K.convert(c) for c in nu], check=False)
    print('  at x = alpha: alpha in used nodes:', al in T.used, '; slack at level 6:', T.slack(H1, al),
          '; slack at level 5:', T.slack(H1 - 1, al), '; generic slack at level 6 (x = 7919/13):', T.slack(H1, K.convert(QQ(7919, 13))))
    nv = [sum((K.convert(QQ.from_sympy(c)) * al ** i for i, c in enumerate(reversed(e.all_coeffs()))), K.zero) for e in n]
    print('  functional n(alpha) == 0:', all(v == K.zero for v in nv))
    # the space of stage-11 functionals at alpha cutting [5, 6]
    A = T.ann(T.W(H1, al) + T.U[H1 - 2], H1)
    print('  functionals killing W_alpha(6) + U_4: dimension', len(A))
    lead = n[pidx]
    lv = sum((K.convert(QQ.from_sympy(c)) * al ** i for i, c in enumerate(reversed(lead.all_coeffs()))), K.zero)
    print('  n[pidx](alpha) == 0 (the basis Bp of U_6 after stage 11 degenerates there):', lv == K.zero)
