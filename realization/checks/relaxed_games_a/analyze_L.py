"""Checker A: the L-condition of NOTES2 A1 step 4 (U_5 inside W_z(7) on the special curve), its factors and their roots.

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
for f, e in facs:
    fp = Poly(f, X, Z)
    if not (fp.degree(Z) == 1 and fp.degree(X) >= 1 and fp.as_expr() != X - Z):
        continue
    print('curve factor: bidegree (%d, %d)' % (fp.degree(X), fp.degree(Z)))
    c1 = fp.as_expr().coeff(Z, 1); c0 = fp.as_expr().subs(Z, 0)
    P0 = Poly(0, X)
    ee = [sum((n[a] * Poly(tos(cc), X) for a, cc in enumerate(S.coords(B6, w))), P0) for w in U5]
    fv = [ee[1] * Poly(tos(U5[0][m]), X) - ee[0] * Poly(tos(U5[1][m]), X) for m in range(k + 1)]
    c1p, c0p = Poly(c1, X), Poly(c0, X)
    from sympy import Rational
    Jrows = [[P0] + [b[i] * Poly(Rational(1, i + 1), X) for i in range(k)] for b in Bp]
    Trows = [[(c1p * (b[i - 1] if i else P0)) + c0p * b[i] for i in range(k + 1)] for b in Bp]
    rows8 = Jrows + Trows
    g = None
    for sub in itertools.combinations(range(len(rows8)), k - 1):
        Mg = Matrix([[r[m].as_expr() for m in range(1, k + 1)] for r in [rows8[i] for i in sub] + [fv]])
        dd = Poly(Mg.det(), X)
        if not dd.is_zero:
            g = dd if g is None else g.gcd(dd)
            if g.degree() <= 0:
                break
    print('L-condition gcd degree', g.degree())
    for ff, mult in factor_list(g.as_expr())[1]:
        fq = Poly(ff, X)
        if fq.degree() < 1:
            continue
        print(' factor of degree %d, multiplicity %d, roots %s' % (fq.degree(), mult, [r.evalf(8) for r in fq.all_roots()]))
        if fq.degree() == 1:
            K = QQ; al = QQ.from_sympy(-fq.all_coeffs()[1] / fq.all_coeffs()[0])
        else:
            K = AlgebraicField(QQ, CRootOf(fq.as_expr(), 0)); al = K.from_sympy(K.ext)
        ev = lambda pp: sum((K.convert(QQ.from_sympy(c)) * al ** i for i, c in enumerate(reversed(Poly(pp, X).all_coeffs()))), K.zero)
        T = XS(k, K)
        for (x, H, nu) in S.moves:
            T.apply(K.convert(x), H, [K.convert(c) for c in nu], check=False)
        A = T.ann(T.W(H1, al), H1)
        cutsU5 = [a for a in A if any(T.dot(r, a) != K.zero for r in T.U[H1 - 1])]
        print('   x11 = alpha: used node %s; c1(alpha) = 0: %s; slack at level 6: %d; dim of functionals killing W_alpha(6): %d;'
              ' some of them cut U_5: %s; n[pidx](alpha) = 0: %s; n(alpha) = 0: %s' % (
              al in T.used, ev(c1) == K.zero, T.slack(H1, al), len(A), bool(cutsU5), ev(n[pidx].as_expr()) == K.zero,
              all(ev(e.as_expr()) == K.zero for e in n)))
