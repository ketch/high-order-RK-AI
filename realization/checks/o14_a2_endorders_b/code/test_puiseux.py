"""Positive controls for the own Newton-Puiseux code and the valuation determinant.

1. A synthetic polynomial with known branches:
   P = (Y-1-w)(Y-1-2w) ((Y-2)^2 - w^3) ((Y-3)^4 - 5w) ((Y+1)^3 - w^2 (Y+1) - 7 w^3) (2Y - 7)
   expected at w = 0: Y=1: two rational e=1 branches; Y=2: e=2 (two rational branches c = +-1 for a fixed
   tau, one place); Y=3: one e=4 branch over Q(5^(1/4)); Y=-1: cubic edge c^3 - c - 7 (slope 1, d=3);
   Y = 7/2 simple.  Total 12 sheets.  Also the norm-order identity sum (d/e) ord_tau(Y - 2) over the Y=2
   sheets = 3 = ord_w of (Y-2)^2 - w^3 at Y=2.
2. det_valuation on matrices with known determinant orders, exact and precision-limited.
"""
import flint
from kseries import Field, S, INF, QP, Q, det_valuation
import puiseux as PU

ZP = flint.fmpz_poly
W = ZP([0, 1])


def polyY(coeffs):  # list over Y-power of fmpz_poly in w
    return coeffs


def mul(a, b):
    out = [ZP(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


f1 = [-(1 + W), ZP(1)]
f2 = [-(1 + 2 * W), ZP(1)]
f3 = [ZP(4) - W**3, ZP(-4), ZP(1)]                                  # (Y-2)^2 - w^3
f4 = [ZP(81) - 5 * W, ZP(-108), ZP(54), ZP(-12), ZP(1)]              # (Y-3)^4 - 5w
# (Y+1)^3 - w^2 (Y+1) - 7 w^3 = Y^3 + 3Y^2 + (3 - w^2) Y + 1 - w^2 - 7w^3
f5 = [1 - W**2 - 7 * W**3, 3 - W**2, ZP(3), ZP(1)]
f6 = [ZP(-7), ZP(2)]
P = f1
for fx in (f2, f3, f4, f5, f6):
    P = mul(P, fx)
brs, tot = PU.puiseux_at(P, 0, 30, 'synthetic')
print('total sheets', tot, '(expected 12)')
for b in brs:
    Y = PU.assemble_Y(b)
    # check P(w(tau), Y(tau)) = 0 to precision
    K = b['K']
    acc = None
    for k in range(len(P) - 1, -1, -1):
        cs = [Q(int(x)) for x in P[k].coeffs()]
        nc = [Q(0)] * (b['E'] * max(len(cs) - 1, 0) + 1)
        for j, x in enumerate(cs):
            nc[b['E'] * j] = x
        ck = S(K, [QP(nc)] + [QP(0)] * (K.d - 1))
        acc = ck if acc is None else (acc * Y).trunc(Y.N) + ck
    print(b['hist'], 'E', b['E'], 'd', K.d, 'P on sheet zero to precision', acc.trunc(Y.N).is_zero(), 'N', Y.N)
    if b['hist'][0][1] == '2':
        y2 = Y - S.const(K, [Q(2)] + [Q(0)] * (K.d - 1))
        print('    ord_tau(Y-2) =', y2.val(), ' weight d/e =', K.d, '/', b['E'])

# determinant controls
K = Field(QP([0, 1]))
T = lambda k, c=1, N=20: S(K, [QP([0] * k + [c])], N)
one = T(0)
# [[t^2, 1],[t^3, t]]  det = t^3 - t^3 = 0 exactly -> lower bound only
m1 = [[T(2), one], [T(3), T(1)]]
print('det [[t^2,1],[t^3,t]] (exactly 0):', det_valuation(m1)[1:])
# [[t^2, 1+t],[t^3, t]] det = t^3 - t^3 - t^4 = -t^4
m2 = [[T(2), one + T(1)], [T(3), T(1)]]
d2 = det_valuation(m2)
print('det [[t^2,1+t],[t^3,t]] = -t^4:', d2[0].val(), d2[2])
# same but entries known only mod t^3: det not determinable beyond; must not overstate
m3 = [[T(2, 1, 3), (one + T(1)).trunc(3)], [S.zero(K, 3), T(1, 1, 3)]]
d3 = det_valuation(m3)
print('precision-limited: result', (d3[0].val(), d3[0].N, d3[2]) if d3[0] is not None else d3[1:])
