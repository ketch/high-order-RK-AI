"""Designed positive control for the I circuit, and variants as negative controls.

Construct a moment vector with the structure used in interior/end_checks/README.md: nodes c, Y, X and a double
node G; H_j = a X^j + b Y^j + e c^j (j = 1..6), so the shifted Hankel kernel is (t-c)(t-Y)(t-X); S_1 free and
S_{j+1} = H_j + G S_j.  Impose the two linear conditions D(G) = c E(G), U(G) = c V(G) (from h = t(t-c/2)P_G).
Then F(G) = 0 and B(G) = E^3 P_G(c) = 0, so Res(F,B) = 0 while J4 and Res(D,E) are generically nonzero:
I = 0.  With a mis-transcribed circuit (variants U1, G2 of cuts.I_parts) Res(F,B) should be nonzero.
"""
import random
from fractions import Fraction as Fr
import flint
from cuts import I_parts, sylvester

Q = flint.fmpq


class RQ:
    @staticmethod
    def zero(): return Q(0)
    @staticmethod
    def one(): return Q(1)
    @staticmethod
    def sc(x, q): return x * Q(q.numerator, q.denominator)


def Svec(params, nodes):
    a, b, e, S1 = params
    c, Y, X, G = nodes
    H = {j: a * X**j + b * Y**j + e * c**j for j in range(1, 7)}
    S = {1: S1}
    for j in range(1, 7):
        S[j + 1] = H[j] + G * S[j]
    return S


def evalpoly(p, x):
    return sum((p[k] * x**k for k in range(len(p))), Q(0))


random.seed(3)
for trial in range(3):
    c, Y, X, G = [Q(random.randint(1, 30), random.randint(1, 7)) for _ in range(4)]
    nodes = (c, Y, X, G)
    # the two conditions are linear in (a, b, e, S1): build their matrix from unit vectors
    rows = []
    for k in range(4):
        par = [Q(0)] * 4
        par[k] = Q(1)
        S = Svec(par, nodes)
        # D - cE and U - cV at G, with P_G replaced by the fixed monic cubic (t-c)(t-Y)(t-X) (proportional)
        p = [-c * Y * X, c * Y + c * X + Y * X, -(c + Y + X), Q(1)]
        H = {j: S[j + 1] - G * S[j] for j in range(1, 7)}
        D = 2 * sum(p[j] * S[j + 4] / ((j + 3) * (j + 4)) for j in range(4))
        E = sum(p[j] * S[j + 3] / ((j + 2) * (j + 3)) for j in range(4))
        U = 2 * sum(p[j] * H[j + 3] / (j + 3) for j in range(4))
        V = sum(p[j] * H[j + 2] / (j + 2) for j in range(4))
        rows.append((D - c * E, U - c * V))
    Mt = flint.fmpq_mat([[rows[k][0] for k in range(4)], [rows[k][1] for k in range(4)]])
    # kernel: two free coordinates; set S1 = 1, e = 1 and solve for a, b
    A2 = flint.fmpq_mat([[Mt[0, 0], Mt[0, 1]], [Mt[1, 0], Mt[1, 1]]])
    rhs = flint.fmpq_mat([[-(Mt[0, 2] + Mt[0, 3])], [-(Mt[1, 2] + Mt[1, 3])]])
    sol = A2.solve(rhs)
    params = [sol[0, 0], sol[1, 0], Q(1), Q(1)]
    S = Svec(params, nodes)
    out = []
    for var in (None, 'U1', 'G2'):
        F, Bq, D, E, J4 = I_parts(S, RQ, variant=var)
        res = flint.fmpq_mat(sylvester(F, Bq, 7, 12, RQ)).det()
        rde = flint.fmpq_mat(sylvester(D, E, 3, 3, RQ)).det()
        out.append((var, res == 0, rde != 0, J4 != 0, evalpoly(F, G) == 0, evalpoly(Bq, G) == 0))
    print('trial', trial, 'nodes', [str(x) for x in nodes])
    for o in out:
        print('   circuit', o[0] or 'as transcribed', ': Res(F,B)=0', o[1], ' Res(D,E)!=0', o[2], ' J4!=0', o[3],
              ' F(G)=0', o[4], ' B(G)=0', o[5])
