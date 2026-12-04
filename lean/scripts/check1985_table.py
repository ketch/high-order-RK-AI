"""Independent check of the dictionary and of Table 2.1 (moment layer) for the blueprint
lean/notes/butcher1985_blueprint.md.  Y_m are transcribed from the printed table (p. 527) by the
checker; W_m from p. 526 (with the variants noted)."""
import itertools, sys
import sympy as sp
from check1985_engine import *

# 1. dictionary
cnt = 0
for L in range(0, 7):
    for w in itertools.product('AC', repeat=L):
        w = ''.join(w)
        assert sp.expand(mom(w) - butcher_rhs(w)) == 0, w
        cnt += 1
print('dictionary: Lean lam*catMom == Butcher (1.3) rhs for', cnt, 'words (lengths 0..6)')

# 2. case definitions with free scalars
al, be, ga, de, mu, nu = sp.symbols('alpha beta gamma delta mu nu')
c2, c4, c5, c6, c7, c8, c9, c10 = sp.symbols('c2 c4 c5 c6 c7 c8 c9 c10')
th1, th2, ph1, ph2 = sp.symbols('theta1 theta2 phi1 phi2')
Bcases = {
    'A': (add(scal(al, Apow(2)), scal(-be, mul(sC(c10), A))), al - (n + 1) * be, be * (1 - c10)),
    'B': (mul(A, sC(c8)), n + 2, -(1 - c8)),
    'C': (add(scal(ga, mul(sC(1), A)), scal(-de, mul(sC(1), sC(c9)))),
          (n + 1) * (ga - (n + 2) * de), (n + 1) * de * (1 - c9)),
    'D': (mul(sC(1), A), n + 1, sp.Integer(0)),
    'E': (add(scal(n + 2, mul(sC(1), A)), scal(-1, mul(sC(1), sC(c9)))), sp.Integer(0), (n + 1) * (1 - c9)),
    'F': (add(scal(n + 1, Apow(2)), scal(-1, mul(sC(c10), A))), sp.Integer(0), 1 - c10),
}
Dcases = {
    'a': (add(scal(mu, A), scal(-nu, Cs(c2))), mu - 2 * nu, nu * c2),
    'b': (A, sp.Integer(1), sp.Integer(0)),
    'c': (add(scal(2, A), scal(-1, Cs(c2))), sp.Integer(0), c2),
}
Bbar = (scal(1 / ((n + 1) * (n + 2) * (n + 3)), mul(sC(1), sC(1 - th1), sC(1 - th2))),
        -(th1 + th2) / (n + 3), th1 * th2 / ((n + 2) * (n + 3)))
Btil = (mul(add(scal(n + 1, A), scal(-1, sC(c10))), sC(c8)), (n + 1) * (1 - c10), -(1 - c8) * (1 - c10))
Dbar = (scal(sp.Rational(1, 6), mul(Cs(ph1), Cs(ph2))), -(ph1 + ph2) / 3, ph1 * ph2 / 6)
bplain = (ONE, None, None)
cvec = (ONE, None, None)   # right vector c itself


def fr(j):
    return fac_ratio(j)


def U(P, Q):  # (n+8)! u_j
    return lambda j: P * fr(8 - j) + Q * fr(7 - j)


def Ubar(P, Q):
    return lambda j: fr(8 - j) + P * fr(7 - j) + Q * fr(6 - j)


def Fct(j):  # (n+8)!/(j+n)!
    return fr(j)


# rows: (left kind, middle op, right kind, Y builder)
#   left kind: 'B','b','Bt','Bb'; right kind: 'D','c','Db'
def rows():
    R_ = []
    M = mul
    R_.append((1, 'B', Apow(3), 'D', lambda u, R, S: u(0) * R + u(1) * S))
    R_.append((2, 'B', M(A, Cs(c6), Cs(c4)), 'D', lambda u, R, S: (12 * u(0) * R + 6 * u(1) * S) - (c4 + c6) * (3 * u(1) * R + 2 * u(2) * S) + c4 * c6 * (u(2) * R + u(3) * S)))
    R_.append((3, 'B', M(A, A, Cs(c4)), 'D', lambda u, R, S: (3 * u(0) * R + 2 * u(1) * S) - c4 * (u(1) * R + u(2) * S)))
    R_.append((4, 'B', M(A, Cs(c6), A), 'D', lambda u, R, S: (4 * u(0) * R + 3 * u(1) * S) - c6 * (u(1) * R + u(2) * S)))
    R_.append((5, 'B', M(Cs(c7), A, Cs(c4)), 'D', lambda u, R, S: (15 * u(0) * R + 8 * u(1) * S) - c4 * (4 * u(1) * R + 3 * u(2) * S) - c7 * (3 * u(1) * R + 2 * u(2) * S) + c4 * c7 * (u(2) * R + u(3) * S)))
    R_.append((6, 'B', M(Cs(c7), A, A), 'D', lambda u, R, S: (5 * u(0) * R + 4 * u(1) * S) - c7 * (u(1) * R + u(2) * S)))
    R_.append((7, 'B', M(Cs(c7), Cs(c5), A), 'D', lambda u, R, S: (20 * u(0) * R + 12 * u(1) * S) - (c5 + c7) * (4 * u(1) * R + 3 * u(2) * S) + c5 * c7 * (u(2) * R + u(3) * S)))
    R_.append((8, 'B', M(A, Cs(c5), A), 'D', lambda u, R, S: (4 * u(0) * R + 3 * u(1) * S) - c5 * (u(1) * R + u(2) * S)))
    R_.append((9, 'b', M(A, A, A, Cs(c6), Cs(c4)), 'D', lambda u, R, S: (12 * R * Fct(8) + 6 * S * Fct(7)) - (c4 + c6) * (3 * R * Fct(7) + 2 * S * Fct(6)) + c4 * c6 * (R * Fct(6) + S * Fct(5))))
    R_.append((10, 'B', M(Cs(c6), Cs(c4)), 'D', lambda u, R, S: (12 * u(1) * R + 6 * u(2) * S) - (c4 + c6) * (3 * u(2) * R + 2 * u(3) * S) + c4 * c6 * (u(3) * R + u(4) * S)))
    R_.append((11, 'B', M(Cs(c6), Cs(c4), A, A), 'c', lambda u, R, S: 20 * u(0) - (c4 + c6) * 4 * u(1) + c4 * c6 * u(2)))
    R_.append((12, 'B', M(Cs(c6), A, A, A), 'c', lambda u, R, S: 5 * u(0) - c6 * u(1)))
    R_.append((13, 'b', M(A, A, A, Cs(c6), A), 'D', lambda u, R, S: (4 * R * Fct(8) + 3 * S * Fct(7)) - c6 * (R * Fct(7) + S * Fct(6))))
    R_.append((14, 'B', M(A, Cs(c6), Cs(c5)), 'D', lambda u, R, S: (12 * u(0) * R + 6 * u(1) * S) - (c5 + c6) * (3 * u(1) * R + 2 * u(2) * S) + c5 * c6 * (u(2) * R + u(3) * S)))
    R_.append((15, 'B', M(A, Cs(c5)), 'D', lambda u, R, S: (3 * u(1) * R + 2 * u(2) * S) - c5 * (u(2) * R + u(3) * S)))
    R_.append((16, 'B', M(Cs(c5), A), 'D', lambda u, R, S: (4 * u(1) * R + 3 * u(2) * S) - c5 * (u(2) * R + u(3) * S)))
    R_.append((17, 'B', M(A, Cs(c4), A, A), 'c', lambda u, R, S: 4 * u(0) - c4 * u(1)))
    R_.append((18, 'b', M(A, A, A, A, Cs(c4)), 'D', lambda u, R, S: (3 * R * Fct(8) + 2 * S * Fct(7)) - c4 * (R * Fct(7) + S * Fct(6))))
    R_.append((19, 'B', M(Cs(c6), Cs(c4), A), 'D', lambda u, R, S: (20 * u(0) * R + 12 * u(1) * S) - (c4 + c6) * (4 * u(1) * R + 3 * u(2) * S) + c4 * c6 * (u(2) * R + u(3) * S)))
    R_.append((20, 'Bt', Apow(3), 'D', lambda u, R, S: u(0) * R + u(1) * S))
    R_.append((21, 'Bt', M(A, Cs(c5), A), 'D', lambda u, R, S: (4 * u(0) * R + 3 * u(1) * S) - c5 * (u(1) * R + u(2) * S)))
    R_.append((22, 'Bb', M(A, A), 'D', lambda u, R, S: u(0) * R + u(1) * S))
    R_.append((23, 'Bb', M(A, Cs(c4)), 'D', lambda u, R, S: (3 * u(0) * R + 2 * u(1) * S) - c4 * (u(1) * R + u(2) * S)))
    R_.append((24, 'B', M(A, A), 'Db', lambda u, R, S: u(0) + u(1) * R + u(2) * S))
    R_.append((25, 'B', M(Cs(c7), A), 'Db', lambda u, R, S: (5 * u(0) + 4 * u(1) * R + 3 * u(2) * S) - c7 * (u(1) + u(2) * R + u(3) * S)))
    R_.append((26, 'Bb', M(Cs(c5), A), 'D', lambda u, R, S: (4 * u(0) * R + 3 * u(1) * S) - c5 * (u(1) * R + u(2) * S)))
    R_.append((27, 'B', M(A, Cs(c6)), 'Db', lambda u, R, S: (4 * u(0) + 3 * u(1) * R + 2 * u(2) * S) - c6 * (u(1) + u(2) * R + u(3) * S)))
    R_.append((28, 'Bb', A, 'Db', lambda u, R, S: u(0) + u(1) * R + u(2) * S))
    return R_


def lefts(kind):
    if kind == 'B':
        return [(k, L, U(P, Q)) for k, (L, P, Q) in Bcases.items()]
    if kind == 'Bt':
        L, P, Q = Btil
        return [('Btil', L, lambda j: P * fr(7 - j) + Q * fr(6 - j))]  # u~_j (p. 525)
    if kind == 'Bb':
        L, P, Q = Bbar
        return [('Bbar', L, Ubar(P, Q))]
    if kind == 'b':
        return [('b', ONE, None)]


def rights(kind):
    if kind == 'D':
        return [(k, Rop, R, S) for k, (Rop, R, S) in Dcases.items()]
    if kind == 'Db':
        Rop, R, S = Dbar
        return [('Dbar', Rop, R, S)]
    if kind == 'c':
        return [('c', ONE, None, None)]


def check_row(m, lk, mid, rk, Yf, verbose=True):
    ok = True
    ml = 0
    for (ln, L, u) in lefts(lk):
        for (rn, Rop, R, S) in rights(rk):
            full = mul(L, mid, Rop)
            ml = max(ml, maxlen(full))
            W = evaluate(full)
            Y = Yf(u, R, S)
            d = sp.simplify(sp.together(W - sp.expand(Y)))
            if d != 0:
                ok = False
                if verbose:
                    print(f'  row {m} FAIL {ln}x{rn}: diff = {sp.factor(d)}')
    return ok, ml


if __name__ == '__main__':
    allok = True
    for (m, lk, mid, rk, Yf) in rows():
        ok, ml = check_row(m, lk, mid, rk, Yf)
        print(f'row {m:2d} ({lk:2s},{rk:2s}): {"OK" if ok else "FAIL"}  max word length {ml}')
        allok &= ok
    print('all rows:', allok)

    # printed variants
    print('\n--- printed variants ---')
    for label, lk, mid, rk, Yf in [
        ('13 printed with B', 'B', mul(Apow(3), Cs(c6), A), 'D', None),
        ('20 printed with Bbar', 'Bb', Apow(3), 'D', None)]:
        try:
            for (ln, L, u) in lefts(lk):
                for (rn, Rop, R, S) in rights(rk):
                    evaluate(mul(L, mid, Rop))
            print(label, ': evaluable (unexpected)')
        except ValueError as e:
            print(label, ': needs a word outside Cat n 8 10:', e)
    # row 16 printed with b: compare moment with printed Y16
    Y16 = rows()[15][4]
    for (rn, Rop, R, S) in rights('D'):
        W = evaluate(mul(sC(0), Cs(c5), A, Rop))  # placeholder, replaced below
    # b^T (C-c5) A D
    for (rn, Rop, R, S) in rights('D'):
        W = evaluate(mul(Cs(c5), A, Rop))
        print('row 16 with b, D-case', rn, ': W =', sp.factor(W), '(no P,Q: cannot equal Y16 in u_j for all B-cases)')
    # row 18 printed with three A's (a_ij a_kl a_lm read as A^3)
    Y18 = rows()[17][4]
    for (rn, Rop, R, S) in rights('D'):
        W = evaluate(mul(Apow(3), Cs(c4), Rop))
        d = sp.factor(W - Y18(None, R, S))
        print('row 18 with A^3, D-case', rn, ': W - Y18 =', d)
