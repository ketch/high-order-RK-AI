"""Check Table 2.1 of Butcher (1985), moment layer:  W_m = Y_m  as a consequence of (1.3) only.

For every row m, every admissible left vector (B in cases A-F, Bbar, Btilde, or b) and every right
vector (D in cases a-c, Dbar, or c), expand W_m = b^T L M R c into words, evaluate each word with
(1.3), and compare with Butcher's Y_m (transcribed from p. 527) after substituting the case's
P, Q, R, S.  Also records the maximal word length (<= 6 means only conditions (1.3) are used).

Also checks the "generalized order conditions" (2.1)-(2.5) for all middle words of the stated length.

Run:  python3 butcher1985_table.py  (a few seconds).
"""
import itertools
import sympy as sp
from butcher1985_engine import (Op, I, A, C, prod, shift, evaluate, ifac, u, ubar, util, n,
                                BCASES, BBAR, BTIL, DCASES, DBAR, c4, c5, c6, c7, is_zero,
                                butcher_rhs)

# ------------------------------------------------------------------ rows of Table 2.1
# (left, middle, right, Y) ; left in {'B','b','Bbar','Btil'}, right in {'D','c','Dbar'}
# Y is a function of a context dict: U(k) for the left vector's u-sequence, R, S, Rb, Sb.
f = ifac


ROWS = {
    1: ('B', A * A * A, 'D', lambda U, R, S, Rb, Sb: U(0) * R + U(1) * S),
    2: ('B', A * shift(c6) * shift(c4), 'D', lambda U, R, S, Rb, Sb:
        (12 * U(0) * R + 6 * U(1) * S) - (c4 + c6) * (3 * U(1) * R + 2 * U(2) * S)
        + c4 * c6 * (U(2) * R + U(3) * S)),
    3: ('B', A * A * shift(c4), 'D', lambda U, R, S, Rb, Sb:
        (3 * U(0) * R + 2 * U(1) * S) - c4 * (U(1) * R + U(2) * S)),
    4: ('B', A * shift(c6) * A, 'D', lambda U, R, S, Rb, Sb:
        (4 * U(0) * R + 3 * U(1) * S) - c6 * (U(1) * R + U(2) * S)),
    5: ('B', shift(c7) * A * shift(c4), 'D', lambda U, R, S, Rb, Sb:
        (15 * U(0) * R + 8 * U(1) * S) - c4 * (4 * U(1) * R + 3 * U(2) * S)
        - c7 * (3 * U(1) * R + 2 * U(2) * S) + c4 * c7 * (U(2) * R + U(3) * S)),
    6: ('B', shift(c7) * A * A, 'D', lambda U, R, S, Rb, Sb:
        (5 * U(0) * R + 4 * U(1) * S) - c7 * (U(1) * R + U(2) * S)),
    7: ('B', shift(c7) * shift(c5) * A, 'D', lambda U, R, S, Rb, Sb:
        (20 * U(0) * R + 12 * U(1) * S) - (c5 + c7) * (4 * U(1) * R + 3 * U(2) * S)
        + c5 * c7 * (U(2) * R + U(3) * S)),
    8: ('B', A * shift(c5) * A, 'D', lambda U, R, S, Rb, Sb:
        (4 * U(0) * R + 3 * U(1) * S) - c5 * (U(1) * R + U(2) * S)),
    9: ('b', A * A * A * shift(c6) * shift(c4), 'D', lambda U, R, S, Rb, Sb:
        (12 * R * f(8) + 6 * S * f(7)) - (c4 + c6) * (3 * R * f(7) + 2 * S * f(6))
        + c4 * c6 * (R * f(6) + S * f(5))),
    10: ('B', shift(c6) * shift(c4), 'D', lambda U, R, S, Rb, Sb:
         (12 * U(1) * R + 6 * U(2) * S) - (c4 + c6) * (3 * U(2) * R + 2 * U(3) * S)
         + c4 * c6 * (U(3) * R + U(4) * S)),
    11: ('B', shift(c6) * shift(c4) * A * A, 'c', lambda U, R, S, Rb, Sb:
         20 * U(0) - (c4 + c6) * 4 * U(1) + c4 * c6 * U(2)),
    12: ('B', shift(c6) * A * A * A, 'c', lambda U, R, S, Rb, Sb: 5 * U(0) - c6 * U(1)),
    13: ('b', A * A * A * shift(c6) * A, 'D', lambda U, R, S, Rb, Sb:
         (4 * R * f(8) + 3 * S * f(7)) - c6 * (R * f(7) + S * f(6))),
    14: ('B', A * shift(c6) * shift(c5), 'D', lambda U, R, S, Rb, Sb:
         (12 * U(0) * R + 6 * U(1) * S) - (c5 + c6) * (3 * U(1) * R + 2 * U(2) * S)
         + c5 * c6 * (U(2) * R + U(3) * S)),
    15: ('B', A * shift(c5), 'D', lambda U, R, S, Rb, Sb:
         (3 * U(1) * R + 2 * U(2) * S) - c5 * (U(2) * R + U(3) * S)),
    16: ('B', shift(c5) * A, 'D', lambda U, R, S, Rb, Sb:
         (4 * U(1) * R + 3 * U(2) * S) - c5 * (U(2) * R + U(3) * S)),
    17: ('B', A * shift(c4) * A * A, 'c', lambda U, R, S, Rb, Sb: 4 * U(0) - c4 * U(1)),
    18: ('b', A * A * A * A * shift(c4), 'D', lambda U, R, S, Rb, Sb:
         (3 * R * f(8) + 2 * S * f(7)) - c4 * (R * f(7) + S * f(6))),
    19: ('B', shift(c6) * shift(c4) * A, 'D', lambda U, R, S, Rb, Sb:
         (20 * U(0) * R + 12 * U(1) * S) - (c4 + c6) * (4 * U(1) * R + 3 * U(2) * S)
         + c4 * c6 * (U(2) * R + U(3) * S)),
    20: ('Btil', A * A * A, 'D', lambda U, R, S, Rb, Sb: U(0) * R + U(1) * S),
    21: ('Btil', A * shift(c5) * A, 'D', lambda U, R, S, Rb, Sb:
         (4 * U(0) * R + 3 * U(1) * S) - c5 * (U(1) * R + U(2) * S)),
    22: ('Bbar', A * A, 'D', lambda U, R, S, Rb, Sb: U(0) * R + U(1) * S),
    23: ('Bbar', A * shift(c4), 'D', lambda U, R, S, Rb, Sb:
         (3 * U(0) * R + 2 * U(1) * S) - c4 * (U(1) * R + U(2) * S)),
    24: ('B', A * A, 'Dbar', lambda U, R, S, Rb, Sb: U(0) + U(1) * Rb + U(2) * Sb),
    25: ('B', shift(c7) * A, 'Dbar', lambda U, R, S, Rb, Sb:
         (5 * U(0) + 4 * U(1) * Rb + 3 * U(2) * Sb) - c7 * (U(1) + U(2) * Rb + U(3) * Sb)),
    26: ('Bbar', shift(c5) * A, 'D', lambda U, R, S, Rb, Sb:
         (4 * U(0) * R + 3 * U(1) * S) - c5 * (U(1) * R + U(2) * S)),
    27: ('B', A * shift(c6), 'Dbar', lambda U, R, S, Rb, Sb:
         (4 * U(0) + 3 * U(1) * Rb + 2 * U(2) * Sb) - c6 * (U(1) + U(2) * Rb + U(3) * Sb)),
    28: ('Bbar', A, 'Dbar', lambda U, R, S, Rb, Sb: U(0) + U(1) * Rb + U(2) * Sb),
}

# Printed W column differs from the rows above in three places (see blueprint):
#  row 13 printed with B (we use b), row 16 printed with b (we use B), row 18 printed without a_jk,
#  rows 20, 21 printed with Bbar / B-decoration (we use Btilde, as the Y column uses u-tilde).
# The script also tests the printed alternatives and reports that they fail.
ALTERNATIVES = {
    13: ('B', A * A * A * shift(c6) * A, 'D'),
    16: ('b', shift(c5) * A, 'D'),
    18: ('b', A * A * A * shift(c4), 'D'),
    20: ('Bbar', A * A * A, 'D'),
    21: ('Bbar', A * shift(c5) * A, 'D'),
}


def lefts(kind):
    if kind == 'b':
        yield 'b', I, (lambda k: None)
    elif kind == 'B':
        for name, d in BCASES.items():
            P, Q = d['P'], d['Q']
            yield name, d['op'], (lambda k, P=P, Q=Q: u(k, P, Q))
    elif kind == 'Bbar':
        P, Q = BBAR['P'], BBAR['Q']
        yield 'Bbar', BBAR['op'], (lambda k: ubar(k, P, Q))
    elif kind == 'Btil':
        P, Q = BTIL['P'], BTIL['Q']
        yield 'Btil', BTIL['op'], (lambda k: util(k, P, Q))


def rights(kind):
    if kind == 'c':
        yield 'c', I, None, None
    elif kind == 'D':
        for name, d in DCASES.items():
            yield name, d['op'], d['R'], d['S']
    elif kind == 'Dbar':
        yield 'Dbar', DBAR['op'], DBAR['R'], DBAR['S']


def check_row(m, left, mid, right, Y, verbose=True):
    ok_all = True
    maxlen = 0
    for lname, lop, U in lefts(left):
        for rname, rop, R, S in rights(right):
            op = lop * mid * rop
            maxlen = max(maxlen, op.maxlen())
            W, lengths = evaluate(op)
            if right == 'Dbar':
                Yv = Y(U, None, None, R, S)
            else:
                Yv = Y(U, R, S, None, None)
            ok = is_zero(W - Yv)
            ok_all &= ok
            if verbose and not ok:
                print(f'   row {m}: FAIL for left {lname}, right {rname}')
    return ok_all, maxlen


def main():
    print('Table 2.1, moment layer W_m = Y_m from (1.3) (symbolic n, all case combinations)')
    summary = {}
    for m, (left, mid, right, Y) in ROWS.items():
        ok, L = check_row(m, left, mid, right, Y)
        combos = len(list(lefts(left))) * len(list(rights(right)))
        summary[m] = (ok, L)
        print(f'row {m:2d}: left={left:4s} right={right:4s} combos={combos:2d} '
              f'max word length={L}  W=Y: {"OK" if ok else "FAIL"}')
    print()
    print('Printed alternatives (expected to FAIL or to exceed (1.3)):')
    for m, (left, mid, right) in ALTERNATIVES.items():
        Y = ROWS[m][3]
        try:
            ok, L = check_row(m, left, mid, right, Y, verbose=False)
            print(f'row {m:2d} printed form: left={left}: W=Y {"OK" if ok else "FAILS"}; max length {L}')
        except TypeError:
            print(f'row {m:2d} printed form: left={left}: Y_{m} is written with u_k, which is undefined for b')
        except Exception as e:  # TooLong
            print(f'row {m:2d} printed form: left={left}: needs a word of length > 6 ({e})')
    print()
    # ---------------------------------------------------------- (2.1)-(2.5)
    print('Generalized conditions (2.1)-(2.5) for all middle words of the stated length:')
    g = lambda *ops: evaluate(prod(*ops))[0]

    def words(maxl):
        for L in range(0, maxl + 1):
            for w in itertools.product('AC', repeat=L):
                yield Op.word(*w) if L else I

    # (2.1) B^T Z D = [P Q][[g11,g12],[g21,g22]][R;S], m<=5 -> |Z|<=3
    ok = True
    for name, d in BCASES.items():
        for dn, dd in DCASES.items():
            for Z in words(3):
                lhs = evaluate(d['op'] * Z * dd['op'])[0]
                g11, g12 = g(A * A, Z, A), g(A * A, Z)
                g21, g22 = g(A, Z, A), g(A, Z)
                rhs = d['P'] * (g11 * dd['R'] + g12 * dd['S']) + d['Q'] * (g21 * dd['R'] + g22 * dd['S'])
                ok &= is_zero(lhs - rhs)
    print('(2.1) B, D, |Z|<=3, cases A-F x a-c:', 'OK' if ok else 'FAIL')
    # (2.2) Bbar with D, m<=4 -> |Z|<=2
    ok = True
    for dn, dd in DCASES.items():
        for Z in words(2):
            lhs = evaluate(BBAR['op'] * Z * dd['op'])[0]
            row = lambda k: (g(prod(*([A] * k)), Z, A), g(prod(*([A] * k)), Z))
            (g01, g02), (g11, g12), (g21, g22) = row(3), row(2), row(1)
            rhs = (g01 * dd['R'] + g02 * dd['S']) + BBAR['P'] * (g11 * dd['R'] + g12 * dd['S']) \
                + BBAR['Q'] * (g21 * dd['R'] + g22 * dd['S'])
            ok &= is_zero(lhs - rhs)
    print('(2.2) Bbar, D, |Z|<=2:', 'OK' if ok else 'FAIL')
    # (2.3) B with Dbar, m<=4
    ok = True
    for name, d in BCASES.items():
        for Z in words(2):
            lhs = evaluate(d['op'] * Z * DBAR['op'])[0]
            col = lambda k: (g(A * A, Z, prod(*([A] * k))), g(A, Z, prod(*([A] * k))))
            (g10, g20), (g11, g21), (g12, g22) = col(2), col(1), col(0)
            rhs = d['P'] * (g10 + g11 * DBAR['R'] + g12 * DBAR['S']) + d['Q'] * (g20 + g21 * DBAR['R'] + g22 * DBAR['S'])
            ok &= is_zero(lhs - rhs)
    print('(2.3) B, Dbar, |Z|<=2:', 'OK' if ok else 'FAIL')
    # (2.4) Bbar with Dbar, m<=3
    ok = True
    for Z in words(1):
        lhs = evaluate(BBAR['op'] * Z * DBAR['op'])[0]
        tot = 0
        for lk, lc in ((3, 1), (2, BBAR['P']), (1, BBAR['Q'])):
            for rk, rc in ((2, 1), (1, DBAR['R']), (0, DBAR['S'])):
                tot += lc * rc * g(prod(*([A] * lk)), Z, prod(*([A] * rk)))
        ok &= is_zero(lhs - tot)
    print('(2.4) Bbar, Dbar, |Z|<=1:', 'OK' if ok else 'FAIL')
    # (2.5) Btilde with D, m<=5: test the printed form (A^3, A^2 rows) and the A^1, A^0 form
    ok_printed, ok_shift = True, True
    for dn, dd in DCASES.items():
        for Z in words(3):
            lhs = evaluate(BTIL['op'] * Z * dd['op'])[0]
            def gg(k, extra):
                return evaluate(prod(*([A] * k)) * Z * extra, strict=False)[0] if True else 0
            # values as formulas (may exceed length 6; the formula value is used)
            def formula(k, extra):
                op = prod(*([A] * k)) * Z * extra
                (w, cf), = op.d.items()
                return butcher_rhs(w)
            pr = BTIL['P'] * (formula(3, A) * dd['R'] + formula(3, I) * dd['S']) \
                + BTIL['Q'] * (formula(2, A) * dd['R'] + formula(2, I) * dd['S'])
            sh = BTIL['P'] * (formula(1, A) * dd['R'] + formula(1, I) * dd['S']) \
                + BTIL['Q'] * (formula(0, A) * dd['R'] + formula(0, I) * dd['S'])
            ok_printed &= is_zero(lhs - pr)
            ok_shift &= is_zero(lhs - sh)
    print('(2.5) Btilde, D, |Z|<=3, printed rows g0*, g1* (b^T A^3.., b^T A^2..):',
          'OK' if ok_printed else 'FAILS')
    print('(2.5) Btilde, D, |Z|<=3, rows b^T A Z.., b^T Z.. :', 'OK' if ok_shift else 'FAIL')


if __name__ == '__main__':
    main()
