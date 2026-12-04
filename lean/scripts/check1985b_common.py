"""Second independent checker for lean/notes/butcher1985_blueprint.md: shared helpers.

Reuses the word/moment engine check1985_engine.py (first checker): evaluate(op) = (n+8)! * b^T op c
under Cat n 8 10 (only words of length <= 6; longer words raise).

Abstract Y-values.  Instead of transcribing Butcher's u_j-formulas from Table 2.1, the values Y are
computed from the operators, using the equivalences (2.1)-(2.5) (checked by the first checker,
check1985_table.log):
    B^T   ~ b^T (P A^2 + Q A)                      (B-cases A-F)
    Bbar^T~ b^T (A^3 + Pb A^2 + Qb A)              (B-bar)
    Btil^T~ b^T (Pt A + Qt)                        (B-tilde)
    D     ~ (R A + S) c                            (D-cases a-c)
    Dbar  ~ (A^2 + Rb A + Sb) c                    (D-bar)
These are re-verified here against the concrete case operators for the words that are used
(function `verify_equivalences`).
"""
import sympy as sp
from check1985_engine import n, mul, add, scal, A, Cm, Cs, sC, Apow, ONE, evaluate, maxlen

ex = sp.expand
fac = sp.factor

P, Q, R, S = sp.symbols('P Q R S')
Pb, Qb, Rb, Sb, Pt, Qt = sp.symbols('Pb Qb Rb Sb Pt Qt')
c2, c4, c5, c6, c7, c8, c9, c10 = sp.symbols('c2 c4 c5 c6 c7 c8 c9 c10')
al, be, ga, de, mu, nu, th1, th2, ph1, ph2 = sp.symbols('alpha beta gamma delta mu nu theta1 theta2 phi1 phi2')

# abstract left / right factors
LB = add(scal(P, Apow(2)), scal(Q, A))
Lb_ = ONE
LBbar = add(Apow(3), scal(Pb, Apow(2)), scal(Qb, A))
LBtil = add(scal(Pt, A), {'': Qt})
RD = add(scal(R, A), {'': S})
RDbar = add(Apow(2), scal(Rb, A), {'': Sb})
Rc = ONE


def Yabs(L, Z, Rt):
    """(n+8)! * value of (left)^T Z (right) c by the abstract equivalences."""
    return evaluate(mul(L, Z, Rt))


# concrete B-cases: (operator L with B^T = b^T L, P, Q)
def Bcases():
    return {
        'A': (add(scal(al, Apow(2)), scal(-be, mul(sC(c10), A))), al - (n + 1) * be, be * (1 - c10)),
        'B': (mul(A, sC(c8)), n + 2, -(1 - c8)),
        'C': (add(scal(ga, mul(sC(1), A)), scal(-de, mul(sC(1), sC(c9)))), (n + 1) * (ga - (n + 2) * de), (n + 1) * de * (1 - c9)),
        'D': (mul(sC(1), A), n + 1, sp.Integer(0)),
        'E': (add(scal(n + 2, mul(sC(1), A)), scal(-1, mul(sC(1), sC(c9)))), sp.Integer(0), (n + 1) * (1 - c9)),
        'F': (add(scal(n + 1, Apow(2)), scal(-1, mul(sC(c10), A))), sp.Integer(0), 1 - c10),
    }


# concrete D-cases: (operator, R, S); D = op c
def Dcases():
    return {
        'a': (add(scal(mu, A), scal(-nu, Cs(c2))), mu - 2 * nu, nu * c2),
        'b': (A, sp.Integer(1), sp.Integer(0)),
        'c': (add(scal(2, A), scal(-1, Cs(c2))), sp.Integer(0), c2),
    }


def Bbar_op():
    k = 1 / ((n + 1) * (n + 2) * (n + 3))
    return scal(k, mul(sC(1), sC(1 - th1), sC(1 - th2))), -(th1 + th2) / (n + 3), th1 * th2 / ((n + 2) * (n + 3))


def Btil_op():
    # Btil^T = ((n+1) b^T A - b^T (c10 - C)) (c8 - C)
    return mul(add(scal(n + 1, A), scal(-1, sC(c10))), sC(c8)), (n + 1) * (1 - c10), -(1 - c8) * (1 - c10)


def Dbar_op():
    return scal(sp.Rational(1, 6), mul(Cs(ph1), Cs(ph2))), -(ph1 + ph2) / 3, ph1 * ph2 / 6


def same(e1, e2):
    return sp.simplify(sp.together(ex(e1) - ex(e2))) == 0


def _try(f):
    try:
        return f()
    except ValueError:
        return None


def verify_equivalences(Zlist):
    """Check concrete == abstract value for every left kind (B-cases A-F, b, Bbar, Btil) and right kind
    (D-cases a-c, c, Dbar) and every middle word Z, where the concrete words lie in Cat n 8 10.
    Returns (all_ok, number of checked pairs, number skipped because a concrete word is too long)."""
    ok, cnt, skip = True, 0, 0
    lefts = [(L, LB, {P: P0, Q: Q0}) for (L, P0, Q0) in Bcases().values()]
    Lb, Pb0, Qb0 = Bbar_op(); Lt, Pt0, Qt0 = Btil_op()
    lefts += [(ONE, ONE, {}), (Lb, LBbar, {Pb: Pb0, Qb: Qb0}), (Lt, LBtil, {Pt: Pt0, Qt: Qt0})]
    Db, Rb0, Sb0 = Dbar_op()
    rights = [(Dop, RD, {R: R0, S: S0}) for (Dop, R0, S0) in Dcases().values()]
    rights += [(ONE, ONE, {}), (Db, RDbar, {Rb: Rb0, Sb: Sb0})]
    for Z in Zlist:
        for (Lc, La, sl) in lefts:
            for (Rc_, Ra, sr) in rights:
                conc = _try(lambda: evaluate(mul(Lc, Z, Rc_)))
                if conc is None:
                    skip += 1
                    continue
                abst = Yabs(La, Z, Ra).subs({**sl, **sr})
                cnt += 1
                if not same(conc, abst):
                    ok = False
                    print('MISMATCH', Z, sl, sr)
    return ok, cnt, skip


# Table 2.1 (corrected readings, see blueprint section 3): m -> (left kind, middle Z, right kind)
def ROWS():
    B, b, Bb, Bt = 'B', 'b', 'Bbar', 'Btil'
    D, c, Db = 'D', 'c', 'Dbar'
    return {
        1: (B, Apow(3), D), 2: (B, mul(A, Cs(c6), Cs(c4)), D), 3: (B, mul(Apow(2), Cs(c4)), D),
        4: (B, mul(A, Cs(c6), A), D), 5: (B, mul(Cs(c7), A, Cs(c4)), D), 6: (B, mul(Cs(c7), Apow(2)), D),
        7: (B, mul(Cs(c7), Cs(c5), A), D), 8: (B, mul(A, Cs(c5), A), D), 9: (b, mul(Apow(3), Cs(c6), Cs(c4)), D),
        10: (B, mul(Cs(c6), Cs(c4)), D), 11: (B, mul(Cs(c6), Cs(c4), Apow(2)), c), 12: (B, mul(Cs(c6), Apow(3)), c),
        13: (b, mul(Apow(3), Cs(c6), A), D), 14: (B, mul(A, Cs(c6), Cs(c5)), D), 15: (B, mul(A, Cs(c5)), D),
        16: (B, mul(Cs(c5), A), D), 17: (B, mul(A, Cs(c4), Apow(2)), c), 18: (b, mul(Apow(4), Cs(c4)), D),
        19: (B, mul(Cs(c6), Cs(c4), A), D), 20: (Bt, Apow(3), D), 21: (Bt, mul(A, Cs(c5), A), D),
        22: (Bb, Apow(2), D), 23: (Bb, mul(A, Cs(c4)), D), 24: (B, Apow(2), Db), 25: (B, mul(Cs(c7), A), Db),
        26: (Bb, mul(Cs(c5), A), D), 27: (B, mul(A, Cs(c6)), Db), 28: (Bb, A, Db),
    }


_LK = {'B': LB, 'b': ONE, 'Bbar': LBbar, 'Btil': LBtil}
_RK = {'D': RD, 'c': ONE, 'Dbar': RDbar}


def Ytable():
    return {m: Yabs(_LK[l], Z, _RK[r]) for m, (l, Z, r) in ROWS().items()}
