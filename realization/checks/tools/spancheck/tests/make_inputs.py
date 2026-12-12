"""Write the test tableaux to tests/inputs/ and the list of cases to tests/inputs/cases.txt (file, P, field note).

Sources: textbook methods typed in here (forward Euler, midpoint, Kutta 3, RK4, 3/8 rule, Butcher's 6-stage order-5
method, backward Euler, trapezoid, Radau IIA(2), Lobatto IIIA(3), SDIRK2 with gamma = (3+sqrt 3)/6, Gauss 2 and 3);
degenerate variants of RK4 (duplicated stage, zero row, unused stage); the explicit midpoint-extrapolation tableaux of
check B (realization/checks/zhang_review_b/methods/midpoint_extrap/, copied, not edited); implicit-midpoint
extrapolation DIRKs (the construction of Zhang's replay.js, dirkMidpoint, rebuilt here over Q); random rational ERK and
DIRK tableaux; planted perturbations b + delta with delta orthogonal to u(t) for all trees of order <= q (so the first
failure is at order q+1 if delta.u(t) != 0 for some tree of order q+1); a ring Q[x]/((x^2-3)(x^2-2)) case.
Run from this folder: python3 make_inputs.py   (refuses to overwrite: delete inputs/ first)
"""
import os
import random
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from brute import all_trees, QField, NField  # noqa: E402
from tabio import read_tableau, write_nf, fmt_q  # noqa: E402

OUT = os.path.join(HERE, 'inputs')
MPX = os.path.join(HERE, '..', '..', '..', 'zhang_review_b', 'methods', 'midpoint_extrap')
cases = []


def write_q(name, A, b, header, p):
    path = os.path.join(OUT, name + '.txt')
    s = len(b)
    with open(path, 'x') as f:
        for h in header:
            f.write('# %s\n' % h)
        for i in range(s):
            for j in range(s):
                if A[i][j] != 0:
                    f.write('a %d %d %s\n' % (i + 1, j + 1, fmt_q(A[i][j])))
        for i in range(s):
            if b[i] != 0:
                f.write('b %d %s\n' % (i + 1, fmt_q(b[i])))
    cases.append((name + '.txt', p))


def write_k(name, m, root, A, b, header, p):
    path = os.path.join(OUT, name + '.txt')
    write_nf(path, header, m, root, A, b)
    cases.append((name + '.txt', p))


def Z(s):
    return [[F(0)] * s for _ in range(s)]


def lower(rows):
    s = len(rows)
    A = Z(s)
    for i, r in enumerate(rows):
        for j, x in enumerate(r):
            A[i][j] = F(x)
    return A


# ---------------------------------------------------------------------------------------------------- textbook, Q
def textbook():
    write_q('euler', [[F(0)]], [F(1)], ['forward Euler, order 1'], 3)
    write_q('midpoint', lower([[0], [F(1, 2)]]), [F(0), F(1)], ['explicit midpoint, order 2'], 4)
    write_q('kutta3', lower([[0], [F(1, 2)], [-1, 2]]), [F(1, 6), F(2, 3), F(1, 6)], ['Kutta 3rd order'], 5)
    rk4A = lower([[0], [F(1, 2)], [0, F(1, 2)], [0, 0, 1]])
    rk4b = [F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
    write_q('rk4', rk4A, rk4b, ['classical RK4'], 6)
    write_q('rk38', lower([[0], [F(1, 3)], [F(-1, 3), 1], [1, -1, 1]]), [F(1, 8), F(3, 8), F(3, 8), F(1, 8)],
            ['3/8 rule, order 4'], 6)
    write_q('butcher5', lower([[0], [F(1, 4)], [F(1, 8), F(1, 8)], [0, F(-1, 2), 1], [F(3, 16), 0, 0, F(9, 16)],
                               [F(-3, 7), F(2, 7), F(12, 7), F(-12, 7), F(8, 7)]]),
            [F(7, 90), F(0), F(32, 90), F(12, 90), F(32, 90), F(7, 90)], ["Butcher's 6-stage method of order 5"], 7)
    # degenerate variants of RK4
    A = Z(5)  # stage 2 duplicated (stages 2 and 3 equal, each half of b_2 and feeding stage 4 half each)
    A[1][0] = A[2][0] = F(1, 2)
    A[3][1] = A[3][2] = F(1, 4)
    A[4][3] = F(1)
    write_q('rk4_dupstage', A, [F(1, 6), F(1, 6), F(1, 6), F(1, 3), F(1, 6)],
            ['RK4 with stage 2 split into two equal stages (repeated node 1/2, equal rows)'], 6)
    A = Z(5)  # a zero row inserted as stage 2 (node 0 repeated), b_2 = 0
    A[2][0] = F(1, 2)
    A[3][2] = F(1, 2)
    A[4][3] = F(1)
    write_q('rk4_zerorow', A, [F(1, 6), F(0), F(1, 3), F(1, 3), F(1, 6)],
            ['RK4 with an extra zero row as stage 2 (b_2 = 0)'], 6)
    A = Z(5)
    for i in range(4):
        for j in range(4):
            A[i][j] = rk4A[i][j]
    A[4][0], A[4][3] = F(3), F(-2)
    write_q('rk4_unused', A, rk4b + [F(0)], ['RK4 with an extra stage 5 (row 3, 0, 0, -2) that has b_5 = 0'], 6)
    write_q('zeroA_s2', Z(2), [F(1, 2), F(1, 2)], ['A = 0, b = (1/2, 1/2): order 1, two identical stages'], 3)
    write_q('bsum_wrong', lower([[0], [F(1, 2)]]), [F(1, 2), F(1, 3)], ['sum b != 1: fails at order 1'], 3)
    # implicit methods (rational)
    write_q('backward_euler', [[F(1)]], [F(1)], ['backward Euler (implicit), order 1'], 3)
    write_q('trapezoid', lower([[0], [F(1, 2), F(1, 2)]]), [F(1, 2), F(1, 2)], ['trapezoidal rule (DIRK), order 2'], 4)
    write_q('radau2a_2', [[F(5, 12), F(-1, 12)], [F(3, 4), F(1, 4)]], [F(3, 4), F(1, 4)],
            ['Radau IIA, 2 stages (fully implicit), order 3'], 5)
    write_q('lobatto3a_3', [[F(0)] * 3, [F(5, 24), F(1, 3), F(-1, 24)], [F(1, 6), F(2, 3), F(1, 6)]],
            [F(1, 6), F(2, 3), F(1, 6)], ['Lobatto IIIA, 3 stages (implicit), order 4'], 6)


def copy_mpx():
    for fn, p in [('s13_p7_midpoint_extrap.txt', 9), ('s17_p8_midpoint_extrap.txt', 10),
                  ('s26_p10_midpoint_extrap.txt', 11), ('s37_p12_midpoint_extrap.txt', 12)]:
        T = read_tableau(os.path.join(MPX, fn))
        A = [[T.A[i][j][0] if T.A[i][j] else F(0) for j in range(T.s)] for i in range(T.s)]
        b = [x[0] if x else F(0) for x in T.b]
        write_q('mpx_' + fn[:-4], A, b, ['copied from realization/checks/zhang_review_b/methods/midpoint_extrap/' +
                                          fn] + [h.lstrip('# ') for h in T.header[:1]], p)


def dirk_midpoint(m):
    """implicit-midpoint extrapolation DIRK of replay.js (dirkMidpoint), over Q: chain j has j+1 implicit-midpoint
    steps of size 1/(j+1); extrapolation in h^2 at the nodes 1/(j+1)^2"""
    nodes = [F(1, (i + 1) ** 2) for i in range(m)]
    s = m * (m + 1) // 2
    A, b = [], []
    for j in range(m):
        w = F(1)
        for i, x in enumerate(nodes):
            if i != j:
                w *= -x / (nodes[j] - x)
        first = len(A)
        for k in range(j + 1):
            row = [F(0)] * s
            for c in range(first, len(A)):
                row[c] = F(1, j + 1)
            row[len(A)] = F(1, 2 * (j + 1))
            A.append(row)
            b.append(w / (j + 1))
    return A, b


def dirks():
    for m in (2, 3, 4, 5):
        A, b = dirk_midpoint(m)
        write_q('dirkmid_m%d' % m, A, b, ['implicit-midpoint extrapolation DIRK, %d chains (replay.js dirkMidpoint '
                                          'over Q), %d stages, expected order %d' % (m, len(b), 2 * m)], 2 * m + 1)


def randoms():
    rnd = random.Random(20261212)
    for k in range(4):
        dirk = k % 2 == 1
        s = 4 if k < 2 else 5
        A = Z(s)
        for i in range(s):
            for j in range(i + 1 if dirk else i):
                A[i][j] = F(rnd.randint(-6, 6), rnd.randint(1, 5))
        b = [F(rnd.randint(-6, 6), rnd.randint(1, 5)) for _ in range(s)]
        if k >= 2:
            b[-1] = 1 - sum(b[:-1])  # order 1 holds
        write_q('random_%s_%d' % ('dirk' if dirk else 'erk', k), A, b,
                ['random rational %s tableau (seed 20261212, case %d)%s' % ('DIRK' if dirk else 'ERK', k,
                                                                            ', sum b = 1' if k >= 2 else '')], 6)


# ---------------------------------------------------------------------------------------------------- planted
def nullspace(rows, n):
    """basis of {x in Q^n : r.x = 0 for all r in rows}"""
    M = [list(r) for r in rows]
    piv_cols, R = [], []
    for r in M:
        v = list(r)
        for pc, rr in zip(piv_cols, R):
            if v[pc] != 0:
                f = v[pc]
                v = [x - f * y for x, y in zip(v, rr)]
        pc = next((k for k, x in enumerate(v) if x != 0), None)
        if pc is None:
            continue
        f = v[pc]
        v = [x / f for x in v]
        for idx in range(len(R)):
            if R[idx][pc] != 0:
                g = R[idx][pc]
                R[idx] = [x - g * y for x, y in zip(R[idx], v)]
        piv_cols.append(pc)
        R.append(v)
    free = [k for k in range(n) if k not in piv_cols]
    basis = []
    for fcol in free:
        x = [F(0)] * n
        x[fcol] = F(1)
        for pc, rr in zip(piv_cols, R):
            x[pc] = -rr[fcol]
        basis.append(x)
    return basis


def u_vectors(A, s, q):
    T = all_trees(q)
    memo = {}

    def u(t):
        if t not in memo:
            v = [F(1)] * s
            for c in t:
                w = u(c)
                w = [sum(A[i][j] * w[j] for j in range(s)) for i in range(s)]
                v = [x * y for x, y in zip(v, w)]
            memo[t] = v
        return memo[t]
    return [(n, u(t)) for n in range(1, q + 1) for t in T[n]]


def planted(name, A, b, q, header, p):
    s = len(b)
    U = u_vectors(A, s, q + 1)
    low = [v for n, v in U if n <= q]
    hi = [v for n, v in U if n == q + 1]
    N = nullspace(low, s)
    delta = None
    for x in N:
        if any(sum(a * c for a, c in zip(x, v)) != 0 for v in hi):
            delta = x
            break
    if delta is None:
        raise RuntimeError('no planted direction for %s q=%d' % (name, q))
    b2 = [x + F(1, 7) * y for x, y in zip(b, delta)]
    write_q(name, A, b2, header + ['planted: b + delta/7, delta orthogonal to u(t) for |t| <= %d, not for some '
                                   '|t| = %d; expected first failure at order %d' % (q, q + 1, q + 1)], p)


def planted_cases():
    T = read_tableau(os.path.join(MPX, 's26_p10_midpoint_extrap.txt'))
    A = [[T.A[i][j][0] if T.A[i][j] else F(0) for j in range(T.s)] for i in range(T.s)]
    b = [x[0] if x else F(0) for x in T.b]
    for q in (3, 6, 8):
        planted('planted_mpx26_q%d' % q, A, b, q, ['midpoint extrapolation s26_p10 (check B)'], 11)
    A, b = dirk_midpoint(5)
    for q in (4, 7):
        planted('planted_dirkmid5_q%d' % q, A, b, q, ['implicit-midpoint extrapolation DIRK, 5 chains'], 11)


# ---------------------------------------------------------------------------------------------------- number fields
def nf_cases():
    r3 = (F(1732, 1000), F(1733, 1000))
    # SDIRK2, gamma = (3 + sqrt3)/6 = 1/2 + x/6, x = sqrt 3
    g = [F(1, 2), F(1, 6)]
    write_k('sdirk2_sqrt3', [F(-3), F(0), F(1)], r3,
            [[g, []], [[F(0), F(-1, 3)], g]], [[F(1, 2)], [F(1, 2)]],
            ['2-stage SDIRK, gamma = (3 + sqrt 3)/6, order 3; x = sqrt 3'], 5)
    # Gauss 2: A = [[1/4, 1/4 - x/6], [1/4 + x/6, 1/4]], x = sqrt 3
    write_k('gauss2_sqrt3', [F(-3), F(0), F(1)], r3,
            [[[F(1, 4)], [F(1, 4), F(-1, 6)]], [[F(1, 4), F(1, 6)], [F(1, 4)]]], [[F(1, 2)], [F(1, 2)]],
            ['Gauss-Legendre, 2 stages, order 4; x = sqrt 3'], 6)
    # same with x = sqrt(3)/2, field 4x^2 - 3 (non-monic input)
    write_k('gauss2_halfsqrt3', [F(-3), F(0), F(4)], (F(866, 1000), F(867, 1000)),
            [[[F(1, 4)], [F(1, 4), F(-1, 3)]], [[F(1, 4), F(1, 3)], [F(1, 4)]]], [[F(1, 2)], [F(1, 2)]],
            ['Gauss-Legendre, 2 stages, order 4; x = sqrt(3)/2 (non-monic field polynomial)'], 6)
    # Gauss 3, x = sqrt 15
    A = [[[F(5, 36)], [F(2, 9), F(-1, 15)], [F(5, 36), F(-1, 30)]],
         [[F(5, 36), F(1, 24)], [F(2, 9)], [F(5, 36), F(-1, 24)]],
         [[F(5, 36), F(1, 30)], [F(2, 9), F(1, 15)], [F(5, 36)]]]
    write_k('gauss3_sqrt15', [F(-15), F(0), F(1)], (F(3872, 1000), F(3873, 1000)), A,
            [[F(5, 18)], [F(4, 9)], [F(5, 18)]], ['Gauss-Legendre, 3 stages, order 6; x = sqrt 15'], 7)
    # Gauss 2 in the ring Q[x]/((x^2-3)(x^2-2)) = Q[x]/(x^4 - 5x^2 + 6): the root near 1.732 gives Gauss 2
    write_k('gauss2_ring_r3', [F(6), F(0), F(-5), F(0), F(1)], r3,
            [[[F(1, 4)], [F(1, 4), F(-1, 6)]], [[F(1, 4), F(1, 6)], [F(1, 4)]]], [[F(1, 2)], [F(1, 2)]],
            ['Gauss 2 entries over the ring Q[x]/((x^2-3)(x^2-2)), root near sqrt 3 selected'], 6)
    write_k('gauss2_ring_r2', [F(6), F(0), F(-5), F(0), F(1)], (F(1414, 1000), F(1415, 1000)),
            [[[F(1, 4)], [F(1, 4), F(-1, 6)]], [[F(1, 4), F(1, 6)], [F(1, 4)]]], [[F(1, 2)], [F(1, 2)]],
            ['Gauss 2 entries over the ring Q[x]/((x^2-3)(x^2-2)), root near sqrt 2 selected'], 6)
    write_k('gauss2_ring_noroot', [F(6), F(0), F(-5), F(0), F(1)], None,
            [[[F(1, 4)], [F(1, 4), F(-1, 6)]], [[F(1, 4), F(1, 6)], [F(1, 4)]]], [[F(1, 2)], [F(1, 2)]],
            ['Gauss 2 entries over the ring Q[x]/((x^2-3)(x^2-2)), no root given'], 6)
    # Gauss 3 with b planted (field Q(sqrt 15)): b + delta, delta orthogonal to trees of order <= 2 in K^3
    # (computed by hand: u(leaf) = 1, u([*]) = c; delta proportional to (1, -2, 1) * w with c-weighted check below)
    # c = (1/2 - x/10, 1/2, 1/2 + x/10); delta = (1, -2, 1) satisfies sum = 0 and delta.c = 0, delta.c^2 = 2 x^2/100 != 0
    write_k('gauss3_planted_q2', [F(-15), F(0), F(1)], (F(3872, 1000), F(3873, 1000)), A,
            [[F(5, 18) + F(1, 7)], [F(4, 9) - F(2, 7)], [F(5, 18) + F(1, 7)]],
            ['Gauss 3 with b + (1, -2, 1)/7: orders 1, 2 hold, order 3 fails; x = sqrt 15'], 7)


def main():
    os.makedirs(OUT, exist_ok=False)
    textbook()
    copy_mpx()
    dirks()
    randoms()
    planted_cases()
    nf_cases()
    with open(os.path.join(OUT, 'cases.txt'), 'x') as f:
        for name, p in cases:
            f.write('%s %d\n' % (name, p))
    print('%d cases written to %s' % (len(cases), OUT))


if __name__ == '__main__':
    main()
