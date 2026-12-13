"""Own check of the degree-69 prefix cut I and the identity I Res(D,E)^3 J_4^15 = Res(F,B).

Written from the statements in interior/end_checks/README.md ("One univariate opposite-prefix test",
"Removing the rank-three Hankel factor"), not from ChatGPT's code.  Exact rational arithmetic
(python-flint fmpq, fmpq_poly, fmpq_mat).

Notation.  S_1..S_7 are the seven moments (S(t^j) = S_j).  G is the variable (the physical stage-ten node).
  H_j = S_{j+1} - G S_j (j = 1..6);  P_G(t) = sum_k P_k t^k, P_k = (-1)^k (3x3 minor of the 3x4 matrix
  (H_{1+i+j})_{i<3, j<4} without column k);  D = 2 S(J^2(t^2 P_G)), E = S(J^2(t P_G)),
  U = 2 H(J(t^2 P_G)), V = H(J(t P_G));  F = DV - EU, B = sum_k P_k D^k E^(3-k);
  J_4 = det(S_{1+i+j})_{i,j<4}.  Res(F,B), Res(D,E) are Sylvester determinants at the prescribed
  G-degrees (7,12) and (3,3).  R1 = Res(F,B), R2 = Res(D,E).
Checks (each prints its result):
  L1 [X on each line]  On random rational lines S(tau) = S0 + tau S1: R1, R2, J_4 are interpolated exactly
     in tau (degrees <= 201, 24, 4, with extra check points), and R2^3 J_4^15 divides R1 with quotient of
     degree exactly 69.
  L2 [X at the points used]  Orders at tau = 0 on lines through points of J_4 = 0 (ChatGPT's example
     S_{j+1} = 1+2^j+3^j with direction e_7, and random three-atom points with random directions):
     ord J_4 = 1, ord R2 = 3, ord R1 = 24 (so ord of I = 0 there).
  L3 [X]  Positive control: S solving the five linear conditions that make (G0, c) a common zero of the
     three forms P_G(c), D - cE, U - cV (kernel of the H-Hankel contains (t-c)(t-Y)(t-X); S(J^2 h) = 0,
     H(Jh) = 0 with h = t(t-c/2)(t-c)(t-Y)(t-X)):  R1 = 0, J_4 != 0, I = 0; changing one moment gives I != 0.
  L4 [X on each line]  The generic identity with independent coefficients: random forms P(G,c) of bidegree
     (3,3), D,E cubic, U,V quartic, all coefficients affine in tau: R2^3 divides R1 with quotient of degree
     exactly 7+15+12 = 34 (the degree of the multihomogeneous resultant on such a line).
"""
import random
import sys
from flint import fmpq, fmpq_poly, fmpq_mat

ZERO = fmpq_poly([])


def det_poly(M):
    """Determinant of a small square matrix of fmpq_poly by Laplace expansion (n <= 4)."""
    n = len(M)
    if n == 1:
        return M[0][0]
    out = ZERO
    for j in range(n):
        if M[0][j] == 0:
            continue
        minor = [row[:j] + row[j+1:] for row in M[1:]]
        term = M[0][j] * det_poly(minor)
        out = out + term if j % 2 == 0 else out - term
    return out


def prefix_polys(S):
    """S = [S_1..S_7] as fmpq.  Returns P (4 polys), D, E, U, V, F, B in the variable G."""
    S = [None] + list(S)
    H = [None] + [fmpq_poly([S[j+1], -S[j]]) for j in range(1, 7)]
    A = [[H[1+i+j] for j in range(4)] for i in range(3)]
    P = []
    for k in range(4):
        minor = [row[:k] + row[k+1:] for row in A]
        d = det_poly(minor)
        P.append(d if k % 2 == 0 else -d)
    D = 2 * sum((P[k] * (S[k+4] / ((k+3)*(k+4))) for k in range(4)), ZERO)
    E = sum((P[k] * (S[k+3] / ((k+2)*(k+3))) for k in range(4)), ZERO)
    U = 2 * sum((P[k] * H[k+3] * fmpq(1, k+3) for k in range(4)), ZERO)
    V = sum((P[k] * H[k+2] * fmpq(1, k+2) for k in range(4)), ZERO)
    F = D*V - E*U
    B = sum((P[k] * D**k * E**(3-k) for k in range(4)), ZERO)
    return P, D, E, U, V, F, B


def coeffs(p, d):
    c = [fmpq(x) for x in p.coeffs()]
    assert len(c) <= d + 1, (len(c), d)
    return c + [fmpq(0)] * (d + 1 - len(c))


def res_fixed(p, q, dp, dq):
    """Sylvester determinant of p, q at prescribed degrees (dp, dq)."""
    cp = coeffs(p, dp)[::-1]; cq = coeffs(q, dq)[::-1]
    n = dp + dq
    rows = []
    for s in range(dq):
        rows.append([fmpq(0)]*s + cp + [fmpq(0)]*(n - dp - 1 - s))
    for s in range(dp):
        rows.append([fmpq(0)]*s + cq + [fmpq(0)]*(n - dq - 1 - s))
    return fmpq_mat(n, n, [x for r in rows for x in r]).det()


def J4(S):
    return fmpq_mat(4, 4, [S[i+j] for i in range(4) for j in range(4)]).det()


def three_values(S):
    _, D, E, U, V, F, B = prefix_polys(S)
    return res_fixed(F, B, 7, 12), res_fixed(D, E, 3, 3), J4(S)


def interpolate(xs, ys):
    """Exact Newton interpolation; returns fmpq_poly."""
    n = len(xs)
    c = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i-1]) / (xs[i] - xs[i-j])
    p = fmpq_poly([c[-1]])
    for i in range(n - 2, -1, -1):
        p = p * fmpq_poly([-xs[i], 1]) + c[i]
    return p


def line_polys(S0, S1, degs=(201, 24, 4), extra=4):
    n = max(degs) + 1 + extra
    xs = [fmpq(k) for k in range(n)]
    vals = [three_values([a + x*b for a, b in zip(S0, S1)]) for x in xs]
    out = []
    for idx, d in enumerate(degs):
        p = interpolate(xs[:d+1], [v[idx] for v in vals[:d+1]])
        for x, v in zip(xs[d+1:], vals[d+1:]):      # check points beyond the degree bound
            assert p(x) == v[idx]
        out.append(p)
    return out


def ord0(p):
    c = p.coeffs()
    assert any(c)
    return next(i for i, x in enumerate(c) if x != 0)


def L1(rng, nlines=3):
    for k in range(nlines):
        S0 = [fmpq(rng.randint(-60, 60), rng.randint(1, 9)) for _ in range(7)]
        S1 = [fmpq(rng.randint(-60, 60), rng.randint(1, 9)) for _ in range(7)]
        R1, R2, J = line_polys(S0, S1)
        den = R2**3 * J**15
        q, r = divmod(R1, den)
        print('[X] L1 line', k, ': deg R1, R2, J4 =', R1.degree(), R2.degree(), J.degree(),
              '; remainder of R1 / (R2^3 J4^15) is', 'zero' if r == 0 else 'NONZERO',
              '; quotient degree', q.degree(), flush=True)
        assert r == 0 and q.degree() == 69 and R1.degree() == 201


def three_atom(nodes, weights):
    # S_j = sum_k w_k r_k^j, j = 1..7
    return [sum((w * r**j for w, r in zip(weights, nodes)), fmpq(0)) for j in range(1, 8)]


def L2(rng, npoints=3):
    cases = []
    S0 = [fmpq(1**j + 2**j + 3**j) for j in range(7)]           # ChatGPT's example S_{j+1} = 1+2^j+3^j
    cases.append(('example, direction e7', S0, [fmpq(0)]*6 + [fmpq(1)]))
    for k in range(npoints):
        while True:
            nodes = [fmpq(rng.randint(-30, 30), rng.randint(1, 7)) for _ in range(3)]
            if len(set(nodes)) == 3 and all(n != 0 for n in nodes):
                break
        weights = [fmpq(rng.randint(1, 30) * rng.choice([-1, 1]), rng.randint(1, 7)) for _ in range(3)]
        direc = [fmpq(rng.randint(-20, 20), rng.randint(1, 5)) for _ in range(7)]
        cases.append(('random three-atom point %d, random direction' % k, three_atom(nodes, weights), direc))
    for name, S0, S1 in cases:
        assert J4(S0) == 0
        R1, R2, J = line_polys(S0, S1)
        o = (ord0(J), ord0(R2), ord0(R1))
        print('[X] L2', name, ': ord_tau at 0 of (J4, Res(D,E), Res(F,B)) =', o,
              '; ord of the quotient =', o[2] - 3*o[1] - 15*o[0], flush=True)
        assert o == (1, 3, 24)


def L3(rng, trials=3):
    for k in range(trials):
        while True:
            G0, c, Y, X = [fmpq(rng.randint(-25, 25), rng.randint(1, 6)) for _ in range(4)]
            if len({G0, c, Y, X, fmpq(0), c/2}) == 6:
                break
        T = fmpq_poly([0, 1])
        qc = (T - c) * (T - Y) * (T - X)
        h = T * (T - c/2) * qc

        def J(p):
            cs = p.coeffs()
            return fmpq_poly([0] + [fmpq(x) / (i + 1) for i, x in enumerate(cs)])

        def row(p):  # coefficients of S(p) in S_1..S_7, p must have p(0) = 0 and degree <= 7
            cs = coeffs(p, 7)
            assert cs[0] == 0
            return cs[1:8]
        conds = [row((T - G0) * T**(1+i) * qc) for i in range(3)]
        conds.append(row(J(J(h))))
        conds.append(row((T - G0) * J(h)))
        M = fmpq_mat(5, 7, [x for r in conds for x in r])
        assert M.rank() == 5
        # null space: solve with S_6, S_7 free (if the 5x5 block is invertible)
        A5 = fmpq_mat(5, 5, [conds[i][j] for i in range(5) for j in range(5)])
        assert A5.det() != 0
        s6, s7 = fmpq(rng.randint(-9, 9), 1), fmpq(rng.randint(1, 9), 1)
        rhs = fmpq_mat(5, 1, [-(conds[i][5]*s6 + conds[i][6]*s7) for i in range(5)])
        sol = A5.solve(rhs)
        S = [sol[i, 0] for i in range(5)] + [s6, s7]
        P, D, E, U, V, F, B = prefix_polys(S)
        Pv = [p(G0) for p in P]
        qcv = coeffs(qc, 3)
        prop = all(Pv[i]*qcv[3] == Pv[3]*qcv[i] for i in range(4)) and Pv[3] != 0
        R1, R2, Jv = three_values(S)
        # I at S via a line S + tau S1 (exact interpolation), evaluated at tau = 0
        S1 = [fmpq(rng.randint(-20, 20), rng.randint(1, 5)) for _ in range(7)]
        r1, r2, jj = line_polys(S, S1)
        Ipoly, rem = divmod(r1, r2**3 * jj**15)
        assert rem == 0
        Sbad = list(S); Sbad[2] += 1
        r1b, r2b, jjb = line_polys(Sbad, S1)
        Ibad, remb = divmod(r1b, r2b**3 * jjb**15)
        assert remb == 0
        print('[X] L3 control', k, ': P_G0 proportional to (t-c)(t-Y)(t-X):', prop,
              '; D(G0)-cE(G0) =', D(G0) - c*E(G0), ', U(G0)-cV(G0) =', U(G0) - c*V(G0),
              ', F(G0) =', F(G0), ', B(G0) =', B(G0), '; Res(F,B) =', R1, '; J4 != 0:', Jv != 0,
              '; Res(D,E) != 0:', R2 != 0, '; I(S) =', Ipoly(0),
              '; after changing S_3: I != 0:', Ibad(0) != 0, flush=True)
        assert prop and F(G0) == 0 and B(G0) == 0 and R1 == 0 and Jv != 0 and Ipoly(0) == 0 and Ibad(0) != 0


def L5(rng, trials=2):
    """Positive control on Res(D,E) = 0: the conditions of L3 plus E(G0) = 0 (so D(G0) = E(G0) = 0).
    Then Res(F,B) = Res(D,E) = 0, and the necessity claim (through the 129-degree resultant) still
    predicts I(S) = 0 when J_4 != 0.  I(S) is computed on a line through S."""
    for k in range(trials):
        while True:
            G0, c, Y, X = [fmpq(rng.randint(-25, 25), rng.randint(1, 6)) for _ in range(4)]
            if len({G0, c, Y, X, fmpq(0), c/2}) == 6:
                break
        Tt = fmpq_poly([0, 1])
        qc = (Tt - c) * (Tt - Y) * (Tt - X)
        h = Tt * (Tt - c/2) * qc

        def J(p):
            cs = p.coeffs()
            return fmpq_poly([0] + [fmpq(x) / (i + 1) for i, x in enumerate(cs)])

        def row(p):
            cs = coeffs(p, 7)
            assert cs[0] == 0
            return cs[1:8]
        conds = [row((Tt - G0) * Tt**(1+i) * qc) for i in range(3)]
        conds.append(row(J(J(h))))
        conds.append(row((Tt - G0) * J(h)))
        # E(G0) = S(J^2(t P_G0)) is linear in S only after fixing P_G0 = (t-c)(t-Y)(t-X) (kernel property)
        conds.append(row(J(J(Tt * qc))))
        A6 = fmpq_mat(6, 6, [conds[i][j] for i in range(6) for j in range(6)])
        assert A6.det() != 0
        s7 = fmpq(1)
        sol = A6.solve(fmpq_mat(6, 1, [-conds[i][6]*s7 for i in range(6)]))
        S = [sol[i, 0] for i in range(6)] + [s7]
        P, D, E, U, V, F, B = prefix_polys(S)
        R1, R2, Jv = three_values(S)
        S1 = [fmpq(rng.randint(-20, 20), rng.randint(1, 5)) for _ in range(7)]
        r1, r2, jj = line_polys(S, S1)
        Ipoly, rem = divmod(r1, r2**3 * jj**15)
        assert rem == 0
        print('[X] L5 control', k, ': D(G0) =', D(G0), ', E(G0) =', E(G0), '; Res(D,E) =', R2,
              '; Res(F,B) =', R1, '; J4 != 0:', Jv != 0, '; ord_tau of Res(D,E) on the line:', ord0(r2),
              '; I(S) =', Ipoly(0), flush=True)
        assert D(G0) == 0 and E(G0) == 0 and R2 == 0 and R1 == 0 and Jv != 0 and Ipoly(0) == 0


def L4(rng, nlines=3):
    def rnd():
        return fmpq(rng.randint(-15, 15), rng.randint(1, 4))
    for k in range(nlines):
        # coefficient vectors: base + tau * direction, for P (16), D, E (4 each), U, V (5 each)
        base = {'P': [rnd() for _ in range(16)], 'D': [rnd() for _ in range(4)], 'E': [rnd() for _ in range(4)],
                'U': [rnd() for _ in range(5)], 'V': [rnd() for _ in range(5)]}
        dirc = {key: [rnd() for _ in v] for key, v in base.items()}

        def values(x):
            cf = {key: [b + x*d for b, d in zip(base[key], dirc[key])] for key in base}
            Pk = [fmpq_poly([cf['P'][4*i + kk] for i in range(4)]) for kk in range(4)]  # coefficient of c^kk
            D = fmpq_poly(cf['D']); E = fmpq_poly(cf['E']); U = fmpq_poly(cf['U']); V = fmpq_poly(cf['V'])
            F = D*V - E*U
            B = sum((Pk[kk] * D**kk * E**(3-kk) for kk in range(4)), ZERO)
            return res_fixed(F, B, 7, 12), res_fixed(D, E, 3, 3)
        n = 52 + 1 + 4
        xs = [fmpq(i) for i in range(n)]
        vals = [values(x) for x in xs]
        R1 = interpolate(xs[:53], [v[0] for v in vals[:53]])
        R2 = interpolate(xs[:7], [v[1] for v in vals[:7]])
        for x, v in zip(xs, vals):
            assert R1(x) == v[0] and R2(x) == v[1]
        q, r = divmod(R1, R2**3)
        print('[X] L4 generic line', k, ': deg Res(F,B) =', R1.degree(), ', deg Res(D,E) =', R2.degree(),
              '; Res(D,E)^3 divides Res(F,B):', r == 0, '; quotient degree', q.degree(), flush=True)
        assert r == 0 and q.degree() == 34


if __name__ == '__main__':
    import flint
    print('python-flint', flint.__version__, flush=True)
    which = sys.argv[1:] or ['L4', 'L3', 'L2', 'L1']
    rng = random.Random(1213)
    for name in which:
        globals()[name](rng)
    print('DONE', which)
