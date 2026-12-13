"""Check C-b, item Q13: symbolic checks of the hand derivation in NOTES.md (laptop, sympy).

(a) I-alpha stage identity N(Jh) = a F(h) on h in V_5, F(h) = h'(1) + d h'(0) (opening I, stage seven,
    quoted from realization/checks/order16_end/CHECK.md Section 3), gives n_j = N(t^j) = a j(j-1) for
    j = 3..6 and n_2 = 2a(1+d); n_1 = N(t) is not constrained (t = J1, 1 not in V_5).
(b) On n_j = j(j-1) (j >= 3) the recurrence row j divided by j(j-1) is the quadratic Q(j) of bb/README;
    row 4 with general n_2 equals 12 Q(4) + 12 D T (n_2 - 2).
(c) The case analysis: DT = 0 or D = 1 or T = 1 forces n_2 = 2 (d = 0) or is inconsistent.
"""
import sympy as sp

t, d, a, D, T, s, beta, n1, n2, th, j = sp.symbols('t d a D T s beta n1 n2 theta j')
ok = True


def check(name, cond):
    global ok
    print(('PASS ' if cond else 'FAIL ') + name)
    ok = ok and bool(cond)


def Fop(h):
    hp = sp.diff(h, t)
    return hp.subs(t, 1) + d * hp.subs(t, 0)


# (a) n_j for j = 2..6 from t^j = J(j t^{j-1}), t^{j-1} in V_5
n = {jj: sp.expand(a * jj * Fop(t**(jj - 1))) for jj in range(2, 7)}
check('n_j = a j(j-1) for j = 3..6', all(sp.expand(n[jj] - a * jj * (jj - 1)) == 0 for jj in range(3, 7)))
check('n_2 = 2a(1+d)', sp.expand(n[2] - 2 * a * (1 + d)) == 0)


def row(jj, nm2, nm1, nj):
    return jj * (jj - 1) * D * T * nm2 + jj * (D * s - (jj + 1) * (D + T)) * nm1 + ((jj + 1) * (jj + 2 - s) - beta) * nj


Q = lambda jj: (D * T * (jj - 2) * (jj - 3) - (D + T) * (jj + 1) * (jj - 2) + D * s * (jj - 2) - (jj + 1) * s - beta
                + (jj + 1) * (jj + 2))
nn = lambda jj: jj * (jj - 1)
check('row j / (j(j-1)) = Q(j) for j = 5, 6 on n_j = j(j-1)',
      all(sp.expand(row(jj, nn(jj - 2), nn(jj - 1), nn(jj)) - nn(jj) * Q(jj)) == 0 for jj in (5, 6)))
check('row 4 = 12 Q(4) + 12 D T (n_2 - 2)',
      sp.expand(row(4, n2, nn(3), nn(4)) - 12 * Q(4) - 12 * D * T * (n2 - 2)) == 0)
Qj = sp.Poly(sp.expand(Q(j)), j)
check('leading coefficient of Q in j is (1-D)(1-T)', sp.expand(Qj.LC() - (1 - D) * (1 - T)) == 0)
# (c) DT = 0: row 4 is 12 Q(4), so Q vanishes at 4, 5, 6, hence identically; leading coeff (1-D)(1-T) = 0
for (D0, T0) in ((0, 1), (1, 0)):
    q = sp.Poly(sp.expand(Q(j).subs({D: D0, T: T0})), j)
    sol = sp.solve(q.all_coeffs(), [s, beta], dict=True)
    if (D0, T0) == (0, 1):
        check('(D,T) = (0,1): Q == 0 iff s = 4, beta = 0', sol == [{s: 4, beta: 0}])
        r3 = row(3, n1, n2, nn(3)).subs({D: 0, T: 1, s: 4, beta: 0})
        check('(D,T) = (0,1): row 3 forces n_2 = 2', sp.solve(r3, n2) == [2])
    else:
        check('(D,T) = (1,0): Q == 0 has no solution (linear coefficient 4)', sol == [] and q.coeff_monomial(j) - 0 != 0)
        print('    Q(j) at (1,0) =', q.as_expr())
# DT != 0 and D = 1 (or T = 1): Q affine in j, zero at 5, 6, hence zero at 4; row 4 gives 12 D T (n_2 - 2) = 0
for sub in ({D: 1}, {T: 1}):
    q = sp.Poly(sp.expand(Q(j).subs(sub)), j)
    check(f'{sub}: Q has degree <= 1 in j', q.degree() <= 1)
    check(f'{sub}: Q(4) = 2 Q(5) - Q(6) (so Q(5) = Q(6) = 0 imply Q(4) = 0)',
          sp.expand((Q(4) - 2 * Q(5) + Q(6)).subs(sub)) == 0)
print('ALL CHECKS PASSED' if ok else 'SOME CHECK FAILED')
