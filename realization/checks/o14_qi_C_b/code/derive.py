"""Check C-b (items Q13, Q14 of realization/checks/o14_quoted_inputs/INVENTORY.md).

Own derivation of the I-alpha source equations from the polynomial form of the local scalar identity
(README Section 9 and bb/README "Moments of the scalar identity"), with no use of the stated recurrence
except for comparison.

Definitions (quoted, README Sections 1, 9):
  B(f,g) = int_0^1 f(t) g(1-t) dt,  J = integration from 0,
  K = t - 27t^2 + 225t^3 - 825t^4 + 1485t^5 - 1287t^6 + 429t^7,
  D_z v = (t-z) v' + z v'(0) K',  u = D_z f + s f,
  local scalar identity  E := (D_y + 1) u - beta f = 0  (E lies in V_6 = t P_5),
  f in V_6 is fixed by the opposite stage-nine row: m_j(f) = B(Jf, t^j) = c^j n_j  (j = 1..6),
  y = 1 - c D, z = 1 - c T  (physical double and simple node; c = physical opening scale).
I-alpha normalization (derived in NOTES.md, item Q13): n_j = j(j-1) (j = 3..6), n_2 = 2(1+d).

Output: data/PQ.txt with the two scale polynomials P(c), Q(c) (integer coefficients, lines "i j k coeff"
for c^i D^j T^k) and data/params.txt with s, beta, n_2, n_1, theta as rational functions of D, T.
"""
import sys
import sympy as sp

t = sp.symbols('t')
y, z, s, beta, c, D, T, d = sp.symbols('y z s beta c D T d')
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
Kp = sp.diff(K, t)


def B(f, g):
    return sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1))


def J(f):
    return sp.integrate(f, (t, 0, t))


def Dop(lam, v):
    vp = sp.diff(v, t)
    return sp.expand((t - lam) * vp + lam * vp.subs(t, 0) * Kp)


ok_all = True


def check(name, cond):
    global ok_all
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)
    ok_all = ok_all and bool(cond)


# --- K and kappa
check("K(1) = 1 and K'(0) = 1", K.subs(t, 1) == 1 and Kp.subs(t, 0) == 1)
check('B(K, t^j) = 0 for j = 1..6', all(B(K, t**j) == 0 for j in range(1, 7)))
kappa = B(K, sp.Integer(1))
check('kappa = B(K,1) = 1/56', kappa == sp.Rational(1, 56))

# --- general f in V_6
fs = sp.symbols('f1:7')
f = sum(fs[i - 1] * t**i for i in range(1, 7))
u = sp.expand(Dop(z, f) + s * f)
E = sp.expand(Dop(y, u) + u - beta * f)
check('E(0) = 0 and deg E <= 6', sp.expand(E.subs(t, 0)) == 0 and sp.degree(E, t) <= 6)


def mom(j, g):
    return sp.expand(B(J(g), t**j))


Mmat = sp.Matrix(6, 6, lambda a, b: sp.expand(mom(a + 1, t**(b + 1))))
check('m_j(t^i) = i! j!/(i+j+2)!', all(Mmat[a, b] == sp.factorial(a + 1) * sp.factorial(b + 1) / sp.factorial(a + b + 4)
                                       for a in range(6) for b in range(6)))
check('moment matrix invertible', Mmat.det() != 0)
Minv = Mmat.inv()
w = (sp.Matrix([[mom(0, t**(b + 1)) for b in range(6)]]) * Minv)
print('theta = m_0(f) in terms of m_1..m_6:', list(w))
check('theta weights 54,-675,3300,-7425,7722,-3003 (bb/README)', list(w) == [54, -675, 3300, -7425, 7722, -3003])

# --- comparison with the stated moment recurrence (bb/README), physical form
mf = [mom(j, f) for j in range(7)]
mE = [mom(j, E) for j in range(7)]
for j in range(2, 7):
    stated = (j * (j - 1) * (1 - y) * (1 - z) * mf[j - 2]
              + j * ((1 - y) * s - (j + 1) * ((1 - y) + (1 - z))) * mf[j - 1]
              + ((j + 1) * (j + 2 - s) - beta) * mf[j])
    check(f'row {j}: m_{j}(E) equals the stated recurrence (physical form)', sp.expand(mE[j] - stated) == 0)
Jf1 = sum(fs[i - 1] / sp.Integer(i + 1) for i in range(1, 7))
stated1 = ((1 - y) * ((1 - z) * Jf1 + (s - 2) * mf[0] + z * kappa * fs[0]) - 2 * (1 - z) * mf[0]
           - (2 * (s - 3) + beta) * mf[1])
check('row 1: m_1(E) equals the stated row 1 (times c, physical form)', sp.expand(mE[1] - stated1) == 0)

# --- I-alpha: substitute f from the normalized moments; compute rows directly from m_j(E)
n1, th = sp.symbols('n1 theta')
nn = {1: n1, 2: 2 * (1 + d), 3: 6, 4: 12, 5: 20, 6: 30}
mvec = sp.Matrix([c**j * nn[j] for j in range(1, 7)])
fvec = Minv * mvec
sub = {fs[i]: fvec[i] for i in range(6)}
sub.update({y: 1 - c * D, z: 1 - c * T})
rows = {}
for j in range(1, 7):
    rows[j] = sp.expand(mE[j].subs(sub, simultaneous=True))
# rows j >= 3 are c^j times a polynomial free of c (they involve only n_1..n_6); row 2 contains theta(c)
for j in range(3, 7):
    q, r = sp.div(sp.Poly(rows[j], c), sp.Poly(c**j, c))
    check(f'row {j} divisible by c^{j} with c-free quotient', r.is_zero and q.degree() == 0)
    rows[j] = sp.expand(q.as_expr())
# solve rows 6, 5 for s, beta
sol = sp.solve([rows[6], rows[5]], [s, beta], dict=True)
check('rows 5, 6 have a unique solution (s, beta)', len(sol) == 1)
sS, bS = sp.factor(sol[0][s]), sp.factor(sol[0][beta])
print('s    =', sS)
print('beta =', bS)
r4 = sp.factor(rows[4].subs({s: sS, beta: bS}))
dS = sp.solve(r4, d)
check('row 4 linear in d', len(dS) == 1)
dS = sp.factor(dS[0])
n2S = sp.factor(2 * (1 + dS))
print('n_2  =', n2S)
r3 = sp.factor(rows[3].subs({s: sS, beta: bS, d: dS}))
n1S = sp.solve(r3, n1)
check('row 3 linear in n_1', len(n1S) == 1)
n1S = sp.factor(n1S[0])
print('n_1  =', n1S)
# row 2 in the stated recurrence form, with theta as unknown, to obtain theta(D,T)
rec2 = 2 * D * T * th + 2 * (D * s - 3 * (D + T)) * n1 + (3 * (4 - s) - beta) * nn[2]
thS = sp.solve(rec2.subs({s: sS, beta: bS, d: dS, n1: n1S}), th)
thS = sp.factor(thS[0])
print('theta =', thS)
# physical row 2 is c^2 * rec2 with theta = sum w_k c^k n_k  (check)
thc = sum(w[k - 1] * c**k * nn[k] for k in range(1, 7))
check('row 2 equals c^2 * (stated row 2 with theta = sum w_k c^k n_k)',
      sp.expand(rows[2] - c**2 * rec2.subs(th, thc)) == 0)
allsub = {s: sS, beta: bS, d: dS, n1: n1S}
Pexpr = sp.together((thc - th).subs(allsub).subs(th, thS))
q1, r1 = sp.div(sp.Poly(sp.expand(rows[1]), c), sp.Poly(c, c))
check('row 1 divisible by c', r1.is_zero)
Qexpr = sp.together(q1.as_expr().subs(allsub))
Pn, Pd = sp.fraction(sp.factor(Pexpr))
Qn, Qd = sp.fraction(sp.factor(Qexpr))
print('denominator of P:', sp.factor(Pd))
print('denominator of Q:', sp.factor(Qd))
PP = sp.Poly(sp.expand(Pn), c, D, T)
QP = sp.Poly(sp.expand(Qn), c, D, T)
PP = PP.primitive()[1]
QP = QP.primitive()[1]
print('deg_c P, Q =', PP.degree(c), QP.degree(c))
print('LC_c P =', sp.factor(sp.Poly(PP.as_expr(), c).LC()))
print('LC_c Q =', sp.factor(sp.Poly(QP.as_expr(), c).LC()))
print('P(0) =', sp.factor(PP.as_expr().subs(c, 0)))
print('Q(0) =', sp.factor(QP.as_expr().subs(c, 0)))
# remaining content of P, Q as polynomials in c over Q[D,T]
Pc = sp.Poly(PP.as_expr(), c)
Qc = sp.Poly(QP.as_expr(), c)
print('content_c P =', sp.factor(sp.gcd_list(Pc.all_coeffs())))
print('content_c Q =', sp.factor(sp.gcd_list(Qc.all_coeffs())))

out = sys.argv[1] if len(sys.argv) > 1 else 'PQ.txt'
with open(out, 'x') as fh:
    for name, poly in (('P', PP), ('Q', QP)):
        fh.write(f'# {name}\n')
        for (i, j, k), co in sorted(poly.terms()):
            fh.write(f'{i} {j} {k} {co}\n')
with open(out.replace('PQ', 'params'), 'x') as fh:
    for name, v in (('s', sS), ('beta', bS), ('d', dS), ('n2', n2S), ('n1', n1S), ('theta', thS)):
        fh.write(f'{name} = {v}\n')
print('ALL CHECKS PASSED' if ok_all else 'SOME CHECK FAILED')
