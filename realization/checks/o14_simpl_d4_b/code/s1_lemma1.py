"""Step 1: N1 Lemma 1 for d_4 = 4 (stages 7..10), redone with own code, node x = c_7 kept symbolic.

Rows are represented by their functionals on V_k (values on t, ..., t^k). For a row r in R_k(m) ending at m with
node c, rA and r(C - c) lie in R_{k-1}(m-1); their functionals are N o J and N o (t - c) on V_{k-1}.
"""
import sympy as sp
from fl import t, J, apply, ev, d1, integ, integw, compJ, compT, restrict

x, th, c, m = sp.symbols('x theta c m')
ok = True


def say(*a):
    print(*a, flush=True)


# ---------------- stage 7: r_7 A = r_6 (alpha = 1 after scaling), r_7 (C - x) = theta r_6 -----------------
# W_j = w(t^j); from N7(t^{j+1}) = (j+1) W_j and N7(t^{j+1}) - x N7(t^j) = theta W_j:
#   j >= 2:  ((j+1) - theta) W_j = j x W_{j-1}  (in nu-normalization: (j+1-theta) nu_j = x nu_{j-1})
W2 = sp.Integer(1)
W1 = (3 - th) * W2 / (2 * x)
W3 = 3 * x * W2 / (4 - th)
W4 = 4 * x * W3 / (5 - th)
w = [W1, W2, W3, W4]
n1 = (2 - th) * W1 / x
N7 = [n1] + [(j + 1) * w[j - 1] for j in range(1, 5)]
assert [sp.simplify(a - b) for a, b in zip(compJ(N7), w)] == [0] * 4
res7 = [sp.simplify(a - th * b) for a, b in zip(compT(N7, x), w)]
say('stage 7: residuals of r_7(C-x) = theta r_6 (must be 0):', res7)
ok &= res7 == [0] * 4

# a = 0 case at stage 8: f'(0) (functional [1,0,0,0] on V_4) is not in <w, N7> on V_4
# f'(0) = beta w + gamma N7 on V_4 forces beta w + gamma N7 = 0 on t^2, t^3, t^4: need w, N7 independent there
M = sp.Matrix([w[1:], restrict(N7, 4)[1:]])
mins2 = [sp.factor(M.extract([0, 1], [i, j]).det()) for i in range(3) for j in range(i + 1, 3)]
say('stage 8, a = 0: 2x2 minors of [w; N7] on t^2..t^4:', mins2, '(the (t^3,t^4) one is nonzero for x != 0)')

# ---------------- stage 8 with a = 1, b = 0 (normalized): N8(t^{j+1}) = (j+1) N7(t^j) --------------------
be, ga, c8 = sp.symbols('beta gamma c8')
N8 = [m] + [(j + 1) * N7[j - 1] for j in range(1, 5)]
eqs = [sp.together(a - be * b - ga * d) for a, b, d in zip(compT(N8, c8), w, restrict(N7, 4))]
# j = 2,3,4 (indices 1..3) do not involve m: solve the first two for beta, gamma, the third is the condition
sol = sp.solve([sp.numer(eqs[1]), sp.numer(eqs[2])], [be, ga], dict=True)
assert len(sol) == 1
cond = sp.factor(sp.numer(sp.together(eqs[3].subs(sol[0]))))
say('stage 8: consistency condition at degrees 2..4:', cond)
ok &= sp.simplify(cond / (c8 - x)).is_number
# expected: (c8 - x) times a factor that never vanishes for admissible theta
s8 = {c8: x}
bg = {k: sp.factor(v.subs(s8)) for k, v in sol[0].items()}
say('stage 8 with c8 = x: beta, gamma =', bg)
# diagonal C (c_7 = c_8): coefficient gamma of r_7 must vanish
thsol = sp.solve(sp.numer(sp.together(bg[ga])), th)
say('gamma = 0 gives theta in', thsol)
ok &= thsol == [-1] and bg[be] == 0
msol = sp.solve(sp.numer(sp.together(eqs[0].subs(s8).subs(bg))), m)
say('degree-1 equation gives m =', [sp.factor(v) for v in msol])

# now theta = -1: the three series
sub = {th: -1}
wv = [sp.simplify(v.subs(sub)) for v in w]
N7v = [sp.simplify(v.subs(sub)) for v in N7]
N8v = [sp.simplify(v.subs(sub).subs(m, msol[0].subs(sub))) for v in N8]
lam = sp.simplify(wv[0] / integw(x, 4)[0])
chk = [sp.simplify(wv[i] - lam * integw(x, 4)[i]) for i in range(4)] + \
      [sp.simplify(N7v[i] - lam * integ(x, 5)[i]) for i in range(5)] + \
      [sp.simplify(N8v[i] - lam * ev(x, 5)[i]) for i in range(5)]
say('theta = -1: w, N7, N8 proportional (common factor %s) to int_0^x (x-t)., int_0^x, ev_x:' % lam,
    all(v == 0 for v in chk))
ok &= all(v == 0 for v in chk)
say('also r_8(C - x) acts as', [sp.simplify(v) for v in compT(N8v, x)], 'on V_4 (0 means r_8 C = x r_8)')

# ---------------- from here: w = integw(x), N7 = integ(x), N8 = ev(x) ---------------------------------
w4, N7_5, N8_5, N8_6 = integw(x, 4), integ(x, 5), ev(x, 5), ev(x, 6)


def nullspace_info(rows_J, rows_T, k, cc, label):
    """Unknowns: N on V_k; conditions N o J in span(rows_J), N o (t-cc) in span(rows_T) on V_{k-1}.
    Returns the matrix of the homogeneous linear system in (N, coefficients)."""
    Nv = sp.symbols('n1:%d' % (k + 1))
    aJ = sp.symbols('aJ0:%d' % len(rows_J))
    aT = sp.symbols('aT0:%d' % len(rows_T))
    eq = []
    for i, v in enumerate(compJ(list(Nv))):
        eq.append(v - sum(a * r[i] for a, r in zip(aJ, rows_J)))
    for i, v in enumerate(compT(list(Nv), cc)):
        eq.append(v - sum(a * r[i] for a, r in zip(aT, rows_T)))
    unk = list(Nv) + list(aJ) + list(aT)
    A = sp.Matrix([[sp.diff(e, u) for u in unk] for e in eq])
    return A, Nv, unk


# ---------------- stage 9 of order 6: N on V_6, rA, r(C-c) in R_5(8) = <r_7, r_8> --------------------
A9, Nv, unk = nullspace_info([N7_5, N8_5], [N7_5, N8_5], 6, c, 's9o6')
gen = A9.subs({x: 7, c: sp.Rational(3, 11)}).nullspace()
say('stage 9 order 6: generic nullity (x=7, c=3/11):', len(gen))
# rank drops: all maximal minors in c: compute via fraction-free elimination at symbolic x, c
for cv in [0, x, sp.Rational(1, 2) * x]:
    ns = A9.subs(c, cv).nullspace()
    say('  c =', cv, ': nullity', len(ns))
    for v in ns:
        v = sp.simplify(v / [e for e in v if e != 0][0])
        say('    N =', [sp.simplify(e) for e in v[:6]], ' coefficients (J: r7,r8; T: r7,r8) =',
            [sp.simplify(e) for e in v[6:]])
# exact: determine all c with nullity > 1 (the generic solution is N = ev_x).  Use a random x and the
# full minors of the 10 x 10 matrix: det as a polynomial in c.
detc = sp.factor(A9.det())
say('stage 9 order 6: det of the 10x10 system =', detc, '(nullity >= 1 always, since ev_x solves it)')
# Square system with a known solution: use rank of the system after appending the normalization
# "N is not a multiple of ev_x": project out ev_x by imposing N(t) = 0 (ev_x(t) = x != 0).
A9b = A9.row_insert(A9.rows, sp.Matrix([[1] + [0] * (len(unk) - 1)]))
mins = []
from itertools import combinations
# columns are 10 unknowns, rows 11: nullity > 0 iff all 10x10 minors vanish
for R in combinations(range(A9b.rows), A9b.cols):
    mins.append(sp.factor(A9b.extract(list(R), list(range(A9b.cols))).det()))
g = 0
for e in mins:
    g = sp.gcd(g, e)
say('stage 9 order 6: gcd of 10x10 minors (zero set = nodes c where a second solution exists):', sp.factor(g))
ok &= set(sp.solve(sp.factor(g), c)) == {0, x} and len(gen) == 1

# ---------------- stage 9 of order 5: N on V_5, rA, r(C-c) in R_4(8) = <r_6, r_7, r_8> ------------------
A95, Nv5, unk5 = nullspace_info([w4, restrict(N7_5, 4), restrict(N8_5, 4)],
                                [w4, restrict(N7_5, 4), restrict(N8_5, 4)], 5, c, 's9o5')
ns = A95.nullspace()
say('stage 9 order 5: nullity for symbolic c:', len(ns))
ok &= len(ns) == 3
# the functionals N (first 5 entries) modulo <N7, N8>
Ns = sp.Matrix([list(v[:5]) for v in ns])
B = sp.Matrix([N7_5, N8_5])
say('  rank of solutions + <N7, N8>:', sp.Matrix.vstack(Ns, B).rank(simplify=True))
g = sp.symbols('g')
N9 = [a + g * b for a, b in zip(d1(x, 5), d1(0, 5))]
gsol = sp.solve(apply(N9, (t - c) * sp.expand(t * (t - x) * (5 * t**2 - 5 * x * t + x**2))), g)
say('  N9 = f\'(x) + g f\'(0) kills (t-c)q for g =', [sp.factor(v) for v in gsol])
N9g = [sp.simplify(e.subs(g, gsol[0])) for e in N9]
inside = sp.Matrix.vstack(Ns, sp.Matrix([N9g])).rank(simplify=True)
say('  N9 lies in the solution space (rank stays %d):' % inside, inside == len(ns))
ok &= inside == len(ns)
# special nodes c = 0, c = x
for cv in [0, x]:
    nsv = A95.subs(c, cv).nullspace()
    say('  c =', cv, ': nullity', len(nsv))
    for v in nsv:
        say('    N =', [sp.simplify(e) for e in v[:5]], ' coeffs =', [sp.simplify(e) for e in v[5:]])

# ---------------- U_4(8) and V = U_5(9) ------------------------------------------------------------
q = sp.expand(t * (t - x) * (5 * t**2 - 5 * x * t + x**2))
vals = [sp.simplify(apply(F, q)) for F in (w4, restrict(N7_5, 4), restrict(N8_5, 4))]
say('q = t(t-x)(5t^2-5xt+x^2) is killed by w, N7, N8 on V_4:', vals)
ok &= vals == [0, 0, 0]
a_ = J(q)
b_ = sp.expand((t - c) * q)
N9c = [sp.simplify(e.subs(g, gsol[0])) for e in N9]
vals = [sp.simplify(apply(F, f)) for F in (N7_5, N8_5, N9c) for f in (a_, b_)]
say('Jq and (t-c)q are killed by N7, N8, N9 on V_5:', vals)
ok &= vals == [0] * 6
say('Jq / (t^2 (t-x)^2 (2t-x)) =', sp.factor(a_ / (t**2 * (t - x)**2 * (2 * t - x))))

# ---------------- stage 10 of order 7: N on V_7, rA, r(C-c) in R_6(9) = <r_8> ----------------------------
A10, Nv7, unk7 = nullspace_info([ev(x, 6)], [ev(x, 6)], 7, c, 's10o7')
expect10 = {c: 0, 0: 1, x: 1}
for cv in [c, 0, x]:
    nsv = A10.subs(c, cv).nullspace()
    say('stage 10 order 7, c =', cv, ': nullity', len(nsv))
    ok &= len(nsv) == expect10[cv]
    for v in nsv:
        say('    N =', [sp.simplify(e) for e in v[:7]], ' coeffs (J, T) =', [sp.simplify(e) for e in v[7:]])

say('ALL ASSERTED CHECKS PASSED' if ok else 'A CHECK FAILED')

# ---------------- special nodes: where can the nullity jump? -------------------------------------------
from itertools import combinations as _comb


def jump_gcd(A):
    """gcd of the maximal minors (rank = number of rows generically)."""
    G = sp.Integer(0)
    for C in _comb(range(A.cols), A.rows):
        e = sp.factor(A.extract(list(range(A.rows)), list(C)).det())
        if e != 0:
            G = sp.gcd(G, e)
    return sp.factor(G)


G95 = jump_gcd(A95)   # 8 equations, 11 unknowns: nullity 3 iff rank 8
say('stage 9 order 5: gcd of the 8x8 minors:', G95, '(nullity > 3 only at its zeros)')
ok2 = G95.free_symbols <= {x}   # only powers of x != 0: no node c is special
# stage 10: 12 equations, 9 unknowns: nullity 0 iff some 9x9 minor (rows) is nonzero
G = sp.Integer(0)
for R in _comb(range(A10.rows), A10.cols):
    e = sp.factor(A10.extract(list(R), list(range(A10.cols))).det())
    if e != 0:
        G = sp.gcd(G, e)
say('stage 10 order 7: gcd of the 9x9 minors:', sp.factor(G), '(a solution exists only at its zeros)')
ok3 = set(sp.solve(G, c)) <= {0, x}
say('special nodes only c in {0, x} at stage 10:', ok3, '; stage 9 order 5 never jumps:', ok2)
say('FINAL:', 'ALL ASSERTED CHECKS PASSED' if (ok and ok2 and ok3) else 'A CHECK FAILED')
