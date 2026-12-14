"""Steps 2-3: the plane V, type A (v0 = Jq), A2, A1, the node-1 row of R_7(12), and E Section 6 for a general
functional.  Unit x = c_7 = c_8 = 1 (all conditions below are homogeneous under t -> t/x)."""
import sympy as sp
from fl import (t, J, apply, ev, d1, d2, integ, integw, compJ, compT, restrict, mat_of_polys,
                mat_of_polys_lo, minors)

y, w, S, P, c, u, g = sp.symbols('y w S P c u g')
ok = True


def say(*a):
    print(*a, flush=True)


def gcd_all(es, var):
    G = sp.Integer(0)
    for e in es:
        if e != 0:
            G = sp.gcd(G, e)
    return sp.factor(G)


q = sp.expand(t * (t - 1) * (5 * t**2 - 5 * t + 1))
a = J(q)
b = sp.expand((t - y) * q)
say('q =', sp.factor(q), '; a = Jq =', sp.factor(a))

# q, Jq, tq independent (so (x_q)_9 != 0)
r = mat_of_polys([q, J(q), t * q], 5).rank()
say('rank[q, Jq, tq] =', r)
ok &= r == 3

# Jb = ta - Ja - ya
idt = sp.expand(J(b) - (t * a - J(a) - y * a))
say('Jb - (ta - Ja - ya) =', idt)
ok &= idt == 0

# dim(V + JV + tV) = rank[a, b, Ja, ta, tb] in V_6
M = mat_of_polys([a, b, J(a), t * a, t * b], 6)
G = gcd_all(minors(M, 5), y)
say('gcd of the 5x5 minors of [a, b, Ja, ta, tb] (in y):', G)
ok &= sp.Poly(G, y).as_expr().free_symbols <= {y} and set(sp.roots(sp.Poly(G, y)).keys()) <= {0, 1}

# ---- A2: (t-w)v0, t(t-w)v0, (t-w)Jv0, J^2 v0 in t^2 P_5 (coordinates t^2..t^7) ----
v0 = a
A2 = mat_of_polys_lo([(t - w) * v0, t * (t - w) * v0, (t - w) * J(v0), J(J(v0))], 2, 7)
G = gcd_all(minors(A2, 4), w)
say('A2: gcd of the 4x4 minors (in w):', G, '-> rank 4 for every w' if G.is_number and G != 0 else '')
ok &= G.is_number and G != 0
# controls: v0 = t^2 (monomial) has rank <= 3 for every w ((t-w)Jv0 ~ t(t-w)v0); a synthetic set
# [(t-w)t^2, t^3, t^4, t^5] drops rank exactly at w = 0
A2c = mat_of_polys_lo([(t - w) * t**2, t * (t - w) * t**2, (t - w) * J(t**2), J(J(t**2))], 2, 7)
Gc = gcd_all(minors(A2c, 4), w)
say('A2 control (v0 = t^2): gcd of 4x4 minors =', Gc, '(expected 0: rank drop for all w)')
ok &= Gc == 0
Gs = gcd_all(minors(mat_of_polys_lo([(t - w) * t**2, t**3, t**4, t**5], 2, 7), 4), w)
say('synthetic control: gcd =', Gs, '(expected w up to a constant)')
ok &= sp.simplify(Gs / w).is_number

# ---- A1: Jv0, tJv0, J^2 v0, (t^2 - S t + P) v0 rank <= 3 ----
B3 = mat_of_polys_lo([J(v0), t * J(v0), J(J(v0))], 2, 7)
say('A1: rank[Jv0, tJv0, J^2v0] =', B3.rank())
ok &= B3.rank() == 3
A1 = mat_of_polys_lo([J(v0), t * J(v0), J(J(v0)), (t**2 - S * t + P) * v0], 2, 7)
eqs = [e for e in minors(A1, 4) if e != 0]
sol = sp.solve(eqs, [S, P], dict=True)
say('A1: rank <= 3 iff (S, P) in', sol, '  [(t-c12)(t-c13) = t^2 - S t + P]')
ok &= sol == [{S: 1, P: 0}]

# ---- M_6(11) = Ann<v0, tv0, Jv0> = <ev_1, f'(1), f'(0)> on V_6 ----
U611 = [v0, t * v0, J(v0)]
vals = [[apply(F, f) for f in U611] for F in (ev(1, 6), d1(1, 6), d1(0, 6))]
say('ev_1, d_1, d_0 on v0, tv0, Jv0:', vals)
ok &= all(v == 0 for row in vals for v in row)
r1 = mat_of_polys(U611, 6).rank()
r2 = sp.Matrix([ev(1, 6), d1(1, 6), d1(0, 6)]).rank()
say('rank U_6(11) generators =', r1, '; rank of the three functionals =', r2)
ok &= (r1, r2) == (3, 3)

# ---- rows of R_7(m) with node c: N o J, N o (t-c) in M_6(11) ----
Nv = sp.symbols('n1:8')
al = sp.symbols('al0:3')
be = sp.symbols('be0:3')
basis6 = [ev(1, 6), d1(1, 6), d1(0, 6)]
eq = [vv - sum(A_ * B_[i] for A_, B_ in zip(al, basis6)) for i, vv in enumerate(compJ(list(Nv)))]
eq += [vv - sum(A_ * B_[i] for A_, B_ in zip(be, basis6)) for i, vv in enumerate(compT(list(Nv), c))]
unk = list(Nv) + list(al) + list(be)
Mx = sp.Matrix([[sp.diff(e, z) for z in unk] for e in eq])
for cv, expect in [(c, [d1(1, 7), d1(0, 7)]), (1, [d1(1, 7), d2(1, 7), d1(0, 7)]),
                   (0, [d1(1, 7), d2(0, 7), d1(0, 7)])]:
    ns = Mx.subs(c, cv).nullspace()
    sols = sp.Matrix([[sp.simplify(e) for e in v[:7]] for v in ns])
    E = sp.Matrix(expect)
    same = sols.rank(simplify=True) == E.rank() == sp.Matrix.vstack(sols, E).rank(simplify=True)
    say('node c =', cv, ': solution space of N has dim', sols.rank(simplify=True), '; equals the expected span:', same)
    ok &= same

# ---- after the exchange (node 1 at stage 12): U_6(12) contains Jv0, (t-1)v0 ----
U612 = [J(v0), (t - 1) * v0]
Sp4 = U612 + [t * f for f in U612] + [J(f) for f in U612]
r = mat_of_polys(Sp4, 7).rank()
say('dim(U_6 + tU_6 + JU_6) =', r)
ok &= r == 4
vals = [[apply(F, f) for f in Sp4] for F in (d1(0, 7), d1(1, 7), d2(1, 7))]
say('d_0, d_1, d_1^2 kill it:', all(v == 0 for row in vals for v in row))
ok &= all(v == 0 for row in vals for v in row) and sp.Matrix([d1(0, 7), d1(1, 7), d2(1, 7)]).rank() == 3
K = 429 * t**7 - 1287 * t**6 + 1485 * t**5 - 825 * t**4 + 225 * t**3 - 27 * t**2 + t
say("K'(0) =", sp.diff(K, t).subs(t, 0), "(so M_7(12), which kills K, is not inside <f'(0), f'(1)>)")

# ---- E Section 6 for a general functional N = ga f''(1) + bt f'(1) + de f'(0) ----
ga, bt, de = sp.symbols('ga bt de')
N = [ga * p1 + bt * p2 + de * p3 for p1, p2, p3 in zip(d2(1, 7), d1(1, 7), d1(0, 7))]
sig = compT(N, 1)
target = [2 * ga * p1 + bt * p2 - de * p3 for p1, p2, p3 in zip(d1(1, 6), ev(1, 6), d1(0, 6))]
dd = [sp.expand(s1 - s2) for s1, s2 in zip(sig, target)]
say("sigma = r(C-1) acts as 2ga f'(1) + bt ev_1 - de f'(0):", dd == [0] * 6)
ok &= dd == [0] * 6
# (i), (ii) on V_5
i1 = [sp.expand(s1 - s2) for s1, s2 in zip(compT(d1(1, 6), 1), ev(1, 5))]
i2 = compT(d1(0, 6), 0)
say("rho(C-1) acts as ev_1 on V_5:", i1 == [0] * 5, "; kappa C acts as 0 on V_5:", i2 == [0] * 5)
ok &= i1 == [0] * 5 and i2 == [0] * 5
gg = 1 - 1 / u
N9 = [p + gg * r_ for p, r_ in zip(d1(1, 5), d1(0, 5))]
R511 = sp.Matrix([integ(1, 5), ev(1, 5), N9, d1(1, 5), d1(0, 5)])
say('rank of the functionals of R_5(11) = <r7, r8, r9, rho, kappa> on V_5:', R511.rank(simplify=True),
    '(kernel spanned by z = r9 - rho - g kappa)')
ok &= R511.rank(simplify=True) == 4
# check N9 kills V (stage 9 functional with node u)
vals = [sp.simplify(apply(N9, f)) for f in (J(q), (t - u) * q)]
say('N9 = f\'(1) + (1-1/u) f\'(0) kills Jq, (t-u)q:', vals)
ok &= vals == [0, 0]
# r9 (C - u) = p r6 + q r7 + t' r8 on V_4
pp, qq, tt = sp.symbols('pp qq tt')
lhs = compT(N9, u)
rhs = [pp * A_ + qq * B_ + tt * C_ for A_, B_, C_ in zip(integw(1, 4), integ(1, 4), ev(1, 4))]
sol = sp.solve([sp.together(l - r_) for l, r_ in zip(lhs, rhs)], [pp, qq, tt], dict=True)
say('r9(C-u) = p r6 + q r7 + t r8 with', {k: sp.factor(v) for k, v in sol[0].items()})
ok &= len(sol) == 1 and sp.solve(sol[0][qq], u) == [1]
say('-> q = 0 only for u = 1, which is excluded (Lemma 1: c_9 != c_8 = 1)')

say('ALL ASSERTED CHECKS PASSED' if ok else 'A CHECK FAILED')
