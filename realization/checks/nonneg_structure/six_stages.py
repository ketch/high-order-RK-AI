"""Order 5, six stages, A >= 0, b >= 0: exact exclusion of the main case |S1| = 2, beta != 0 on S1, by real algebra (nlsat in z3),
instead of the sign discussion of NOTES.md, Sections 4.5 and 4.6. (The other cases are rederived by hand in CHECK.md.)
Setting: S1 = {2,o}, o = 3 or 4, c_2 = c_o = g, f = first stage of N2 (4 or 3), e = c_f, x = c_5, d = c_6; b = 0 on S1; beta = bA.
Unknowns: bf b5 b6; a = a_5f; Bf = beta_f, B5 = beta_5 = b6 a65; G = beta_2+beta_o; om = beta_4 a_43 (0 if o = 3);
s5 = a_52+a_5o; S6 = b6 (a_62+a_6o); yk = (Az)_k, Y6 = b6 y_6.
Only necessary conditions are used; first columns of A enter only through sigma_f <= e and 0 < z_3 <= g^2/2 (o = 3).
Needs the program z3 (4.15.3 used). Run: python3 six_stages.py"""
import subprocess, sys, tempfile, os, time, random
import sympy as sp
from sympy import Rational as Q, symbols, together, fraction, Poly
from fractions import Fraction as Fr
g, e, x, d, bf, b5, b6, a, Bf, B5, G, om, s5, S6, yf, y5, Y6 = VARS = symbols('g e x d bf b5 b6 a Bf B5 G om s5 S6 yf y5 Y6')
K = lambda t: 1-4*t+5*t*t
w = lambda c: c*(c-g)
r1, r2, r3, r4 = (1-2*g)/12, (8-15*g)/120, (3-5*g)/60, (2-5*g)/120
def raw(o):
    """(equations, strict, weak) in the unknowns above"""
    E = [bf*e**k+b5*x**k+b6*d**k-Q(1, k+1) for k in range(1, 5)]                       # b c^k, k = 1..4
    E += [G*g**k+Bf*e**k+B5*x**k-Q(1, (k+1)*(k+2)) for k in (1, 2, 3)]                 # beta c^k
    E += [s5*g+a*e-x**2/2, G*g-bf*e**2/2-b5*s5*g-S6*g]                                 # (Ac)_5 = x^2/2; G = sum b_k sigma_k
    E += [d*r1-r2-b5*a*w(e)*(d-x)]                                                     # b A w = r1, b C A w = r2
    E += [om*w(e)+B5*a*w(e)-r4]                                                        # beta A w = r4
    E += [bf*yf+b5*y5+Y6, bf*e*yf+b5*x*y5+d*Y6]                                        # b y = b C y = 0
    W = [bf, b5, 1-bf-b5-b6, a, Bf, B5, om, s5, S6, 2*g-e, Bf-b5*a, 2*y5+s5*g**2, 2*Y6+S6*g**2]
    if o == 3: E += [om, Bf*yf+B5*y5-G*g**3/4]; W += [e**2*g-4*yf, e**2*g+4*yf, s5*g**2-2*y5, S6*g**2-2*Y6]
    else: E += [4*yf+e**2*g, Bf*yf+B5*y5-g/2*(G*g**2/2-om*e)]; W += [G*g**2/2-om*e]
    return E, [g, e, x, d, b6, G], W
def poly(f, vs):
    T = ['(* '+' '.join([str(int(q)) if q >= 0 else '(- %d)' % -q]+[str(v) for v, n in zip(vs, m) for _ in range(n)]+['1'])+')' for m, q in Poly(f, *vs).clear_denoms()[1].terms()]
    return '(+ 0 '+' '.join(T)+')'
def solve(name, vs, E, S, W, NE=(), T=50, expect='unsat', quiet=False):
    """E = 0, S > 0, W >= 0, NE != 0 for rational functions. Each is factored; a sign condition becomes a Boolean condition on the signs
    of the irreducible factors. Every denominator is asserted to be nonzero (the callers justify this)."""
    L = []; dens = set()
    for rel, lst in (('=', E), ('>', S), ('>=', W), ('ne', NE)):
        for ex in lst:
            n, m = fraction(sp.cancel(together(ex))); cn, fn = sp.factor_list(n); cm, fm = sp.factor_list(m); dens |= {f for f, _ in fm}
            zero = '(or false false '+' '.join(f'(= {poly(f, vs)} 0)' for f, _ in fn)+')' if n != 0 else 'true'
            neg = 'true' if cn*cm < 0 else 'false'                                     # parity of the number of negative factors
            for f, k in fn+fm:
                if k % 2: neg = f'(xor {neg} (< {poly(f, vs)} 0))'
            L.append({'=': zero, 'ne': f'(not {zero})', '>': f'(and (not {zero}) (not {neg}))', '>=': f'(or {zero} (not {neg}))'}[rel])
    L = [f'(assert {q})' for q in L+[f'(not (= {poly(f, vs)} 0))' for f in dens]]
    with tempfile.TemporaryDirectory() as D:
        fn = os.path.join(D, 'p.smt2'); open(fn, 'w').write('\n'.join(['(set-logic QF_NRA)']+[f'(declare-const {v} Real)' for v in vs]+L+['(check-sat)']))
        t = time.time(); r = subprocess.run(['z3', '-T:%d' % T, '-memory:900', fn], capture_output=True, text=True).stdout.split()[0]
    if not quiet: print('  %-58s %s  %.2f s   denominators: %s' % (name, r, time.time()-t, ', '.join(sorted(map(str, dens)))), flush=True)
    assert r == expect, (name, r); return r
N = lambda u, v: Q(1, 4)-(u+v)/3+u*v/2                # int t(t-u)(t-v)
M = lambda u, v: Q(1, 5)-(u+v)/4+u*v/3                # int t^2(t-u)(t-v)
RAD = lambda u: 10*u*u-12*u+3
def elim(o, kind):
    """values of the unknowns, solved from the equations, for g, e, x, d with e != x, e != g, x != g"""
    V = {}
    if kind == 'gen': D = M(e, x)/N(e, x); V.update({d: D, bf: N(x, D)/(e*(e-x)*(e-D)), b5: N(e, D)/(x*(x-e)*(x-D)), b6: N(e, x)/(D*(D-e)*(D-x))})
    if kind == 'bf=0': D = Q(6, 5)-x; V.update({d: D, bf: Q(0), b5: (D/2-Q(1, 3))/(x*(D-x)), b6: (x/2-Q(1, 3))/(D*(x-D))})
    if kind == 'b5=0': D = Q(6, 5)-e; V.update({d: D, b5: Q(0), bf: (D/2-Q(1, 3))/(e*(D-e)), b6: (e/2-Q(1, 3))/(D*(e-D))})
    if kind == 'e=d': V.update({d: e, bf: bf, b5: (e/2-Q(1, 3))/(x*(e-x)), b6: (x/2-Q(1, 3))/(e*(x-e))-bf})
    V = {k: sp.factor(v) for k, v in V.items()}; D = V[d]
    V[Bf] = sp.factor((x*r1-r3)/(w(e)*(x-e))); V[B5] = sp.factor((r3-e*r1)/(w(x)*(x-e)))
    V[a] = a if kind == 'b5=0' else sp.factor((D*r1-r2)/(V[b5]*(D-x)*w(e)))
    V[G] = sp.factor((Q(1, 6)-V[Bf]*e-V[B5]*x)/g); V[s5] = sp.factor((x**2/2-V[a]*e)/g); V[S6] = sp.factor(V[G]-V[bf]*e**2/(2*g)-V[b5]*V[s5])
    V[om] = Q(0) if o == 3 else sp.factor(r4/w(e)-V[B5]*V[a])
    R = V[G]*g**3/4 if o == 3 else g/2*(V[G]*g**2/2-V[om]*e)        # beta_f y_f + beta_5 y_5
    if kind == 'gen':                                              # (bf yf, b5 y5, Y6) = t (pf, p5, p6)
        pf, p5, p6 = 1/((e-x)*(e-D)), 1/((x-e)*(x-D)), 1/((D-e)*(D-x))
        t = R/(V[Bf]*pf/V[bf]+V[B5]*p5/V[b5]) if o == 3 else -e**2*g/4*V[bf]/pf     # o = 3: R > 0, so the bracket is not zero
        V[yf], V[y5], V[Y6] = t*pf/V[bf], t*p5/V[b5], t*p6
    if kind in ('bf=0', 'e=d'): V[y5] = Q(0); V[yf] = R/V[Bf] if o == 3 else -e**2*g/4; V[Y6] = -V[bf]*V[yf]
    if kind == 'b5=0': V[yf] = V[Y6] = Q(0); V[y5] = R/V[B5]        # o = 3 only
    return {k: sp.factor(v) for k, v in V.items()}
def substituted(o, kind, more=None):
    V = elim(o, kind); f = lambda p: sp.cancel(together(sp.sympify(p).subs(V, simultaneous=True).subs(more or {}))); E, S, W = raw(o); return [list(map(f, q)) for q in (E, S, W)]
# ---- control: rebuild full tableaux from the formulas and test all 17 conditions from the trees
def control():
    from gamma_paper import trees, weights, dens
    random.seed(3); cnt = 0
    for o, n in ((3, 12), (4, 12)):
        V = elim(o, 'gen')
        while n:
            q = Q(random.randint(1, 60), random.randint(20, 60)); X = Q(random.randint(1, 60), random.randint(20, 60)); z = Q(random.randint(1, 9), 10)
            P = {g: q, e: q/(2*K(q)), x: X} if o == 3 else {e: q, g: q/(2*K(q)), x: X}
            try: v = {k: sp.nsimplify(u.subs(P)) for k, u in V.items()}
            except ZeroDivisionError: continue
            if any(not u.is_rational for u in v.values()) or 0 in (v[bf], v[b5], v[b6]): continue
            v.update(P); gg, ee = P[g], P[e]; z2 = -gg**2/2
            assert all(p.subs(v) == 0 for p in raw(o)[0])           # all raw equations hold
            fr = lambda u: Fr(int(sp.Rational(u).p), int(sp.Rational(u).q)); A = [[Q(0)]*6 for _ in range(6)]
            split = lambda s, y: ((z*s-y)/(z-z2), (y-s*z2)/(z-z2))  # entries in columns 2, o with sum s and (Az) = y
            F, O = (3, 2) if o == 3 else (2, 3)                     # zero-based stages f, o
            A[1][0] = gg
            if o == 3: A[2][1] = (z+gg**2/2)/gg; A[3][1], A[3][2] = split(ee**2/(2*gg), v[yf])
            else:
                A[2][1] = ee**2/(2*gg); bo = -v[G]*z2/(z-z2); A[3][2] = v[om]/bo; A[3][1] = (z+gg**2/2-A[3][2]*ee)/gg
            A[4][1], A[4][O] = split(v[s5], v[y5]); A[5][1], A[5][O] = split(v[S6]/v[b6], v[Y6]/v[b6])
            A[4][F] = v[a]; A[5][F] = (v[Bf]-v[b5]*v[a])/v[b6]; A[5][4] = v[B5]/v[b6]
            for i, c in enumerate((0, gg, gg if o == 3 else ee, ee if o == 3 else gg, X, v[d])): A[i][0] = c-sum(A[i][1:])
            b = [1-v[bf]-v[b5]-v[b6], Q(0), Q(0), Q(0), v[b5], v[b6]]; b[F] = v[bf]
            AA = [[fr(u) for u in r] for r in A]; bb = [fr(u) for u in b]
            assert all(sum(p*r for p, r in zip(bb, weights(t, AA))) == Fr(1, dens(t)) for k in range(1, 6) for t in trees(k)); cnt += 1; n -= 1
    print('control: %d random members rebuilt from the formulas satisfy all raw equations and all 17 order conditions exactly' % cnt)
if __name__ == '__main__':
    control(); allv = list(VARS)
    for o in (3, 4):
        print('o =', o); E, S, W = raw(o); dist = [e-x, e-d, x-d]
        sub = lambda s, L: [sp.sympify(p).subs(s) for p in L]
        def direct(name, s, E1=(), NE=()):
            solve(name, [v for v in allv if v not in s], sub(s, E)+list(E1), sub(s, S), sub(s, W), NE)
        # special positions, all unknowns kept; the equations E1 are consequences, added to help the solver:
        # bw = beta_f w_f + beta_5 w_5 = r1, b(Cw) = r3; two nonzero nodes of b are the Radau nodes (sum 6/5, zeros of RAD)
        direct('e = g; e, x, d different', {e: g}, NE=[g-x, g-d, x-d])
        # x = g: beta_f w_f = r1 and e r1 = r3, so e = r3/r1 (r1 = 0 = r3 is impossible) and b, d, Bf, a are functions of g; B5 remains
        X0 = {e: r3/r1, x: g}; D0 = M(e, x)/N(e, x); Z = {d: D0, bf: N(x, D0)/(e*(e-x)*(e-D0)), b5: N(e, D0)/(x*(x-e)*(x-D0)), b6: N(e, x)/(D0*(D0-e)*(D0-x))}
        Z = {k: sp.cancel(q.subs(X0)) for k, q in Z.items()}; print('  x = g: d =', Z[d], ' b5 =', sp.factor(Z[b5])); assert Z[d] == 1
        f = lambda L: [sp.cancel(sp.sympify(p).subs(Z).subs(X0)) for p in L]
        E0, S0, W0 = f(E), f(S), f(W); solve('x = g; e, x, d different', [g, a, Bf, B5, G, om, s5, S6, yf, y5, Y6], E0+f([Bf*w(e)-r1]), S0, W0, f([e-g, e-d, g-d]))
        # e = x: Radau nodes e, d = 6/5-e, and e r1 = r3, i.e. g = (5e-3)/(10e-5)
        g1 = (5*e-3)/(10*e-5); assert sp.cancel((e*r1-r3).subs(g, g1)) == 0; f = lambda L: [sp.cancel(sp.sympify(p).subs({x: e, d: Q(6, 5)-e}).subs(g, g1)) for p in L]
        solve('e = x', [e, bf, b5, b6, a, Bf, B5, G, om, s5, S6, yf, y5, Y6], [RAD(e)]+f(E+[(Bf+B5)*w(e)-r1]), f(S), f(W))
        direct('x = d', {x: Q(6, 5)-e, d: Q(6, 5)-e}, [RAD(e), (Q(6, 5)-e)*r1-r2])
        direct('e = d = g', {e: g, d: g, x: Q(6, 5)-g}, [RAD(g), r4]); direct('e = d, x = g', {e: Q(6, 5)-g, d: Q(6, 5)-g, x: g}, [RAD(g), y5])
        # from here on g != e, g != x, e != x, x != d
        base = [e-x, e-g, x-g]
        for kind in ('bf=0', 'b5=0', 'e=d'):
            if kind == 'b5=0' and o == 4: direct('b5 = 0; e, x, d different', {b5: 0}, NE=dist); continue
            E1, S1, W1 = substituted(o, kind); rad = [RAD(e if kind == 'b5=0' else x)]+([x+e-Q(6, 5)] if kind == 'e=d' else [])
            ne = base+([e-Q(6, 5)+x] if kind != 'e=d' else [])
            solve(kind+(', Radau nodes'), [g, e, x]+([a] if kind == 'b5=0' else [bf] if kind == 'e=d' else []), E1+rad, S1, W1, ne)
        # e, x, d different, all b > 0. Factor the remaining equation.
        V = elim(o, 'gen'); H = 10*e*x-5*e-5*x+3
        assert sp.factor(V[G]-H/(60*g*(e-g)*(x-g))) == 0            # so H != 0
        rel = sp.factor(r4/w(e)-V[B5]*V[a]) if o == 3 else sp.factor(V[Bf]*V[yf]+V[B5]*V[y5]-g/2*(V[G]*g**2/2-V[om]*e)); print('  remaining equation: 0 =', rel)
        u, v = (g, e) if o == 3 else (e, g)                         # v = u/(2K(u))
        assert sp.cancel(rel/(H*(2*K(u)*v-u))).free_symbols and sp.rem(Poly(fraction(rel)[0], v), Poly(2*K(u)*v-u, v)).is_zero
        c, L = sp.factor_list(fraction(rel)[0]); assert {sp.Poly(q, g, e, x).monic() for q, _ in L if q != g} == {Poly(H, g, e, x).monic(), Poly(2*K(u)*v-u, g, e, x).monic()}
        E1, S1, W1 = substituted(o, 'gen', {v: u/(2*K(u))})
        assert all(p == 0 for p in E1)                              # the two-parameter family solves everything
        ss = {v: u/(2*K(u))}; R0 = raw(o)[2]; f = lambda q: sp.cancel(sp.sympify(q).subs(ss)); ne = [f(q) for q in base]
        C = {str(r): q for r, q in zip(R0, W1) if not r.has(S6) and r != 1-bf-b5-b6}     # conditions on row 6, columns 2 and o, and b_1 >= 0 are not needed
        S2 = [u, x]+S1+[f(V[q]) for q in (bf, b5)]; cuts = [Q(k, 100) for k in (0, 10, 20, 27, 28, 29, 30, 40, 50, 65, 85, 101, 200)]; xc = [Q(k, 100) for k in (0, 50, 60, 70, 80, 85, 90, 100, 200)]
        run = lambda W2, B, want, nm, T=10: solve(nm, [u, x], [], S2, W2+B, ne, T=T, expect=want, quiet=True)
        box = lambda t, lo, hi: [t-lo]+([hi-t] if hi is not None else [])                # closed boxes that cover u, x > 0
        n = 0
        for lo, hi in zip(cuts, cuts[1:]+[None]):
            fine = o == 3 and Q(27, 100) <= lo < Q(3, 10)
            for X in ([box(x, *q) for q in zip(xc, xc[1:]+[None])] if fine else [[f(x-e)], [f(e-x)]]): run(list(C.values()), box(u, lo, hi)+X, 'unsat', 'family'); n += 1
        print('  e, x, d different, b > 0, %s = %s/(2K(%s)): unsat in all %d boxes that cover %s, x > 0' % (v, u, u, n, u))
        # control of the encoding: without one of the conditions there are solutions; compare with exact evaluation at random rational points
        random.seed(5); pts = [{u: Q(random.randint(1, 1200), 1000), x: Q(random.randint(1, 1200), 1000)} for _ in range(4000)]
        lam = {k: sp.lambdify((u, x), q) for k, q in C.items()}; lS = [sp.lambdify((u, x), q) for q in S2]; found = {}
        for p in pts:
            a0, x0 = float(p[u]), float(p[x])
            try: bad = [k for k, q in lam.items() if q(a0, x0) < 0]; ok = all(q(a0, x0) > 0 for q in lS)
            except ZeroDivisionError: continue
            assert not (ok and not bad)
            if ok and len(bad) == 1: found.setdefault(bad[0], p)
        for k, p in found.items(): run([q for r, q in C.items() if r != k], box(u, p[u], p[u])+box(x, p[x], p[x]), 'sat', 'control')
        print('  control: points found that violate only one condition, confirmed "sat" without it:', {k: (str(p[u]), str(p[x])) for k, p in found.items()}); assert found
    print('all cases excluded')
