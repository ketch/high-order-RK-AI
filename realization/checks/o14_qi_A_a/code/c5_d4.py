"""Q5: d_4 = 4. Exact checks (sympy), unit scale c_7 = c_8 = 1."""
import sympy as sp, itertools
from lib import t, J, mat, Q2, qD
w, a, b, s, p, z, u = sp.symbols('w a b s p z u')
q = sp.expand(qD())
# 1. U_4(8) = <q>: q in V_4 killed by r_6: int (1-t) f, r_7: int f, r_8: f(1)
print('int(1-t)q, int q, q(1):', sp.integrate((1 - t)*q, (t, 0, 1)), sp.integrate(q, (t, 0, 1)), q.subs(t, 1))
c = sp.symbols('c0:5')
f = sum(c[i]*t**(i + 1) for i in range(4))
sol = sp.solve([sp.integrate((1 - t)*f, (t, 0, 1)), sp.integrate(f, (t, 0, 1)), f.subs(t, 1)], c[:3], dict=True)
print('kernel of the three functionals on V_4 is the line of q:', sp.factor(f.subs(sol[0])))
# 2. dim Q_2(q_D)
print('det Q_2(q_D) =', sp.factor(mat(Q2(q), 1, 6).det()))
v0 = J(q)
print('v0 = Jq =', sp.factor(v0))
# 3. A2: rank [(t-w)v0, t(t-w)v0, (t-w)Jv0, J^2 v0] on t^2..t^7 must be 4 for all w
M = mat([sp.expand((t - w)*v0), sp.expand(t*(t - w)*v0), sp.expand((t - w)*J(v0)), J(J(v0))], 2, 7)
mins = [sp.factor(M[:, list(cc)].det()) for cc in itertools.combinations(range(6), 4)]
G = None
for m in mins:
    if m != 0:
        G = m if G is None else sp.gcd(G, m)
print('A2: gcd of 4x4 minors (rank 4 for all w iff constant):', G)
# 4. A1: rank [Jv0, tJv0, J^2 v0, (t-a)(t-b) v0] <= 3 (K adds the fifth dimension) => {a,b}
M = mat([J(v0), sp.expand(t*J(v0)), J(J(v0)), sp.expand((t - a)*(t - b)*v0)], 2, 7)
print('A1: rank of the first three:', mat([J(v0), sp.expand(t*J(v0)), J(J(v0))], 2, 7).rank())
mins = [sp.expand(M[:, list(cc)].det()) for cc in itertools.combinations(range(6), 4)]
GB = sp.groebner([m for m in mins if m != 0], a, b, order='lex')
print('A1: Groebner basis in (a,b):', [sp.factor(e) for e in GB.exprs])
# 5. type B (b): rank[g, tg, Jg, mJq, tmq] <= 4, m = t^2 - s t + p, guard s^2-4p != 0
m_ = t**2 - s*t + p
g = J(J(q))
M = mat([g, sp.expand(t*g), J(g), sp.expand(m_*J(q)), sp.expand(t*m_*q)], 2, 7)
mins = [sp.expand(M[:, [cc for cc in range(6) if cc != d]].det()) for d in range(6)]
print('type B (b), all (s,p): Groebner basis =', [sp.factor(e) for e in sp.groebner([x for x in mins if x != 0], s, p, order='lex').exprs])
GB = sp.groebner([x for x in mins if x != 0] + [z*(s**2 - 4*p) - 1], z, s, p, order='lex')
print('type B (b) with la != ka: Groebner basis =', GB.exprs)
# p = 0: add b = mq and Jb (both in t^2P)
bb = sp.expand(m_*q).subs(p, 0)
polys0 = [g, sp.expand(t*g), J(g), sp.expand(m_*J(q)).subs(p, 0), sp.expand(t*m_*q).subs(p, 0), bb, J(bb)]
M0 = mat(polys0, 2, 7)
mins0 = [sp.expand(M0[list(r), [cc for cc in range(6) if cc != d]].det()) for r in itertools.combinations(range(7), 5) for d in range(6)]
print('type B (b), p = 0 (s != 0): Groebner basis =', sp.groebner([x for x in mins0 if x != 0] + [z*s - 1], z, s, order='lex').exprs)
