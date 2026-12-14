"""Step 4: type B for d_4 = 4 (unit c_7 = c_8 = 1), with positive controls.

One node w:   J^2q, tJ^2q, J^3q, (t-w)Jq, t(t-w)Jq  in U_7(12) cap t^2P (dim 4).
Two nodes:    J^2q, tJ^2q, J^3q, mJq, tmq            in U_7(12) cap t^2P, m = (t-la)(t-ka) = t^2 - s t + p;
              if p = 0 also mq is in t^2P, so six polynomials there.
"""
import sys
import sympy as sp
from fl import t, J, mat_of_polys_lo, minors

w, s, p, k = sp.symbols('w s p k')
ok = True


def say(*a):
    print(*a, flush=True)


def gcd_all(es):
    G = sp.Integer(0)
    for e in es:
        if e != 0:
            G = sp.gcd(G, e)
    return sp.factor(G)


def one_node(q):
    g = J(J(q))
    polys = [g, t * g, J(g), (t - w) * J(q), t * (t - w) * J(q)]
    M = mat_of_polys_lo(polys, 2, 7)
    return gcd_all(minors(M, 5)), M


def two_nodes(q):
    g = J(J(q))
    m = t**2 - s * t + p
    polys = [g, t * g, J(g), sp.expand(m * J(q)), sp.expand(t * m * q)]
    M = mat_of_polys_lo(polys, 2, 7)
    eqs = [e for e in minors(M, 5) if e != 0]
    GB = sp.groebner(eqs, s, p, order='lex')
    return eqs, GB, M


def solve_gb(GB):
    return sp.solve(list(GB.exprs), [s, p], dict=True)


qD = sp.expand(t * (t - 1) * (5 * t**2 - 5 * t + 1))

# ---------------- d_4 = 4 -------------------------------------------------------------------------
G1, _ = one_node(qD)
say('d_4 = 4, one node: gcd of 5x5 minors in w:', G1)
eqs, GB, M2 = two_nodes(qD)
say('d_4 = 4, two nodes: lex Groebner basis of the 5x5 minors (s > p):', [sp.factor(e) for e in GB.exprs])
sols = solve_gb(GB)
say('  solutions (s, p):', sols)
ok &= sorted([(d[s], d[p]) for d in sols]) == [(1, 0), (2, 1)]
# multiplicity/scheme: report the ideal; the variety is what matters
for d in sols:
    mm = sp.factor(t**2 - d[s] * t + d[p])
    say('  m =', mm, ': la = ka' if sp.discriminant(t**2 - d[s] * t + d[p], t) == 0 else ': la != ka, p = %s' % d[p])
# p = 0 case: add mq (in t^2P when p = 0)
g = J(J(qD))
for (sv, pv) in [(1, 0)]:
    m = t**2 - sv * t + pv
    six = [g, t * g, J(g), sp.expand(m * J(qD)), sp.expand(t * m * qD), sp.expand(m * qD)]
    r6 = mat_of_polys_lo(six, 2, 7).rank()
    r5 = mat_of_polys_lo(six[:5], 2, 7).rank()
    say('  (s,p) = (%s,%s): rank of the five = %d, with mq added = %d (must be <= 4)' % (sv, pv, r5, r6))
    ok &= r5 == 4 and r6 == 5
# general p = 0: six polynomials, all s
six_s = [g, t * g, J(g), sp.expand((t**2 - s * t) * J(qD)), sp.expand(t * (t**2 - s * t) * qD),
         sp.expand((t**2 - s * t) * qD)]
M6 = mat_of_polys_lo(six_s, 2, 7)
Gp0 = gcd_all(minors(M6, 5))
say('  p = 0, any s: gcd of 5x5 minors of the six =', Gp0, '(nonzero constant: rank 5 > 4 for all s)')
ok &= Gp0.is_number and Gp0 != 0

# ---------------- positive controls -----------------------------------------------------------------
# (1) the solution (2,1) above is itself a rank drop; check it directly
r = mat_of_polys_lo([g, t * g, J(g), sp.expand((t - 1)**2 * J(qD)), sp.expand(t * (t - 1)**2 * qD)], 2, 7).rank()
say('control: rank at m = (t-1)^2 is', r, '(drop to 4 expected)')
ok &= r == 4
# (2) opening I, q = t^2(t-1)^2: one node rank <= 4 iff w in {0, 1} (o14_qi_A_a 2.2, eta = 1)
GI, _ = one_node(sp.expand(t**2 * (t - 1)**2))
say('control opening I one node: gcd =', GI)
# (3) opening II at k = 1/3 (off the cubic 18k^3-39k^2+25k-3): two nodes must have a genuine solution with
#     la != ka (family Gb: s, p rational in k)
kv = sp.Rational(1, 3)
qII = sp.expand(t * (t - 1) * (t - sp.Rational(1, 2)) * (t - kv))
eqsII, GBII, _ = two_nodes(qII)
solII = solve_gb(GBII)
say('control opening II, k = 1/3: solutions (s, p) =', solII)
gen = [d for d in solII if (d[s]**2 - 4 * d[p]) != 0 and d[p] != 0]
say('  solutions with la != ka and p != 0:', gen)
ok &= len(gen) >= 1
for d in gen:
    m = t**2 - d[s] * t + d[p]
    r = mat_of_polys_lo([J(J(qII)), t * J(J(qII)), J(J(J(qII))), sp.expand(m * J(qII)),
                         sp.expand(t * m * qII)], 2, 7).rank()
    say('  direct rank at this point:', r)
    ok &= r <= 4

say('ALL ASSERTED CHECKS PASSED' if ok else 'A CHECK FAILED')
sys.exit(0 if ok else 1)
