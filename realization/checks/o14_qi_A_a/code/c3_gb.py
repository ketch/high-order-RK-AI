"""Q4/Gb: rank[g, tg, Jg, mJq, tmq] <= 4 on t^2..t^7, g = J^2 q, m = t^2 - s t + p, q = t(t-1)(t-1/2)(t-k).
Expect p = P/d, s = S/d (gb README) when p != 0, and p = 0 impossible. Exact (sympy)."""
import sympy as sp, itertools, time
from lib import t, J, mat, qII
k, s, p, z = sp.symbols('k s p z')
q = qII(k); m = t**2 - s*t + p
g = J(J(q))
assert sp.expand(J(sp.expand(m*q)) - (m*J(q) - sp.diff(m, t)*g + 2*J(g))) == 0  # Jb = mJq - m'g + 2Jg
polys = [g, sp.expand(t*g), J(g), sp.expand(m*J(q)), sp.expand(t*m*q)]
M = mat(polys, 2, 7)
mins = [sp.expand(M[:, [c for c in range(6) if c != d]].det()) for d in range(6)]
mins = [sp.numer(sp.together(x)) for x in mins if x != 0]
print('number of nonzero 5x5 minors:', len(mins))
cub = 18*k**3 - 39*k**2 + 25*k - 3
guard = k*(k - 1)*cub*p*(s**2 - 4*p)
t0 = time.time()
GB = sp.groebner(mins + [sp.expand(z*guard - 1)], z, s, p, k, order='lex')
print('Groebner basis with guards k(k-1)cub*p*(s^2-4p) != 0 (lex z>s>p>k), %.1f s:' % (time.time() - t0))
gb = [e for e in GB.exprs if not e.has(z)]
for e in gb:
    print('  ', sp.factor(e))
d = 36*k**4 - 432*k**3 + 801*k**2 - 315*k + 31
P = -2*k*(306*k**3 - 669*k**2 + 361*k - 39)
S = ((11682*k**3 - 135441*k**2 + 206868*k + 24123)*P + (198594*k**3 - 353550*k**2 + 123619*k + 105261)*d) / 83669
# test: substitute p = P/d, s = S/d into all minors
ok = all(sp.simplify(sp.together(mm.subs({p: P/d, s: S/d}))) == 0 for mm in mins)
print('README curve (p,s) = (P/d, S/d) satisfies all minors:', ok)
print('gcd(d, P) =', sp.gcd(d, P))
# p = 0 case: add b and Jb (both in t^2P): rank of 7 polynomials <= 4
b = sp.expand(m*q).subs(p, 0); polys0 = [x.subs(p, 0) for x in polys] + [b, J(b)]
M0 = mat(polys0, 2, 7)
mins0 = []
for rows in itertools.combinations(range(7), 5):
    for drop in range(6):
        e = sp.expand(M0[list(rows), [c for c in range(6) if c != drop]].det())
        if e != 0:
            mins0.append(sp.numer(sp.together(e)))
guard0 = k*(k - 1)*cub*s
GB0 = sp.groebner(mins0 + [sp.expand(z*guard0 - 1)], z, s, k, order='lex')
print('p = 0 case, guards k(k-1)cub*s != 0: Groebner basis =', GB0.exprs)
