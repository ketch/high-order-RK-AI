"""Step 1: endpoint relation, recurrence and the curve P_m (README Sec. 8, first parts)."""
import pickle
import sympy as S
from s8lib import b, k, t, Fcoef, Fpoly, Jt, phys, middle_rows, prim

out = {}
for m in (1, 2):
    F = Fpoly(m)
    a_, d_ = -(m + 1), 7 * (6 - b)          # units k = 1
    lhs = t * (t - 1) * F
    rhs = (a_ + b * t) * Jt(F) + d_ * Jt(Jt(F))
    assert S.expand(lhs - rhs) == 0
    # physical form with general k: t(t-k)f = (-k(m+1) + b t) J f + 7(6-b) J^2 f
    f = sum(c_ * t**i for i, c_ in enumerate(phys(m)))
    assert S.expand(t * (t - k) * f - ((-k * (m + 1) + b * t) * Jt(f) + 7 * (6 - b) * Jt(Jt(f)))) == 0
    F5 = S.factor(Fcoef(m)[5])
    print('m', m, 'F_5 =', F5, flush=True)
    # uniqueness of (a, b, d) given f: the relation is linear in (a,b,d); check rank 3 generically
    rows = middle_rows(phys(m), ((0, 1), (1, 1), (0, 2), (1, 2), (0, 3)))
    det = S.Matrix(rows).det(method='berkowitz')
    fl = S.factor_list(S.expand(det))
    print('m', m, 'det factor list (degree data):',
          [(S.Poly(q, b, k).total_degree(), S.degree(q, b), S.degree(q, k), e) for q, e in fl[1]], 'const', fl[0], flush=True)
    mixed = [q for q, e in fl[1] if q.has(b) and q.has(k)]
    assert len(mixed) == 1
    P = prim(mixed[0], (b, k))
    print('m', m, 'P_m total degree', P.total_degree(), 'deg_k', P.degree(k), 'deg_b', P.degree(b),
          'LC_k', S.Poly(P.as_expr(), k).LC(), flush=True)
    others = [q for q, e in fl[1] if q not in mixed]
    print('m', m, 'other factors', others, flush=True)
    out[m] = P.as_expr()
with open('Pm.pkl', 'wb') as fh:
    pickle.dump({m: str(v) for m, v in out.items()}, fh)
print('done')
