"""Step 5: rho2, rho3 of the chart R (default 1345, any 4 of the rows 1..5) factor as
   rho2 = -k^4 (b-12)(b-6) rho2',   rho3 = k^5 (b-12)(b-6) rho3',
with rho2', rho3' binary forms of degree 5 in (c, k) over Z[b].  With gamma = c/k (k != 0):
   rho2' = k^5 r2(b, gamma),  rho3' = k^5 r3(b, gamma),
so at every solution b in {6, 12} or Res_gamma(r2, r3)(b) = 0 (formal degrees (5,5); the Sylvester
determinant vanishes at every common root, whatever the leading coefficients).
This script checks the factorizations, computes R23(b) = Res_gamma(r2, r3) exactly and factors it.
Usage: python3 s5_homog.py [R]"""
import sys, pickle
import sympy as S

Rkey = tuple(int(ch) for ch in (sys.argv[1] if len(sys.argv) > 1 else '1345'))
d = pickle.load(open('rho.pkl', 'rb'))
b, k, c, gm = S.symbols('b k c gamma')
ch = d['charts'][Rkey]
rho = {nm: S.Poly(sum(cf * b**m[0] * k**m[1] * c**m[2] for m, cf in ch['polys'][nm].items()), b, k, c)
       for nm in ('rho1', 'rho2', 'rho3', 'eps')}
out = {}
for nm in ('rho2', 'rho3'):
    q, r = S.div(rho[nm], S.Poly(k**4 * (b - 12) * (b - 6), b, k, c))
    assert r.is_zero
    # q (= +-rho' times possibly a further power of k) must be a binary form in (c, k) over Z[b]
    degs = {m[1] + m[2] for m in q.monoms()}
    print(nm, ': quotient by k^4 (b-12)(b-6) has (c,k)-degrees', sorted(degs))
    assert len(degs) == 1
    dd = degs.pop()
    rr = S.Poly(S.expand(q.as_expr().subs(c, gm * k) / k**dd), b, gm)
    assert not rr.as_expr().has(k)
    out[nm] = rr
    print('  r(b, gamma): degree in gamma', rr.degree(gm), ', in b', rr.degree(b))
    print('  r =', S.factor(rr.as_expr()))
r2, r3 = out['rho2'], out['rho3']
R23 = S.Poly(S.resultant(r2.as_expr(), r3.as_expr(), gm), b)
print('Res_gamma(r2, r3) degree', R23.degree())
print('factored:', S.factor(R23.as_expr()))
pickle.dump(dict(r2=str(r2.as_expr()), r3=str(r3.as_expr()), R23=str(R23.as_expr())), open('homog_%s.pkl' % ''.join(map(str, Rkey)), 'wb'))
