"""Step 8 (cross-check modulo a prime, [M]): msolve input for the direct system WITHOUT E13 and saturated
only by k (T k - 1 = 0), i.e. exactly the hypotheses used by cert_v2f4.py.  Its eliminant in b must divide
a power of (b-6)(b-7)(b-8)(b-10)(b-11)(b-12)(17b^3-199b^2+96b+3312).
Usage: python3 s8_msolve_cross.py P [sat]   -> cross_P.ms   (sat: also saturate by c Y (Y-c)(b-10)(b-11)(b-12))
Coefficients are reduced modulo P before writing; no parentheses are written."""
import sys
import sympy as S
from v2lib import full_system, G, lam, X, Y, c, k, b

P = int(sys.argv[1])
sat = len(sys.argv) > 2 and sys.argv[2] == 'sat'
T = S.Symbol('T')
eqs = full_system(with_E13=False)
nz = k * c * Y * (Y - c) * (b - 10) * (b - 11) * (b - 12) if sat else k
eqs.append(S.expand(T * nz - 1))
vars_ = (T,) + tuple(G[1:]) + (lam, X, Y, c, k, b)
lines = []
for e in eqs:
    p = S.Poly(e, *vars_, domain=S.QQ).clear_denoms(convert=True)[1]
    terms = []
    for mon, cf in p.terms():
        cm = int(cf) % P
        if cm == 0:
            continue
        mono = '*'.join('%s^%d' % (v, d) if d > 1 else str(v) for v, d in zip(vars_, mon) if d)
        terms.append(str(cm) + ('*' + mono if mono else ''))
    s = '+'.join(terms)
    assert '(' not in s and ')' not in s
    lines.append(s)
name = 'cross_%d%s.ms' % (P, '_sat' if sat else '')
open(name, 'w').write(','.join(map(str, vars_)) + '\n%d\n' % P + ',\n'.join(lines) + '\n')
print('wrote', name, 'with', len(lines), 'polynomials')
