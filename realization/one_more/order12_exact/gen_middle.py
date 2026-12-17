"""msolve input for the MIDDLE system (found here, see NOTES.md): unknowns v6, v8, a, v10, d;
equations E2, E3 (main factors), pair(q^2, JF) = pair(s q^2, JF) = pair(30 J q^2, JF) = 0, F = a^5 f5(t/a).
(The functional h -> Lambda_F(J h), Lambda_F(g) = int_0^1 g(s) F(1-s) ds, must be a multiple of D_d on s^2 P_3.)
x11 does not enter; h8, rho, sig are then rational in x11.
python3 gen_middle.py OUT PRIME [--fix VAR=VALUE] [--last VAR]   (PRIME 0: integer coefficients, char 0)"""
import sys, time, pickle, os, sympy as sp
from reduced import *
from model import beta
out, prime = sys.argv[1], int(sys.argv[2])
args = sys.argv[3:]
v6 = sp.Symbol('v6')
T0 = time.time()
cache = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'middle_eqs.pkl')
if os.path.exists(cache):
    E, prod = pickle.load(open(cache, 'rb'))
else:
    B = build(v6)
    spur = set()
    def main_factor(e, keep_var):
        n, _ = sp.fraction(sp.together(e)); fl = sp.factor_list(sp.expand(n))[1]; main = sp.Integer(1)
        for f, m in fl:
            P = sp.Poly(f, v6, v8, a, v10, d)
            if P.degree(keep_var) > 0: main *= f
            elif P.degree(a) == 0 and P.degree(v10) == 0 and P.degree(d) == 0 and not P.is_ground: spur.add(sp.expand(f))
        return sp.expand(main)
    E2 = main_factor(B['E2'], a); print('E2', time.time()-T0, flush=True)
    E3 = main_factor(B['E3'], v10); print('E3', time.time()-T0, flush=True)
    f5 = sp.together(B['F'].subs(t, a*tau)); n5, d5 = sp.fraction(f5); P5 = sp.Poly(sp.expand(n5), tau); cs = P5.all_coeffs()
    g = cs[0]
    for c in cs[1:]: g = sp.gcd(g, c)
    for f, m in sp.factor_list(g)[1]:
        P = sp.Poly(f, v6, v8, a, v10, d)
        if P.degree(a) == 0 and P.degree(v10) == 0 and P.degree(d) == 0 and not P.is_ground: spur.add(sp.expand(f))
    cs = [sp.expand(sp.cancel(c/g)) for c in cs][::-1]
    print('f5', time.time()-T0, flush=True)
    fc = [c*a**(5-k) for k, c in enumerate(cs)]               # F(t) = sum fc[k] t^k
    JFc = [sp.Integer(0)]+[c/(k+1) for k, c in enumerate(fc)]
    q = s*(s-d)
    def pr(gg, coeffs):
        gc = sp.Poly(sp.expand(gg), s).all_coeffs()[::-1]
        return sum(gi*fj*beta(i, j) for i, gi in enumerate(gc) for j, fj in enumerate(coeffs))
    M = [sp.expand(sp.fraction(sp.together(pr(w, JFc)))[0]) for w in (q**2, s*q**2, s**3*(6*s**2-15*d*s+10*d**2))]
    E = [E2, E3]+M
    spur |= {v6, v8, v8-1, v6-1, v8-v6}
    prod = a*d*cs[5]
    for f in spur: prod *= f
    pickle.dump((E, prod), open(cache, 'wb'))
    print('built', time.time()-T0, 'spurious factors', spur, flush=True)
fix = {}; last = None
for x in args:
    if x.startswith('--fix'): pass
    elif '=' in x: k, v = x.split('='); fix[sp.Symbol(k)] = sp.Rational(v)
    elif x.startswith('--last'): pass
    else: last = sp.Symbol(x)
zz = sp.Symbol('zz')
vs = [x for x in (zz, v6, v8, a, v10, d) if x not in fix and x != last]+([last] if last else [])
Es = [sp.expand(e.subs(fix)) for e in E]+[sp.expand(zz*prod.subs(fix)-1)]
def fmt(e):
    P = sp.Poly(e, *vs)
    den = sp.ilcm(*[sp.Rational(c).q for c in P.coeffs()]); terms = []
    for mon, c in P.terms():
        c = int(sp.Rational(c)*den)
        if prime: c = c % prime
        if c == 0: continue
        m = '*'.join(('%s^%d' % (v, k) if k > 1 else str(v)) for v, k in zip(vs, mon) if k)
        terms.append(str(c) if not m else (m if c == 1 else str(c)+'*'+m))
    s_ = '+'.join(terms).replace('+-', '-')
    assert '(' not in s_ and ')' not in s_
    return s_
with open(out, 'w') as fo:
    fo.write(','.join(map(str, vs))+'\n%d\n' % prime)
    fo.write(',\n'.join(fmt(e) for e in Es)+'\n')
print('wrote', out, vs, 'degrees:', [[sp.Poly(e, v6, v8, a, v10, d).degree(x) for x in (v6, v8, a, v10, d)] for e in E], 'time %.1f' % (time.time()-T0))
