"""The exact construction of build_exact.py reduced modulo primes p at which the tower Q(t, w, s, r) has F_p-points:
t a root of h12 mod p, delta(t), disc(t), disc_r squares mod p.  Builds the 19-stage tableau over F_p with
exact_halves (nmod) and writes it as integer representatives ('a i j v' / 'b i v'), for spancheck.py FILE P PRIME.
python3 modp_method.py X11 H6 C2 NPRIMES OUTPREFIX"""
import sys, pickle
from fractions import Fraction as Fr
import flint
import exact_halves as H, fields
from construct import step2_eqs, theta
def parse(polystr):
    """str of a flint fmpq_poly ('c*x^k + (-c)*x^j + ... + c0') -> coefficient list (strings)"""
    if polystr.strip() == '0': return ['0']
    co = {}
    for term in polystr.split(' + '):
        term = term.strip()
        if '*x' in term:
            cf, mon = term.split('*x', 1); k = int(mon[1:]) if mon.startswith('^') else 1
        elif term in ('x',): cf, k = '1', 1
        elif term.startswith('x^'): cf, k = '1', int(term[2:])
        else: cf, k = term, 0
        co[k] = co.get(k, Fr(0))+Fr(cf.strip('()'))
    return [str(co.get(i, 0)) for i in range(max(co)+1)]
X11s, H6s, C2s, NP, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
E = pickle.load(open('half_exact.pkl', 'rb'))
Lp = pickle.load(open('line_%s_%s.pkl' % (X11s.replace('/', 'o'), H6s.replace('/', 'o')), 'rb'))
def red(cs, p): return flint.nmod_poly([int((Fr(c).numerator % p)*pow(Fr(c).denominator, -1, p) % p) for c in cs], p)
def sqrt_mod(x, p):
    f = flint.nmod_poly([-int(x), 0, 1], p); r = f.roots()
    return [int(z) for z, m in r]
p = 10**9+7; found = 0
while found < NP:
    p = int(flint.fmpz(p+1).next_prime()) if hasattr(flint.fmpz, 'next_prime') else int(__import__('sympy').nextprime(p))
    try:
        h = red(E['h12'], p)
        if h.degree() < 12: continue
        roots = [int(z) for z, m in h.roots()]
    except ZeroDivisionError: continue
    for t0 in roots:
        T = flint.nmod(t0, p)
        a = red(E['a'], p)(T); q9 = [red(c, p)(T) for c in E['q9']]
        dl = q9[1]**2-4*q9[2]*q9[0]; ws = sqrt_mod(dl, p)
        if not ws or int(dl) == 0: continue
        w = flint.nmod(ws[0], p)
        be = red(parse(Lp['be'][0]), p)(T); al = red(parse(Lp['al'][0]), p)(T)
        N = [red(parse(x[0]), p)(T) for x in Lp['N']]
        ds = N[1]**2-4*N[2]*N[0]; ss = sqrt_mod(ds, p)
        if not ss or int(ds) == 0: continue
        s2 = (-N[1]+flint.nmod(ss[0], p))/(2*N[2]); s1 = al+be*s2; dr = s1**2-4*s2; rs = sqrt_mod(dr, p)
        if not rs or int(dr) == 0: continue
        r = flint.nmod(rs[0], p); r2 = (s1+r)/2; r3 = (s1-r)/2
        H.set_field(fields.nmod_conv(p))
        v9 = (-q9[1]+w)/(2*q9[2]); v10 = (-q9[1]-w)/(2*q9[2])
        X11 = H.Q(Fr(X11s)); H6 = H.Q(Fr(H6s)); C2 = H.Q(Fr(C2s))
        try:
            F = H.left_functionals(a, a*T, a/2, a*v9, a*v10, X11); JF = H.J(F['f5'])
            lam = [H.pair([H.Q(0)]*k+[H.Q(1)], JF) for k in range(6)]; d = 2*lam[3]/(3*lam[2])
            q_, q2, qd = H.qq(d); F2 = H.sh(F['f5'], X11); sq2 = [H.Q(0)]+q2; sqd = [H.Q(0)]+qd
            h8 = H.pair(sq2, F2)/H.pair(q2, F2); rho = -H.pair(qd, JF)/H.pair(sqd, JF); sig = -(H.pair(qd, F2)+rho*H.pair(sqd, F2))/H.pair(q2, F2)
            X = [a, a*T, a/2, a*v9, a*v10, d, h8, rho, sig]
            lin = H.linear_system(X, X11)
            L = H.left_half(C2, X, X11); R = H.right_half(r2, r3, H6, X)
            t19, e2, S = step2_eqs(L, R, X); th = theta(L, R, S); nl = H.nonlinear(L, R, th, S)
            A, b, c = H.tableau(L, R, th, S)
        except (ZeroDivisionError, AssertionError) as ex:
            print('p = %d, t = %d: degenerate (%s)' % (p, t0, ex)); continue
        found += 1
        fn = '%s_p%d.txt' % (OUT, p)
        with open(fn, 'w') as f:
            f.write('# the exact method of build_exact.py (x11 = %s, h6 = %s, c2 = %s) at an F_p-point of the tower, p = %d, t = %d; integer representatives\n' % (X11s, H6s, C2s, p, t0))
            for i in range(19):
                for j in range(i): f.write('a %d %d %d\n' % (i+1, j+1, int(A[i][j])))
            for i in range(19): f.write('b %d %d\n' % (i+1, int(b[i])))
        print('p = %d, t = %d: linear eqs zero %s, t19 and S1 - y S0 zero %s, nonlinear zero %s; wrote %s' % (p, t0, all(int(x) == 0 for x in lin), int(t19) == 0 and int(e2) == 0, all(int(x) == 0 for x in nl), fn), flush=True)
        break
