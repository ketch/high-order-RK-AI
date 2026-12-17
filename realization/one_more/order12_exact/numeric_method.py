"""Evaluate the exact construction of build_exact.py numerically at the real points of the tower (D digits) and write
decimal tableaux; independent of the exact tableau assembly.  Uses half_exact.pkl (K12 data) and line_*.pkl (step 2).
python3 numeric_method.py X11 H6 C2 DIGITS OUTPREFIX"""
import sys, pickle, itertools
import mpmath as mp
from fractions import Fraction as Fr
import exact_halves as H
from construct import step2_eqs, theta
X11s, H6s, C2s, D, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
mp.mp.dps = D+40
H.set_field(lambda x: mp.mpf(x.numerator)/x.denominator if isinstance(x, Fr) else mp.mpf(x)); H.TOL = mp.mpf(10)**(-D)
E = pickle.load(open('half_exact.pkl', 'rb'))
Lp = pickle.load(open('line_%s_%s.pkl' % (X11s.replace('/', 'o'), H6s.replace('/', 'o')), 'rb'))
q = lambda s: mp.mpf(Fr(s).numerator)/Fr(s).denominator
h12 = [q(c) for c in E['h12']]
def nf(coeffs, t): return sum(q(c)*t**i for i, c in enumerate(coeffs))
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
roots = [mp.re(x) for x in mp.polyroots(h12[::-1], maxsteps=800, extraprec=8*D) if abs(mp.im(x)) < mp.mpf(10)**(-D//2)]
X11 = q(X11s); H6 = q(H6s); C2 = q(C2s)
n = 0
for t in roots:
    a = nf(E['a'], t); q9 = [nf(c, t) for c in E['q9']]
    dl = q9[1]**2-4*q9[2]*q9[0]
    if dl <= 0: continue
    for sw in (1, -1):
        w = sw*mp.sqrt(dl)
        # recompute the step-1 point from (v6, a, v9, v10, d) instead of parsing the pickle
        v9 = (-q9[1]+w)/(2*q9[2]); v10 = (-q9[1]-w)/(2*q9[2])
        F = H.left_functionals(a, a*t, a/2, a*v9, a*v10, X11); JF = H.J(F['f5'])
        lam = [H.pair([0]*k+[1], JF) for k in range(6)]; d = 2*lam[3]/(3*lam[2])
        qq_, q2, qd = H.qq(d); F2 = H.sh(F['f5'], X11); sq2 = [0]+q2; sqd = [0]+qd
        h8 = H.pair(sq2, F2)/H.pair(q2, F2); rho = -H.pair(qd, JF)/H.pair(sqd, JF); sig = -(H.pair(qd, F2)+rho*H.pair(sqd, F2))/H.pair(q2, F2)
        X = [a, a*t, a/2, a*v9, a*v10, d, h8, rho, sig]
        res1 = max(abs(v) for v in H.linear_system(X, X11))
        # step 2 data are elements of K24: evaluate them at (t, w)
        ev24 = lambda pr: nf(parse(pr[0]), t)+nf(parse(pr[1]), t)*w
        L = H.left_half(C2, X, X11)
        al = ev24(Lp['al']); be = ev24(Lp['be']); N = [ev24(x) for x in Lp['N']]
        dd = N[1]**2-4*N[2]*N[0]
        if dd <= 0: continue
        for ss in (1, -1):
            s2 = (-N[1]+ss*mp.sqrt(dd))/(2*N[2]); s1 = al+be*s2; dr = s1**2-4*s2
            if dr <= 0: continue
            for sr in (1, -1):
                r2 = (s1+sr*mp.sqrt(dr))/2; r3 = (s1-sr*mp.sqrt(dr))/2
                R = H.right_half(r2, r3, H6, X); t19, e2, S = step2_eqs(L, R, X); th = theta(L, R, S)
                nl = H.nonlinear(L, R, th, S)
                A, b, c = H.tableau(L, R, th, S)
                n += 1; fn = '%s_%d.txt' % (OUT, n)
                with open(fn, 'w') as f:
                    f.write('# real point %d of the exact method (build_exact.py, x11 = %s, h6 = %s, c2 = %s): t = %s, signs (w, s, r) = (%d, %d, %d); %d digits\n' % (n, X11s, H6s, C2s, mp.nstr(t, 20), sw, ss, sr, D))
                    for i in range(19):
                        for j in range(i): f.write('a %d %d %s\n' % (i+1, j+1, mp.nstr(A[i][j], D)))
                    for i in range(19): f.write('b %d %s\n' % (i+1, mp.nstr(b[i], D)))
                print(fn, 't = %s' % mp.nstr(t, 8), 'linear res %s, nonlinear res %s' % (mp.nstr(res1, 3), mp.nstr(max(abs(v) for v in nl), 3)),
                      'nodes in [%s, %s], max|a| %s, max|b| %s' % (mp.nstr(min(c), 4), mp.nstr(max(c), 4), mp.nstr(max(abs(x) for row in A for x in row), 5), mp.nstr(max(abs(x) for x in b), 4)), flush=True)
