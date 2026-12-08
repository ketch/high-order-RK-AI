"""Certificate (NOTES.md, Section 6). Needs only Python. Proof content: Krawczyk's test for the 20 equations, then the construction in interval
arithmetic with every inequality certified. python3 -B certify.py param.json out.txt [control]
param.json: file with the center, roles, free parameters. out.txt: enclosures of the coefficients, lines 'a i j m r' and 'b i m r', meaning
|coefficient - m*2^-400| <= r*2^-400 with integers m, r."""
import json, sys
from arith import *
from equations import equations, NAMES
from build import Rec, method
from fractions import Fraction
from math import isqrt

def krawczyk(c, rbits):
    """c: integers (center * 2^P). Returns an enclosure of the unique zero in the box |x - c| <= 2^-rbits, or stops"""
    n = len(c); h = 1 << (P - rbits); pt = [I(x) for x in c]; box = [I(x - h, x + h) for x in c]; one = lambda i, j: I(int(i == j) << P)
    Fc = [e if isinstance(e, I) else I.of(e) for e in equations(pt)[0]]; dF = [e.g for e in equations([D(x, [one(i, j) for j in range(n)]) for i, x in enumerate(box)])[0]]; assert len(Fc) == n
    md = lambda x: I((x.lo + x.hi) // 2); M = [[md(x) for x in r] + [one(i, j) for j in range(n)] for i, r in enumerate(dF)]
    for j in range(n):                                                       # approximate inverse Y (any matrix is allowed)
        k = max(range(j, n), key=lambda i: M[i][j].size()); M[j], M[k] = M[k], M[j]; M[j] = [md(x / M[j][j]) for x in M[j]]
        for i in range(n):
            if i != j: a = M[i][j]; M[i] = [md(x - a * y) for x, y in zip(M[i], M[j])]
    Y = [r[n:] for r in M]; K = []; norm = 0; dB = I(-h, h)
    for i in range(n):
        s = pt[i]; t = 0
        for j in range(n): s = s - Y[i][j] * Fc[j]
        for j in range(n):
            e = one(i, j)
            for k in range(n): e = e - Y[i][k] * dF[k][j]
            s = s + e * dB; t += max(abs(e.lo), abs(e.hi))
        norm = max(norm, t); K.append(s)
    for x, b in zip(K, box):
        if not (b.lo < x.lo and x.hi < b.hi): raise ArithmeticError("Krawczyk's test fails")
    if norm >= 1 << P: raise ArithmeticError('norm of 1 - Y F\' not below 1')
    print("Krawczyk's test passed: box radius 2^-%d, norm of 1 - YF' <= %.1e, enclosure radius <= %.1e" % (rbits, flo(norm), max(rad(x) for x in K))); return K

def run(par, control=None, verbose=True):
    assert par['bits'] == P; c = [int(x) for x in par['center']]; Z = krawczyk(c, 700)
    assert control in (None, 'shift', 'null5')
    if control == 'shift': Z[5] = Z[5] + Fraction(1, 10 ** 30)
    if verbose:
        for a, x in zip(NAMES[:8], Z): print('  %-2s = %.16g +- %.1e' % (a, mid(x), rad(x)))
    n = isqrt(21 << (2 * P)); sq = I(n, n + 1); assert n * n <= 21 << (2 * P) < (n + 1) ** 2; fr = Fraction
    pr = dict(roles=par['roles'], s1=fr(par['s1']), nuS=[fr(x) for x in par['nuS']], seed=[fr(x) for x in par['seed']], X1=fr(par['X1']), sigma1=fr(par['sigma1']), null5=control == 'null5'); rec = Rec(mid); return (rec,) + method(I, rec, sq, Z[:8], pr)

if __name__ == '__main__':
    par = json.load(open(sys.argv[1])); rec, A, b, zs, S1, S2, rho, eps = run(par, sys.argv[3] if len(sys.argv) > 3 else None); N = len(b); assert N == 30 == len(A)
    print('certified nonzero: %d numbers; smallest absolute values:' % len(rec.nz))
    for name, x in sorted(rec.nz, key=lambda t: t[1].low())[:12]: print('   %.3e  %s' % (abs(mid(x)), name))
    print('equations that hold by the proofs: %d; all intervals contain 0; largest bound %.1e' % (len(rec.rest), max(flo(max(abs(x.lo), abs(x.hi))) for _, x in rec.rest)))
    print('nodes of the first part', ' '.join('%.5f' % mid(x * 1) for x in S1.c), '(times a)'); print('nodes of the second part, t = 1 - s:', ' '.join('%.5f' % mid(1 - x) for x in S2.c[::-1]))
    print('zeta', ' '.join('%.3g' % mid(x) for x in S2.zeta)); print('rho', ' '.join('%.3g' % mid(x) for x in rho)); print('eps', ' '.join('%.3g' % mid(x) for x in eps))
    print('stages %d, max|a| %.5g, max|b| %.5g, largest radius %.1e' % (N, max(abs(mid(x)) for r in A for x in r), max(abs(mid(x)) for x in b), max(rad(x) for r in A + [b] for x in r)))
    S = P - 400; out = open(sys.argv[2], 'x'); out.write('# explicit Runge-Kutta method of order 15 with 30 stages: |coefficient - m*2^-400| <= r*2^-400; lines a i j m r, b i m r (1-based)\n')
    def enc(x): m = (x.lo + x.hi) >> (S + 1); r = max(abs(x.lo - (m << S)), abs(x.hi - (m << S))); return m, -((-r) >> S)
    for i in range(N):
        for j in range(N):
            if j >= i: assert A[i][j].lo == A[i][j].hi == 0; continue
            m, r = enc(A[i][j])
            if m or r: out.write('a %d %d %d %d\n' % (i + 1, j + 1, m, r))
    for i in range(N): out.write('b %d %d %d\n' % ((i + 1,) + enc(b[i])))
    out.close()
