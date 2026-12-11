"""msolve_bigint_demo.py : demonstrates that msolve misreads integer coefficients above 2^63 in an
input file over a prime field.  Two univariate polynomials (the stratum XYc of infinity_p1.py at
65521; coefficients up to 3.3e21) have a common factor of degree 9 over Q and modulo 65521
(sympy), but msolve returns the Groebner basis [1]; with the coefficients reduced modulo 65521
first, msolve returns the degree-9 gcd."""
import subprocess, sympy as S
b = S.Symbol('b'); p = 65521
L = open('demo/inf_XYc.ms').read().splitlines()[2:]
P = [S.Poly(S.sympify(l.rstrip(',').replace('^', '**')), b) for l in L]
print('max |coefficient|:', max(abs(int(a)) for Q in P for a in Q.coeffs()), '> 2^63:', max(abs(int(a)) for Q in P for a in Q.coeffs()) > 2**63)
print('gcd over Q, degree:', S.gcd(P[0], P[1]).degree(), '; modulo 65521, degree:',
      S.Poly(P[0].as_expr(), b, modulus=p).gcd(S.Poly(P[1].as_expr(), b, modulus=p)).degree())
for name, polys in (('raw', [str(Q.as_expr()) for Q in P]),
                    ('reduced', [' + '.join('%d*b^%d' % (int(a) % p, m[0]) for m, a in Q.terms()) for Q in P])):
    open('demo/demo_%s.ms' % name, 'w').write('b\n%d\n' % p + ',\n'.join(s.replace('**', '^') for s in polys) + '\n')
    subprocess.run(['msolve', '-g', '2', '-f', 'demo/demo_%s.ms' % name, '-o', 'demo/demo_%s.out' % name], capture_output=True)
    print('msolve on', name, 'input:', ''.join(l for l in open('demo/demo_%s.out' % name) if not l.startswith('#')).strip()[:80])
