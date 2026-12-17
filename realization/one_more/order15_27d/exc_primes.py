"""Exceptional primes of the plane part of the family: N = Res_x(P16, Res_s(e1, e2)) (orbit_vs_family.py); small prime factors."""
import sympy as sp, msparam, time
t0 = time.time()
vars_, lin, elim, den, nums = msparam.read('tmp/self5_P.out')
x, s = sp.symbols('x s')
P = sp.Poly([int(c) for c in reversed(elim)], x); D = sp.Poly([int(c) for c in reversed(den)], x)
N_ = [sp.Poly([int(c) for c in reversed(n)], x) for n, c in nums]; C = [int(c) for n, c in nums]
V = [-N_[i].as_expr() / C[i] for i in range(3)] + [x * D.as_expr(), D.as_expr()]
v1, v2, v3, v4, v5 = V
e1 = sp.expand(3 * v4 * s**2 + 8 * v5 * s**3 - v2); e2 = sp.expand(3 * v4 * s + 6 * v5 * s**2 + v3)
R = sp.Poly(sp.resultant(e1, e2, s), x); R = R.rem(P)
num, dn = sp.fraction(sp.together(R.as_expr())); Rn = sp.Poly(num, x)
print('gcd with P16:', sp.gcd(Rn, P).degree(), '%.1fs' % (time.time() - t0), flush=True)
Nv = sp.resultant(P, Rn); print('N != 0:', Nv != 0, 'digits', len(str(abs(Nv))), '%.1fs' % (time.time() - t0), flush=True)
small = [p for p in sp.primerange(2, 3000) if Nv % p == 0]
print('prime factors below 3000:', small, ' denominators of R:', sp.factorint(dn) if dn.is_Integer else dn)
