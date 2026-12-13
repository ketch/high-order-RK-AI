"""Step 4: valuation two, endpoint end II-beta F4 with a_{11,10} = 0 (README Sec. 8, last bullet of the
valuation-two analysis and the 'valuation-two II-beta F4 test'), by a direct system of my own.

Unknowns: b, k (physical central node), partner g = t + g2 t^2 + ... + g5 t^5 (g_1 != 0 at the
opposite end, README Secs. 6-7, so g_1 = 1), physical opening nodes c, Y, X of the endpoint end and
the proportionality lam.  Equations (all necessary):
  six middle zero moments B(t^a J^d f, g) = 0;
  stage-nine row N(u) = B(J^2 g, u) (README Sec. 8): N((t-X) t^j) = lam N7(t^j), j = 1..5, with
  N7(u) = c^5 u(Y) - Y^3 (6Y^2 - 15Yc + 10c^2) u(c)  (opening II, physical scale);
  N(J^2 q) = 0, q = t(t-c)(t-c/2)(t-Y)  (beta);
  N7(f)/(c Y (Y-c)) = 0  (the stage-seven row kills f in V).
Saturate by k (k-1) c Y (Y-c) (b-10)(b-11)(b-12) and eliminate everything but b.
Writes a Singular script for characteristic P (argument), or 0.
"""
import sys
from math import factorial
import sympy as S
from s8lib import b, k, t, c, Y, X, Fcoef, Jt

g2, g3, g4, g5, lam = S.symbols('g2 g3 g4 g5 lam')
P = int(sys.argv[1])
m = 2
f = [S.expand(k**(5 - i) * a) for i, a in enumerate(Fcoef(m))]
g = [0, 1, g2, g3, g4, g5]
eqs = []
for a, d in ((0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3)):
    s = 0
    for i, fi in enumerate(f):
        if fi == 0:
            continue
        for j in range(1, 6):
            n = i + d + a
            s += fi * g[j] * S.Rational(factorial(i), factorial(i + d)) * S.Rational(factorial(n) * factorial(j), factorial(n + j + 1))
    eqs.append(S.expand(s))
def N(j):
    return sum(g[i] * S.Rational(factorial(i) * factorial(j), factorial(i + j + 3)) for i in range(1, 6))
def N7(j):
    return c**5 * Y**j - Y**3 * (6 * Y**2 - 15 * Y * c + 10 * c**2) * c**j
for j in range(1, 6):
    eqs.append(S.expand(N(j + 1) - X * N(j) - lam * N7(j)))
q = S.expand(t * (t - c) * (t - c / 2) * (t - Y))
J2q = S.Poly(S.expand(Jt(Jt(q))), t)
eqs.append(S.expand(sum(J2q.coeff_monomial(t**j) * N(j) for j in range(1, 7))))
fpoly = sum(fi * t**i for i, fi in enumerate(f))
num = S.expand(c**5 * fpoly.subs(t, Y) - Y**3 * (6 * Y**2 - 15 * Y * c + 10 * c**2) * fpoly.subs(t, c))
qq, rr = S.div(S.Poly(num, c, Y, k, b), S.Poly(S.expand(c * Y * (Y - c)), c, Y, k, b))
assert rr.is_zero
eqs.append(qq.as_expr())
lines = []
for e in eqs:
    e = S.Poly(e, g2, g3, g4, g5, lam, X, Y, c, k, b, domain=S.QQ).clear_denoms(convert=True)[1].as_expr()
    lines.append(str(S.expand(e)).replace('**', '^'))
out = ['LIB "elim.lib";', 'ring r = %d, (g2,g3,g4,g5,lam,X,Y,c,k,b), dp;' % P,
       'ideal I = ' + ',\n'.join(lines) + ';',
       'poly nz = k*(k-1)*c*Y*(Y-c)*(b-10)*(b-11)*(b-12);',
       'ideal Is = sat(I, nz)[1];',
       'print("saturated; dim and vdim:"); dim(std(Is)); ',
       'ideal E = eliminate(Is, g2*g3*g4*g5*lam*X*Y*c*k);',
       'print("eliminant in b:"); E;',
       'if (size(E) > 0) { factorize(E[1]); }',
       'quit;']
open('v2chart_%d.sing' % P, 'w').write('\n'.join(out) + '\n')
print('wrote v2chart_%d.sing with %d equations' % (P, len(eqs)))
