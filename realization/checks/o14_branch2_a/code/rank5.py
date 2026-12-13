"""README Section 7 (quoted input of branch 2): rank-five quintics F (affine-ratio family, and t + v t^5)
for which K(xt)/x lies in the span of Q_2(F). Own sympy check of the list r = 1/d, x = -1/(2d), 7 <= d <= 11."""
import sympy as S
t, r, x, v = S.symbols('t r x v')
K = [1, -27, 225, -825, 1485, -1287, 429]
J = lambda p: S.integrate(p, (t, 0, t))
def cols(f):
    return [f, t*f, t**2*f, J(f), t*J(f), J(J(f))]
def mat(polys):
    return S.Matrix(7, len(polys), lambda i, j: S.expand(polys[j]).coeff(t, i+1))
F = [S.Integer(1)]
for i in range(1, 5):
    F.append(S.factor(F[-1]*(5-i)*(1+(i-1)*r)/(2*i*(i+1))))
Fp = sum(F[i]*t**(i+1) for i in range(5))
Kx = sum(K[j]*x**j*t**(j+1) for j in range(7))       # K(xt)/x
M = mat(cols(Fp))
assert M.rank() == 5
M7 = mat(cols(Fp) + [Kx])
# rank <= 5 of the 7 x 7 matrix: use the 5 independent columns F, JF, t^2F, tJF, J^2F plus K
B = mat([Fp, J(Fp), t**2*Fp, t*J(Fp), J(J(Fp)), Kx])
mins = [S.factor(B.extract([i for i in range(7) if i != k], list(range(6))).det()) for k in range(7)]
nums = [S.numer(S.together(m)) for m in mins]
g = nums[0]
for n in nums[1:]: g = S.gcd(g, n)
print('gcd of the seven 6x6 minors:', S.factor(g))
nums = [S.factor(n/g) for n in nums]
sol = S.solve(nums, [r, x], dict=True)
print('all common solutions of the seven reduced minors:', sol)
good = [s_ for s_ in sol if x in s_ and r in s_ and s_[x] != 0 and F[4].subs(s_) != 0]
print('with x != 0 and nonzero top coefficient:', good)
for s_ in good:
    d = 1/s_[r]
    print('  d =', d, ' x*2d =', s_[x]*2*d, ' f =', [S.nsimplify(c.subs(s_)) for c in F])
# second family t + v t^5
f2 = t + v*t**5
M2 = mat(cols(f2) + [K[0]*t + sum(K[j]*x**j*t**(j+1) for j in range(1, 7))])
print('t + v t^5: rank of Q_2 =', mat(cols(f2)).rank(), '; rank with K(xt)/x =', M2.rank())
# A1 partner kernels of the six central moments B(x^a J^d f, g) = 0 for the five exceptional quintics
from math import factorial
def B(p, q):
    p, q = S.Poly(p, t), S.Poly(q, t)
    return sum(cp*cq*S.Rational(factorial(i)*factorial(j), factorial(i+j+1))
               for (i,), cp in p.terms() for (j,), cq in q.terms())
for d, fl in [(7, [1,-14,56,-84,42]), (8, [1,-16,72,-120,66]), (9, [1,-18,90,-165,99]),
              (10, [1,-20,110,-220,143]), (11, [1,-22,132,-286,S.Rational(1001,5)])]:
    f = sum(c*t**(i+1) for i, c in enumerate(fl))
    rows = []
    for dd in range(1, 4):
        g_ = f
        for _ in range(dd): g_ = J(g_)
        for a in range(0, 4-dd):
            rows.append([B(t**a*g_, t**j) for j in range(1, 6)])
    ker = S.Matrix(rows).nullspace()
    print('d =', d, 'A1 partner kernel support exponents:', [[j+1 for j in range(5) if k[j] != 0] for k in ker])
    al = S.symbols('al0:%d' % len(ker))
    g = sum(al[i]*sum(ker[i][j]*t**(j+1) for j in range(5)) for i in range(len(ker)))
    # moments in the left time of f against g in reflected time: m_j = B(x^j f, g)
    m = [B(S.expand(t**j*f), S.expand(g)) for j in range(3)]
    print('    Delta = m0 m2 - m1^2 on the whole kernel:', S.factor(m[0]*m[2]-m[1]**2))
