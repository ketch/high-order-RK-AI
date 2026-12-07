"""Exact check of the explicit constants in the sections "Order 12" and "Order 14 and higher"
of writeup/proof/short_proofs.tex.   Run: python3 check_constants.py   (a few seconds, sympy only)
Written from the text of the document; shares no code with the other check directories."""
from itertools import product
from sympy import (Rational as Q, symbols, Poly, integrate, legendre, diff, expand, simplify, factor, cancel, rem, resultant,
                   factorial, groebner, solve, sqrt, N, factorint, discriminant, GF, S, fraction, together, reduced)

k, rho, t, y, w, z, u, c, xi, th, mu, lam, kap, c6, c7, al = symbols('k rho t y w z u c xi theta mu lam kappa c6 c7 alpha')
def d2(f, k0): return expand(f(k0) - 2*f(k0+1) + f(k0+2))     # second difference of three values
def ok(name, cond):
    assert cond, name
    print('ok  ', name)
def numbers(nu, k0, node):                                     # the numbers (k+1)! nu_k / node^k of eq. (affine)
    return [cancel(factorial(j+1)*nu(j)/node**j) for j in range(k0, k0+3)]
def sd(v): return cancel(v[0]-2*v[1]+v[2])

print('--- (eq:affine): k0 = 1 is lem:eight, k0 = 0 is lem:noendsix')
for k0 in (1, 0):
    ok(f'k0={k0}: f -> int_0^c f and f -> f(c) have second difference 0',
       sd(numbers(lambda j: c**(j+1)/factorial(j+1), k0, c)) == 0 and sd(numbers(lambda j: c**j/factorial(j), k0, c)) == 0)
    a1 = numbers(lambda j: c**(j+2)/factorial(j+2), k0, c)     # (A1) nu_k(r A^2) = a_{k+2}, a_k = c^k/k!
    ok(f'k0={k0}: (A1) numbers {[v/c**2 for v in a1]}, second difference {sd(a1)/c**2}',
       a1 == [c**2/(j+2) for j in range(k0, k0+3)] and sd(a1) != 0)
    a2 = numbers(lambda j: j*c**(j-1)/factorial(j) if j else S(0), k0, c)
    ok(f'k0={k0}: (A2) numbers k(k+1)/c, second difference 2/c', all(simplify(v-j*(j+1)/c) == 0 for v, j in zip(a2, range(k0, k0+3))) and simplify(sd(a2)-2/c) == 0)
    # (A3): a_k = xi^(k+1)/(k+1)!, nu_k(s) = a_{k+1}
    s = lambda j: xi**(j+2)/factorial(j+2)
    sA = lambda j: s(j+1)
    sC = lambda j: (j+1)*s(j+1) - c6*s(j)
    qA = expand(cancel(sd(numbers(sA, k0, c)).subs(xi, rho*c)/(rho*c)**3/rho**k0))
    qC = expand(cancel(sd(numbers(sC, k0, c)).subs(xi, rho*c)/(rho*c)**2/rho**k0))
    quad = {1: 2*rho**2-6*rho+5, 0: 3*rho**2-10*rho+10}[k0]
    b1 = {1: Q(1,6)-3*rho/10+2*rho**2/15, 0: Q(1,6)-rho/3+3*rho**2/20}[k0]
    b2 = {1: Q(1,3)-rho/2+rho**2/5, 0: Q(1,2)-2*rho/3+rho**2/4}[k0]
    txt = {1: Q(1,12)-2*rho/20+rho**2/30, 0: Q(1,6)-2*rho/12+rho**2/20}[k0]
    ok(f'k0={k0}: (A3) sA gives {txt} = 0, i.e. {quad} = 0, discriminant {discriminant(quad, rho)}', expand(qA-txt) == 0 and expand(60*txt-quad) == 0)
    ok(f'k0={k0}: (A3) s(C-c6) gives xi*b1 = c6*b2', expand(qC - (rho*c*b1 - c6*b2)) == 0)
    val, root = {1: (rho/10-Q(1,6), Q(5,3)), 0: (rho/6-Q(1,3), S(2))}[k0]
    ok(f'k0={k0}: both brackets = {val}; quadratic at rho={root} is {quad.subs(rho, root)}',
       expand(rem(b1, quad, rho)-val) == 0 and expand(rem(b2, quad, rho)-val) == 0 and quad.subs(rho, root) != 0)

print('--- case (A): the identity in k and its three solutions')
g = symbols('gamma')
lhs = lam*((k+1) - c7*(k+2-th)/xi) - kap
ok('(eq:gd): gamma, mu', simplify(lhs - (lam*(1-c7/xi)*k + lam-kap-lam*c7/xi*(2-th))) == 0)
for k0 in (2, 1):                                              # k = 2,3,4 and k = 1,2,3; r = xi/c
    eqs = lambda gg, mm: [expand(j*rho*(gg*j+mm) - (j+2-th)*(gg*(j-1)+mm)) for j in range(k0, k0+3)]
    ok(f'k={k0},{k0+1},{k0+2}, gamma=1: xi=c, theta=1, mu=gamma', solve(eqs(1, mu), [rho, th, mu], dict=True) == [{rho: 1, th: 1, mu: 1}])
    ok(f'k={k0},{k0+1},{k0+2}, gamma=0: xi=c, theta=2', solve(eqs(0, 1), [rho, th], dict=True) == [{rho: 1, th: 2}])
ok('(A3): mu = -(lambda+kappa) when c7=xi, theta=0', expand((lam-kap-2*lam) + lam + kap) == 0)

print('--- the last stage')
L = expand(legendre(6, 2*t-1)); dL = diff(L, t)
G = sum(symbols(f'g1:7')[i]*t**(i+1) for i in range(6))
sol = solve([integrate(expand(G*t**j), (t, 0, 1)) - 1 for j in range(6)], symbols('g1:7'), dict=True)
ok("G in P_6, G(0)=0, <omega G>=omega(1) on P_5 has the unique solution t L'", len(sol) == 1 and expand(G.subs(sol[0])-t*dL) == 0)
ok("t(1-t) L' is orthogonal to P_4", all(integrate(expand(t*(1-t)*dL*t**j), (t, 0, 1)) == 0 for j in range(5)))
R = lambda v: 33*v**5-30*v**3+5*v
ok("L' is proportional to R(2t-1)", cancel(dL/expand(R(2*t-1))).is_number)
quo = 33*y**4+33*w*y**3+(33*w**2-30)*y**2+(33*w**3-30*w)*y+33*w**4-30*w**2+5
ok("(y-zeta') * quotient = R(y) - R(zeta')", expand((y-w)*quo - R(y) + R(w)) == 0)

print("--- I(zeta, zeta'), z = zeta, w = zeta'")
F = integrate(expand((y+1)*quo), y)
I = expand(F.subs(y, z)-F.subs(y, -1))
rest = Poly(expand(I - Q(33,5)*(1+w)*(1+z**5)), z, w)
ok('I - (33/5)(1+zeta\')(1+zeta^5) has 5-integral coefficients', all(cf.q % 5 for cf in rest.coeffs()))
ok('R: leading coefficient is a 5-unit, the others are divisible by 5', all(cf % 5 == 0 for cf in Poly(R(y), y).all_coeffs()[1:]) and 33 % 5)
roots = [S(0)] + [sg*sqrt((15+s2*2*sqrt(15))/33) for sg in (1, -1) for s2 in (1, -1)]
ok('zeros of R', all(simplify(R(r)) == 0 for r in roots))
vals = sorted((abs(N(I.subs({z: a, w: b}), 40)), i, j) for (i, a), (j, b) in product(enumerate(roots), repeat=2))
ok(f'25 pairs, min |I| = {N(vals[0][0], 8)} > 0.015', len(vals) == 25 and vals[0][0] > Q(15, 1000))

# product over the 25 pairs by resultants:  Res_y(f,g) = lc(f)^deg(g) * prod g(roots of f)
def prod_over_roots(expr, v): e = Poly(expr, v); return expand(Q(1, 33**e.degree())*resultant(R(v), expr, v))
total = prod_over_roots(prod_over_roots(I, z), w)
diag = prod_over_roots(expand(I.subs(w, z)), z)
off = total/diag
num = 1.0
for v in vals: num *= float(v[0])
ok('product agrees with the 25 numerical values', abs(num/abs(float(total))-1) < 1e-9)
fac = lambda q: {**factorint(abs(q.p)), **{pp: -e for pp, e in factorint(q.q).items()}}
print('     product over all pairs  :', fac(total)); print("     pairs with xi = xi'     :", fac(diag)); print("     pairs with xi != xi'    :", fac(off))
ok('primes > 11 of the product', sorted(q for q in fac(total) if q > 11) == [283, 293, 11369, 58913])
ok('5-adic valuation of the product is -25', fac(total)[5] == -25)
print('--- modulo these primes')
disc = discriminant(R(y), y)
for pr in (283, 293, 11369, 58913):
    assert disc % pr                                           # R stays separable: distinct zeros stay distinct, R' != 0 at zeros
    Ip = expand(60*I)
    all_ = groebner([R(z), R(w), Ip], z, w, u, modulus=pr, order='grevlex').exprs
    offd = groebner([R(z), R(w), Ip, 1-u*(z-w)], z, w, u, modulus=pr, order='grevlex').exprs
    dia = groebner([R(z), Ip.subs(w, z)], z, modulus=pr).exprs
    print(f"     {pr}: solutions exist: {all_ != [1]};  with xi = xi': {dia != [1]};  with xi != xi': {offd != [1]}")
    assert all_ != [1]
    if pr == 283: ok("modulo 283 every solution (over the algebraic closure) has xi = xi'", offd == [1] and dia != [1])
    else: ok(f"modulo {pr} there are solutions with xi != xi'", offd != [1])
ok('R(1), R(-1) are units modulo these primes (xi, xi\' are not 0 or 1), so H(xi) != 0 when xi = xi\'', R(1) == 8 and R(-1) == -8)

print('--- counts in thm:higher')
def Fdim(j):  return j+1 if j >= 7 else j if j >= 5 else j-1                  # lem:growth, cor:surplus, lem:seven
def hsix(j):  return max(j, 6+j-5 if j >= 5 else 0)                           # h != 0: lem:growth, lem:hsix
def noend(j): return max(hsix(j), 8+j-6 if j >= 6 else 0)                     # h != 0, no end column: lem:noendsix
def bound(p):
    q = p//2; E = q+1+Fdim(q)
    if p % 2 == 0: return min(E+Fdim(q-1), E+hsix(q-1))
    return min(E+1+Fdim(q), E+1+hsix(q), E+noend(q))
row = {p: (-(-3*p//2), bound(p)) for p in range(12, 21)}
print('     p: (ceil(3p/2), count) ', row)
ok('table', [row[p][0] for p in range(13, 21)] == [20,21,23,24,26,27,29,30] and [row[p][1] for p in range(13, 21)] == [20,22,25,26,28,29,31,32])
ok('ceil(3p/2)+2 for 15 <= p <= 200', all(bound(p) == -(-3*p//2)+2 for p in range(15, 201)))
print('ALL CHECKS PASSED')
