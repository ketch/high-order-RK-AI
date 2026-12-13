"""Independent construction of the A2 common-quartic / common-quartic system
from the definitions in cgpt/order14-24 (README Section 6; last_pair README,
"Three node sections" and "Two common-quartic ends").  No cgpt code is used.

Polynomials in the left time t and the right time s (= t') are dicts
{exponent: coefficient}.  B(t^i, s^j) = i! j! / (i+j+1)!.
"""
import sympy as sp
from math import factorial

w, G, H, u = sp.symbols('w G H u')
q = sp.symbols('q1:5')          # q = q1 t + ... + q4 t^4
r = sp.symbols('r1:5')          # r = r1 s + ... + r4 s^4

def Bmono(i, j):
    return sp.Rational(factorial(i) * factorial(j), factorial(i + j + 1))

def pmul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] = sp.expand(out.get(i + j, 0) + x * y)
    return {k: v for k, v in out.items() if v != 0}

def padd(a, b, cb=1):
    out = dict(a)
    for j, y in b.items():
        out[j] = sp.expand(out.get(j, 0) + cb * y)
    return {k: v for k, v in out.items() if v != 0}

def J(a):
    return {i + 1: sp.expand(sp.sympify(c) / (i + 1)) for i, c in a.items()}

def B(a, b):
    return sp.expand(sum(x * y * Bmono(i, j) for i, x in a.items() for j, y in b.items()))

T = {1: 1}
def lin(c):  # t - c
    return {1: 1, 0: -c}

def shapes(q=q, r=r, G=G, H=H):
    qq = {i + 1: q[i] for i in range(4)}
    rr = {i + 1: r[i] for i in range(4)}
    f = pmul(lin(G), qq)
    g = pmul(lin(H), rr)
    return qq, rr, f, g

def central_args(f, w=w):
    tw = lin(w)
    return [pmul(tw, f), pmul(tw, pmul(T, f)), pmul(tw, J(f)),
            pmul(tw, pmul({2: 1}, f)), pmul(tw, pmul(T, J(f))),
            J(J(f)), pmul(T, J(J(f))), J(J(J(f)))]

def central_forms(f, g, w=w):
    return [B(h, g) for h in central_args(f, w)]

def system(normalize=True):
    qq, rr, f, g = shapes()
    forms = central_forms(f, g)
    ninth = B(J(J(qq)), pmul(lin(1 - w), g))          # B(J^2 q, (s-(1-w)) g)
    tenth = B(pmul(lin(w), f), J(J(rr)))               # B((t-w) f, J^2 r)
    forms = forms + [ninth, tenth]
    if normalize:
        forms = [sp.expand(F.subs({q[0]: 1, r[0]: 1})) for F in forms]
    return forms

def primitive_integer(F, gens):
    P = sp.Poly(F, *gens)
    den = sp.ilcm(*[sp.fraction(c)[1] for c in P.coeffs()])
    P = P * den
    cont = sp.igcd(*[int(c) for c in P.coeffs()])
    return (P * sp.Rational(1, cont)).as_expr()

GENS = [q[1], q[2], q[3], r[1], r[2], r[3], w, G, H, u]

if __name__ == '__main__':
    fs = system()
    for i, F in enumerate(fs):
        print(i + 1, sp.Poly(F, *GENS).total_degree(), len(sp.Poly(F, *GENS).terms()))
