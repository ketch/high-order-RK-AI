"""Gröbner computation from cgpt/right-cut-proof-A.md (n = 1), extracted verbatim; prints each basis."""

import sympy as s

t, x, y = s.symbols("t x y")

# L(t^k) for n = 1
def M(k):
    return s.Rational(1, (k + 1) * (k + 2))

def L(f):
    return sum(a * M(k) for (k,), a in s.Poly(f, t).terms())

def J(f):
    return s.integrate(f, t)  # polynomial primitive with zero constant

moment_matrix = s.Matrix(4, 4, lambda i, j: M(1 + i + j))
families = [
    ([1, x, x**2, x**3], t * (t-x) * (2*t-x)),
    ([0, 0, 0, 1],       t * (t-x)),
    ([1, 0, 0, 0],       t**2 * (t-x)),
]

for moments, h in families:
    coeff = moment_matrix.inv() * s.Matrix(moments)
    p = sum(a * t**i for i, a in enumerate(coeff))
    # This equals p/(t-y) under the first equation p(y)=0.
    q = s.div(p - p.subs(t, y), t-y, t)[0]
    common = [p.subs(t, y), L(q * J(J(h)))]

    g = (t-y) * h
    I = [L(t**j * g) for j in range(4)]
    H = [L((1-t)**j * g) for j in range(4)]
    tails = [
        [I[0]*I[2] - I[1]**2, I[1]*I[3] - I[2]**2,
         I[0]*I[3] - I[1]*I[2]],
        [H[1], H[2]],
        [H[2], H[3]],
        [H[3], y-1],
    ]
    for tail in tails:
        basis = s.groebner(common + tail, y, x, domain=s.QQ,
                           order="grlex")
        print(len(families), list(basis)); assert list(basis) == [1]
