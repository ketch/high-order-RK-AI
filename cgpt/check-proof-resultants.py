"""Exact replacement for the geometric rows R1–R3 of proof.pdf, Section 7.

Run with Python 3 and SymPy. The formulas use the unnormalized beta weight.
R4 and the two sparse families have separate short arguments in the review.
"""
import sympy as sp

t, x, y, m = sp.symbols("t x y m")


def moment(k):
    return sp.factorial(k) / sp.rf(m + 1, k + 1)


def integrate_weight(poly):
    return sp.factor(sum(a * moment(k) for (k,), a in sp.Poly(poly, t).terms()))


def harmless(poly):
    """Recognize constants times products of m+k with positive integer k."""
    return poly != 0 and all(
        (factor - m).is_Integer and factor - m > 0
        for factor, _ in sp.factor_list(poly)[1]
    )


def primitive_numerator(expr, variable):
    num, den = sp.fraction(sp.factor(expr))
    # Parameter denominators are checked here. x-dependent denominators
    # occur only after y substitution, where B_j is known to be nonzero.
    if not den.has(x):
        assert harmless(den), den
    content, poly = sp.Poly(num, variable).primitive()
    assert harmless(content), content
    return poly.as_expr()


def exceptional_factors(poly):
    assert poly != 0
    return [factor for factor, _ in sp.factor_list(poly)[1] if not harmless(factor)]


# Integral of p(t)t^(i+1) is x^i, i=0,1,2,3.
gram = sp.Matrix(4, 4, lambda i, j: moment(1 + i + j))
coeff = gram.inv() * sp.Matrix([1, x, x**2, x**3])
p = sum(sp.factor(a) * t**i for i, a in enumerate(coeff))
h = t * (t - x) * (2*t - x)
second_integral = sp.integrate(sp.integrate(h, (t, 0, t)), (t, 0, t))
divided_difference = sp.div(p - p.subs(t, y), t - y, t)[0]
node = p.subs(t, y)
overlap = integrate_weight(divided_difference * second_integral)

# In R1 the monic (t-y)(t-c8) belongs to the nullspace of the Hankel matrix.
B = [integrate_weight(t**i * h) for i in range(5)]
T = primitive_numerator(sp.det(sp.Matrix(3, 3, lambda i, j: B[i+j])), x)
I = [B[i+1] - y*B[i] for i in range(3)]
minor = primitive_numerator(I[0]*I[2] - I[1]**2, y)
overlap_poly = primitive_numerator(overlap, y)
projection = primitive_numerator(sp.resultant(minor, overlap_poly, y), x)
print("R1", exceptional_factors(sp.resultant(T, projection, x)), flush=True)

# In R2/R3 consecutive zero moments of (t-y)h give y=1-B1/B0.
for j in (1, 2):
    B0, B1, B2 = [integrate_weight((1-t)**i * h) for i in range(j, j+3)]
    Y = sp.factor(1 - B1 / B0)
    determinant = primitive_numerator(B0*B2 - B1**2, x)
    projections = [
        sp.resultant(determinant, primitive_numerator(eq.subs(y, Y), x), x)
        for eq in (node, overlap)
    ]
    print("R" + str(j+1), exceptional_factors(sp.gcd(*projections)), flush=True)
