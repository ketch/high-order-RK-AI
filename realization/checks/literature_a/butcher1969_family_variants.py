"""Item 4, supplement: the two-parameter family of Butcher 1969, p. 137, as printed fails the
conditions for general (lambda, mu) (see check_butcher1969.log). Test the correction of the
denominator of a52: 75 (printed) vs 72."""
import sympy as sp
from check_butcher1969 import family, analyze, lam, mu

print()
print("######## supplement: variants of a52 ########")
for den52 in (75, 72):
    a = family(lam, mu)
    a[5, 2] = 125 * (2 * mu - 1) / (den52 * (5 * mu - 2))
    out = analyze(a, f"variant: a52 = 125(2mu-1)/({den52}(5mu-2)), all other entries as printed")
    th = out["theta"]
    print("   theta - (1, 1/4, ., 1/15):", [sp.factor(th[0] - 1), sp.factor(th[1] - sp.Rational(1, 4)), sp.factor(th[3] - sp.Rational(1, 15))])
    print("   theta_3 =", sp.factor(th[2]))
