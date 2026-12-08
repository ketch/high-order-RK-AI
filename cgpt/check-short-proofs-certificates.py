"""Check the modular certificates in short-proofs-extensions.md using SymPy."""
import sympy as sp

q, S = sp.symbols("q S")


def mod17(expr):
    return sp.Poly(expr, q, modulus=17)


def order_ten():
    D = 168*q**2 - 49*q + 3
    B = 9*q - 1
    P = -2*(42*q**2 + 14*q - 3)
    f = mod17(126*q**3 - 138*q**2 + 51*q - 5)
    H = 25*(21*q**2 - 6*q + 1)**2*(q*P**2 - 4*B*D) - 49*(10*q**2 - 5*q + 1)**2*D**2
    assert mod17(H).rem(f) == mod17(q + 7)
    assert f.eval(-7) % 17 == 12
    print("Order 10: remainder q+7, f(-7) = -5 modulo 17.")


def order_thirteen():
    # Symmetric equations (E1)–(E3) of realization/order13/PROOF.md.
    A = 429*q**3 + 143*q**2 + 39*q + 5
    B = 143*q + 39
    E2 = (2145*q + 165)*S**2 - (12870*q**3 + 10890*q**2 + 2970*q + 150)*S + (
        14157*q**5 + 29205*q**4 + 21450*q**3 + 6690*q**2 + 825*q + 25)
    E3 = 1573*S**3 + (14157*q**2 - 3146*q - 935)*S**2 + (
        -70785*q**4 - 94380*q**3 - 28446*q**2 - 1980*q + 55)*S + (
        155727*q**6 + 273702*q**5 + 200013*q**4 + 75108*q**3 + 14905*q**2 + 1430*q + 75)
    assert A.subs(q, -sp.Rational(3, 11)) == -sp.Rational(448, 121)
    reductions = []
    for eq in (E2, E3):
        cleared = sp.cancel(B**sp.degree(eq, S) * eq.subs(S, -A/B))
        primitive = sp.Poly(cleared, q).primitive()[1]
        reductions.append(mod17(primitive.as_expr()))
    f, g = reductions
    assert (f.degree(), g.degree()) == (7, 9)
    assert (f.LC() % 17, g.LC() % 17) == (10, 3)
    assert f.gcd(g).degree() == 0
    print("Order 13: degrees 7 and 9, leading coefficients 10 and 3, gcd 1 modulo 17.")


if __name__ == "__main__":
    order_ten()
    order_thirteen()
