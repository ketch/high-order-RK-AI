"""Unit tests of alg.py against SymPy (positive and negative controls)."""
import random
import sympy as sp
from alg import Algebra, det_berkowitz
p = 1000003
x = sp.symbols('x')
random.seed(1)
for n in (5, 37, 300):
    h = [random.randrange(p) for _ in range(n)] + [1]
    A = Algebra(h, p)
    H = sp.Poly(list(reversed(h)), x, modulus=p)
    for _ in range(3):
        a = [random.randrange(p) for _ in range(n)]
        b = [random.randrange(p) for _ in range(n)]
        ea, eb = A.elt(a), A.elt(b)
        Pa = sp.Poly(list(reversed(a)), x, modulus=p)
        Pb = sp.Poly(list(reversed(b)), x, modulus=p)
        prod = (Pa * Pb).rem(H)
        got = [int(c) % p for c in (ea * eb).a]
        want = [int(c) % p for c in reversed(prod.all_coeffs())]
        want += [0] * (n - len(want))
        assert got == want, 'mul mismatch'
        if sp.gcd(Pa, H).degree() == 0:
            assert not ((ea * ea.inv()) - 1), 'inverse mismatch'
    # determinant vs sympy over F_p for a 4x4 matrix of scalars embedded in A
    M = [[random.randrange(p) for _ in range(4)] for _ in range(4)]
    d = det_berkowitz([[A.elt(v) for v in r] for r in M], A.elt(1), A.elt(0))
    assert int(d.a[0]) == int(sp.Matrix(M).det()) % p and not d.a[1:].any()
# negative control: non-unit detection
h = sp.Poly((x - 3) * (x - 5) * (x - 7), x, modulus=p)
A = Algebra([int(c) % p for c in reversed(h.all_coeffs())], p)
z = A.elt([p - 3, 1])  # x - 3: zero divisor
assert not z.is_unit() and (A.elt([p - 4, 1])).is_unit()
print('alg tests passed')
