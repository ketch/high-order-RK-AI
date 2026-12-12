"""Check A: where does cgpt/order38/method38.py spend its time under SymPy 1.12?  Times the three SymPy steps of
quadrature_nodes (moment matrix, Matrix.inv, Poly.intervals to 1e-240) for the order-37 and order-38 node
polynomials, using the same calls as method37.py / method38.py.  Run: python3 -I sympy_timing.py"""
import time
import sympy as sp
t = sp.Symbol('t')
print('sympy', sp.__version__, 'ground types', sp.polys.domains.groundtypes.GROUND_TYPES if hasattr(sp.polys.domains.groundtypes, 'GROUND_TYPES') else '?', flush=True)
for name, base, ends, cnt, deg in [
        ('order 37', [sp.Rational(200*i-1, 1000) for i in range(1, 5)], [sp.Rational(200*i-2, 1000) for i in range(1, 5)], [6, 3, 2, 1], 12),
        ('order 38', [sp.Rational(200*i-2, 1000) for i in range(1, 5)], [sp.Rational(200*i-3, 1000) for i in range(1, 5)], [7, 3, 2, 1], 13)]:
    t0 = time.time()
    w = sp.Poly(t*sp.prod(t-x for x in base), t)
    eq = []
    for left, right, count in zip([0]+ends, ends, cnt):
        for k in range(count):
            row = []
            for j in range(deg+1):
                P = (w*sp.Poly(t**(k+j), t)).integrate()
                row.append(P.eval(right)-P.eval(left))
            eq.append(row)
        w *= sp.Poly(t-right, t)
    M = sp.Matrix(eq)
    t1 = time.time()
    coeff = M[:, :deg].inv()*(-M[:, deg])
    t2 = time.time()
    poly = sp.Poly(t**deg+sum(c*t**i for i, c in enumerate(coeff)), t)
    iv = poly.intervals(eps=sp.Rational(1, 10**240))
    t3 = time.time()
    print(f'{name}: moment matrix {t1-t0:.1f} s, Matrix.inv {t2-t1:.1f} s, intervals {t3-t2:.1f} s ({len(iv)} roots)', flush=True)
