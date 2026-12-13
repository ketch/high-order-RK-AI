"""Write the regular curve C(k,x) and the five regular shape coordinates v_i(k,x) modulo a prime,
as dense coefficient arrays, for the independent FLINT checks in indep.c.
Input: cgpt/order14-24/interior/end_checks/remaining.json (key 'regular'); a = k, b = x."""
import json, sys
from fractions import Fraction
import sympy as S

def dense(expr, p, a, b):
    P = S.Poly(S.sympify(expr.replace('^', '**')), a, b)
    dk, dx = P.degree(a), P.degree(b)
    arr = [[0]*(dx+1) for _ in range(dk+1)]
    for (i, j), c in P.terms():
        c = Fraction(int(S.numer(c)), int(S.denom(c)))
        assert c.denominator % p
        arr[i][j] = c.numerator * pow(c.denominator, -1, p) % p
    return dk, dx, arr

def main(jsonpath, p, out):
    r = json.load(open(jsonpath))['regular']
    a, b = S.symbols('a b')
    polys = [r['curve']] + list(r['shape'])
    assert len(polys) == 6
    with open(out, 'w') as f:
        f.write('%d\n' % p)
        for e in polys:
            dk, dx, arr = dense(e, p, a, b)
            f.write('%d %d\n' % (dk, dx))
            for row in arr:
                f.write(' '.join(map(str, row)) + '\n')

if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3])
