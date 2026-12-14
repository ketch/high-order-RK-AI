"""Recover a cubic condition on the physical double node from a quintic and its normal."""
from fractions import Fraction
from pathlib import Path
import sys

from one_variable_prefix import equations, opposite_moments
from rational import a, at_a, compact, cols, pol, polynomial, value


def divided_coefficients(F, B, G):
    at_g = lambda row: sum(z * G**i for i, z in enumerate(row))
    FG, BG = at_g(F), at_g(B)
    numerator = [z * FG - y * BG for z, y in zip(B, F)]
    # The quotient is monic synthetic division in t, including at G=0.
    v = [numerator[-1]]
    for coefficient in reversed(numerator[1:-1]):
        v.append(coefficient + G * v[-1])
    v.reverse()
    return v, numerator[0] + G * v[0]


def flag_polynomial(f, moments):
    # Coefficients of F=f/t and B=Jf/t, starting at degree zero.
    F = list(map(pol, f)) + [pol(0)]
    B = [pol(0)] + [z * Fraction(1, i + 2) for i, z in enumerate(F[:5])]
    v, remainder = divided_coefficients(F, B, a)
    assert not remainder
    return sum((z * moments[j + 2] * Fraction(1, (j + 2) * (j + 3))
                for j, z in enumerate(v)), pol(0))


def quartic_polynomials(f, moments):
    F = sum((v * a**j for j, v in enumerate(f)), pol(0))
    tail = sum((f[i] * moments[j+2] * Fraction(1, (j+2)*(j+3)) * a**(i-j-1)
                for i in range(1, 5) for j in range(i)), pol(0))
    return F, tail


def over_prime(z, p):
    return polynomial(at_a(pol(str(z).replace('a', 'b')), 0, p), p)


def run():
    from shapes import regular
    p = 1009
    f = [value(z, 2, 339, p) for z in regular('IIb', 'F2')[4][2]]
    moments = compact(cols(f, p), p)[0]
    flag = over_prime(flag_polynomial(f, moments), p)
    prefix = over_prime(equations(moments)[1][0], p)
    common = flag.gcd(prefix)
    assert flag.degree() == 3 and not int(common.eval(566)) % p
    print('[M] genuine regular prefix, degree of flag polynomial', flag.degree(),
          'common node factor', common.as_expr())

    from free_slices import curves
    q, curve, tail = curves()
    k, x, G = 5, 828, 725
    assert not value(curve, k, x, p)
    assert not sum(value(z, k, x, p)*pow(G,i,p) for i,z in enumerate(tail)) % p
    q = [value(z, k, x, p) for z in q]
    f = [(u-G*v) % p for u,v in zip([0]+q,q+[0])]
    moments = compact(cols(f, p), p)[0]
    F, L = [over_prime(z, p) for z in quartic_polynomials(f, moments)]
    assert (F.degree(), L.degree(), F.gcd(L).degree()) == (4, 3, 1)
    assert not int(F.gcd(L).eval(G)) % p
    perturbed = list(moments)
    perturbed[2] += 1
    bad = over_prime(quartic_polynomials(f, perturbed)[1], p)
    assert F.gcd(bad).degree() == 0
    print('[M] common-quartic opening and cubic tail at 1009, roots',k,x,G,
          'recover the unique double node; perturbing the third moment gives unit gcd')

    from central_matrix import matrices
    from central_slice import residue, shape
    w = Fraction(2, 3)
    p, s = 1013, 688
    fg = []
    for transpose in (False, True):
        mons, M, N = matrices(w, transpose)
        fg.append(shape(mons, residue(M, N, s, p), p))
    f, g = fg
    W = w.numerator * pow(w.denominator, -1, p) % p
    moments = opposite_moments(g, W, p)
    flag = over_prime(flag_polynomial(f, moments), p)
    prefix = over_prime(equations(moments)[1][1], p)
    assert (flag.degree(), prefix.degree(), flag.gcd(prefix).degree()) == (3, 12, 0)
    F, L = [over_prime(z, p) for z in quartic_polynomials(f, moments)]
    assert (F.degree(), L.degree(), F.gcd(L).degree()) == (4, 3, 0)
    print('[X] residual A2 orbit at w=2/3, place',p,s,
          'flag against degree-12 prefix gives unit gcd; common-quartic degrees 4,3, unit gcd')
    for name, first, second in (('flag/prefix', flag, prefix), ('quartic/tail', F, L)):
        for retained, dropped in ((first,second), (second,first)):
            witness = min((part for part, _ in retained.factor_list()[1]), key=lambda z: z.degree())
            assert retained.rem(witness).is_zero and not dropped.rem(witness).is_zero
            print('[M] single-equation deletion',name,'retained-degree',retained.degree(),
                  'witness factor',witness.monic().as_expr())
    print('[P,X] common-quartic resultant multidegrees (4,7,4) give at most 2085 central pairs on the specified side')


def stored_controls():
    from contextlib import redirect_stdout
    from io import StringIO
    from stored import ROOT, run as read_end
    import mpmath as mp
    files = [ROOT/'search/solutions'/('s25_p14_realization_%s.txt'%n) for n in ('medium','minerr','smallcoef')]
    assert len(files) == 3
    for file in files:
        with redirect_stdout(StringIO()):
            f, normal, G = read_end(file)
        F = f + [0]
        B = [0] + [z/(i+2) for i,z in enumerate(f)]
        v, remainder = divided_coefficients(F,B,G)
        residual = sum(z*normal[j+2]/((j+2)*(j+3)) for j,z in enumerate(v))
        assert max(abs(residual),abs(remainder)) < mp.mpf('1e-65')
        print('[N]',file.name,'right-end double-node cubic, residual',mp.nstr(abs(residual),4))


if __name__ == '__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    run()
    stored_controls()
