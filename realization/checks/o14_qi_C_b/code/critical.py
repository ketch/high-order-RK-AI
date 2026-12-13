"""Check C-b, step 3 (workstation, python-flint 0.9).

Exact resultants R_D = Res_T(C, dC/dD) and R_T = Res_T(C, dC/dT) in Z[D], their factorization over Q
(after removing only D and D-1), the leading coefficient lc_T(C)(D), and the comparison of the factor lists
of R_D and R_T. Writes data/crit_factors.txt: one line per (resultant, factor): "X e coeffs..." with X in
{D, T}, multiplicity e, integer coefficients in ascending powers of D.
"""
import sys
import time
import flint

W = sys.argv[1] if len(sys.argv) > 1 else '.'
ctx2 = flint.fmpz_mpoly_ctx.get(('D', 'T'), 'lex')


def load_C():
    d = {}
    for line in open(f'{W}/data/C.txt'):
        i, j, co = line.split()
        d[(int(i), int(j))] = int(co)
    return ctx2.from_dict(d)


def to_poly_D(p):
    d = p.to_dict()
    deg = max(i for (i, j) in d)
    co = [0] * (deg + 1)
    for (i, j), v in d.items():
        assert j == 0
        co[i] = int(v)
    return flint.fmpz_poly(co)


def coeff_T(p, k):
    """coefficient of T^k of p in Z[D] as fmpz_poly"""
    d = p.to_dict()
    deg = max([i for (i, j) in d if j == k], default=0)
    co = [0] * (deg + 1)
    for (i, j), v in d.items():
        if j == k:
            co[i] = int(v)
    return flint.fmpz_poly(co)


t0 = time.time()
C = load_C()
x = flint.fmpz_poly([0, 1])
lcT = coeff_T(C, 18)
print('lc_T(C) = coeff of T^18: degree', lcT.degree(), ' factors:',
      [(g.degree(), e) for g, e in lcT.factor()[1]], flush=True)
out = open(f'{W}/data/crit_factors.txt', 'x')
lists = {}
for X in ('D', 'T'):
    CX = C.derivative(X)
    t1 = time.time()
    R = to_poly_D(C.resultant(CX, 'T'))
    print(f'R_{X} = Res_T(C, C_{X}): degree {R.degree()}, height {R.height_bits()} bits, '
          f'time {time.time() - t1:.1f}s', flush=True)
    a = 0
    while R(0) == 0:
        R = R // x
        a += 1
    b = 0
    while R(1) == 0:
        R = R // (x - 1)
        b += 1
    print(f'   removed D^{a} (D-1)^{b}', flush=True)
    t1 = time.time()
    const, facs = R.factor()
    print(f'   factored in {time.time() - t1:.1f}s; constant {const}', flush=True)
    facs = sorted(facs, key=lambda ge: (ge[0].degree(), ge[1], str(ge[0])))
    lists[X] = facs
    tot = 0
    for g, e in facs:
        tot += g.degree() * e
        if g.leading_coefficient() < 0:
            g = -g
        txt = str(g) if g.degree() <= 2 else f'degree {g.degree()}, height {g.height_bits()} bits'
        print(f'   factor {txt}  multiplicity {e}', flush=True)
        out.write(f'{X} {e} ' + ' '.join(str(int(v)) for v in g.coeffs()) + '\n')
    print(f'   total degree accounted {tot} = {R.degree()}', flush=True)
out.close()
# compare the two lists and the leading coefficient
for gD, eD in lists['D']:
    for gT, eT in lists['T']:
        if gD == gT or gD == -gT:
            print(f'common factor of degree {gD.degree()}: multiplicity {eD} in R_D, {eT} in R_T')
for gT, eT in lists['T']:
    if lcT % gT == 0:
        print(f'factor of R_T of degree {gT.degree()} (multiplicity {eT}) divides lc_T(C)')
for gD, eD in lists['D']:
    if lcT % gD == 0:
        print(f'factor of R_D of degree {gD.degree()} (multiplicity {eD}) divides lc_T(C)')
print('total time %.1fs' % (time.time() - t0))
