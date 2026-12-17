"""Exact field identities, identification with the all-tree existence proof, and tableau comparison."""
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import runpy
import sys

import flint
from evaluate import Circuit, HERE, certified, decimal, ball
from fields12 import Base, Extension, setup


def algebra(C):
    P = flint.fmpz_poly(list(reversed(C.p)))
    assert P.factor() == (1, [(P,1)])
    d,z = setup(C)
    vals = C.evaluator(['quadratic']+['linear'+str(i) for i in range(1,10)],
                       Extension.coerce)({'d':Extension(d), 'z':z})
    assert all(v == 0 for v in vals)
    # The degree-one simple place of Q(d) over 101 is unramified.  The
    # discriminant is an integral unit there, with nonsquare residue.
    p = 101
    assert int(P(12))%p == 0 and int(P.derivative()(12))%p != 0
    def mod(q):
        return flint.nmod(q.numerator % p,p)/flint.nmod(q.denominator % p,p)
    l,k = C.evaluator(['l','k'],mod)({'d':mod(Fraction(12))})
    assert (int(l), int(k), int(l*l-4*k)) == (13,45,90)
    assert pow(90,50,101) == 100
    print('P irreducible of degree 12 over Q; quadratic irreducible over Q(d).')
    print('All nine middle equations vanish exactly in the degree-24 field.')


def project_certificate(C, out):
    root = HERE.parents[1]
    archive = root/'search/solutions/s19_p12_realization_smallcoef.txt'
    A = [[Fraction(0)]*19 for _ in range(19)]
    b = [Fraction(0)]*19
    for line in archive.read_text().splitlines():
        parts = line.split()
        if parts[0] == 'a':
            i,j = map(int,parts[1:3])
            A[i-1][j-1] = Fraction(parts[3])
        elif parts[0] == 'b':
            b[int(parts[1])-1] = Fraction(parts[2])
    c = list(map(sum,A))
    d = 1-c[15]
    start = [c[i] for i in (3,5,7,8,9)]+[(1-c[16])/d,1-c[13]]
    restore = sys.argv.copy()
    refine = root/'realization/one_more/order12_opt/refine.py'
    log = StringIO()
    with TemporaryDirectory() as tmp:
        try:
            sys.argv = [str(refine),str(Path(tmp)/'tableau.txt'),'93/250','427/1000',
                        '191/500',*map(str,start)]
            with redirect_stdout(log):
                check = runpy.run_path(str(refine),run_name='__main__')
        finally:
            sys.argv = restore
    for line in log.getvalue().splitlines():
        if any(s in line for s in ('Krawczyk','certified nonzero','sanity test')):
            print(line)
    # x and y are the actual dyadic centers of the two uniqueness boxes in refine.py.
    ours = [out[f'c{i}'] for i in (4,6,8,9,10)]
    ours += [1-out['c16'],1-out['c12'],out['rho'],out['sigma'],
             out['r3'],1-out['c14'],out['theta']]
    centers = check['x']+check['y']
    assert all((v-c.mid()).mag()*10**65 < ball.ONE for v,c in zip(ours,centers,strict=True))
    for i in range(19):
        for j in range(i):
            assert Fraction(decimal(out[f'a{i+1}_{j+1}'],110)) == A[i][j]
        assert Fraction(decimal(out[f'b{i+1}'],110)) == b[i]
    print('All 12 parameters inside the certified uniqueness boxes (distance < 1e-65).')
    print('All 190 coefficients agree with the archived 110-place rounding.')


if __name__ == '__main__':
    circuit = Circuit(HERE/'rk12_19_exact.txt')
    algebra(circuit)
    project_certificate(circuit, certified(circuit,110))
