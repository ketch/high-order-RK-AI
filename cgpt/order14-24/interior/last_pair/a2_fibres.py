"""Exact exclusion of selected physical middle nodes for the full A2 incidence."""
from a2_sections import base
from central_matrix import matrices
from central_slice import save, residue, shape
from one_variable_prefix import projective_test, opposite_moments
from rational import A2full, B, pol, linear_places, S, polynomial, at_a
from one_variable_prefix import equations
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys


def test(w, row, families):
    multiplicity, text = row.split(' ', 1)
    factor = pol(text)
    degree = factor.deg()[0]
    for prime in S.primerange(1009, 3500):
        p = int(prime)
        if w.denominator % p == 0:
            continue
        W = w.numerator * pow(w.denominator, -1, p) % p
        if W in (0, 1):
            continue
        for t in linear_places(factor,p):
            models=[shape(mons,residue(M,N,t,p),p) for mons,M,N in families]
            if any(v is None for v in models):
                continue
            f,g=models
            if not A2full(f,g,W,p):
                continue
            for side,G,side_w in ((0,g,W),(1,f,(1-W)%p)):
                moments=opposite_moments(G,side_w,p)
                if not any(moments):
                    continue
                if projective_test(moments,p) != ([7,12,15],0,0):
                    continue
                polys=[polynomial(at_a(pol(str(v).replace('a','b')),0,p),p) for v in equations(moments)[1][:2]]
                for v,u in (polys,polys[::-1]):
                    witness=min((q for q,_ in v.factor_list()[1]),key=lambda q:q.degree())
                    assert v.rem(witness).is_zero and u.rem(witness)
                print('[X] orbit degree and multiplicity',degree,multiplicity,'place',p,t,'end',side,
                      'full prefix degrees 7 and 12, gcd one; [M] either single-equation deletion has a root',flush=True)
                return degree
    raise ArithmeticError(('no unit prefix certificate',str(w),degree))


def run(w):
    exe=os.environ['CENTRAL_DET']
    fam=[matrices(w,side) for side in (False,True)]
    with TemporaryDirectory(dir=os.environ.get('TMPDIR','.')) as scratch:
        paths=[Path(scratch)/str(side) for side in range(2)]
        for path,(_,M,N) in zip(paths,fam):
            save(M+N,path)
        factors=subprocess.check_output([exe,str(paths[0])],text=True).splitlines()
        assert sum(int(e)*pol(H).deg()[0] for e,H in (r.split(' ',1) for r in factors))==70
        print('[X] exact projected degree 70 at w =',w,flush=True)
        for row in factors:
            e,H=row.split(' ',1)
            h=pol(H)
            if h.deg()[0]==1:
                T=S.sympify(str(h))
                a,=T.free_symbols
                t,=S.solve(T,a)
                excluded=False
                for side,((mons,_,_),path) in enumerate(zip(fam,paths)):
                    rank,*piv=map(int,subprocess.check_output([exe,str(path),str(t.p),str(t.q)],text=True).split())
                    if any(mons.index(5*8**i) in piv for i in (0,4)):
                        print('[X] exact boundary kernel at',t,'multiplicity',e,'end',side,'rank',rank,flush=True)
                        excluded=True
                        break
                if excluded:
                    continue
            test(w,row,fam)
    print('[P,X] no A2 pair over this middle node or its reflection',w,1-w,flush=True)


if __name__=='__main__':
    run(Fraction(sys.argv[1]))
