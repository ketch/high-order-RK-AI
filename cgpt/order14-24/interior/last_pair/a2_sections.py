"""Two slices of the joined A2 curve in the pencil coordinate, at arbitrary middle node."""
from pathlib import Path
import json, sys
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(base/'end_checks'),str(base.parent)]
from central_matrix import matrices
from central_slice import residue,shape
from rational import a,pol,S,linear_places,A2full
from algebra import factor_a
from one_variable_prefix import projective_test,opposite_moments

def run():
    for line in (base/'end_checks/factors/central-cover.jsonl').read_text().splitlines():
        item=json.loads(line)
        j=item['form'];D=pol(item['polynomial'])
        factors=factor_a(D)
        assert sorted((h.deg()[0],e) for h,e in factors)==[(1,50),(1,50),(250,1)]
        for h,e in factors:
            if h.deg()[0]==1:
                assert not (a*(a-1)).rem(h)
                continue
            for p0 in S.primerange(1009,5000):
                p=int(p0)
                for w in linear_places(h,p):
                    if w in (0,1):continue
                    fg=[]
                    for trans in (False,True):
                        mons,M,N=matrices(w,trans,global_units=True)
                        rows=M if j==0 else M[:56]+N[56:]
                        fg.append(shape(mons,residue(rows,[[0]*126]*126,0,p),p))
                    if not all(fg):continue
                    f,g=fg
                    if not (f[0] and f[-1] and g[0] and g[-1]):continue
                    assert A2full(f,g,w,p)
                    left=projective_test(opposite_moments(g,w,p),p)
                    right=projective_test(opposite_moments(f,(1-w)%p,p),p)
                    if left!=([7,12,15],0,0) or right!=left:continue
                    print('[X] A2 pencil section',j,'degree-250 orbit at',p,w,
                          'two corank-one kernels; both necessary projective prefix gcds are one')
                    print('[M] deleting either univariate generator gives roots of degree at most 7 or 12; full degrees retained')
                    break
                else:continue
                break
            else:raise ArithmeticError('no qualifying place')
if __name__=='__main__':run()
