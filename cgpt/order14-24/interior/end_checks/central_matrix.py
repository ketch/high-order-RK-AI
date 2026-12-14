"""The eight A2 moment forms, with a ninth bilinear form for projection."""
from fractions import Fraction
from functools import lru_cache,reduce
from itertools import combinations,combinations_with_replacement
from math import factorial,gcd,lcm
import random
def forms(w,normalize=True):
    def gram(i,j):return Fraction(factorial(i)*factorial(j),factorial(i+j+1))
    out=[[] for _ in range(8)]
    for j in range(1,6):
        vals=[[] for _ in out]
        for i in range(1,6):
            v=[gram(i+d,j) for d in range(4)]
            ij=Fraction(1,i+1);i2=ij/(i+2)
            for row,s in zip(vals,[v[1]-w*v[0],v[2]-w*v[1],(v[2]-w*v[1])*ij,v[3]-w*v[2],
                                  (v[3]-w*v[2])*ij,v[2]*i2,v[3]*i2,v[3]*i2/(i+3)]):row.append(s)
        for row,s in zip(out,vals):row.append(s)
    if not normalize:return out
    for k,form in enumerate(out):
        den=lcm(*(u.denominator for row in form for u in row))
        ints=[[int(u*den) for u in row] for row in form]
        cont=reduce(gcd,(x for row in ints for x in row))
        out[k]=[[x//cont for x in row] for row in ints]
    return out
def projection_rows():
    rng=random.Random(131)
    return [[[rng.randrange(-3,4) for i in range(5)] for j in range(5)] for z in range(2)]

def global_forms(w):
    zero=forms(Fraction(0),normalize=False);one=forms(Fraction(1),normalize=False)
    out=[]
    for base,shift in zip(zero,one):
        den=lcm(*(v.denominator for row in base+shift for v in row))
        out.append([[int(den*x)+w*int(den*(y-x)) for x,y in zip(r,s)] for r,s in zip(base,shift)])
    return out

def matrices(w,transpose=False,global_units=False):
    eqs=(global_forms(w) if global_units else forms(w))+projection_rows()
    if transpose:eqs=[list(map(list,zip(*form))) for form in eqs]
    # Degree-d monomials in f are encoded as five base-eight digits.
    units=[8**j for j in range(5)]
    mons=[sum(v) for v in combinations_with_replacement(units,5)]
    @lru_cache(None)
    def minors(rows,cols):
        if not rows:return {0:1}
        res={}
        for pos,j in enumerate(cols):
            sign=(-1)**pos
            vec=eqs[rows[-1]][j]
            for m,z in minors(rows[:-1],cols[:pos]+cols[pos+1:]).items():
                for c,u in zip(vec,units):
                    res[m+u]=res.get(m+u,0)+sign*z*c
        return res
    def column(ids):
        p=minors(ids,tuple(range(5)))
        return [p.get(m,0) for m in mons]
    alone=[column(v) for v in combinations(range(8),5)]
    either=[[column(v+(j,)) for v in combinations(range(8),4)] for j in [8,9]]
    return mons,alone+either[0],[[0]*len(mons) for _ in alone]+either[1]
if __name__=='__main__':
    import sys
    from pathlib import Path
    mons,D,E=matrices(Fraction(sys.argv[1]))
    with Path(sys.argv[2]).open('w') as out:
        for mat in (D,E):
            for row in mat:out.write(' '.join(map(str,row))+'\n')
