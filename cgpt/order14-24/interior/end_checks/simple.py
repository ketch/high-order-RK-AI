from rational import *
from shapes import stage,tail_test
from algebra import jj,tt
import os

def ia_f2():
    h=stage('Ia')[0]
    # a is the double-node G, b the nonzero coefficient E in the normalized shape.
    extended=h+[pol(0)]
    f=[pol(1)]+[b*Fraction(j+1,j-1)*(extended[j-1]-a*extended[j]) for j in range(2,6)]
    D=tail_test(f,h)
    rem=f[4]*f[0]*b
    for v in D.factors():
        if not rem.rem(v):continue
        print('Ia F2 factor',v.deg(),str(v)[:120],flush=True)
        if not v.deg()[1]:
            # Every shape at excluded a has to be examined unless F4 or rank fails.
            yield 'vertical',v,f;continue
        yield 'curve',v,f

def linear_curve(C,f):
    aa,bb=S.symbols('a b')
    lin=S.Poly(str(C).replace('^','**'),bb)
    assert lin.degree()==1
    num,den=[pol(str(x).replace('**','^')) for x in [-lin.nth(0),lin.nth(1)]]
    # If the leading coefficient vanishes, the constant cannot vanish
    # simultaneously: C is irreducible primitive and has positive b degree.
    assert not num.gcd(den).factors()
    D=max(v.deg()[1] for v in f);shape=[]
    for v in f:
        expr=S.Poly(str(v).replace('^','**'),bb)
        shape.append(sum((pol(str(co).replace('**','^'))*num**j*den**(D-j)
                          for (j,),co in expr.terms() if co),pol(0)))
    return prim(shape)[0]

if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    for kind,C,f in ia_f2():
        if kind=='curve':solve_family(linear_curve(C,f))
