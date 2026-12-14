"""Exclude a stage-eleven functional supported at one evaluation node."""
from rational import *
from algebra import grid_norm,linear_places,value,at_a
from central_matrix import forms
from itertools import combinations
from math import factorial
def run():
    t=S.Symbol('t');L=pol('429*a^6-1287*a^5+1485*a^4-825*a^3+225*a^2-27*a+1')
    fs=L.factors();assert len(fs)==1 and fs[0].deg()[0]==6
    assert not S.gcd(S.Poly(str(L).replace('^','**').replace('a','t'),t),
                     S.Poly(str(L).replace('^','**').replace('a','t'),t).diff()).degree()
    # Moment j of evaluation at the physical point a is a^(j-1) up to scale.
    gram=S.Matrix(6,6,lambda i,j:S.Rational(factorial(i+1)*factorial(j+1),factorial(i+j+3)))
    inv=gram.inv();assert all(x.q==1 for x in inv)
    u=[sum((int(inv[i,j])*a**j for j in range(6)),pol(0)) for i in range(6)]
    for pp in S.primerange(1009,3000):
        p=int(pp)
        for A in linear_places(L,p):
            U=[value(v,A,0,p) for v in u]
            if not U[-1]:continue
            # b is the physical middle node. The division remainder vanishes at b.
            g=[pol(0)]*5;g[-1]=pol(U[-1])
            for j in range(4,0,-1):g[j-1]=U[j]+(1-b)*g[j]
            remainder=U[0]+(1-b)*g[0]
            G=polynomial(at_a(remainder,0,p),p)
            assert G.degree()==5
            forms0=forms(Fraction(0),normalize=False);forms1=forms(Fraction(1),normalize=False)
            rows=[[sum((g[j]*(z[j][i]+b*pol(one[j][i]-z[j][i])) for j in range(5)),pol(0))
                   for i in range(5)] for z,one in zip(forms0,forms1)]
            for d in range(3):
                rows.append([pol(Fraction(A**(j+d)*factorial(j),factorial(j+d))) for j in range(1,6)])
            common=G
            for ix in combinations(range(len(rows)),5):
                D=det([rows[i] for i in ix]);v=polynomial(at_a(D,0,p),p)
                common=common.gcd(v)
                if common.degree()==0:
                    print('[X] single-evaluation normal: simple degree-six place',p,A,'all five possible opposite roots excluded by rank, last minor',ix,flush=True)
                    return
    raise ArithmeticError('rank test did not exclude all nodes')
if __name__=='__main__':run()
