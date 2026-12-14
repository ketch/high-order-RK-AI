"""The whole I-alpha B end in its two normalized bridge nodes."""
from shape import *
from scales import inverse_pairing
from algebra import grid_norm
import sympy as sp
from functools import reduce,cache
from math import factorial

def build():
    D,T=sp.symbols('a b'); ss,be=sp.symbols('s beta')
    def row(j,lo,mid,hi):
        return (j*(j-1)*D*T*lo+j*(D*ss-(j+1)*(D+T))*mid+
                ((j+1)*(j+2-ss)-be)*hi)
    n={j:sp.Integer(j*(j-1)) for j in range(3,7)}
    sol=sp.solve([row(j,n[j-2],n[j-1],n[j]) for j in [5,6]],[ss,be],dict=True)[0]
    s,beta=[sp.factor(sol[v]) for v in (ss,be)]
    for j in [4,3,2]:
        n[j-2]=sp.factor(-row(j,0,n[j-1],n[j]).subs(sol)/(j*(j-1)*D*T))
    I=inverse_pairing()
    f1={j:I[0,j-1]*n[j] for j in range(1,7)}
    jf={j:sum(I[i,j-1]/(i+2) for i in range(6))*n[j] for j in range(1,7)}
    p0={j:sum(I[i,j-1]/((i+2)*(i+3)) for i in range(6))*n[j] for j in range(1,7)}
    P=[-n[0]]+[p0[j] for j in range(1,7)]
    Q=[(D*(s-2)-2*T)*n[0]-(2*(s-3)+beta)*n[1]]
    for j in range(1,8):Q.append(D*(T*jf.get(j-1,0)+(f1.get(j,0)-T*f1.get(j-1,0))/56))
    def clear(row):
        row=list(map(sp.cancel,row));loc=reduce(sp.lcm,[v.as_numer_denom()[1] for v in row])
        assert not sp.cancel((D*T*(D-1))**18/loc).as_numer_denom()[1].free_symbols
        return prim([pol(str(sp.cancel(z*loc)).replace('**','^')) for z in row])
    P,cp=clear(P);Q,cq=clear(Q)
    return n,s,beta,P,Q,cp,cq

def curves():
    n,s,beta,P,Q,cp,cq=build()
    guard=a*b*(a-1)*(b-1)*(a-b)
    assert all(not guard.rem(v) for z in (cp,cq) for v in z.factors())
    pro=grid_norm(P,Q);assert pro
    curves=[v for v in pro.factors() if guard.rem(v)]
    return P,Q,curves

if __name__=='__main__':
    P,Q,cs=curves()
    print('[X] I-alpha degrees in the physical scale',len(P)-1,len(Q)-1,
          'moving curve factors',[(v.deg(),str(v)[:60]) for v in cs],flush=True)
