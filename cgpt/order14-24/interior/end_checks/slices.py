"""Specialize one opening parameter exactly and decompose the pencil by its linear pivots."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from shapes import regular,combine,tail_test,in_state,pol
from algebraic import Fibre
from exceptional import charts
from functools import reduce

def decompose(state,flag,L,exc):
    F=Fibre(L)
    h,q,rc,pairs,_=regular(state,flag,exc)
    h=[z.rem(L) for z in h];q=[z.rem(L) for z in q]
    if not any(q) or (not h[0] and not q[0]):return
    opens=[rc]+([] if exc else in_state(state))
    pairs=[(m.rem(L),n.rem(L)) for m,n in pairs]
    # The complement of each previous pivot is included in the next chart.
    previous=[]
    for m,n in sorted(pairs,key=lambda v:sum(v[1].deg())):
        if not n:continue
        f=[v.rem(L) for v in combine(h,q,n,-m)]
        if not f[0] or not f[-1]:
            previous.append(n)
            if F.gcd(previous).degree()==0:return
            continue
        eq=previous+[m1*n-n1*m for m1,n1 in pairs]
        G=F.gcd(eq)
        if not G or G.degree()>0:
            D=tail_test(f,q).rem(L)
            G=G.gcd(F.get(D)).monic() if G else F.get(D)
        if not G:
            yield ('curve',L,n,f,[])
            previous.append(n)
            if F.gcd(previous).degree()==0:return
            continue
        G=F.strip(G,opens+[n,f[0],f[-1]])
        if G.degree()>0:
            yield ('regular',L,F.unpack(G.monic()),f,[])
        previous.append(n)
        if F.gcd(previous).degree()==0:return
    G=F.gcd([v for pair in pairs for v in pair])
    if not G:
        if flag!='F4':yield ('free-base',L,pol(0),h,q)
        return
    G=F.strip(G,opens)
    for bad in (q,[h[0],q[0]]):
        d=F.gcd(bad)
        if not d:return
        while (g:=G.gcd(d)).degree()>0:G=G.exquo(g)
    if G.degree()>0:yield ('pencil',L,F.unpack(G.monic()),h,q)

if __name__=='__main__':
    for i,(L,e) in enumerate(charts(),4):
        for flag in ('F4','F2'):
            print(i,flag,[(typ,str(l),g.deg()) for typ,l,g,f,q in decompose('IIb',flag,L,e)])
