"""Resolve the lower-degree verticals of the common-quartic component."""
from free_fibres import *
from algebra import fibre_eval,fibre_gcd
from good_fibre import strip
def rank_rows():
    q=[pol(1)]
    for s in (1,a,b):q=mulnode(q,s)
    samples=[cof(qcols(mulnode(q,pol(z)))) for z in range(1,8)]
    return [interpolate(list(v)) for v in zip(*samples)]
def univar(v):return sum((y*b**j for j,y in enumerate(v)),pol(0))
def split(L,C,T,D,R,M,S0):
    # An auxiliary small resultant identifies a distinguished x over Q[k]/L.
    special=fibre_gcd(L,C,S0 if L.deg()[0]==42 else T[-1])
    assert special.deg()[1]==1
    x=b-special;assert x.deg()[1]<=0
    other=strip(L,C,special)
    rows=[fibre_eval(L,y,x) for y in T];TZ=univar(rows)
    if L.deg()[0]==42:
        Y=TZ
        for row in M:
            Y=fibre_gcd(L,Y,univar([fibre_eval(L,y,x) for y in row]))
        assert Y.deg()[1]==1
        TZ=strip(L,TZ,Y)
        assert TZ.deg()[1]==2
    else:assert TZ.deg()[1]==2
    for pp in S.primerange(1009,3000):
        p=int(pp)
        for k in linear_places(L,p):
            sub=lambda z:polynomial(at_a(z,k,p),p)
            q=sub(other)
            if q.degree()!=other.deg()[1] or q.gcd(sub(R)).degree()!=0:continue
            xx=value(x,k,0,p)
            if not xx:continue
            g=sub(TZ);d=polynomial([value(y,k,xx,p) for y in D],p)
            if g.degree()==TZ.deg()[1] and g.gcd(d).degree()==0:
                print('[X] residual x and z gcds one at',p,k,xx,'k degree',L.deg()[0],flush=True)
                return
    raise ValueError('no unit place')
def run():
    C,T,D,R,fac=projected()
    M=rank_rows();S0=grid_norm(T,M[0])
    for L,e in fac:
        if not (a*(a-1)).rem(L):continue
        if L.deg()[0]>50:assert main_orbit(L,C,T,D,R)
        else:split(L,C,T,D,R,M,S0)
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]));run()
