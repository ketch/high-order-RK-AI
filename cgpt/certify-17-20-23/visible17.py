"""The 12 visible equations at the stored 35-stage order-17 solutions."""
from adjoint23 import *
from join16 import pair
from itertools import permutations
from iv import independent
src17=here.parents[1]/'realization/one_more/order17c/methods'
def opening(v,detail=False):
    x,xi,z,w,w3=v[:5];d=x/xi;k=xi*(xi-1)*(4*xi-5)/(6*xi*xi-15*xi+10)
    a=k*k*k*(6*k*k-15*k+10);Q=b.prod([0,0,1],b.lin(xi),b.lin(xi))
    tm=[Q,shift(Q),shift(shift(Q))]
    la=[b.ev(b.dif(p),k)-a*b.ev(b.dif(p),iv(1)) for p in tm];mu=[b.ev(J(p),xi) for p in tm]
    pc=[la[(i+1)%3]*mu[(i+2)%3]-la[(i+2)%3]*mu[(i+1)%3] for i in range(3)]
    e1=pc[2]/7;e0=-pc[0]/(3*xi)
    b0,b1=square([la[:2],la[1:]],[la[2]*e1,la[1]*e0*xi-la[2]*(e0-e1*xi)])
    ph=[-z*b0,-e0*xi+b0-z*b1,e0-e1*xi+b1+z*e1];cu=[0,-e0*xi,e0-e1*xi,e1]
    ka=-b.ev(cu,w)/b.ev(ph,w);be=-(b.ev(b.dif(cu),w)+ka*b.ev(b.dif(ph),w))/b.ev(ph,w)
    w2=-(cu[2]+ka*ph[2]+be*(ph[1]-w*ph[2]))/(e1+be*ph[2])-2*w
    psi=b.mul(Q,ph);jp=J(psi);n0=b.ev(jp,xi)
    e2=add([jp,b.mul(psi,b.lin(w))],[1,-1]);e_1=b.prod(Q,b.lin(w),b.lin(w),b.lin(w2))
    g=-b.ev(b.dif(e2),w2)/b.ev(b.dif(e_1),w2)
    t=[iv(1),b.ev(jp,w)/n0,b.ev(e2,w2)/n0,b.ev(add([e2,e_1],[1,g]),w3/d)/n0]
    if detail:return k,a,Q,[b0,b1,-e1],ph,cu,ka,psi
    return [x,w*d,w2*d,w3],t
def calc(v,de,detail=False):
    nod,t=opening(v)
    E=[b.pw(x,8) for x in nod]
    nu=[add([r,E[0]],[1,-y]) for r,y in zip(E[1:],t[1:])]
    U=restrict(basis(8)[1:],nu)
    lv=[i for i in range(4) if i!=de];P=basis(4);eq=[]
    for i,y in enumerate(v[5:9]):
        js=list(map(J,U));Mat=[[(nod[j]-y)*t[j] for j in lv]]+[[b.ev(f,nod[j]) for j in lv] for f in js]
        rhs=[iv(0)]+[b.ev(f,y) for f in js]
        if i<3:
            w=square(Mat[:3],rhs[:3]);eq += [apply(r,w)-z for r,z in zip(Mat[3:],rhs[3:])]
        else:
            w=[v[9]]+square([r[1:] for r in Mat],[z-r[0]*v[9] for r,z in zip(Mat,rhs)])
        co=[iv(0)]*4
        for j,a in zip(lv,w):co[j]=a
        P.append(co);nod.append(y)
        if len(U)>1:U=restrict(U,[add([b.pw(y,7)]+[E[j][:8] for j in lv],[1]+[-a for a in w])])
    Tp=[[iv(0)]+list(z) for z in zip(*solve([b.pw(x,8)[1:] for x in nod],P))]
    c,D,X=v[-3:]
    ve=[0,iv(1),0,-2*(D+1),2*(D+1),-3*(D+1)/5];om=J(ve);u=J(om)
    R=[[a/p for a,p in zip(f,b.pw(c,8))] for f in [om,shift(om),shift(shift(om)),u]]
    m=[[pair(f,p) for p in Tp] for f in R]
    g=R[-1]
    eq += [pair(f,p) for f in [J(g),b.mul(g,b.lin(X))] for p in Tp]
    from math import prod
    eq.append(sum((-1)**sum(i>j for k,i in enumerate(pm) for j in pm[k+1:])*prod(m[i][j] for i,j in enumerate(pm)) for pm in permutations(range(4))))
    if detail:return nod,P,t,Tp,R,m,ve,om,u
    return eq
def load(name):
    lines=(src17/('s35_p17_'+name+'.txt')).read_text().splitlines()
    de=int(lines[1].split('de = ')[1].split(';')[0])-1
    return de,*[list(map(iv,lines[i].split(' = ')[-1].split())) for i in (1,2)]
def certify17(name):
    de,v,h=load(name);fn=lambda q:calc(q,de)
    F0=fn(independent(v));ids=select([z.g for z in F0],12)[1]
    def put(w):
        a=list(v)
        for i,z in zip(ids,w):a[i]=z
        return a
    f=lambda w:fn(put(w))
    center=newton(f,[v[i] for i in ids],2)
    ok,box=krawczyk(f,center,iv('1e-175').mag());assert ok=='PASSED'
    return de,put(box),h
if __name__=='__main__':certify17(sys.argv[1] if len(sys.argv)>1 else 'first')
