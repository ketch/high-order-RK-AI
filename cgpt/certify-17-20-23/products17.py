"""Gram, endpoint and branching tests and the degree-nine graph argument for RK(35,17)."""
from visible17 import *
from trees16 import sqrt
from iv import exact0
import trees16
def prepare17(v,de):
    nod,P,t,Tp,R,m,ve,om,u=calc(v,de,True)
    c,D,X=v[-3:]
    sub=[m[i] for i in (0,1,3)]
    ids=select(sub,3)[1];extra=next(j for j in range(4) if j not in ids)
    r=solve([[r[i] for i in ids] for r in sub],[[-z[extra]]+e for z,e in zip(sub,basis(3))])
    polys=[add([Tp[i] for i in ids]+[Tp[extra]],list(v)+[int(i==0)]) for i,v in enumerate(zip(*r))]
    hs,u1,u2,u4=polys
    p0,p1=pair(R[2],u1),pair(R[2],u2);s=sqrt(p1*p1+4*p0);a,h=(p1+s)/2,(p1-s)/2
    fn=lambda p:[pair(m,p)/d for m,d in zip(basis(9),b.pw(c,8))]
    fs=[fn(p) for p in [hs,add([u1,u2],[1,a]),add([u1,u2],[1,h]),u4]]
    pre=(c,D,X,nod,None,None,ve,om,u,a,h,fs)
    # U(P_i), y U(P_i), and evaluation at the first reflected stage, on P7.
    m8=[[pair(f,p) for f in basis(8)] for p in Tp+list(map(shift,Tp))]+[basis(8)[0]]
    rows,_=select(m8,8);from iv import det
    determinant=det([m8[i] for i in rows]);assert not determinant.has0()
    print('Degree-nine test, rows',rows,'minor',show(determinant),flush=True)
    return pre,P,t,Tp
def eq(h,pre,P,t,Tp,de,detail=False):
    c,D,X,nod,_,_,ve,om,u,a,hh,fs=pre
    H=trees16.right_for_products(pre,h,True)
    rr=[r for o,r,f in H.rows if o>=7]
    mm=[[v*s for v,s in zip(f,b.pw(c,7))] for o,r,f in H.rows if o>=7]
    rows=solve(mm,rr);nd=[iv(0)]+nod
    lv=[i for i in range(4) if i!=de]
    Pi=[iv(0),iv(1)]
    for i,x in enumerate(nod):
        if i!=de:Pi=b.mul(Pi,b.lin(x))
    polys=[Pi]+[Tp[i] for i in lv]
    weights=[ [apply(col,[pair(q,p) for q in basis(8)]) for col in zip(*rows)] for p in polys]
    ys=[1-c*x for x in H.c]
    eta=[w/b.ev(Pi,x) for w,x in zip(weights[0],ys)]
    bs=square(list(zip(*[b.pw(x,8) for x in nd])),[iv(F(1,j+1))-sum(e*b.pw(y,j)[-1] for e,y in zip(eta,ys)) for j in range(9)])
    ts=[[iv(0)]+[r[i] for r in P]+[b.ev(Tp[i],y)-w/e for y,w,e in zip(ys,W,eta)] for i,W in zip(lv,weights[1:])]
    out=[sum(w*x*y for w,x,y in zip(bs+eta,ts[i],ts[j])) for i in range(3) for j in range(i+1)]
    tt=add(ts,[t[i] for i in lv])
    # Direct mixed condition from the reflected degree-two defect.
    # Tt has degree seven after cancellation of its degree-eight term by Pi.
    Tt=add([Tp[i] for i in lv],[t[i] for i in lv]);Tt=add([Tt,Pi],[1,-Tt[8]])[:8]
    delta=[apply(r,H.c)-x*x/2 for r,x in zip(H.A,H.c)]
    out += [tt[9],sum(e*d*(b.ev(Tt,y)-z)*(b.ev(Tt,y)-z) for e,d,y,z in zip(eta,delta,ys,tt[9:]))]
    if detail:
        assert all(not x.has0() for x in H.zeta+eta)
        bush=18*sum(w*b.pw(x,17)[-1] for w,x in zip(bs+eta,nd+ys))-1
        assert not bush.has0()
        print('Order-18 bush defect',show(bush))
    return out
def run(name):
    de,v,h=certify17(name);pre,P,t,Tp=prepare17(v,de);f=lambda w:eq(w,pre,P,t,Tp,de)
    print('Hidden residuals',list(map(show,f(h))),flush=True)
    ok,box=krawczyk(f,h,iv('1e-69').mag());assert ok=='PASSED'
    eq(box,pre,P,t,Tp,de,True)
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 'first')
