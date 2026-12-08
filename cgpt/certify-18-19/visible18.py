"""Unnormalized equations for the 39-stage flag.  The three middle roots are variables."""
from common import *

def isolation18():
    A,w,n,u,hidden=table(18);d,x3,x4,c,D,y1=u
    def opening(v):
        k,x1,x2,x8=v;v0,h,_=shape(k);G=J(J(v0))
        return [b.ev(G,x1),b.ev(J(G),x1),b.ev(J(G),x2),b.ev(v0,x8)*b.ev(h,one)-b.ev(h,x8)*b.ev(v0,one)]
    k,x1,x2,x8=isolate(opening,[iv(n[i])/d for i in (5,14,15,7)],2,'1e-230')
    # Hold right-hand shape and scale fixed; x3,x4 and d are the other visible coordinates.
    def system(v,details=False):
        d,x3,x4,y2,y3,y4=v;xx=[d*x1,d*x2,x3,x4];ve,om=right_shape(D)
        vfun,phi=[inner(scale(f,c),13) for f in (ve,om)]
        p4=poly(xx);p3=times(p4,y4);p2=times(p3,y3);p1=times(p2,y2);ps=[p1,p2,p3,p4]
        ph=lambda f:apply(phi,f)
        alpha=lambda f:ph(J(J(f)))
        gamma=lambda f:alpha(J(f))
        eq=[alpha(p1),gamma(p1),alpha(t(p1)),gamma(p2)]
        m=[ph(J(f)) for f in (p1,t(p1),t(t(p1)))]
        xp=(m[2]-y1*m[1])/(m[1]-y1*m[0])
        R=lambda f:xp*ph(J(f))-ph(J(t(f)))
        a21=R(J(p2))/R(p1);a32=gamma(p3)/alpha(p2)
        a31=(R(J(p3))-a32*R(p2))/R(p1)
        V=[times(p1,y1),J(p1),add([J(p2),p1],[1,-a21]),add([J(p3),p1,p2],[1,-a31,-a32])]
        def col(f):return [ph(f),ph(t(f)),ph(t(t(f))),ph(J(f))]
        # r3(f)=phi((t^2+bt+a)f)+k phi(Jf); three independent rows.
        M=[col(f) for f in V];co=[[r[j] for j in (0,1,3)] for r in M]
        ids=select(co,3)[0];a,bb,kk=square([co[i] for i in ids],[-M[i][2] for i in ids])
        r3=lambda f:apply(col(f),[a,bb,1,kk])
        eq.append(r3(V[next(i for i in range(4) if i not in ids)]))
        def tail(q):
            a42=(gamma(p4)-q*alpha(p3))/alpha(p2)
            a41=(R(J(p4))-a42*R(p2)-q*R(p3))/R(p1)
            return add([J(p4),p1,p2,p3],[1,-a41,-a42,-q])
        w0=r3(tail(z));q=w0/(w0-r3(tail(one)));V.append(tail(q))
        # The independent fourth right-polynomial constraint is the remaining 5x5 minor.
        rows=[[ph(f),ph(t(f)),ph(J(f)),apply(vfun,f),apply(vfun,t(f))] for f in V]
        cols=list(zip(*rows));ids=select(rows,4);rr,cc=ids
        j=next(i for i in range(5) if i not in cc);i=next(k for k in range(5) if k not in rr)
        ww=square([[rows[k][l] for l in cc] for k in rr],[rows[k][j] for k in rr])
        eq.append(rows[i][j]-apply(ww,[rows[i][l] for l in cc]))
        if details:
            s=sqrt(bb*bb-4*a)
            return dict(k=k,x8=x8,x=[x1,x2,x3/d,x4/d],d=d,c=c,D=D,V=V,ps=ps,y=[y1,y2,y3,y4],nodes=[(-bb+s)/2,(-bb-s)/2],xp=xp)
        return eq
    init=[d,x3,x4]+[iv(n[i]) for i in (20,19,18)]
    X=isolate(system,init,2)
    return system(X,True)
if __name__=='__main__':print('Physical right nodes',list(map(show,isolation18()['nodes'])))
