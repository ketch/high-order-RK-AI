"""Certify the left opening, the quartic node and the four equations on the right flag."""
from common import *

def left_data(k,x,n,d):
    v,h,u=shape(k);om=J(v);j=J(om);G=J(j);K=J(G)
    def ordroots(a):
        a1,a2,a8=a
        return [b.ev(G,a1),b.ev(G,a2),b.ev(v,a8)*b.ev(h,one)-b.ev(h,a8)*b.ev(v,one)]
    x1,x2,x8=isolate(ordroots,[iv(n[i])/d for i in (16,17,7)],2,'1e-230')
    x=[x1,x2]+x;x3,x4,x5=x[2:]
    I=lambda f,x:b.ev(J(f),x)
    s=[one]+[b.ev(K,xx)/b.ev(K,x1) for xx in (x2,x3)]
    def tests(f):return [b.ev(f,x1),b.ev(f,x2),I(f,x2)-s[1]*I(f,x1),I(f,x3)-s[2]*I(f,x1),b.ev(f,x3)]
    B=[t(om),om,j,t(j),G];M=list(zip(*map(tests,B)))
    def cut(f):
        w=square(M,[-a for a in tests(f)])
        return add([f]+B,[1]+w),w
    g1,w=cut(t(t(om)));ha,_=cut(v);hb,_=cut(t(v))
    s.append(I(g1,x4)/I(g1,x1))
    wA=I(ha,x4)-s[3]*I(ha,x1);wB=I(hb,x4)-s[3]*I(hb,x1)
    g2=add([ha,hb],[wB,-wA]);fs=add([g1,g2],[b.ev(g2,x4),-b.ev(g1,x4)])
    s.append(I(fs,x5)/I(fs,x1))
    p=poly(x);T=[z]+square([b.pw(xx,5)[1:] for xx in x],s)
    gs=list(map(J,[T,p,t(p),t(t(p)),t(t(t(p))) ]));M=[[b.ev(f,xx) for f in gs] for xx in x]
    a,bv=list(zip(*solve(M,[[xx*ss,ss] for xx,ss in zip(x,s)])))
    ga=add(gs,a);gb=add(gs,bv)
    y,=isolate(lambda q:[b.ev(ga,q[0])-q[0]*b.ev(gb,q[0])],[iv(n[21])/d],2,'1e-180')
    s6=b.ev(gb,y);mu=(s6-b.ev(T,y))/b.ev(p,y);q=times(p,y)
    return dict(k=k,x8=x8,x=x,s=s,e=w[:2],f4=g2,rho=[wB,-wA],y5=y,L5=p,B=[add([T,p],[1,mu]),q,t(q),t(t(q))])
def isolation19():
    _,_,n,u,_=table(19)
    k,d,x3,x4,x5,c,D,y2,y1=u
    L=left_data(k,[x3,x4,x5],n,d)
    def system(v,details=False):
        d,c,D,y2=v
        B=[scale(f,d) for f in L['B']];ve,om=right_shape(D)
        vf,pf=[inner(scale(f,c),15) for f in (ve,om)]
        ph=lambda f:apply(pf,f)
        M=[[ph(J(J(f))) for f in B],[ph(J(J(J(f)))) for f in B],[ph(J(J(t(f)))) for f in B]]
        cc=select(M,3)[1];fr=next(j for j in range(4) if j not in cc)
        rhs=[[int(i==j) for j in range(3)]+[-r[fr]] for i,r in enumerate(M)]
        co=solve([[r[j] for j in cc] for r in M],rhs)
        ba,bg,bt,l1=[add([B[j] for j in cc]+[B[fr]],list(w)+[int(i==3)]) for i,w in enumerate(zip(*co))]
        mm=[ph(J(f)) for f in (l1,t(l1),t(t(l1)))];m0,m1,m2=mm;dd=m0*m2-m1*m1
        def E(f):
            a,bv=ph(J(f)),ph(J(t(f)));hat=add([f,l1,t(l1)],[1,(bv*m1-a*m2)/dd,(a*m1-bv*m0)/dd])
            return [ph(hat),ph(t(hat)),ph(t(t(hat))),apply(vf,hat),apply(vf,t(hat))]
        l2=add([ba,bt],[1,y2]);V=[E(J(l1)),E(J(l2)),E(times(l2,y2))]
        # E(t l1) and E(l1) vanish exactly. Work on a fixed two-coordinate quotient.
        rr=select(list(zip(*V)),3)[0];rest=[i for i in range(5) if i not in rr]
        def pr(f):
            r=E(f);v=fit(V,r,rr)
            return [r[i]-apply(v,[h[i] for h in V]) for i in rest]
        def wedge(a,b):return a[0]*b[1]-a[1]*b[0]
        q=cross(V[0][:3],V[1][:3])
        eq=[apply(q,V[2][:3])]
        a=pr(add([J(bg),l2],[1,-1]));bb=pr(J(bt));i=coordinate(bb)
        h=-a[i]/bb[i];eq.append(wedge(a,bb));l3=add([bg,bt],[1,h]);q3=pr(l3);i=coordinate(q3)
        p3=pr(add([t(l3),l2],[1,-h]));y3=p3[i]/q3[i];a43=bb[i]/q3[i]
        eq.extend([wedge(p3,q3),wedge(bb,q3)])
        if details:
            y4,e43=square(list(zip(pr(bt),q3)),pr(add([t(bt),l2],[1,-1])))
            xp=(m2-y1*m1)/(m1-y1*m0)
            R=lambda f:xp*ph(J(f))-ph(J(t(f)))
            red=lambda f:add([f,l1],[1,-R(f)/R(l1)])
            Mpol=[times(l1,y1),J(l1),red(J(l2)),red(add([J(l3),l2],[1,-1])),red(add([J(bt),l3],[1,-a43]))]
            # These five exact linear tests on t P9 identify M. Full rank
            # upgrades membership of the remaining flag columns to containment in V.
            xx=[d*x for x in L['x']]; yy=d*L['y5']
            LL=B+[scale(L['L5'],d)]
            w=square([[b.ev(J(f),x) for x in xx] for f in LL],[b.ev(J(f),yy) for f in LL])
            def tests(f):
                return [b.ev(f,yy)-apply(w,[b.ev(f,x) for x in xx]),ph(J(J(f))),R(f)]+pr(f)
            rank_at_least([tests(f) for f in basis(11)[1:]],5)
            rank_at_least([f+[z]*(11-len(f)) for f in Mpol],5)
            assert all(val(v).has0() for f in Mpol for v in tests(f))
            disc=sqrt(q[1]*q[1]-4*q[0]*q[2]);nodes=[(-q[1]+disc)/(2*q[2]),(-q[1]-disc)/(2*q[2])]
            if val(nodes[0]-iv(n[28])).mag()>val(nodes[1]-iv(n[28])).mag():nodes.reverse()
            return dict(**L,d=d,c=c,D=D,V=Mpol,ps=[l1,l2,l3,bt,scale(L['L5'],d)],y=[y1,y2,y3,y4,d*L['y5']],nodes=nodes,xp=xp)
        return eq
    X=isolate(system,[d,c,D,y2],2,'1e-130')
    return system(X,True)
def cross(a,b):
    return [a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3)]
if __name__=='__main__':print('Physical right nodes',list(map(show,isolation19()['nodes'])))
