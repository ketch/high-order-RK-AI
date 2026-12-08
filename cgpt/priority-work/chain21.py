"""Rational, seven-equation Schur complement for the order-21 chain, opening 5."""
import json
from join16 import root,b,iv,krawczyk
from trees16 import square,add_poly
from iv import I, newton, val
from fractions import Fraction as F
p=root/'realization/moderate/explicit20to22/data'
data=json.loads((p/'s21_52_b1_1.json').read_text())
marks=list(map(F,data['marks']));d0=F(data['d'])
ratios=[F(round(m/marks[0]*10**24),10**24) for m in marks[1:]]
nodes=[F(x)*d0 for x in data['x']]
def constants():
    poly=[48,-346,72,723,-738,216]
    z=newton(lambda x:[b.ev(poly,x[0])],[iv('0.1493')],8)[0]
    ok,box=krawczyk(lambda x:[b.ev(poly,x[0])],[z],iv('1e-160').mag()); assert ok=='PASSED'
    k=box[0]; k2=k*k;k3=k*k2
    h=b.J(b.mul([iv(0),iv(F(1,2)),iv(F(-3,2)),iv(1)],b.lin(k)))
    e=(72*k3-108*k2+12*k+12)/(6*k2*k2-10*k3+3*k2)
    v=[iv(0),iv(1)]+[e*h[j]/(j-1) for j in range(2,6)]
    a=add_poly([[0]+v,b.J(v)],[1,-2]);u=b.J(b.J(v))
    eq=[[0]+a,a,u,[0]+u,b.J(u)]
    M=[[f[j] if j<len(f) else 0 for f in eq] for j in range(3,8)]
    sol=square(M,[-a[j-2] for j in range(3,8)])
    # The remaining coefficient identity is gpoly's identity in Q[k].
    return v,-sol[0],sol[1],-sol[2]+2*sol[0],4-sol[3],-4-sol[4]
def equations(v,C,detail=False):
    d,a,*xs=v
    xs=[iv(nodes[0])]+xs
    pi=[iv(1)]
    for m in [0,a]+[a*t for t in ratios]:pi=b.mul(pi,[1-m,-1])
    fs=[[sum(w*F(1,i+j+1) for j,w in enumerate(pi)) for i in range(20)]]
    for x in xs[::-1]:fs.insert(0,[b1-x*a1 for a1,b1 in zip(fs[0],fs[0][1:])])
    f=lambda k,t:b.dot(fs[k],t)
    g=lambda k,t:f(k,b.J(t))
    ve,P,M,L0,L1,L2=C
    ve=[a/z for a,z in zip(ve,b.pw(d,5))]
    u=b.J(b.J(ve)); bb=b.mul(ve,[M*d*d,-P*d,1]);ju=b.J(u);jb=b.J(bb)
    B=[bb,u,[0]+u,ju,jb]
    fn=[lambda t:g(0,t),lambda t:g(1,t),lambda t:g(1,b.J(t)),lambda t:g(2,b.J(t))]
    rh,th,al,be=square([[z(t) for t in B[1:]] for z in fn],[-z(bb) for z in fn])
    c=add_poly(B,[1,rh,th,al,be])
    j2=lambda t:b.J(b.J(t))
    b1=g(1,j2(bb))/g(1,j2(u)); dl=b1-L1
    y1=d*L0/dl; y2=d*L0/(th*y1)
    X=f(0,[0]+c)/f(0,c)
    U1=b.J(c);U2=b.mul(b.lin(X),c)
    E=add_poly([jb,ju],[1,-b1]);je=b.J(E);jju=j2(u)
    def clear(h):
        v2=-h(U1)/f(2,U1)
        v1=-(h(U2)+v2*f(2,U2))/f(1,U2)
        return lambda t:h(t)+v2*f(2,t)+v1*f(1,t)
    F2=lambda t:g(2,t)-g(2,U2)/f(1,U2)*f(1,t)
    F3=clear(lambda t:g(3,t))
    k1=f(0,je)/f(0,c)
    k3,k4=square([[z(E),z(c)] for z in [lambda t:f(0,t),lambda t:g(1,t)]],[f(0,jju),g(1,jju)])
    U3=add_poly([je,c],[1,-k1]);U4=add_poly([jju,E,c],[1,-k3,-k4])
    h4=clear(lambda t:g(4,t));h3=clear(lambda t:f(3,t))
    zeta=-h4(U3)/h3(U3)
    U=[U1,U2,U3,U4]
    if detail:
        y4=y2+(2*b1+L2)*(1-y2/y1)*k3
        assert not (y4-X).has0()
        square([[f(k,t) for t in U] for k in range(1,5)],[1,0,0,0])
        return d,a,xs,U,fs,(y1,y2,y4,X),c,E,b1,u,bb
    return [th*y1+rh+b1,2*b1+L2+(al+be*b1)*y1,F2(U3),F3(U3),F2(U4),F3(U4),h4(U4)+zeta*h3(U4)]
def run():
    C=constants();initial=list(map(iv,[d0,marks[0],*nodes[1:]]))
    eq=lambda v:equations(v,C)
    center=newton(eq,initial,4)
    ok,V=krawczyk(eq,center,iv('1e-95').mag());assert ok=='PASSED'
    return equations(V,C,True)
if __name__=='__main__':run()
