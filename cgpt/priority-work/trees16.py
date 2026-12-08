"""Eight hidden tree equations after the certified visible join, using the original eight parameters."""
from join16 import run,pair,b,iv,krawczyk
from iv import I,P,solve,det,val
from math import isqrt,factorial
from fractions import Fraction as F

def add_poly(ps,w):
    return [sum(a*p[j] for a,p in zip(w,ps) if j<len(p)) for j in range(max(map(len,ps)))]
def square(M,v):
    return [a[0] for a in solve(M,[[x] for x in v])]
def sqrt(x):
    assert x.a>0
    return I(isqrt(x.a<<P),isqrt(x.b<<P)+1)
def prepare(V):
    xi,x,w,al,w3,w4,a4,c,D,X=V
    L=b.left_functionals(xi,x,w,al,w3,w4,a4)
    nodes=[x,L['y'],w,w3,w4]
    pv=[1,0]+[r[1] for r in L['live']]
    qv=[0,1]+[r[2] for r in L['live']]
    ve=[iv(0),iv(1),iv(0),-2*(D+1),2*(D+1),-3*(D+1)/5]
    om=b.J(ve); u=b.J(om)
    pol=[om,[0]+om,[0,0]+om,u]
    fs=[[a/p for a,p in zip(g,b.pw(c,len(g)-1))] for g in pol]
    M=[[pair(f,l) for l in L['U']] for f in fs]
    # Solve for duals to rows 1,2,4 and the unique kernel vector.
    minor=[[row[j] for j in range(3)] for row in [M[0],M[1],M[3]]]
    cols=solve(minor,[[-row[3]]+[iv(int(i==j)) for j in range(3)] for i,row in enumerate([M[0],M[1],M[3]])])
    hs,u1,u2,u4=[add_poly(L['U'],list(z)+[int(i==0)]) for i,z in enumerate(zip(*cols))]
    p0,p1=pair(fs[2],u1),pair(fs[2],u2)
    r=sqrt(p1*p1+4*p0); a,h=(p1+r)/2,(p1-r)/2
    def fn(f):
        return [pair([0]*j+[1],f)/d for j,d in enumerate(b.pw(c,8))]
    funcs=[fn(f) for f in (hs,add_poly([u1,u2],[1,a]),add_poly([u1,u2],[1,h]),u4)]
    return c,D,X,nodes,pv,qv,ve,om,u,a,h,funcs

def right_for_products(pre,hid,full=False):
    c,D,X,nd,pv,qv,ve,om,u,a,h,fs=pre
    r2,r3,x6,x8,x10,th,w1,w2=hid
    g=6*r2*r3-4*(r2+r3)+3
    b2=(2*r3-1)/(12*r2*(r3-r2)*(1-r2));b3=(1-2*r2)/(12*r3*(r3-r2)*(1-r3))
    b4=g/(12*(1-r2)*(1-r3))
    A=None
    if full:
        a32=r3*(r3-r2)/(2*r2*(1-2*r2))
        a42=(1-r2)*(r2+r3-1-(2*r3-1)*(2*r3-1))/(2*r2*(r3-r2)*g)
        a43=(1-2*r2)*(1-r2)*(1-r3)/(r3*(r3-r2)*g)
        A=[[],[r2],[r3-a32,a32],[1-a42-a43,a42,a43],[1-b2-b3-b4,b2,b3,b4]]
    H=b.Half([iv(0),r2,r3,iv(1),iv(1)],A,[(99,[1,0,0,0,0],[iv(1)]+[iv(0)]*8),(4,[0,0,0,0,1],[iv(1)]*9),(3,[1-b2-b3-b4,b2,b3,b4,0],[iv(F(1,j+1)) for j in range(9)])],full)
    for j,x in enumerate((x6,x8,x10),1):
        y=(1-x)/(1-(1+D)*x)
        ff=[iv(factorial(k)//factorial(k-j) if k>=j else 0) for k in range(9)]
        oo=[iv(factorial(j) if k==j else 0) for k in range(9)]
        v=[D*t+(12*D*(D+1) if j==3 and k==1 else 0) for k,t in enumerate(oo)]
        H.add(3+j,x,[d+(1-x)/x*o for d,o in zip(ff,oo)] if j==1 else [(1-y)*d-y*o for d,o in zip(ff,v)])
        H.add(4+j,y,[d+o for d,o in zip(ff,v)])
    rows=[om,u,[0]+om,ve,[0]+ve,[0,0]+ve,[0]*7+[1]]
    for w in (w1,w2):
        H.add(7,w,[iv(0)]+square([[iv(t[i]) if i<len(t) else iv(0) for i in range(1,8)] for t in rows],[0,0,0,1,w,w*w,0]))
    yy=b.mul(b.mul(ve,b.lin(w1)),b.lin(w2))
    for x,f in zip([b.dot(fs[0],[0]+yy)/b.dot(fs[0],yy),a,h,X/c],fs): H.add(8,x,f)
    H.mix45(th)
    return H

def equations(pre,hid,full=False):
    c,D,X,nd,pv,qv,ve,om,u,a,h,fs=pre
    H=right_for_products(pre,hid,full)
    rr=[r for o,r,f in H.rows if o>=7]
    mm=[[t*p for t,p in zip(f,b.pw(c,7))] for o,r,f in H.rows if o>=7]
    rows=solve(mm,rr)
    mo=[[pair([0]*k+[1],[0]*l+[1]) for k in range(8)] for l in range(8)]
    moments=[[sum(z*v for z,v in zip(col,m)) for m in mo] for col in zip(*rows)]
    y=[1-c*q for q in H.c]; nd=[iv(0)]+nd
    mat=list(map(list,zip(*[b.pw(n,5) for n in nd])))
    co=solve(mat,[[m[k+1]-t*m[k] for t,m in zip(y,moments)]+[F(1,k+1)-sum(m[k] for m in moments)] for k in range(6)])
    ro=[[row[i]/(n-y[i]) for row,n in zip(co,nd)] for i in range(17)]
    b1=[row[-1]+sum(col) for row,col in zip(co,zip(*ro))]
    eta=[m[0]-sum(r) for m,r in zip(moments,ro)]
    t,s=[0]+pv,[0]+qv
    vec=[t,s,[x*y for x,y in zip(nd,t)],[x*y for x,y in zip(nd,s)],[0]*5+[1]]
    if full:return H,ro,eta,b1,vec
    return [sum(bi*v*w for bi,v,w in zip(b1,vec[i],vec[j]))+sum(b.dot(r,vec[i])*b.dot(r,vec[j])/e for r,e in zip(ro,eta)) for i,j in [(0,0),(0,1),(1,1),(0,2),(0,3),(1,3),(0,4),(1,4)]]
if __name__=='__main__':
    V,h=run();pre=prepare(V)
    verdict,box=krawczyk(lambda x:equations(pre,x),h,iv('1e-70').mag())
    assert verdict=='PASSED'
