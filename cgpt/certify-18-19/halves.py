"""Construct the two halves by integration and multiplication of their stage functionals."""
from common import *
from math import factorial
E=lambda x:b.pw(x,10)
def functional(pol,v):
    return [z]+square([[f[i] if i<len(f) else z for i in range(1,len(pol)+1)] for f in pol],v)
def refit(fs,tests,v):
    M=[[apply(f,q) for f in fs] for q in tests]
    rr,cc=select(M,4);free=next(i for i in range(5) if i not in cc)
    a,h=zip(*solve([[M[i][j] for j in cc] for i in rr],[[v[i],-M[i][free]] for i in rr]))
    return add([fs[i] for i in cc],a),add([fs[i] for i in cc]+[fs[free]],list(h)+[one])
class Half:
    def __init__(self,c,A):
        self.c=c;self.A=A
        self.R=[(99,E(z),[one]),(4,E(one),[z]*4+[one]),(3,[one/(i+1) for i in range(11)],A[-1])]
    def lift(self,j,x,f,omit=None):
        rs=[(g,r) for k,g,r in self.R if k>=j-1]
        mat=list(zip(*[g[:j] for g,r in rs]))
        def row(v):
            cs=fit([g[:j] for g,r in rs],v)
            assert all(val(apply(cs,rr)-s).has0() for rr,s in zip(mat,v)),('predecessor',j)
            return [sum((a*r[i] for a,(_,r) in zip(cs,rs) if i<len(r)),z) for i in range(len(self.c))]
        g=row([f[i+1]/(i+1) for i in range(j)])
        # For a pure evaluation the multiplication predecessor is identically zero.
        sig=row([f[i+1]-x*f[i] for i in range(j)])
        if omit is not None:assert val(sig[omit]).has0()
        tau=[z if i==omit else s/(x-y) for i,(s,y) in enumerate(zip(sig,self.c))]
        sc=f[0]+sum(tau,z)
        ar=[g[i]+sum((tau[k]*self.A[k][i] for k in range(i+1,len(self.c))),z) for i in range(len(self.c))]
        return tau,sc,ar
    def stage(self,j,x,f,omit=None):
        m,sc,ar=self.lift(j,x,f,omit)
        self.A.append([a/sc for a in ar]);self.c.append(x);self.R.append((j,f,[-s for s in m]+[sc]))
def left(D,p,wh):
    k,x8,d=D['k'],D['x8'],D['d'];x=D['x']
    v,h,u=shape(k);om=J(v);w=times(u,x8);j=J(om)
    al=one/3;A=[[],[al],[one/2-one/(8*al),one/(8*al)],[-one+one/(2*al),-one/(2*al),2*one],[one/6,z,2*one/3,one/6]]
    H=Half([z,al,one/2,one,one],A)
    a=b.ev([0,0,0,10,-15,6],k)
    H.stage(4,k,[z,1/k,2*one,3*one,4*one])
    H.stage(5,k,add([E(k),E(one)],[1,-a]),5)
    H.stage(5,x8,add([E(x8),E(one)],[1,-b.ev(h,x8)/b.ev(h,one)]))
    f=functional([h,t(h),v,t(v),om,w],[0,0,0,0,0,1]);H.stage(6,apply(f,t(w)),f)
    x10=iv(F(17,20));g=times(h,x10)
    H.stage(6,x10,functional([v,t(v),om,g,w,h],[0,0,0,0,0,1]))
    B=[v,t(v),t(t(v)),om,t(om),j,basis(8)[7]]
    f=functional(B,[0]*6+[1]);H.stage(7,apply(f,t(g))/apply(f,g),f)
    if p==18:
        tests=lambda f:[b.ev(f,x[0]),b.ev(f,x[1])]+[b.ev(J(f),i) for i in x[:3]]
        pol=[t(v),v,om,t(om),j];r=square(list(zip(*map(tests,pol))),[-i for i in tests(t(t(v)))])
        e1,e2=r[:2];s=sqrt(e1*e1-4*e2);wh=[(-e1+s)/2,(-e1-s)/2]
    for xx in wh:H.stage(7,xx,functional(B,[1,xx,xx*xx,0,0,0,0]))
    if p==18:
        xx=-iv(F(3,10));H.stage(7,xx,functional(B,[0,0,-(r[2]+r[3]*xx),1,xx,0,0]))
        for i,xx in enumerate(x):H.stage(8,xx,E(xx),11 if i==0 else None)
    else:
        ea,eb=D['e'];disc=sqrt(ea*ea-4*eb);r0,r1=D['rho']
        bs=[om,t(om),t(t(om)),j,t(j),J(j),D['f4'][:9],v if r1.mig()>r0.mig() else t(v)]
        f=functional(bs,[0]*7+[1]);y=times(times(v,wh[0]),wh[1])
        H.stage(8,apply(f,t(y))/apply(f,y),f)
        for xx in ((-ea+disc)/2,(-ea-disc)/2):H.stage(8,xx,functional(bs,[1,xx,xx*xx,0,0,0,0,0]))
        H.stage(8,x[0],E(x[0]))
        for xx,ss in zip(x[1:],D['s'][1:]):H.stage(9,xx,add([E(xx),E(x[0])],[1,-ss]))
    return H

def right(D,p,hidden,ref,nodes,weights):
    c,D0=D['c'],D['D'];ve,om=right_shape(D0);r2,r3,x6,x8,x10,w1,w2=hidden[:7]
    g=6*r2*r3-4*(r2+r3)+3;b2=(2*r3-1)/(12*r2*(r3-r2)*(1-r2));b3=(1-2*r2)/(12*r3*(r3-r2)*(1-r3))
    b4=g/(12*(1-r2)*(1-r3));a32=r3*(r3-r2)/(2*r2*(1-2*r2))
    a42=(1-r2)*(r2+r3-1-(2*r3-1)*(2*r3-1))/(2*r2*(r3-r2)*g)
    a43=(1-2*r2)*(1-r2)*(1-r3)/(r3*(r3-r2)*g)
    H=Half([z,r2,r3,one,one],[[],[r2],[r3-a32,a32],[1-a42-a43,a42,a43],[1-b2-b3-b4,b2,b3,b4]])
    for j,x in enumerate((x6,x8,x10),1):
        y=(1-x)/(1-(1+D0)*x)
        ff=[iv(factorial(k)//factorial(k-j) if k>=j else 0) for k in range(11)]
        oo=[iv(factorial(j) if k==j else 0) for k in range(11)]
        rr=[D0*t+(12*D0*(D0+1) if j==3 and k==1 else 0) for k,t in enumerate(oo)]
        H.stage(3+j,x,add([ff,oo if j==1 else rr],[1,(1-x)/x] if j==1 else [1-y,-y]))
        H.stage(4+j,y,add([ff,rr],[1,1]))
    for x in (w1,w2):
        H.stage(7,x,functional([om,J(om),t(om),ve,t(ve),t(t(ve)),basis(8)[7]],[0,0,0,1,x,x*x,0]))
    # Recover a free gauge from the numerical construction. Four family values determine
    # an affine line. A single fixed decimal coordinate selects a point on that line.
    def dual(f):return scale(inner(f,10),c)
    fn=list(map(dual,D['V']))
    fam=[om,t(om),t(t(om)),J(om),ve];pp=times(times(ve,w1),w2)
    N=len(ref);th=hidden[-1] if p==19 else z
    def source_row(i):
        # Undo the reflected equal-node mixing on columns 4 and 5.
        vals=[iv(ref[N-1-j][N-1-i]*weights[N-1-j]/weights[N-1-i])/c for j in range(i)]
        vals[3],vals[4]=vals[3]+th*vals[4],(1-th)*vals[4]
        return vals
    for i in range(13,17):
        xp=iv(nodes[N-1-i]) if i==13 else (D['nodes'][i-14] if i<16 else D['xp'])
        x=(1-xp)/c
        v=[0,0,0,0,1] if i==13 else ([1,x,x*x,0,0] if i<16 else [0,0,0,1,0])
        ff,hh=refit(fn,fam if i<16 else [om,t(om),J(om),ve],[*v] if i<16 else [0,0,1,0])
        if i==13:
            x=apply(ff,t(pp))/apply(ff,pp)
        # Both functionals have the necessary predecessors, so the unnormalized
        # new stage row and its normalization are linear in the gauge.
        _,sf,af=H.lift(8,x,ff);_,sh,ah=H.lift(8,x,hh);target=source_row(i)
        differences=[v-sh*u for v,u in zip(ah,target)]
        j=max(range(i),key=lambda j:val(differences[j]).mig())
        if val(differences[j]).mig()>iv('1e-53').mag():
            gauge=(sf*target[j]-af[j])/differences[j]
        else:gauge=z
        H.stage(8,x,add([ff,hh],[1,gauge]))
    for y,pol in zip(D['y'],D['ps']):H.stage(9,(1-y)/c,dual(pol))
    return H
