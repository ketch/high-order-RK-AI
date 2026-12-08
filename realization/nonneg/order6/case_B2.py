"""Case B2 (h = 0): interval branch and bound. Parameters x1, x2, x4 (box), x3 from int t prod(t-x_i) = 0. usage: python3 case_B2.py all 8e7"""
import numpy as np, itertools, sys, time
from interval import I, dn
from fractions import Fraction as Fr
def e3(a,b,c): return a+b+c, a*b+a*c+b*c, a*b*c
def J3(a,b,c,k=1):
    """int t^k (t-a)(t-b)(t-c) dt"""
    s1,s2,s3=e3(a,b,c); return I.q(Fr(1,k+4))-s1*I.q(Fr(1,k+3))+s2*I.q(Fr(1,k+2))-s3*I.q(Fr(1,k+1))
def J3t(x,y,z,k=1):
    # tighter: evaluate as polynomial linear in each variable, at corners (multiaffine => extreme values at corners)
    L=None
    for a in (x.l,x.h):
        for b in (y.l,y.h):
            for c in (z.l,z.h):
                v=J3(I(a),I(b),I(c),k); L=v if L is None else I(np.minimum(L.l,v.l),np.maximum(L.h,v.h))
    return L
def J2(a,b,k):
    L=None
    for u in (a.l,a.h):
        for v in (b.l,b.h):
            z=I.q(Fr(1,k+3))-(I(u)+I(v))*I.q(Fr(1,k+2))+I(u)*I(v)*I.q(Fr(1,k+1)); L=z if L is None else I(np.minimum(L.l,z.l),np.maximum(L.h,z.h))
    return L
def det(a,b):
    """A^2-A'B on the box: mean value form intersected with the direct evaluation"""
    d=J2(a,b,2).sq()-J2(a,b,3)*J2(a,b,1)
    ma,mb=I((a.l+a.h)/2),I((b.l+b.h)/2); c=J2(ma,mb,2).sq()-J2(ma,mb,3)*J2(ma,mb,1)
    L1=lambda x,k: I.q(Fr(1,k+2))-x*I.q(Fr(1,k+1))      # int t^k (t-x); d/da J2(a,b,k) = -L1(b,k)
    ga=-2*J2(a,b,2)*L1(b,2)+L1(b,3)*J2(a,b,1)+J2(a,b,3)*L1(b,1); gb=-2*J2(a,b,2)*L1(a,2)+L1(a,3)*J2(a,b,1)+J2(a,b,3)*L1(a,1)
    m=c+ga*(a-ma)+gb*(b-mb); return I(np.maximum(d.l,m.l),np.minimum(d.h,m.h))
SG=(-1,1,-1,1); PERM=list(itertools.permutations(range(4)))
def excluded(B,perm,e,last1):
    """B: array (n,3,2). True where the box contains no admissible point"""
    y=[I(B[:,k,0],B[:,k,1]) for k in range(3)]; n=len(B); out=np.zeros(n,bool)                # y = (x1,x2,x4); x3 = N3/J3, J3 < 0
    out|=(y[0].l>=y[1].h)|(y[1].l>=y[2].h); JK=J3t(*y); out|=JK.l>=0; L=None
    for a in (y[0].l,y[0].h):
        for b in (y[1].l,y[1].h):
            for c in (y[2].l,y[2].h):
                v=J3(I(a),I(b),I(c),2)*J3(I(a),I(b),I(c),1).inv(); L=v if L is None else I(np.minimum(L.l,v.l),np.maximum(L.h,v.h))
    ng=JK.h<0; x3=I(np.where(ng,np.maximum(L.l,y[1].l),y[1].l),np.where(ng,np.minimum(L.h,y[2].h),y[2].h)); out|=x3.l>x3.h; x3=I(np.minimum(x3.l,x3.h),x3.h)
    out|=(JK-x3*J3t(*y,k=0)).h<0                                                         # b_1 >= 0: int prod(t-x_i) >= 0
    X=[y[0],y[1],x3,y[2]]; J=[J3t(*[X[k] for k in range(4) if k!=i]) for i in range(4)]; J[2]=JK
    # J_i J_3 = A^2 - A'B with A, A', B = int t^k (t-a)(t-b), k = 2, 3, 1 (a, b the other two of x1, x2, x4)
    for i in (0,1,3):
        a,b=[X[k] for k in (0,1,3) if k!=i]; D=det(a,b); out|=(D.l>=0) if SG[i]>0 else (D.h<=0); r=D*I(np.where(ng,JK.l,-1.),np.where(ng,JK.h,-1.)).inv()
        J[i]=I(np.where(ng,np.maximum(J[i].l,r.l),J[i].l),np.where(ng,np.minimum(J[i].h,r.h),J[i].h)); out|=J[i].l>J[i].h; J[i]=I(np.minimum(J[i].l,J[i].h),J[i].h)
    for i in range(4): out|=(J[i].h<=0) if SG[i]>0 else (J[i].l>=0)
    # clip signs
    J=[I(np.maximum(J[i].l,0.),np.maximum(J[i].h,0.)) if SG[i]>0 else I(np.minimum(J[i].l,0.),np.minimum(J[i].h,0.)) for i in range(4)]
    P=perm[0]; ee=X[e]; t23=I.q(Fr(2,3)); Dp=ee-t23*X[P] if e!=P else X[P]*I.q(Fr(1,3)); Lam=X[P]*J[P]*Dp; out|=Lam.l>=0; Lam=I(np.minimum(Lam.l,0),np.minimum(Lam.h,0)); out|=(X[P]-2*ee).l>0
    if e!=P: out|=(Dp.l>=0) if SG[P]>0 else (Dp.h<=0)
    elif SG[P]>0: out[:]=True
    av=[e]; sets={}
    for st,new in zip(perm[1:],perm[:3]): av=av+[new]; sets[st]=sorted(set(av))
    for st,a in sets.items():     # Lam = x J (E-2x/3) for every row, with E between the extreme nodes: intersect
        c=t23*X[st]; lo=X[st]*I.q(Fr(1,3)) if a[0]==st else X[a[0]]-c; hi=X[st]*I.q(Fr(1,3)) if a[-1]==st else X[a[-1]]-c
        R=X[st]*J[st]*I(lo.l,np.maximum(lo.l,hi.h)); Lam=I(np.maximum(Lam.l,R.l),np.minimum(Lam.h,R.h)); out|=Lam.l>Lam.h; Lam=I(np.minimum(Lam.l,Lam.h),Lam.h)
    for st,a in sets.items():
        # sign of E-2x/3 is -SG: linear consequences
        out|=((X[st]-I.q(Fr(3,2))*X[a[0]]).h<=0) if SG[st]>0 else ((X[st]-I.q(Fr(3,2))*X[a[-1]]).l>=0)
        xJ=X[st]*J[st]; s=SG[st]
        g=xJ*(t23*X[st]-X[a[0]])+Lam if st!=a[0] else xJ*X[st]*I.q(Fr(-1,3))+Lam; out|=(g.h<0) if s>0 else (g.l>0)     # E>=min
        g=xJ*(t23*X[st]-X[a[-1]])+Lam if st!=a[-1] else xJ*X[st]*I.q(Fr(-1,3))+Lam; out|=(g.l>0) if s>0 else (g.h<0)   # E<=max
        g=X[st]*xJ*I.q(Fr(1,3))+2*Lam; out|=(g.h<0) if s>0 else (g.l>0)                          # x<=2E
    for K in (3,2):     # sum_i b_i v_i (x_K-x_i) = 0: lower bound for the left side (times 2), i != K
        S=None
        for i in [k for k in range(4) if k!=K]:
            o=[k for k in range(4) if k not in(i,K)]; den=(X[i]-X[o[0]])*(X[i]-X[o[1]]); sgn=(1 if i>o[0] else -1)*(1 if i>o[1] else -1)
            den=I(np.maximum(den.l,0),np.maximum(den.h,0)) if sgn>0 else I(np.minimum(den.l,0),np.minimum(den.h,0)); iv=den.inv()
            xJ=X[i]*J[i]; h=X[i].sq()*I.q(Fr(1,2))
            if i==P: lo=(-(xJ*(ee.sq()-h if e!=i else h)*iv)).l
            else:
                a=sets[i]; xE=t23*X[i]*xJ+Lam; lo=np.full(n,-np.inf)
                # E[t^2] >= (u+v)E-uv for neighbors u,v of the set; E[t^2] <= the same for the two extreme nodes
                for u,v in (zip(a[:-1],a[1:]) if i<K else [(a[0],a[-1])]): lo=np.fmax(lo,(-((xE*(X[u]+X[v])-xJ*(X[u]*X[v]+h))*iv)).l)
            lo=np.where(np.isnan(lo),-np.inf,lo); S=lo if S is None else dn(S+lo)
        out|=S>0
    return out
def bb(perm,e,last1,maxn=40_000_000,depth=60,verbose=True):
    t0=time.time(); B=np.array([[[0.,.3551],[0.,1.],[1. if last1 else .8872,1.]]]); tot=0
    for d in range(depth):
        keep=[]
        for k in range(0,len(B),200000):
            b=B[k:k+200000]; keep.append(b[~excluded(b,perm,e,last1)])
        tot+=len(B); B=np.concatenate(keep)
        if len(B)==0: print(perm,'e at',e,'l=1' if last1 else 'e=l','EXCLUDED boxes',tot,'depth',d,'%.0fs'%(time.time()-t0),flush=True); return True
        if tot+2*len(B)>maxn: break
        ax=d%(2 if last1 else 3); m=(B[:,ax,0]+B[:,ax,1])/2; C=B.copy(); C[:,ax,1]=m; D=B; D[:,ax,0]=m; B=np.concatenate([C,D])
    print(perm,'e at',e,'l=1' if last1 else 'e=l','NOT finished: left',len(B),'of',tot,'hull of rest',B[:,:,0].min(axis=0),B[:,:,1].max(axis=0),flush=True); return False
if __name__=='__main__':
    mx=int(float(sys.argv[2])); sel=sys.argv[1]
    if sel in('1','all'):
        for perm in PERM:
            if perm[3]==3:
                for e in perm[:3]: bb(perm,e,True,mx)
    if sel in('l','all'):
        for perm in (PERM if len(sys.argv)<4 else [tuple(map(int,c)) for c in sys.argv[3:]]): bb(perm,perm[3],False,mx)
