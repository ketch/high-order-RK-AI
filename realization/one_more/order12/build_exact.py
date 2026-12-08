"""19-stage tableau of order 12 for the caterpillar conditions, from a zero (c,g,x) of the reduced system.
Works over any field type (mpf, or integers mod a prime with class Fp).  Structure: NOTES.md, Sections 3-5.
Run: python3 build_exact.py [digits]   writes methods/cat_s19_p12.txt"""
import sys, os, numpy as np
from reduced_exact import *
HERE=os.path.dirname(os.path.abspath(__file__))
def arr(x): 
    a=np.empty((len(x),len(x[0])),dtype=object)
    for i,r in enumerate(x):
        for j,v in enumerate(r): a[i,j]=v
    return a
class Field:
    def __init__(s,one,small): s.one=one; s.small=small          # small(q): q is (numerically) zero
    def zeros(s,*sh): a=np.empty(sh,dtype=object); a[...]=0*s.one; return a
    def eye(s,n): a=s.zeros(n,n); a[range(n),range(n)]=s.one; return a
    def inv(s,M):
        n=len(M); return s.gauss(M,s.eye(n))
    def gauss(s,M,R):
        n=len(M); A=np.hstack([M,R]).copy()
        for i in range(n):
            if hasattr(s.one,'p'): p=next(r for r in range(i,n) if not s.small(A[r,i]))
            else:
                p=max(range(i,n),key=lambda r:abs(A[r,i])); assert not s.small(A[p,i]),"singular"
            if p!=i: A[[i,p]]=A[[p,i]]
            A[i]=A[i]*(1/A[i,i])
            for r in range(n):
                if r!=i: A[r]=A[r]-A[i]*A[r,i]
        return A[:,n:]
    def coeff(s,B,r):
        """x with x B = r, B (k x m) of full row rank k<=m; checks the remaining equations"""
        k,m=B.shape
        # choose k independent columns by elimination with column search
        A=B.copy(); cols=[]; 
        for i in range(k):
            j=max((j for j in range(m) if j not in cols),key=lambda j: (0 if s.small(A[i,j]) else (abs(A[i,j]) if not hasattr(s.one,'p') else 1)))
            assert not s.small(A[i,j]),"rank"
            cols.append(j)
            for q in range(i+1,k): A[q]=A[q]-A[i]*(A[q,j]/A[i,j])
        x=s.gauss(B[:,cols].T,r[cols].reshape(k,1))[:,0]
        d=x@B-r; assert all(s.small(q) for q in d),("not in span",[str(q)[:12] for q in d])
        return x
    def nullrows(s,M,m):
        """basis of {f : f M = 0}, M (m x k) of rank k, as rows"""
        k=M.shape[1]; A=np.hstack([M,s.eye(m)]).copy(); r0=0
        for j in range(k):
            cand=[r for r in range(r0,m) if not s.small(A[r,j])]; assert cand
            p=cand[0] if hasattr(s.one,'p') else max(cand,key=lambda r:abs(A[r,j]))
            A[[r0,p]]=A[[p,r0]]
            for r in range(r0+1,m): A[r]=A[r]-A[r0]*(A[r,j]/A[r0,j])
            r0+=1
        return A[k:,k:]
def opening(K,c,c2,c3,s,c6):
    one=K.one; u,v=c2/c,c3/c
    b2=(2*v-1)/(12*u*(v-u)*(1-u)); b3=(1-2*u)/(12*v*(v-u)*(1-v)); b4=(6*u*v-4*u-4*v+3)/(12*(1-u)*(1-v)); b1=1-b2-b3-b4
    a32=v*(v-u)/(2*u*(1-2*u)); a43=b3*(1-v)/b4; a42=(b2*(1-u)-b3*a32)/b4
    A=K.zeros(6,6); A[1,0]=u; A[2,1]=a32; A[2,0]=v-a32; A[3,1]=a42; A[3,2]=a43; A[3,0]=1-a42-a43
    bb=K.zeros(6); bb[:4]=[b1,b2,b3,b4]; A[4]=(bb-A[3]*s)*(1/(1-s)); A=A*c
    nod=[c2,c3,c,c]; u3=bb[1:5]*c; u4=K.zeros(4); u4[2]=s; u4[3]=1-s
    r=c6/c; ap=6-5*r; bp=7*r-6; mu=(1-r)/r
    rr=K.zeros(4)
    for j in range(4): rr[j]=(ap*u4[j]+(bp-ap)/c*u3[j])/(nod[j]-c6)
    z=(mu-sum(rr[j]*nod[j] for j in range(4)))/c6; assert not K.small(z)
    A[5,1:5]=(u4-u3*(1/c)-rr@A[1:5,1:5])*(1/z); A[5,0]=c6-sum(A[5,1:5],0*one)
    U=K.zeros(2,5); U[0,:4]=u4; U[1,:4]=rr; U[1,4]=z
    Z=K.zeros(2,4)
    for k in range(1,5): Z[0,k-1]=c**k; Z[1,k-1]=(k-1)*c**(k-1)
    Z[1,0]=mu
    return A,U,Z,[c2,c3,c,c,c6]
def build(K,c,g,x,x9,left,right,verbose=False):
    """left=(c2,c3,s,c6); right = the same for the reflection."""
    one=K.one; z0=0*one; d=system(c,g,x,one,full=True); ka,v=d['ka'],d['v']
    vec=lambda l:arr([l])[0]
    P=[vec(d[k]) for k in('P10','P11','P12','P13')]
    C0=K.zeros(5,5); J0=K.zeros(5,5)
    for k in range(1,6):
        im=K.zeros(5)
        if k<5: im[k]=one
        else:
            for q in range(5): im[q]=-one*tL[q+1]/tL[6]
        C0[:,k-1]=im; J0[:,k-1]=im*(one/(k+1))
    D=lambda m,y: vec(dfun(m,y,5,one))
    sg=-x9/(c-x9); la=sg*ka
    z7=D(1,c)+D(1,z0)*ka; z8=D(2,c)+D(2,z0)*la+D(1,z0)*(sg*v); f9=D(2,c)+D(2,z0)*ka+D(1,z0)*v
    n10=K.nullrows(np.array([P[1],P[2],P[3]],dtype=object).T,5)
    f10=n10[0]+n10[1]*3 ; n11=K.nullrows(np.array([P[2],P[3]],dtype=object).T,5); n12=K.nullrows(np.array([P[3]],dtype=object).T,5)
    f11=n11[0]+n11[1]*2+n11[2]*5; f12=n12[0]+n12[1]*2-n12[2]*3+n12[3]*7; f13=vec([one,2*one,-one,one,3*one])
    c10=(f10@C0@P[0])/(f10@P[0]); c11=c12=1-x
    c8=c/(1+la); c2,c3,s,c6=left; c7=c/(1-ka/(c/c6-1)); h2,h3,sh,h6=right; kah=d['kah']; h7=g/(1-kah/(g/h6-1)); c13=1-h7
    nodes=[c7,c8,x9,c10,c11,c12,c13]
    if verbose: print("c7..c13",[str(q)[:12] for q in nodes])
    A6,U,Z,nl=opening(K,c,c2,c3,s,c6); B6,Uh,Zh,nr=opening(K,g,h2,h3,sh,h6)
    rho=K.zeros(7,7)
    for i,f in enumerate((z7,z8,f9,f10,f11,f12,f13)): rho[i,:5]=f
    rho[0,5]=one; rho[1,6]=one
    NA=K.zeros(7,7); NC=K.zeros(7,7)
    for i in range(7): NC[i,i]=nodes[i]
    J4=K.zeros(5,4); C4=K.zeros(5,4); I4=K.eye(5)[:,:4]
    for k in range(1,5): J4[k,k-1]=one/(k+1); C4[k,k-1]=one
    K.coeff(Z,z7@J4); K.coeff(Z,z7@(C4-I4*c7))
    Zs=np.vstack([Z,z7[:4].reshape(1,4)])
    NA[1,0]=K.coeff(Zs,z8@J4)[2]; NC[1,0]=K.coeff(Zs,z8@(C4-I4*c8))[2]
    I5=K.eye(5)
    for i in range(2,7):
        m=min(i,5); prev=rho[:m,:5]; f=rho[i,:5]
        NA[i,:m]=K.coeff(prev,f@J0); NC[i,:m]=K.coeff(prev,f@(C0-I5*nodes[i]))
    assert K.small(NC[5,4]),"Jordan block at c11=c12"
    n12r=K.zeros(7); n12r[:5]=-K.coeff(rho[:5,:5],f12); n12r[5]=one
    wj=K.zeros(4,5)
    for j in range(1,5):
        for k in range(1,6): wj[j-1,k-1]=one*factorial(j)*factorial(k)/factorial(j+k+1)
    Ri=K.inv(rho); nz=K.nullrows(Zh.T,4)      # rows r with Zh r = 0
    def fix(N):
        M0=Ri@N@rho; N1=N.copy(); N1[6]=N1[6]+n12r; M1=Ri@N1@rho
        r0=(nz@wj@M0[:5,5:]).ravel(); r1=(nz@wj@M1[:5,5:]).ravel()-r0
        j=max(range(4),key=lambda j: 0 if K.small(r1[j]) else (1 if hasattr(one,'p') else abs(r1[j])))
        t=-r0[j]/r1[j]; assert all(K.small(p+t*q) for p,q in zip(r0,r1)),"right condition"
        return M0+(M1-M0)*t, N+(N1-N)*t
    Am,NA=fix(NA); Cm,NC=fix(NC)
    n=19; A=K.zeros(n,n); C=K.zeros(n,n); F=slice(1,6);T=slice(6,11);G=slice(11,13);H=slice(13,18);e=18; rev=[4,3,2,1,0]
    cF=vec(nl); cH=vec(nr)
    A[F,0]=C[F,0]=cF; A[6,0]=C[6,0]=one
    A[F,F]=A6[1:,1:]; A[H,H]=B6[1:,1:].T[np.ix_(rev,rev)]
    for i in range(5): C[1+i,1+i]=cF[i]; C[13+i,13+i]=1-cH[rev[i]]
    A[6:13,6:13]=Am; C[6:13,6:13]=Cm
    for X,Xm,sgn in((A,Am,1),(C,Cm,-1)):
        for q in range(2):
            X[11+q,F]=-(K.coeff(Z,Xm[5+q,:4])@U)
            X[H,11+q]=-(K.coeff(Zh,wj@Xm[:5,5+q])@Uh)[rev]
    C[e,10]=one/tL[6]; A[e,10]=one/tL[6]/6; C[e,e]=one
    b=K.zeros(n); b[0]=b[e]=one
    for k in range(1,6): b[5+k]=one/(k+1)
    b[H]=one
    C[e,G]=-(b[:18]@C[:18,G]); A[e,G]=-(b[:18]@A[:18,G]); A[e,H]=cH[rev]-sum(A[13+i,H] for i in range(5))
    eta=K.zeros(n); eta[0]=one
    nod=[z0]+nl+nodes+[1-q for q in nr][::-1]+[one]
    # triangular coordinates
    B=K.eye(n); B[6:13,6:13]=rho; Bi=K.eye(n); Bi[6:13,6:13]=Ri
    A,C,eta,b=B@A@Bi,B@C@Bi,B@eta,b@Bi
    S=K.eye(n)
    for i in range(n):
        for j in range(i-1,-1,-1):
            r=-sum((S[i,k]*C[k,j] for k in range(j+1,i+1)),z0); df=nod[j]-nod[i]
            if K.small(df): assert K.small(r),("C not diagonalizable",i+1,j+1)
            else: S[i,j]=r/df
    Si=K.inv(S); A=S@A@Si; C=S@C@Si; eta=S@eta; b=b@Si
    for i in range(n):
        assert not K.small(eta[i]),("eta",i+1)
        for j in range(n):
            assert K.small(C[i,j]-(nod[i] if i==j else z0)),("C",i,j)
            assert j<i or K.small(A[i,j]),("A",i,j)
    for i in range(n):
        for j in range(n): A[i,j]=A[i,j]*eta[j]/eta[i] if j<i else z0
    b=np.array([b[i]*eta[i] for i in range(n)],dtype=object)
    return A,b,nod
def mpfield(dps):
    from mpmath import mp, mpf
    mp.dps=dps; tol=mpf(10)**(-dps*0.6); return Field(mpf(1),lambda q: abs(q)<tol)
START=[('0.640690551669172514927374543806','0.183368883260710647530713571585','0.603458137533053619089546058018'),
       ('0.311822254509531448237611378228','0.180693530772810186640147137038','0.561657136151387683298709773137')]
def zero(k,dps):
    from mpmath import mp,mpf,findroot
    mp.dps=dps+15; r=findroot(lambda c,g,x:system(c,g,x,mpf(1)),[mpf(q) for q in START[k]],tol=mpf(10)**(-2*dps+10) if dps<40 else mpf(10)**(-dps),maxsteps=30)
    mp.dps=dps; return [+q for q in r]
if __name__=="__main__":
    dps=int(sys.argv[1]) if len(sys.argv)>1 else 80
    from mpmath import mp,mpf
    c,g,x=zero(0,dps); K=mpfield(dps)
    left=(mpf(1)/4,c/2,mpf(1)/3,mpf(2)/5); right=(mpf(1)/15,mpf(1)/9,mpf(2)/5,mpf(1)/4)
    A,b,nod=build(K,c,g,x,mpf(4)/5,left,right,True)
    print("nodes",[mp.nstr(q,8) for q in nod]); print("row sums",mp.nstr(max(abs(sum(A[i])-nod[i]) for i in range(19)),3),"max |a|",mp.nstr(max(abs(q) for q in A.ravel()),6),"max |b|",mp.nstr(max(abs(q) for q in b),6))
    fn=os.path.join(HERE,"methods","cat_s19_p12.txt")
    with open(fn,"w") as f:
        f.write("# 19 stages, order 12 for the caterpillar conditions (linear problems y'=M(t)y) only; NOT order 12 for nonlinear problems\n# built by build_exact.py, %d digits computed; lines: a i j value, b i value\n"%dps)
        for i in range(19):
            for j in range(i): f.write("a %d %d %s\n"%(i+1,j+1,mp.nstr(A[i,j],dps-20)))
        for i in range(19): f.write("b %d %s\n"%(i+1,mp.nstr(b[i],dps-20)))
    print("written")
