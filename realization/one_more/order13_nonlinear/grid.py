"""Fast sampling of the right parameters.  For fixed (L, c6', c9') the values T at the reflected stages 5'..11' are fixed, T(2') = g(c2'), T(3') = g(c3') with one function g,
and the five equations "T in F'_5" are linear in T(4') (which replaces the mixing parameter rs).  So a grid in (c2',c3') is cheap."""
from fast import *
BEr=BEc.real.copy()
B0c=.2
WFc=.003
@J
def cwr(x): x=abs(x); return x/(1+x/B0c)+WFc
@J
def lsr(M,r): Q,R=np.linalg.qr(M); return np.linalg.solve(R,Q.T.copy()@r)
@J
def prep(L,Cref,X):
    """X: grid of nodes.  returns C,ka,v,functionals f10,f11,nodes, left data, and for each grid node x, and for x = 0, C: matrix R(x) (7 x 6) with rho = R P"""
    r,Cc,ka,v,nL,t,RL,Psi,MJ,MT=redf(L+0j,Cref+0j); C=Cc.real; n0=MJ[1,0].real; n1=-MJ[0,0].real; s=np.sqrt(n0**2+n1**2); n0/=s;n1/=s; Pr=Psi.real.copy(); Mt=MT.real
    f10=n0*Pr[0]+n1*Pr[1]; f11=-n1*Pr[0]+n0*Pr[1]; c10=(n0*Mt[0,0]+n1*Mt[1,0])*n0+(n0*Mt[0,1]+n1*Mt[1,1])*n1; c11=Mt[0,0]+Mt[1,1]-c10
    f10/=np.abs(f10).max(); f11/=np.abs(f11).max(); cL=np.zeros(7); tL=np.zeros(7); cL[1:]=L[2]*nL.real; tL[1:]=t.real; MM=np.ones((7,7))
    for k in range(1,6): MM[k]=MM[k-1]*cL
    MM[6]=tL; Mi=np.linalg.inv(MM); m0=Mi[:,:6].copy()@BEr[:6,:6].T.copy(); m1=Mi[:,:6].copy()@BEr[:6,1:7].T.copy()
    return C,ka.real,v.real,f10,f11,c10,c11,cL,tL,m0,m1
@J
def Rx(x,cL,m0,m1):
    y=1-x; R=np.empty((7,6))
    for j in range(7):
        for k in range(6): R[j,k]=(m1[j,k]-y*m0[j,k])/(cL[j]-y)
    return R
@J
def Rgrid(X,cL,m0,m1):
    G=np.empty((len(X),7,6))
    for i in range(len(X)): G[i]=Rx(X[i],cL,m0,m1)
    return G
@J
def outer(pre,c6,c9,X,G,thr,maxc,out):
    """out: array (maxc,5) for (c2,c3,rs,metric,theta); returns the number of candidates"""
    C,ka,v,f10,f11,c10,c11,cL,tL,m0,m1=pre; c7=C/(1-ka/(C/c6-1)); c8=C/(1-c9/(C-c9)*ka); nod=np.array([c6,c7,c8,c9,c10,c11])
    F=np.zeros((8,6)); pc=1.; d1=np.empty(6); d2=np.zeros(6)
    for k in range(1,7): d1[k-1]=k*pc; F[1,k-1]=pc*C; F[0,k-1]=pc*C*C/(k+1); d2[k-1]=k*(k-1)*pc/C; pc*=C
    sg=-c9/(C-c9); F[2]=d1-F[1]/C; F[2,0]+=C/c6-1; F[3]=d1; F[3,0]+=ka; F[4]=d2; F[4,1]+=2*sg*ka; F[4,0]+=sg*v; F[5]=d2; F[5,1]+=2*ka; F[5,0]+=v; F[6]=f10; F[7]=f11
    lo=(0,1,1,3,3,3); hi=(2,3,4,5,6,7); co=np.zeros((6,8)); deg=(3,4,4,5,5,5)
    for q in range(6):
        n=deg[q]; M=F[lo[q]:hi[q],:n].T.copy()
        x=lsr(M,F[q+2,1:n+1]-nod[q]*F[q+2,:n])
        co[q,lo[q]:hi[q]]=x
    Fi=np.linalg.inv(F[3:,:5].copy())
    # entries: phi(x) for base v=1; chi (node C, base u=1); om[l] for unit diagonal at stage l
    nx=len(X); ph=np.zeros((nx+1,8)); chi=np.zeros(8); om=np.zeros((6,8)); chi[1]=1.
    for i in range(nx+1):
        x=X[i] if i<nx else C; ph[i,0]=1.
        for q in range(6): 
            s=0.
            for a in range(8): s+=co[q,a]*ph[i,a]
            ph[i,q+2]=s/(x-nod[q])
    for q in range(6):
        s=0.
        for a in range(8): s+=co[q,a]*chi[a]
        chi[q+2]=s/(C-nod[q])
    for l in range(6):
        om[l,l+2]=1.
        for q in range(l+1,6):
            s=0.
            for a in range(8): s+=co[q,a]*om[l,a]
            om[l,q+2]=s/(nod[l]-nod[q])
    # polynomials (coefficients s^1..s^5) and linear functionals z,t (6-vectors with zero constant part unless stage 1')
    def_=np.zeros(5); pi=np.empty((nx+1,5)); gz=np.empty(nx+1); gt=np.empty(nx+1)
    for i in range(nx+1):
        pi[i]=Fi@ph[i,3:]; R=G[i] if i<nx else Rx(C,cL,m0,m1); z=0.;t=0.
        for k in range(5):
            a=0.;b=0.
            for j in range(7): a+=R[j,k+1]; b+=R[j,k+1]*tL[j]
            z+=pi[i,k]*(BEr[k+1,0]-a); t-=pi[i,k]*b
        gz[i]=z; gt[i]=t
    RC=Rx(C,cL,m0,m1); ch=Fi@chi[3:]; B0=0.;B1=0.
    for k in range(5):
        a=0.;b=0.
        for j in range(7): a+=RC[j,k+1]; b+=RC[j,k+1]*tL[j]
        B0+=ch[k]*(BEr[k+1,0]-a); B1-=ch[k]*b
    A0=gz[nx];A1=gt[nx];T5=B1/B0; Tl=np.empty(6); Zl=np.empty(6); Pl=np.empty((6,5))
    for l in range(6):
        Pl[l]=Fi@om[l,3:]; R=Rx(nod[l],cL,m0,m1); z=0.;t=0.
        for k in range(5):
            a=0.;b=0.
            for j in range(7): a+=R[j,k+1]; b+=R[j,k+1]*tL[j]
            z+=Pl[l,k]*(BEr[k+1,0]-a); t-=Pl[l,k]*b
        Zl[l]=z; Tl[l]=t/z
    R=Rx(0.,cL,m0,m1); z0=np.empty(6); t0=np.empty(6)
    for k in range(6):
        a=0.;b=0.
        for j in range(7): a+=R[j,k]; b+=R[j,k]*tL[j]
        z0[k]=BEr[k,0]-a; t0[k]=-b
    # diagonal weights: nu = Mi (a - S)
    Mn=np.zeros((6,6)); av=np.empty(6)
    for q in range(6):
        av[q]=F[q+2,0]-chi[q+2]*C; Mn[q,q]=nod[q]
        for l in range(q): Mn[q,l]=om[l,q+2]*nod[l]
    Mni=np.linalg.inv(Mn); base=Mni@av; Sx=np.empty((nx+1,6))
    for i in range(nx+1):
        x=X[i] if i<nx else C; Sx[i]=Mni@(ph[i,2:]*x)
    # rows k = 7'..11' applied to T, linear in theta = T(4'); P1 = polynomial of stage 1'
    E1=ph[nx,3:]-A0/B0*chi[3:]; nc=0; e0=np.empty(5); sc=np.empty(5); sd=np.empty(5); nu=np.empty(6); wl=np.empty(6); P1=np.empty(6); C2,C3,C4=C**2/2,C**3/3,C**4/4; w5=cwr(B0)
    for i in range(nx):
        x=X[i]
        if abs(gz[i])<1e-12 or not np.isfinite(gt[i]): continue
        for j in range(i):
            y=X[j]
            v2=(C4-(y+C)*C3+y*C*C2)/(x*(x-y)*(x-C)); v3=(C4-(x+C)*C3+x*C*C2)/(y*(y-x)*(y-C)); v4=(C4-(x+y)*C3+x*y*C2)/(C*(C-x)*(C-y)); bm=0.; bn=1e9; nT=w5*T5*T5
            for l in range(6):
                nu[l]=base[l]-v2*Sx[i,l]-v3*Sx[j,l]-v4*Sx[nx,l]; w=abs(nu[l]*Zl[l]); bm=max(bm,w); bn=min(bn,w); wl[l]=w/(1+w/B0c)+WFc; nT+=wl[l]*Tl[l]**2
            w=abs(v2*gz[i]); bm=max(bm,w); bn=min(bn,w); w2=w/(1+w/B0c)+WFc; w=abs(v3*gz[j]); bm=max(bm,w); bn=min(bn,w); w3=w/(1+w/B0c)+WFc; T2=gt[i]/gz[i]; T3=gt[j]/gz[j]; nT+=w2*T2*T2+w3*T3*T3
            if not (bm<60 and bn>1e-6): continue
            P1[0]=1.
            for k in range(5):
                a=ch[k]+v4*pi[nx,k]+v2*pi[i,k]+v3*pi[j,k]
                for l in range(6): a+=nu[l]*Pl[l,k]
                P1[k+1]=-a
            z=0.;t=0.
            for k in range(6): z+=z0[k]*P1[k]; t+=t0[k]*P1[k]
            m=(t/z)**2*cwr(z)/nT
            if not m<thr*thr: continue
            a=0.;b=0.
            for k in range(5):
                u=v2*ph[i,k+3]; w=v3*ph[j,k+3]; s=u*T2+w*T3+(T5+v4*A1/B0)*chi[k+3]; d=u*u/w2+w*w/w3+chi[k+3]**2/w5
                for l in range(6): g=nu[l]*om[l,k+3]; s+=g*Tl[l]; d+=g*g/wl[l]
                e0[k]=s; sd[k]=d; sc[k]=np.sqrt(d*nT); a+=(v4*E1[k]/sc[k])**2; b+=v4*E1[k]*s/sc[k]**2
            th=-b/a
            for k in range(5): m+=((e0[k]+th*v4*E1[k])/sc[k])**2
            if not m<thr*thr: continue
            rs=v4*(A1-th*A0)/(th*B0-B1); z4=abs(v4*A0+rs*B0); z5=abs((1-rs)*B0)
            if not (max(z4,z5)<60 and min(z4,z5)>1e-6): continue
            z4=z4/(1+z4/B0c)+WFc; z5=z5/(1+z5/B0c)+WFc; nT+=z4*th*th+(z5-w5)*T5*T5; m=(t/z)**2*cwr(z)/nT
            for k in range(5): m+=(e0[k]+th*v4*E1[k])**2/nT/(sd[k]-chi[k+3]**2/w5+(v4*ph[nx,k+3]+rs*chi[k+3])**2/z4+((1-rs)*chi[k+3])**2/z5)
            if m<thr*thr and nc<maxc: out[nc,0]=x;out[nc,1]=y;out[nc,2]=rs;out[nc,3]=np.sqrt(m);out[nc,4]=th; nc+=1
    return nc
@J
def outer2(pre,c6,c9,X,G,thr,keep,out,sep=4e-3):
    """as outer, but returns the best `keep` grid points for the metric with orthonormalized rows (that of residual()); nodes separated by sep"""
    C,ka,v,f10,f11,c10,c11,cL,tL,m0,m1=pre; c7=C/(1-ka/(C/c6-1)); c8=C/(1-c9/(C-c9)*ka); nod=np.array([c6,c7,c8,c9,c10,c11]); fx=np.empty(15); fx[:6]=nod; fx[6:13]=1-cL; fx[13]=0.; fx[14]=C
    for a in range(15):
        if not (fx[a]<3 and fx[a]>-2): return 0
        for b in range(a):
            if abs(fx[a]-fx[b])<sep: return 0
    mk=np.ones(len(X),np.bool_); Q=np.empty((5,10)); wt=np.empty(10); Tt=np.empty(10)
    for i in range(len(X)):
        for a in range(15):
            if abs(X[i]-fx[a])<sep: mk[i]=False
    F=np.zeros((8,6)); pc=1.; d1=np.empty(6); d2=np.zeros(6)
    for k in range(1,7): d1[k-1]=k*pc; F[1,k-1]=pc*C; F[0,k-1]=pc*C*C/(k+1); d2[k-1]=k*(k-1)*pc/C; pc*=C
    sg=-c9/(C-c9); F[2]=d1-F[1]/C; F[2,0]+=C/c6-1; F[3]=d1; F[3,0]+=ka; F[4]=d2; F[4,1]+=2*sg*ka; F[4,0]+=sg*v; F[5]=d2; F[5,1]+=2*ka; F[5,0]+=v; F[6]=f10; F[7]=f11
    lo=(0,1,1,3,3,3); hi=(2,3,4,5,6,7); co=np.zeros((6,8)); deg=(3,4,4,5,5,5)
    for q in range(6):
        n=deg[q]; M=F[lo[q]:hi[q],:n].T.copy()
        x=lsr(M,F[q+2,1:n+1]-nod[q]*F[q+2,:n])
        co[q,lo[q]:hi[q]]=x
    Fi=np.linalg.inv(F[3:,:5].copy())
    # entries: phi(x) for base v=1; chi (node C, base u=1); om[l] for unit diagonal at stage l
    nx=len(X); ph=np.zeros((nx+1,8)); chi=np.zeros(8); om=np.zeros((6,8)); chi[1]=1.
    for i in range(nx+1):
        x=X[i] if i<nx else C; ph[i,0]=1.
        for q in range(6): 
            s=0.
            for a in range(8): s+=co[q,a]*ph[i,a]
            ph[i,q+2]=s/(x-nod[q])
    for q in range(6):
        s=0.
        for a in range(8): s+=co[q,a]*chi[a]
        chi[q+2]=s/(C-nod[q])
    for l in range(6):
        om[l,l+2]=1.
        for q in range(l+1,6):
            s=0.
            for a in range(8): s+=co[q,a]*om[l,a]
            om[l,q+2]=s/(nod[l]-nod[q])
    # polynomials (coefficients s^1..s^5) and linear functionals z,t (6-vectors with zero constant part unless stage 1')
    def_=np.zeros(5); pi=np.empty((nx+1,5)); gz=np.empty(nx+1); gt=np.empty(nx+1)
    for i in range(nx+1):
        pi[i]=Fi@ph[i,3:]; R=G[i] if i<nx else Rx(C,cL,m0,m1); z=0.;t=0.
        for k in range(5):
            a=0.;b=0.
            for j in range(7): a+=R[j,k+1]; b+=R[j,k+1]*tL[j]
            z+=pi[i,k]*(BEr[k+1,0]-a); t-=pi[i,k]*b
        gz[i]=z; gt[i]=t
    RC=Rx(C,cL,m0,m1); ch=Fi@chi[3:]; B0=0.;B1=0.
    for k in range(5):
        a=0.;b=0.
        for j in range(7): a+=RC[j,k+1]; b+=RC[j,k+1]*tL[j]
        B0+=ch[k]*(BEr[k+1,0]-a); B1-=ch[k]*b
    A0=gz[nx];A1=gt[nx];T5=B1/B0; Tl=np.empty(6); Zl=np.empty(6); Pl=np.empty((6,5))
    for l in range(6):
        Pl[l]=Fi@om[l,3:]; R=Rx(nod[l],cL,m0,m1); z=0.;t=0.
        for k in range(5):
            a=0.;b=0.
            for j in range(7): a+=R[j,k+1]; b+=R[j,k+1]*tL[j]
            z+=Pl[l,k]*(BEr[k+1,0]-a); t-=Pl[l,k]*b
        Zl[l]=z; Tl[l]=t/z
    R=Rx(0.,cL,m0,m1); z0=np.empty(6); t0=np.empty(6)
    for k in range(6):
        a=0.;b=0.
        for j in range(7): a+=R[j,k]; b+=R[j,k]*tL[j]
        z0[k]=BEr[k,0]-a; t0[k]=-b
    # diagonal weights: nu = Mi (a - S)
    Mn=np.zeros((6,6)); av=np.empty(6)
    for q in range(6):
        av[q]=F[q+2,0]-chi[q+2]*C; Mn[q,q]=nod[q]
        for l in range(q): Mn[q,l]=om[l,q+2]*nod[l]
    Mni=np.linalg.inv(Mn); base=Mni@av; Sx=np.empty((nx+1,6))
    for i in range(nx+1):
        x=X[i] if i<nx else C; Sx[i]=Mni@(ph[i,2:]*x)
    # rows k = 7'..11' applied to T, linear in theta = T(4'); P1 = polynomial of stage 1'
    E1=ph[nx,3:]-A0/B0*chi[3:]; nc=0; e0=np.empty(5); sc=np.empty(5); sd=np.empty(5); nu=np.empty(6); wl=np.empty(6); P1=np.empty(6); C2,C3,C4=C**2/2,C**3/3,C**4/4; w5=cwr(B0)
    for i in range(nx):
        x=X[i]
        if not mk[i] or abs(gz[i])<1e-12 or not np.isfinite(gt[i]): continue
        for j in range(i):
            y=X[j]
            if not mk[j] or abs(x-y)<sep: continue
            v2=(C4-(y+C)*C3+y*C*C2)/(x*(x-y)*(x-C)); v3=(C4-(x+C)*C3+x*C*C2)/(y*(y-x)*(y-C)); v4=(C4-(x+y)*C3+x*y*C2)/(C*(C-x)*(C-y)); bm=0.; bn=1e9; nT=w5*T5*T5
            for l in range(6):
                nu[l]=base[l]-v2*Sx[i,l]-v3*Sx[j,l]-v4*Sx[nx,l]; w=abs(nu[l]*Zl[l]); bm=max(bm,w); bn=min(bn,w); wl[l]=w/(1+w/B0c)+WFc; nT+=wl[l]*Tl[l]**2
            w=abs(v2*gz[i]); bm=max(bm,w); bn=min(bn,w); w2=w/(1+w/B0c)+WFc; w=abs(v3*gz[j]); bm=max(bm,w); bn=min(bn,w); w3=w/(1+w/B0c)+WFc; T2=gt[i]/gz[i]; T3=gt[j]/gz[j]; nT+=w2*T2*T2+w3*T3*T3
            if not (bm<60 and bn>1e-6): continue
            P1[0]=1.
            for k in range(5):
                a=ch[k]+v4*pi[nx,k]+v2*pi[i,k]+v3*pi[j,k]
                for l in range(6): a+=nu[l]*Pl[l,k]
                P1[k+1]=-a
            z=0.;t=0.
            for k in range(6): z+=z0[k]*P1[k]; t+=t0[k]*P1[k]
            m=(t/z)**2*cwr(z)/nT
            if not m<thr*thr: continue
            a=0.;b=0.
            for k in range(5):
                u=v2*ph[i,k+3]; w=v3*ph[j,k+3]; s=u*T2+w*T3+(T5+v4*A1/B0)*chi[k+3]; d=u*u/w2+w*w/w3+chi[k+3]**2/w5
                for l in range(6): g=nu[l]*om[l,k+3]; s+=g*Tl[l]; d+=g*g/wl[l]
                e0[k]=s; sd[k]=d; sc[k]=np.sqrt(d*nT); a+=(v4*E1[k]/sc[k])**2; b+=v4*E1[k]*s/sc[k]**2
            th=-b/a
            for k in range(5): m+=((e0[k]+th*v4*E1[k])/sc[k])**2
            if not m<thr*thr: continue
            rs=v4*(A1-th*A0)/(th*B0-B1); z4=abs(v4*A0+rs*B0); z5=abs((1-rs)*B0)
            if not (max(z4,z5)<60 and min(z4,z5)>1e-6): continue
            z4=z4/(1+z4/B0c)+WFc; z5=z5/(1+z5/B0c)+WFc; nT+=z4*th*th+(z5-w5)*T5*T5; m=(t/z)**2*cwr(z)/nT
            mT=m; wt[0]=w2;wt[1]=w3;wt[2]=z4;wt[3]=z5
            for k in range(5):
                Q[k,0]=v2*ph[i,k+3]; Q[k,1]=v3*ph[j,k+3]; Q[k,2]=v4*ph[nx,k+3]+rs*chi[k+3]; Q[k,3]=(1-rs)*chi[k+3]; Tt[k]=e0[k]+th*v4*E1[k]
                for l in range(6): Q[k,4+l]=nu[l]*om[l,k+3]; wt[4+l]=wl[l]
            for k in range(4,-1,-1):
                for q in range(4,k,-1):
                    a=0.
                    for l in range(10): a+=Q[k,l]*Q[q,l]/wt[l]
                    for l in range(10): Q[k,l]-=a*Q[q,l]
                    Tt[k]-=a*Tt[q]
                d=0.
                for l in range(10): d+=Q[k,l]**2/wt[l]
                d=np.sqrt(d); Tt[k]/=d; mT+=Tt[k]**2/nT
                for l in range(10): Q[k,l]/=d
            p=nc
            while p>0 and out[p-1,3]>mT:
                if p<keep: out[p]=out[p-1]
                p-=1
            if p<keep: out[p,0]=x;out[p,1]=y;out[p,2]=rs;out[p,3]=mT;out[p,4]=th; nc=min(nc+1,keep)
    return nc
@J
def best(L,C,c6,c9,out,nc,G,keep,tmp,kmax=11):
    """full residual (8 tree equations, minus G) of the candidates; returns the best `keep` (parameters, value) with separated nodes"""
    Y=np.empty(11,np.complex128); 
    for j in range(6): Y[j]=L[j]
    Y[6]=c6;Y[7]=c9; m=0
    for i in range(nc):
        Y[8]=out[i,0]/C;Y[9]=out[i,1]/C;Y[10]=out[i,2]; o,_,x,b=residual(Y,C+0j); s=0.
        for k in range(3,kmax): s+=(o[k].real-G[k])**2
        s=np.sqrt(s)
        if not (np.isfinite(s) and b.max()<60 and b.min()>1e-6): continue
        x[11]=100.; y=np.sort(x)
        if np.diff(y).min()<5e-3: continue
        p=m if m<keep else keep
        while p>0 and tmp[p-1,5]>s:
            if p<keep: tmp[p]=tmp[p-1]
            p-=1
        if p<keep:
            tmp[p,0]=c6;tmp[p,1]=c9;tmp[p,2]=out[i,0]/C;tmp[p,3]=out[i,1]/C;tmp[p,4]=out[i,2];tmp[p,5]=s; m=min(m+1,keep)
    return m
