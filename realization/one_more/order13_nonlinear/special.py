"""Sub-branch c3' = C/2.  Then stage 2' has weight 0 in all rows, e_2' is in F'_5, and stage 2' is a copy of another stage q (node c_2' = c_q, same values of all columns of E_7).
(M) holds automatically.  Unknowns 9: L (6), c6', c9', rs; equations: join 3, (E) rank 5, (H) 1: square."""
from fast import *
from grid import lsr,cwr,Rx,prep,BEr,WFc,B0c
from fast import ab,cw,WF,B0
@J
def residual_s(Y,Cref):
    """analytic in Y (also the normalizations), so complex steps give the exact derivative"""
    r,C,c,t,RL,y,rho,z2,b1,m,RR,P=data(Y,Cref); rho=rho.copy(); rho[1]=0; z2=z2.copy(); z2[1]=1e-3; RR=RR.copy(); RR[:,0]=0; out=np.empty(11,np.complex128); out[:3]=r; w1=b1.copy(); w2=z2.copy()
    for j in range(7): w1[j]=cw(b1[j])
    for j in range(11): w2[j]=cw(z2[j])
    T=-(rho@t)/z2; s=np.sqrt((w1*t**2).sum()+(w2*T**2).sum()); t=t/s; T=T/s
    out[3]=T[0]*np.sqrt(w2[0]); Q=RR.copy()   # rows orthonormal for sum r_i^2/w_i (Gram-Schmidt, analytic)
    for k in range(4,-1,-1):
        for l in range(4,k,-1):
            a=0j
            for j in range(10): a+=Q[k,j]*Q[l,j]/(w2[j+1]+WF)
            for j in range(10): Q[k,j]-=a*Q[l,j]
        d=0j
        for j in range(10): d+=Q[k,j]**2/(w2[j+1]+WF)
        d=np.sqrt(d); a=0j
        for j in range(10): Q[k,j]/=d; a+=Q[k,j]*T[j+1]
        out[4+k]=a
    h=np.zeros(7,np.complex128); h[3]=1
    for i in range(3,6):
        a=0j
        for j in range(i): a+=RL[i-1,j]*h[j+1]
        h[i+1]=-a/RL[i-1,i]
    H=-(rho@h)/z2; ct=c*t; yT=y*T; a11=(w1*t*t).sum()+(w2*T*T).sum(); a12=(w1*t*ct).sum()+(w2*T*yT).sum(); a22=(w1*ct*ct).sum()+(w2*yT*yT).sum(); g1=(w1*t*h).sum()+(w2*T*H).sum(); g2=(w1*ct*h).sum()+(w2*yT*H).sum()
    d=a11*a22-a12*a12; e1=(g1*a22-g2*a12)/d; e2=(a11*g2-a12*g1)/d; h=h-e1*t-e2*ct; H=H-e1*T-e2*yT; s=(w1*h**2).sum()+(w2*H**2).sum()
    out[9]=((b1*h*h).sum()+(z2*H*H).sum())/s; u=0j; d=0j
    for j in range(7):
        a=0j
        for i in range(11): a+=m[i]*rho[i,j]
        u+=a*t[j]**2; d+=ab(a)*t[j]**2
    for i in range(11): a=m[i]*z2[i]; u+=a*T[i]**2; d+=ab(a)*T[i]**2
    out[10]=u/d
    x=np.empty(18); x[:7]=c.real; x[7:]=y.real; b=np.empty(18); b[:7]=np.abs(b1.real); b[7:]=np.abs(z2.real)
    return out,C,x,b
FULL=lambda y9: np.concatenate([y9[:8],[.3,.5],y9[8:]])
@J
def full11(y): 
    Y=np.empty(11,np.complex128); Y[:8]=y[:8]; Y[8]=.3; Y[9]=.5; Y[10]=y[8]; return Y
@J
def rs_jac(y,Cref):
    JJ=np.empty((10,9)); r=np.empty(10)
    for j in range(9):
        Z=y.astype(np.complex128); Z[j]+=1e-30j; o=residual_s(full11(Z),Cref)[0]; JJ[:,j]=o[:10].imag*1e30
        if j==0: r[:]=o[:10].real
    return r,JJ
@J
def sample_s(L,C,n,seed,keep):
    """random (c6',c9'), rs from the linear equation for T(4') is replaced by a scan over tan; returns the best `keep`"""
    np.random.seed(seed); best=np.full((keep,4),np.inf); y=np.empty(9,np.complex128); ng=0
    for j in range(6): y[j]=L[j]
    for i in range(n):
        y[6]=np.random.uniform(-.6,1.6); y[7]=np.random.uniform(-.6,1.6); y[8]=np.tan(np.random.uniform(-1.55,1.55)); o,_,x,b=residual_s(full11(y),C+0j); s=0.
        for k in range(3,10): s+=o[k].real**2
        b[8]=.1
        if not (np.isfinite(s) and b.max()<60 and b.min()>1e-5 and x.max()<3 and x.min()>-2): continue
        x[11]=100.; x[8]=200.; z=np.sort(x)
        if np.diff(z).min()<5e-3: continue
        ng+=1; s=np.sqrt(s); p=keep
        while p>0 and best[p-1,3]>s:
            if p<keep: best[p]=best[p-1]
            p-=1
        if p<keep: best[p,0]=y[6].real;best[p,1]=y[7].real;best[p,2]=y[8].real;best[p,3]=s
    return best,ng
