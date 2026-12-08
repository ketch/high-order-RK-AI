"""Order 14, right end F2: for one linear solution all zeros (x9 from a one-dimensional equation, then two equations in (u,x6)).
searchF2.py LINSOL_FILE INDEX|all N6 NU OUT LO HI      (LO, HI: allowed nodes of the stages 2', 3', 6'..9')"""
import sys,time
from F2 import *
from search14_lib import fix
@njit
def EKb(x6,x9,L):
    """T_i(1') = E_i + b1 K_i; returns Phi (scaled), b1"""
    u0,v0,u1,v1=.37,.71,.22,.64; a=allT(np.array([u0,v0,x6,x9]),L)[6]; b=allT(np.array([u1,v1,x6,x9]),L)[6]; p,q=b1of(u0,v0),b1of(u1,v1); K0=(a[0,0]-b[0,0])/(p-q); K1=(a[1,0]-b[1,0])/(p-q); E0=a[0,0]-p*K0; E1=a[1,0]-p*K1; s=(abs(E0)+abs(K0))*(abs(E1)+abs(K1))
    return (E0*K1-E1*K0)/s,-(E0/K0 if abs(K0)>abs(K1) else E1/K1)
@njit
def vof(u,b1): a=3-6*b1; return (2*u-1)/(2*a*u-2)
@njit
def G(u,x6,x9,b1,L):
    v=vof(u,b1); r=eqs(np.array([u,v,x6,x9]),L); return r[2]/r[5],r[3]/r[5],v
@njit
def grid2(ug,xg,b1,x9,L,M):
    for i in range(len(xg)):
        for j in range(len(ug)): a=G(ug[j],xg[i],x9,b1[i],L); M[i,j,0]=a[0]; M[i,j,1]=a[1]
@njit
def newton4(h,L,it=40):
    """Newton on the four equations in (u,v,x6,x9)"""
    h=h.copy(); J=np.empty((4,4)); m=9.
    for k in range(it):
        r=eqs(h,L)[:4].copy()
        for j in range(4): d=1e-6*(abs(h[j])+.1); a=h.copy(); a[j]+=d; b=h.copy(); b[j]-=d; J[:,j]=(eqs(a,L)[:4]-eqs(b,L)[:4])/(2*d)
        if not np.all(np.isfinite(J)): return h,9.
        B=np.empty((4,1))
        for i in range(4): q=np.sqrt(np.sum(J[i]**2))+1e-300; J[i]/=q; B[i,0]=-r[i]/q
        s=solve(J,B)[:,0]; m=np.abs(s/(np.abs(h)+.1)).max()
        if not np.isfinite(m): return h,9.
        h=h+s*min(1.,.15/m)
        if m<1e-9: return h,m
    return h,m
def search(Y,n6,nu,lo,hi,log=print):
    L=lindata(Y); c=L[0]; D=L[5][0]; g=1-c*L[5][2]; f=fix(D); P=lambda x:(1-x)/((1-x)-D*x); r=(1-hi)/c,(1-lo)/c; S=[]
    def half(n):
        x=f[0]+(f[1]-f[0])*(np.arange(n)+.5123)/n; y=r[0]+(r[1]-r[0])*(np.arange(n)+.4877)/n; y=y[(y<f[0])|(y>f[1])]; x=np.sort(np.concatenate([x,P(y)])); p=P(x); return x[(1-c*p>=lo)&(1-c*p<=hi)&(1-c*x>=lo)&(1-c*x<=hi)]
    x9=half(6000); ph=np.array([EKb(.6173,x,L)[0] for x in x9]); R=[]
    for i in range(len(x9)-1):
        if np.isfinite(ph[i]) and np.isfinite(ph[i+1]) and ph[i]*ph[i+1]<0:
            a,b,fa=x9[i],x9[i+1],ph[i]
            for _ in range(50):
                m=(a+b)/2; fm=EKb(.6173,m,L)[0]
                if fm*fa<=0: b=m
                else: a,fa=m,fm
            if abs(fm)<1e-6 and abs(m)>1e-4 and abs(m-1)>1e-4 and abs(P(m))>1e-4 and abs(P(m)-1)>1e-4: R.append(m)       # 0 and 1 are trivial zeros
    xg=half(n6); ug=np.sort(np.concatenate([r[0]+(r[1]-r[0])*(np.arange(nu)+.5)/nu,np.arange(nu//2)/(nu//2)*1.2-.1+1.23e-4])); M=np.empty((len(xg),len(ug),2)); nt=0; dep=[]
    for x in R:
        e=np.array([EKb(q,x,L) for q in xg]); dep.append(np.nanmax(abs(e[:,0]))); grid2(ug,xg,e[:,1],x,L,M); s=np.sign(M); C=[]
        for q in (0,1): a=s[:,:,q]; t=a[:-1,:-1]+a[1:,:-1]+a[:-1,1:]+a[1:,1:]; C.append(np.abs(t)<4)
        W=C[0]&C[1]; W=W|(np.pad(W,1)[2:,1:-1]&C[0]); I=np.argwhere(W)
        for i,j in I:
            u,q=(ug[j]+ug[j+1])/2,(xg[i]+xg[i+1])/2; h=np.array([u,vof(u,(e[i,1]+e[i+1,1])/2),q,x]); nt+=1; h,st=newton4(h,L)
            if not st<1e-9: continue
            for k in (2,3):
                if not f[0]<h[k]<f[1]: h[k]=P(h[k])
            nd=1-c*np.array([h[0],h[1],h[2],h[3],P(h[2]),P(h[3])]); z=np.sort(np.r_[0,1,h])
            if h[0]>h[1]: h[[0,1]]=h[[1,0]]
            if min(abs(h[0]),abs(h[1]),abs(h[0]-h[1]),abs(h[0]-1),abs(h[1]-1),abs(h[0]-.5),abs(h[1]-.5),abs(h[2]-1),abs(h[2]),abs(h[3]),abs(h[3]-1),abs(h[2]-h[3]),abs(h[2]-P(h[3])))<1e-5 or np.abs(nd).max()>4: continue
            if any(np.abs((h-w)/(abs(h)+.1)).max()<1e-5 for w in S): continue
            S.append(h)
    return S,R,nt,(g,D,max(dep) if dep else 0)
if __name__=='__main__':
    np.seterr(all='ignore'); t0=time.time(); Ls=[l.split() for l in open(sys.argv[1])]; n6,nu=int(sys.argv[3]),int(sys.argv[4]); lo,hi=float(sys.argv[6]),float(sys.argv[7])
    for l in Ls:
        if sys.argv[2]!='all' and l[0] not in sys.argv[2].split(','): continue
        Y=[float(v) for v in l[1:]]
        if abs(Y[1])<.02 or max(Y[2:])>2 or min(Y[2:])<-1: continue
        try: S,R,nt,q=search(Y,n6,nu,lo,hi)
        except Exception as e: print('failed',l[0],e); continue
        print('index',l[0],'c %.4f node g %.4f D %.4f'%(Y[1],q[0],q[1]),'x9 roots',np.round(R,4),'(dependence on x6 %.0e)'%q[2],'Newton runs',nt,'zeros',len(S),'time %.0f'%(time.time()-t0),flush=True)
        for h in S: s='SOL2 %s '%l[0]+' '.join('%.16g'%v for v in h); print(s,flush=True); open(sys.argv[5],'a').write(s+' '+' '.join(l[1:])+'\n')
