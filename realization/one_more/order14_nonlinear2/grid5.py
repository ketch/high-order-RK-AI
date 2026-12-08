"""Five reduced equations in (x6,x8,x10,u,v): grid in (x8,x6), x10 from Phi = 0, v from b1, u from D_11 = 0, then Newton's method on all five.
grid5.py INDEX SEED NGRID OUT SECONDS [planted]"""
import sys,time
from dp import *
@njit
def f5(y,L,x,t,tar): return five(y[:3].copy(),y[3],y[4],L[0],L[1],L[2],L[3],x,t)-tar
@njit
def sep(y,de):
    a=np.array([0.,1.,y[0],partner(y[0],de),y[1],partner(y[1],de),y[2],partner(y[2],de)]); m=1e9
    for i in range(8):
        if not np.isfinite(a[i]) or abs(a[i])>300: return 0.
        for j in range(i): m=min(m,abs(a[i]-a[j]))
    for q in (0.,1.): m=min(m,abs(y[3]-q),abs(y[4]-q))
    m=min(m,abs(y[3]-y[4]),abs(y[3]-.5),abs(y[4]-.5)); return m if abs(y[3])<300 and abs(y[4])<300 else 0.
@njit
def jac5(y,L,x,t,tar):
    J=np.empty((5,5))
    for j in range(5):
        s=abs(y[j])+.1; a=y.copy(); a[j]+=1e-6*s; b=y.copy(); b[j]-=1e-6*s; J[:,j]=(f5(a,L,x,t,tar)-f5(b,L,x,t,tar))/2e-6
    return J
@njit
def step(y,L,x,t,tar):
    J=jac5(y,L,x,t,tar); r=f5(y,L,x,t,tar)
    if not np.all(np.isfinite(J)): return np.full(5,1e9),J,r
    for i in range(5): s=np.sqrt(np.sum(J[i]**2))+1e-300; J[i]/=s; r[i]/=s
    return -np.linalg.solve(J,r),J,r
@njit
def newton5(y,L,x,t,tar,maxit):
    la=1.; nst=1e9
    for it in range(maxit):
        s,J,r=step(y,L,x,t,tar); nst=np.sqrt(np.sum(s*s))
        if not np.isfinite(nst) or nst>1e8: return y,1e9,it
        if nst<3e-9: return y,nst,it
        la=min(1.,la*4,.5/nst); ok=False; Ji=np.linalg.inv(jac5(y,L,x,t,tar))
        while la>1e-3*min(1.,1/nst):
            n=y+la*s*(np.abs(y)+.1)
            if sep(n,L[1])>1e-5:
                sb=-Ji@f5(n,L,x,t,tar)
                if np.sqrt(np.sum(sb*sb))<(1-la/4)*nst: ok=True; break
            la/=2
        if not ok: return y,nst,it
        y=n
    return y,nst,maxit
@njit
def EK(x6,x8,x10,L,x,t,tar):
    p=setupX(np.array([x6,x8,x10]),L[0],L[1],L[2],L[3],x,t); return p[5][0]-tar[0],p[5][1]-tar[1],p[6][0],p[6][1]
@njit
def Dof(u,a,b1,pre,P1,L,x,t,tar):
    v=(2*u-1)/(2*a*u-2); b2,b3,b4=weights(u,v); return pre[7]+b1*pre[8]+b2*Pfun(u,pre,L[0],x,t)+b3*Pfun(v,pre,L[0],x,t)+b4*P1-tar[2:]
@njit
def phi(x8,x10,L,x,t,tar):
    E1,E2,K1,K2=EK(.6173,x8,x10,L,x,t,tar); return (E1*K2-E2*K1)/((abs(E1)+abs(K1))*(abs(E2)+abs(K2)))
@njit
def roots10(x8,xg,L,x,t,tar):
    """zeros x10 of Phi(x8,x10) = 0 (Phi does not depend on x6), without the zeros 0 and 1"""
    r=[np.nan]; last=np.nan; xl=0.
    for q in xg:
        f=phi(x8,q,L,x,t,tar)
        if np.isfinite(last) and np.isfinite(f) and f*last<0:
            a,b,fa=xl,q,last
            for _ in range(50):
                m=(a+b)/2; fm=phi(x8,m,L,x,t,tar)
                if fm*fa<=0: b=m
                else: a=m; fa=fm
            m=(a+b)/2
            if abs(m)>1e-5 and abs(m-1)>1e-5 and abs(phi(x8,m,L,x,t,tar))<.5*max(abs(last),abs(f)): r.append(m)
        last=f; xl=q
    return r[1:]
@njit
def cell(x8,x6g,xg,ug,L,x,t,tar,out,cnt):
    for x10 in roots10(x8,xg,L,x,t,tar):
        for x6 in x6g: cnt=ucurve(x6,x8,x10,ug,L,x,t,tar,out,cnt)
    return cnt
@njit
def ucurve(x6,x8,x10,ug,L,x,t,tar,out,cnt):
    pre=setupX(np.array([x6,x8,x10]),L[0],L[1],L[2],L[3],x,t); k=0 if abs(pre[6][0])>abs(pre[6][1]) else 1; b1=-(pre[5][k]-tar[k])/pre[6][k]; a=3-6*b1; P1=Pfun(1.,pre,L[0],x,t); last=np.nan; ul=0.
    for u in ug:
        v=(2*u-1)/(2*a*u-2)
        if not np.isfinite(v) or v<u: last=np.nan; continue                  # (u,v) and (v,u): the same method up to the order of the stages? both are tried through v>u only as a start
        f=Dof(u,a,b1,pre,P1,L,x,t,tar); f0=f[0]
        if np.isfinite(last) and f0*last<0:
            p,q,fa=ul,u,last
            for _ in range(30):
                m=(p+q)/2; fm=Dof(m,a,b1,pre,P1,L,x,t,tar)[0]
                if fm*fa<=0: q=m
                else: p=m; fa=fm
            m=(p+q)/2
            if abs(fm)<1e-3*(abs(f0)+abs(last)):
                y=np.array([x6,x8,x10,m,(2*m-1)/(2*a*m-2)])
                if sep(y,L[1])>1e-4 and cnt<len(out): out[cnt,:5]=y; cnt+=1
        last=f0; ul=u
    return cnt
def tgrid(n,off=0.,w=.7): return np.tan((np.arange(n)+.5+off)/n*np.pi-np.pi/2)*w+.5
if __name__=='__main__':
    ix,seed,ng,T=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[5]); pl=len(sys.argv)>6; z=np.load('linsol.npy')[ix]; L=z[:4].copy(); x=z[4:10].copy(); t=z[10:22].reshape(2,6).copy(); rng=np.random.default_rng(seed); np.seterr(all='ignore'); tar=np.zeros(5); t0=time.time(); S=[]; tot=ntr=ncell=0; best=9.; buf=np.empty((40000,5))
    if pl:
        while 1:
            y0=np.tan(rng.uniform(-1.2,1.2,5))*.4+.5
            if sep(y0,L[1])>.02: break
        tar=f5(y0,L,x,t,tar); print('planted',y0)
    xg=tgrid(1200,rng.uniform(-.4,.4)); ug=tgrid(160,rng.uniform(-.4,.4)); g8=tgrid(ng,rng.uniform(-.4,.4)); g6=tgrid(ng,rng.uniform(-.4,.4)); C=list(g8); rng.shuffle(C)
    for a in C:
        if time.time()-t0>T: break
        ncell+=1; k=cell(a,g6,xg,ug,L,x,t,tar,buf,0); tot+=k
        for y in buf[:k].copy():
            try: s=step(y,L,x,t,tar)[0]
            except Exception: continue
            n=np.linalg.norm(s); best=min(best,n if np.isfinite(n) else 9)
            if not n<1.: continue
            ntr+=1
            try: y2,f,it=newton5(y,L,x,t,tar,60)
            except Exception: continue
            if f<1e-7 and not any(np.max(abs(y2-q)/(abs(q)+.1))<1e-5 for q in S):
                S.append(y2); s='SOL ix %d step %.1e y %s cell %d'%(ix,f,' '.join('%.16g'%q for q in y2),ncell); print(s,flush=True)
                if not pl: open(sys.argv[4],'a').write(s+'\n')
    print('index',ix,'seed',seed,'cells',ncell,'of',len(C),'points',tot,'Newton runs',ntr,'solutions',len(S),'smallest step %.2g'%best,'planted found: %s'%any(np.max(abs(y0-q)/(abs(q)+.1))<1e-4 for q in S) if pl else '','time %.0f'%(time.time()-t0),flush=True)
