"""From a zero of (E): follow the 3-dimensional solution set of (join, E) and solve (H), (M) by a Newton homotopy / Levenberg-Marquardt with (join, E) kept exact.
usage: branch.py SEED SECONDS OUT"""
from ezeros import *
TOL=3e-6           # rounding errors of (E) in double precision can be as large as 1e-7
def retr(Y,C,it=14):
    """Newton with minimal steps onto join = E = 0"""
    n0=1e9
    for k in range(it):
        r,JJ=resjac(Y,C+0j); n=np.linalg.norm(r[:9])
        if not np.isfinite(n) or (k>6 and n>.5*n0): return Y,C,n
        if n<1e-12: break
        n0=n; S=1+np.abs(Y); W=1/np.maximum(np.linalg.norm(JJ[:9]*S,axis=1),1e-3); U,sv,V=np.linalg.svd(W[:,None]*JJ[:9]*S,full_matrices=False); d=-S*(V[:8].T@((U[:,:8].T@(W*r[:9]))/sv[:8])); m=(np.abs(d)/S).max()
        if m>.15: d*=.15/m
        Y=Y+d; C=redf(Y[:6]+0j,C+0j)[1].real
    return Y,C,np.linalg.norm(residual(Y+0j,C+0j)[0].real[:9])
def lm2(Y,C,it=3000,tol=1e-9,ms=.15,info=None):
    """minimize |(H,M)| on the set join = E = 0 (tangent dimension 3)"""
    lam=1e-2; o=residual(Y+0j,C+0j); nr=np.linalg.norm(o[0].real[9:]); why="it"; hist=[]; hl=ms
    for q in range(it):
        r,JJ=resjac(Y,C+0j); S=1+np.abs(Y); W=1/np.maximum(np.linalg.norm(JJ[:9]*S,axis=1),1e-3); U,s,V=np.linalg.svd(W[:,None]*JJ[:9]*S); B=S[:,None]*V[8:].T; J1=JJ[9:]@B; nr=np.linalg.norm(r[9:]); H=J1.T@J1; g=J1.T@r[9:]; acc=False; h=min(ms,4*hl)
        for _ in range(14):
            u=-np.linalg.solve(H+lam*(np.diag(np.diag(H))+1e-9*np.eye(3)),g); nu=np.linalg.norm(u); u*=min(1,h/nu)
            try: Yn,Cn,n=retr(Y+B@u,C); o=residual(Yn+0j,Cn+0j)
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): n=1
            nn=np.linalg.norm(o[0].real[9:]) if n<TOL else np.inf
            if n<TOL and np.isfinite(nn) and nn<nr*(1-1e-6) and ok(o[2],o[3]): Y,C=Yn,Cn; lam*=.2; acc=True; nr=nn; hl=max(min(h,np.linalg.norm(u)),1e-6); break
            lam=max(lam,1e-12)*5; h*=.5
        hist.append(nr)
        if nr<tol: why='zero'; break
        if not acc: why='no step'; break
        if q>150 and nr>.98*hist[-100]: why='slow'; break
    o=residual(Y+0j,C+0j)
    if info is not None: info+=[why,q]
    return nr,Y,C,o
if __name__=='__main__':
    np.set_printoptions(linewidth=230,precision=5,suppress=True); rng=np.random.default_rng(int(sys.argv[1])); t0=tp=time.time(); n=tot=ne=nz=0; LIM.update(sep=3e-4,bmax=3000.,bmin=1e-11,lo=-8,hi=8); out=open(sys.argv[3],'a')
    for L,C in joinpoint(rng):
        if time.time()-t0>float(sys.argv[2]): break
        try: z,b=ezeros(L,C,rng)
        except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): continue
        n+=1; tot+=len(z)>0
        for y in z:
            ne+=1; I=[]; r0=residual(y+0j,C+0j)
            try: s=lm2(y,C,info=I)
            except (np.linalg.LinAlgError,ValueError,ZeroDivisionError) as e: print('error',e); continue
            x=np.sort(np.delete(s[3][2],PAIR)); print('E-zero',r0[0].real[9:],'->',I,'%.1e'%s[0],s[3][0].real[9:],s[1],'sep %.1e b %.1e %.1e'%(np.diff(x).min(),s[3][3].min(),s[3][3].max()),flush=True)
            if s[0]<1e-5: nz+=1; print('ZERO',repr(list(map(float,s[1]))),float(s[2]),'\n  c',s[3][2],'\n  |b|',s[3][3],flush=True); out.write(repr((float(s[0]),list(map(float,s[1])),float(s[2])))+'\n'); out.flush()
        if time.time()-tp>240: tp=time.time(); print('t %d join points %d with E-zeros %d E-zeros %d zeros %d'%(tp-t0,n,tot,ne,nz),flush=True)
    print('join points',n,'with E-zeros',tot,'E-zeros',ne,'zeros',nz)
