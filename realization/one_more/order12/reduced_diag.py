"""Branch c11=c12 with C diagonalizable: (C0-c11)P11 proportional to P13. One-parameter family expected; x9=c9 is fixed.
Run: python3 reduced_diag.py starts seed"""
from build_num import *
import io,contextlib
def resid2(u,x9,root):
    c,ka,x11,cp=u
    ch=chain(c,ka,x9,x11,root)
    if ch is None: return np.full(5,1e2)
    y,M,L3=ch; R=right_space(M); R=np.linalg.qr(R.T)[0].T
    d1=Dw(1,cp); dd=Dw(1,1.); d2=Dw(2,cp); d22=Dw(2,1.)
    S=np.array([d1/np.linalg.norm(d1),dd/np.linalg.norm(dd)]); QS=np.linalg.svd(S)[2][2:]
    P11,_=null(np.vstack([L3[:2],M[:2]/np.linalg.norm(M[:2],axis=1)[:,None]]),1)
    Y=gram@((C0-x11*I5)@P11[:,0]); Y=Y/np.linalg.norm(Y)
    B=np.array([d1,dd,d2,d22]); B=B/np.linalg.norm(B,axis=1)[:,None]; nu,_=null(B,1)
    return np.concatenate([QS@Y, R@nu[:,0]])
def run(n,seed,verbose=True):
    rng=np.random.default_rng(seed); out=[]
    for it in range(n):
        x9=rng.uniform(-.3,1.3); root=int(rng.integers(2))
        u0=[rng.uniform(0,1),rng.normal()*2,rng.uniform(-.2,1.2),rng.uniform(0,1)]
        try: s=least_squares(resid2,u0,args=(x9,root),xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=200)
        except (ValueError,np.linalg.LinAlgError): continue
        if np.abs(s.fun).max()>1e-11: continue
        c,ka,x11,cp=s.x; cc=1-cp
        free=[c*.4,c*.7,.3,c*1.7,cc*.35,cc*.6,.4,cc*1.5]
        try:
            with contextlib.redirect_stdout(io.StringIO()): A,C,eta,b,nod=build([c,x11,cp],[ka,x9],root,free)
        except AssertionError as ex: print("assert",ex,s.x,x9); continue
        sv=np.linalg.svd(C[6:13,6:13]-nod[10]*np.eye(7))[1]; w=words_check(A,C,eta,b).max()
        out.append((s.x,x9,root,w))
        if verbose: print("c %.5f ka %.4f c' %.5f c7..c13"%(c,ka,cp),np.round(nod[6:13],4),"res %.0e"%w,"sv %.1e %.1e"%(sv[-2],sv[-1]))
    return out
if __name__=="__main__":
    o=run(int(sys.argv[1]),int(sys.argv[2])); print("found",len(o))
