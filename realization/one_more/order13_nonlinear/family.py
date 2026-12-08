"""Follows the one-parameter family through a zero (double precision), and prints the largest coefficient (tableau from hp13 with 30 digits), also minimized over c_2/a on a small set.
usage: family.py C0 Y1..Y11 [NSTEP [H]]"""
import sys; args=sys.argv[:]; sys.argv=['x','1','1','/dev/null']
from branch import *
import hp13
from hp13 import mp,mpf
def newt(Y,C,it=25,d0=None):
    """Newton on all 11 equations (rank 10), minimal step"""
    for k in range(it):
        r,JJ=resjac(Y,C+0j); S=1+np.abs(Y); W=1/np.maximum(np.linalg.norm(JJ*S,axis=1),1e-6); U,s,V=np.linalg.svd(W[:,None]*JJ*S); d=-S*(V[:10].T@((U[:,:10].T@(W*r))/s[:10])); m=(np.abs(d)/S).max(); Y=Y+d*min(1,.02/m); C=redf(Y[:6]+0j,C+0j)[1].real
        if m<1e-9: break
    return Y,C,np.linalg.norm(residual(Y+0j,C+0j)[0].real),V[10],S
def size(Y,C,c2s=(1/3,)):
    mp.dps=30; best=None
    for x in c2s:
        A,b,c=hp13.tableau(hp13.evaluate([mpf(float(v)) for v in Y],mpf(float(C)),mpf(x))); m=float(max(abs(v) for v in A.ravel())); 
        if best is None or m<best[0]: k=int(np.argmax(np.abs(A.astype(float)))); best=(m,x,(k//22+1,k%22+1),float(max(abs(v) for v in b)),float(min(c)),float(max(c)))
    return best
if __name__=='__main__':
    np.set_printoptions(linewidth=230,precision=5,suppress=True); LIM.update(sep=1e-4,bmax=1e4,bmin=1e-14,lo=-8,hi=8); C=float(args[1]); Y=np.array([float(x) for x in args[2:13]]); n=int(args[13]) if len(args)>13 else 60; h0=float(args[14]) if len(args)>14 else .01
    Y,C,r,v0,S=newt(Y,C); print('residual %.1e'%r,'size',size(Y,C)); t0=time.time()
    for sgn in (1,-1):
        y,cc,v=Y.copy(),C,sgn*v0; h=h0
        for k in range(n):
            ok_=False
            while h>1e-6:
                try: yn,cn,r,vn,S=newt(y+h*S*v,cc)
                except (np.linalg.LinAlgError,ValueError,ZeroDivisionError): h/=3; continue
                if r<1e-6 and np.linalg.norm((yn-y)/S)<2*h: ok_=True; break
                h/=3
            if not ok_: print('stop: no step'); break
            vn=vn if vn@((yn-y)/S)>0 else -vn; y,cc,v=yn,cn,vn; h=min(h*1.5,.05)
            if k%5==4 or k==n-1: print(sgn*k,'C %.6f'%cc,y,'h %.1e'%h,'size %.3g at c2/a %.2f entry %s max|b| %.2g c in [%.2f,%.2f]'%size(y,cc),flush=True)
            if time.time()-t0>50: print('time'); break
