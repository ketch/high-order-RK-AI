"""Order 14, right end F2 over I alpha (stages 10', 11' have the same node g): real solutions of the linear part.
v0 = s + (2a/3+b)s^3 - ... (../order14_nonlinear2/typeA.py, F2), a = m b, b rational in m, and c a root of a polynomial of degree 6; unit c.
linF2.py FOLDER scan M0 M1 N OUT.npy     |    linF2.py FOLDER solve OUT.txt IN.npy...         FOLDER: copy of ../order14_nonlinear2"""
import sys,os,math
F=os.path.abspath(sys.argv[1]); sys.path.insert(0,F); args=sys.argv[:]; sys.argv=['x']
import numpy as np, real as R
from real import njit
import linhp as H
from mpmath import mp,mpf
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from linF2_lib import *
@njit(cache=False,error_model='numpy')
def lev(n,o1,o2,c,ygrid,dgrid,out,cnt):
    """as level() in real.py, for one weight n; o1, o2: nodes of the stages 12', 13' (trivial zeros)"""
    cu=np.empty(4); g=np.empty((2,6))
    for sg in range(2):
        last=np.nan; ylast=0.; wl=0.
        for y in ygrid:
            w3=R.w3ofy(n,y)[sg]
            if not np.isfinite(w3): last=np.nan; continue
            R.cubic(n,y,w3,cu)
            if cu[3]<0: cu=-cu
            v=R.EA(n,y,w3,cu)
            if np.isfinite(last) and v*last<0 and abs(w3-wl)<.2*(1+abs(w3)):
                a,b=ylast,y; fa=last
                for _ in range(60):
                    m=(a+b)/2; w=R.w3ofy(n,m)[sg]
                    if not np.isfinite(w): break
                    R.cubic(n,m,w,cu)
                    if cu[3]<0: cu=-cu
                    fm=R.EA(n,m,w,cu)
                    if fm*fa<=0: b=m
                    else: a=m; fa=fm
                ym=(a+b)/2; w=R.w3ofy(n,ym)[sg]
                if np.isfinite(w) and abs(w-o1)>1e-5 and abs(w-o2)>1e-5 and abs(w-ym)>1e-5:
                    R.cubic(n,ym,w,cu)
                    if cu[3]<0: cu=-cu
                    if abs(R.EA(n,ym,w,cu))<1e-5: cnt=R.left(n,0,c,0,sg,o1,w,ym,cu,g,dgrid,out,cnt)
            last=v; ylast=y; wl=w3
    return cnt
def res9(X):
    m,c=X[:2]; b=bofm(m); a=m*b; q=kpoly(a,b); om=[x/c**i for i,x in enumerate(polJ(v0(a,b)))]; s=sum(abs(x*c**i) for i,x in enumerate(q)); return [sum(x*c**i for i,x in enumerate(q))]+H.leftres(H.moments(om),*X[2:])
if __name__=='__main__':
    if args[2]=='scan':
        th=np.linspace(float(args[3]),float(args[4]),int(args[5])); yg=np.unique(np.concatenate([np.linspace(-1.5,2.5,1200),R.grid(400)])); dg=np.unique(np.concatenate([np.linspace(-4.0017,6.0031,700),R.grid(150,2.)])); rows=[]; buf=np.empty((20000,14)); np.seterr(all='ignore'); nn=0; mx=0
        for t in th:
            for a,b,c,n,w,w2,nul in dataF2(math.tan(t)):
                nn+=1; k=lev(n,1-c*w,1-c*w2,c,yg,dg,buf,0); rows.append(np.hstack([buf[:k].copy(),np.full((k,1),t)]))
        Z=np.vstack(rows); np.save(args[6],Z); print('angles',len(th),'right halves',nn,'points',len(Z))
    else:
        Z=np.vstack([np.load(f) for f in args[4:]]); T=np.unique(Z[:,14]); C=[]; S=[]; mp.dps=40; np.seterr(all='ignore')
        for a,b in zip(T[:-1],T[1:]):
            A=Z[Z[:,14]==a]; B=Z[Z[:,14]==b]
            for x in A:
                D=np.max(abs(B[:,5:12]-x[5:12]),axis=1)+abs(B[:,0]-x[0]); i=int(np.argmin(D))
                if D[i]<.2 and B[i,12]*x[12]<0: C.append((x,B[i]))
        print('candidates',len(C),flush=True)
        for x,y in C:
            t=abs(x[12])/(abs(x[12])+abs(y[12])); z=x+(y-x)*t
            try: X,r,M=H.newton(res9,[math.tan(z[14]),z[0],z[5],z[7],z[8],z[9],z[6],z[10],z[11]],it=25)
            except (ZeroDivisionError,ValueError): continue
            if not r<mpf(10)**-25: continue
            f=[float(v) for v in X]; b=bofm(f[0]); w=rightnodes(f[0]*b,b,f[1]); nd=[0,1,f[7],f[8]]+f[2:7]+[1-f[1],1-f[1]*w[0],1-f[1]*w[1]]; sep=min(abs(u-v) for i,u in enumerate(nd) for v in nd[:i])
            if not sep>3e-4 or any(max(abs(u-v) for u,v in zip(f[1:],s[1:]))<1e-6 for s in S): continue
            S.append(f); print(len(S)-1,'m %.6f c %.6f'%tuple(f[:2]),'w3 w0 wp w1 w2 d k',' '.join('%.4f'%v for v in f[2:]),'right nodes',' '.join('%.4f'%v for v in nd[-3:]),'sep %.1e'%sep,flush=True); open(args[3],'a').write('%d '%(len(S)-1)+' '.join(mp.nstr(v,35) for v in X)+'\n')
        print('solutions',len(S))
