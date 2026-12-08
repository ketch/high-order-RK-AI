"""Sign changes of F2 between neighboring c (output of real.py), refined by Newton's method in (c, w2, d_L).  find.py file..."""
import sys
from real import *
LB=['c','br','io','sg','w4','w3','w2','w0','wp','w1','d','k','F2']
def data(c,br,old_w4):
    U,de,w=planeF4a(c,br); O=np.empty((2,9)); orderseven(U,O); i=int(np.argmin(abs(O[:,1]-old_w4))); return O[i,2:9].copy(),O[i,1],de,w
def res(X,ref,pl=data):
    """X=(c,w2,d); ref: dict with br, w4, w3, w0, wp, w1 for the choice of branches.  returns residuals and all quantities"""
    c,y,d=X; n,w4,de,w=pl(c,ref['br'],ref['w4']); r=np.array(w3ofy(n,y)); 
    if not np.all(np.isfinite(r)): raise ValueError('w3')
    w3=r[np.argmin(abs(r-ref['w3']))]; cu=np.empty(4); cubic(n,y,w3,cu); q=realcubic(cu)
    if not np.all(np.isfinite(q)): raise ValueError('roots')
    q=list(q); o=[]
    for k in ('w0','wp','w1'): i=int(np.argmin([abs(a-ref[k]) for a in q])); o.append(q.pop(i))
    if cu[np.argmax(abs(cu))]<0: cu=-cu
    g=np.empty((2,6)); Gspace(n,w3,o[0],o[1],o[2],y,g); f1,f2,k=FG(g,d,o[0]); s=1+abs(d)**5+abs(k)**5
    return np.array([EA(n,y,w3,cu),f1/s,f2/s]),dict(c=c,br=ref['br'],w4=w4,w3=w3,w2=y,w0=o[0],wp=o[1],w1=o[2],d=d,k=k,de=de,w=w)
def newton(X,ref,pl=data,it=40):
    X=np.array(X,float)
    try:
        r,ref=res(X,ref,pl)
        for _ in range(it):
            J=np.empty((3,3))
            for j in range(3):
                h=1e-6*(1+abs(X[j])); a=X.copy(); a[j]+=h; b=X.copy(); b[j]-=h; J[:,j]=(res(a,ref,pl)[0]-res(b,ref,pl)[0])/(2*h)
            st=np.linalg.solve(J,-r); m=max(1,np.max(abs(st))/.02); st=st/m; al=1.
            while al>1e-3:
                rn,refn=res(X+al*st,ref,pl)
                if np.sum(rn**2)<np.sum(r**2) or np.max(abs(rn))<1e-12: break
                al/=2
            X=X+al*st; r,ref=rn,refn
            if np.max(abs(st))<1e-11: break
        return np.max(abs(r)),ref,np.linalg.svd(J)[1]
    except (ValueError,np.linalg.LinAlgError): return 1.,ref,np.zeros(3)
def candidates(R,tol=.25):
    """pairs of rows at neighboring c with the same labels, close, opposite signs of F2"""
    cs=np.unique(R[:,0]); out=[]
    for a,b in zip(cs[:-1],cs[1:]):
        A=R[R[:,0]==a]; B=R[R[:,0]==b]
        for x in A:
            Y=B[(B[:,1]==x[1])]
            if not len(Y): continue
            D=np.max(abs(Y[:,4:12]-x[4:12]),axis=1); i=int(np.argmin(D))
            if D[i]<tol and Y[i,12]*x[12]<0: out.append((D[i],x,Y[i]))
    return out
def good(s,tol=1e-5):
    L=[0,s['d'],s['k'],s['w0'],s['wp'],s['w1'],s['w2'],s['w3'],s['w4']]; return min(abs(a-b) for i,a in enumerate(L) for b in L[:i])>tol
def check(s,pl=data):
    n=pl(s['c'],s['br'],s['w4'])[0]; f=F3(n,s['w3'],s['w0'],s['wp'],s['w1'],s['w2'],s['d']); s['F3']=f[0]; s['v0']=f[1]; return abs(f[0])<1e-7
if __name__=='__main__':
    R=np.vstack([np.load(f) for f in sys.argv[1:]]); C=candidates(R); print('rows',len(R),'candidates',len(C)); S=[]
    for D,x,y in C:
        t=abs(x[12])/(abs(x[12])+abs(y[12])); z=x+(y-x)*t; ref={k:z[i] for i,k in enumerate(LB)}; ref['br']=int(x[1])
        e,s,sv=newton([z[0],z[6],z[10]],ref)
        if e<1e-9 and good(s) and check(s) and not any(all(abs(s[k]-u[k])<1e-6 for k in ('c','w0','wp','w1','w2','w3','d','k')) for u in S): S.append(s); print('SOL res %.1e sv %s'%(e,np.array2string(sv,precision=2)),' '.join('%s %.15g'%(k,v) for k,v in s.items()),flush=True)
    print('solutions',len(S))
