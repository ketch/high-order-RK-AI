"""Left half of branch W in closed form: parameters a = c_5, x = c_7, y = c_8, ka10; branches for c_9 (2 roots), c_10 (3 roots)."""
from half import *
def ev(y,n=N): return np.array([y**(i+1) for i in range(N)])@M*(np.arange(N)<n)
def pickr(r,i,drop=None):
    r=r[abs(r.imag)<1e-9*(1+abs(r))].real
    if drop is not None: r=np.delete(r,np.argmin(abs(r-drop)))
    r=np.sort(r)
    if len(r)<=i: raise Bad
    return r[i]
def leftW(a,x,y,ka10,br=(0,0),info=None):
    I=np.eye(N); k6=x*(x-a)/(3*(2*x-a)); c6=x-k6
    s=ev(a,5); U5=cut(I[:,:5],s); U4=cut(cut(I[:,:4],ev(a,4)),(ev(a,5)@Jm)*(np.arange(N)<4))
    S=U5.T@np.hstack([Jm@U4-k6*U4,T@U4-c6*U4]); v,sv=null1(S); n6=U5@v; e1=sv[-1]/sv[0] if len(sv)==U5.shape[1] else 0.
    U5=cut(U5,n6)                                                 # 3 (t P_4)
    X=np.array([ev(a)@Jm@U5,ev(x)@Jm@U5]); t7=X[1]@X[0]/(X[0]@X[0]); e2=np.linalg.norm(X[1]-t7*X[0])/np.linalg.norm(X[1])
    n7=ev(x,6)-t7*ev(a,6); U6=cut(I[:,:6],n7); U5=cut(U5,n7)       # 5, 2
    # (delta_y - t8 delta_a)(J - k8) = 0 on U5
    s8=np.linalg.solve(np.array([ev(a)@Jm@U5,ev(y)@U5]).T,ev(y)@Jm@U5); t8,k8=s8
    n8=ev(y,6)-t8*ev(a,6); U6=cut(U6,n8); U5=cut(U5,n8)           # 4, 1
    u=U5[:,0]; Ju=Jm@u; c=U6.T@Ju; U6r=cut(U6,U6@c)
    d=lambda z: np.linalg.det(np.hstack([Jm@U6,T@U6r-z*U6r])[:7])
    c9=pickr(pencil_roots(d,3),br[0],drop=0.)
    S=np.hstack([Jm@U6,T@U6-c9*U6])[:7]; v,sv9=null1(S); n9=np.append(v,[0,0]); U7=cut(I[:,:7],n9); U6=cut(U6,n9)
    d=lambda z: np.linalg.det(U7.T@np.hstack([Jm@U6-ka10*U6,T@U6-z*U6]))
    c10=pickr(pencil_roots(d,3),br[1]); S=U7.T@np.hstack([Jm@U6-ka10*U6,T@U6-c10*U6]); v,_=null1(S); n10=U7@v
    U7=cut(U7,n10); U6=cut(U6,n10)
    if info is not None: info.update(nodes=[a,c6,x,y,c9,c10],ka=[0,k6,0,k8,0,ka10],t=[t7,t8],nu=[s,n6,n7,n8,n9,n10],chk=(e1,e2,sv9))
    return U6,U7
def resW(q,br):
    a=leftW(*q[:4],br=br[0]); b=half(*q[4:],br=br[1])
    R1=(b[0]@b[0].T)@D@(a[1]@a[1].T); R2=(a[0]@a[0].T)@D@(b[1]@b[1].T)
    return np.concatenate([R1[:6,:7].ravel(),R2[:6,:7].ravel()])
def sep(i1,i2):
    v=[0.]+list(i1['nodes']); w=[0.]+list(i2['nodes']); g=lambda v:min(abs(v[i]-v[j]) for i in range(len(v)) for j in range(i))
    return g(v),g(w),min(abs(a-1+b) for a in v for b in w)
