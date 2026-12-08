"""Left half whose stages 7, 8, ... have stage order 6 (F_6 supported on stages 2..6): after the seed and the evaluations at a
(explicit) and x (implicit), U(5) = <((t(t-a)(t-x))^2)'>, U(6) = t(t-a)(t-x) P_3, U(7) = t P_6. Then stages of order 7."""
from half import *
Mi=np.linalg.inv(M)
def halfn(a,x,ka10,br=(0,0),info=None):
    def pick(r,i,drop=None):
        r=r[abs(r.imag)<1e-9*(1+abs(r))].real
        if drop is not None: r=np.delete(r,np.argmin(abs(r-drop)))
        r=np.sort(r)
        if len(r)<=i: raise Bad
        return r[i]
    om=np.array([a*x,-(a+x),1.])                      # omega/t
    def vec(q): v=np.zeros(N); v[:len(q)]=q; return Mi@v
    U6=orth(np.array([vec(np.concatenate([np.zeros(k),om])) for k in range(4)]).T)
    w2=Po.polymul(np.concatenate([[0],om]),np.concatenate([[0],om]))      # omega^2
    Ju=vec(w2[1:]); I=np.eye(N)
    U6r=cut(U6,U6@(U6.T@Ju))
    d=lambda y: np.linalg.det(np.hstack([Jm@U6,T@U6r-y*U6r])[:7])
    x8=pick(pencil_roots(d,3),br[0],drop=0.)
    S=np.hstack([Jm@U6,T@U6-x8*U6])[:7]; v,s8=null1(S); nu8=np.append(v,[0,0])
    U7=cut(I[:,:7],nu8); U6=cut(U6,nu8)
    d=lambda y: np.linalg.det(U7.T@np.hstack([Jm@U6-ka10*U6,T@U6-y*U6]))
    x9=pick(pencil_roots(d,3),br[1])
    S=U7.T@np.hstack([Jm@U6-ka10*U6,T@U6-x9*U6]); v,_=null1(S); nu9=U7@v
    U7=cut(U7,nu9); U6=cut(U6,nu9)
    if info is not None: info.update(nodes=[a,x,x8,x9],s8=s8)
    return U6,U7
def residual_n(p,br):
    a=halfn(*p[:3],br=br[0]); b=half(*p[3:],br=br[1])
    R1=(b[0]@b[0].T)@D@(a[1]@a[1].T); R2=(a[0]@a[0].T)@D@(b[1]@b[1].T)
    return np.concatenate([R1[:6,:7].ravel(),R2[:6,:7].ravel()])
