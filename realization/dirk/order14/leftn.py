"""Left halves of the nonlinear type with tL in U(7) (L = derivative of the Legendre polynomial of degree 7).
In the basis phi_i, tL is phi_6 up to a factor (orthogonal to (1-t)P_5). Step 1: g1(a,x;br8) = nu8(phi_6) = 0. Step 2: ka10, x10."""
from halfn import *
from scipy.optimize import brentq
def pre(a,x,b8):
    om=np.array([a*x,-(a+x),1.])
    def vec(q): v=np.zeros(N); v[:len(q)]=q; return Mi@v
    U6=orth(np.array([vec(np.concatenate([np.zeros(k),om])) for k in range(4)]).T)
    Ju=vec(Po.polymul(np.concatenate([[0],om]),np.concatenate([[0],om]))[1:]); U6r=cut(U6,U6@(U6.T@Ju))
    d=lambda y: np.linalg.det(np.hstack([Jm@U6,T@U6r-y*U6r])[:7])
    r=pencil_roots(d,3); r=np.delete(r,np.argmin(abs(r)))
    if abs(r[0].imag)>1e-9: raise Bad
    x8=np.sort(r.real)[b8]; S=np.hstack([Jm@U6,T@U6-x8*U6])[:7]; v,s8=null1(S)
    v=v*np.sign(v[0]) ; nu8=np.append(v,[0,0]); return U6,nu8,x8
def g1(a,x,b8): return pre(a,x,b8)[1][6]
def last(a,x,b8):
    """all real (ka10,x10) with nu10 in U(7)* vanishing on (J-ka)U6+(t-x)U6 and on phi_6"""
    U6,nu8,x8=pre(a,x,b8); I=np.eye(N); U7=cut(I[:,:7],nu8); U6=cut(U6,nu8)          # 6, 3
    e6=I[:,6]; W=cut(U7,U7@(U7.T@e6))                                                 # U7 modulo phi_6, dimension 5
    Q=np.linalg.qr(np.hstack([e6[:,None],U7]))[0][:,1:6]                              # complement of phi_6 in U7
    # need rank of Q^T[(J-ka)U6,(t-x)U6] (5x6) <= 4
    def Mx(ka,y): return Q.T@np.hstack([Jm@U6-ka*U6,T@U6-y*U6])
    return U6,U7,Q,Mx,x8
if __name__=='__main__':
    rs=np.concatenate([np.linspace(.9285,.995,12),np.linspace(1.01,1.705,30)])
    for b8 in (0,1):
        for r in rs:
            as_=np.linspace(.03,1.6,600); vals=[]
            for a in as_:
                try: vals.append(g1(a,a*r,b8))
                except Bad: vals.append(np.nan)
            vals=np.array(vals); z=[]
            for i in range(len(as_)-1):
                if vals[i]*vals[i+1]<0 and abs(vals[i]-vals[i+1])<.2:
                    try: z.append(brentq(lambda a:g1(a,a*r,b8),as_[i],as_[i+1],xtol=1e-14))
                    except Bad: pass
            print('b8',b8,'x/a %.4f'%r,'real fraction %.2f'%np.mean(~np.isnan(vals)),'a:',[(round(a,4),round(pre(a,a*r,b8)[2],4)) for a in z])
