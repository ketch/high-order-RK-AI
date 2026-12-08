"""Polynomial-space equations of a pair (first part with marks, reversed second part with a chain); real solutions by least squares.
python3 polysolve.py p nstarts seed"""
import numpy as np, sys, json
from scipy.optimize import least_squares
# forward: (K, seed order q, orders of the free stages, number of marks); reversed: (e, q, orders)
# (seed order, orders, marks with I_x available before the front is complete, further stages of order K+1 that are not marks)
FW={5:(6,[5],1,1),6:(6,[5,6,6],3,0),7:(8,[6,7,7],2,1),8:(10,[7,8,8],3,0),9:(10,[7,8,8,9,9,9],3,1)}
E1MARK={5:1,6:0,7:1,8:1,9:1}                       # the evaluation at 1 has order q, a mark needs order K+1
RV={4:(4,[4]),5:(4,[4,5,5]),6:(6,[5,6,6]),7:(6,[5,6,6,7,7,7]),8:(8,[6,7,7,8,8,8]),9:(10,[7,8,8,9,9,9])}
G=np.random.default_rng(12345).normal(size=(40,6,16))
def Jp(u): return np.concatenate([[0],u/np.arange(1,len(u)+1)])
def tx(u,x): return np.concatenate([[0],u])-x*np.concatenate([u,[0]])
def norm(u): return u/np.linalg.norm(u)
def null(M,n):
    if len(M)==0: return np.eye(n)
    U,s,V=np.linalg.svd(np.array(M)); return V[len(M):]
def seedU(q,jmax):
    U={}
    for j in range(jmax+1):
        f=[[1.0]+[0.0]*j]
        if j<=q: f.append([1.0]*(j+1))
        for i in range(q-j): f.append([1/(k+i+1) for k in range(j+1)])
        U[j]=list(null(f[:j+1],j+1)) if len(f)<j+1 else []
    return U
def cut(L,nu):
    if not L: return []
    v=np.array([nu[:len(u)]@u for u in L]); p=int(np.argmax(abs(v)))
    return [norm(u-v[k]/v[p]*L[p]) for k,u in enumerate(L) if k!=p]
class Par:
    def __init__(s,v): s.v=v; s.i=0
    def __call__(s): s.i+=1; return s.v[s.i-1]
def stage(U,H,x,g):
    """free stage of order H, node x; functional = projection of g onto the annihilator of S"""
    S=[Jp(u) for u in U[H-1]]+[tx(u,x) for u in U[H-1]]; nu=g[:H+1].copy()
    if S: Q,_=np.linalg.qr(np.array(S).T); nu-=Q@(Q.T@nu)
    nu=norm(nu)
    for j in U:
        if j<=H: U[j]=cut(U[j],nu)
    return nu
def run(U,orders,par,tag,out=None):
    for k,H in enumerate(orders):
        m=len(U[H])-2*len(U[H-1]); assert m>=1
        x=par() if U[H-1] else 0.37+0.1*k; th=[par() for _ in range(m-1)] if U[H-1] or True else []
        g=G[tag+k]; nu=stage(U,H,x,g[0]+sum((t*g[i+1] for i,t in enumerate(th)),np.zeros(16)))
        if out is not None: out.append((H,x,nu))
def nfree(q,orders,jmax):
    U=seedU(q,jmax); n=0
    for H in orders:
        n+=(1 if U[H-1] else 0)+len(U[H])-2*len(U[H-1])-1
        for j in U:
            if j<=H and U[j]: U[j]=U[j][1:]
    return n,[len(U[j]) for j in sorted(U)]
def polymul(a,b): return np.convolve(a,b)
def residual(v,K,e,detail=False):
    par=Par(v); r=[]; q,ords,nm,ex=FW[K]; U=seedU(q,K+1); fo=[]; run(U,ords,par,0,fo); marks=[]
    for i in range(nm):
        x=par(); marks.append(x)
        den=np.array([0,0,1.0])                          # I_x u is divided by its known double zeros (0, 1 if a mark, earlier marks)
        for y in ([1.0] if E1MARK[K] else [])+marks[:-1]: den=polymul(den,np.array([y*y,-2*y,1.0]))
        for u in U[K]:
            Q,R=np.polydiv(Jp(u)[::-1],den[::-1]); Q=np.atleast_1d(Q); r.append(np.polyval(Q,x)/np.linalg.norm(Q)/max(1,abs(x))**(len(Q)-1))
        nu=np.array([x**d for d in range(K+2)])
        for j in U: U[j]=cut(U[j],nu)
    assert len(U[K])==ex
    a=par(); d=par(); mk=[0.0]+([a] if E1MARK[K] else [])+[a*x for x in marks]; I=K+2-len(mk)
    pi=np.array([1.0])
    for x in mk: pi=polymul(pi,np.array([1-x,-d]))       # pi(1-d tau), coefficients in tau, increasing
    pi=norm(pi); N=40; nd,wt=np.polynomial.legendre.leggauss(24); L=1/d; nd=L*(nd+1)/2; wt=wt*L/2; W=wt*np.polyval(pi[::-1],nd)
    psi=lambda f: (W*np.polyval(f[::-1],nd)).sum()
    q,ords=RV[e]; V=seedU(q,e+1); ro=[]; run(V,ords,par,20,ro); xs=[par() for _ in range(I)]; w=len(V[e])
    ps=[np.array([1.0])]
    for x in xs[::-1]: ps.insert(0,norm(polymul(ps[0],np.array([-x,1.0]))))
    M=lambda p: np.array([psi(polymul(p,np.eye(e+2)[k][:k+1])) for k in range(e+2)])
    MP=[M(p) for p in ps]; MP=[m/np.linalg.norm(m) for m in MP]; L=V[e]
    for u in L: r.append(MP[0][:e+1]@u)
    for i in range(1,I+1):
        for u in L: r.append(MP[i]@Jp(u))
        L=cut(L,MP[i])
    if detail: return dict(K=K,e=e,marks=marks,a=a,d=d,forward=[(H,x) for H,x,_ in fo],reverse=[(H,x) for H,x,_ in ro],chain=xs,mk=mk,left=len(L))
    return np.array(r)
def nvar(K,e):
    q,o,nm,ex=FW[K]; n1,u1=nfree(q,o,K+1); q2,o2=RV[e]; n2,u2=nfree(q2,o2,e+1); I=K+2-(1+E1MARK[K]+nm); return n1,nm,2,n2,I,u1,u2
S0={4:5,6:8,8:12,10:16}
def count(K,e): q,o,nm,ex=FW[K]; q2,o2=RV[e]; I=K+2-(1+E1MARK[K]+nm); return S0[q]+len(o)+nm+ex+S0[q2]+len(o2)+I
PLAN={12:(5,4),13:(5,5),14:(6,5),15:(6,6),16:(7,6),17:(7,7),18:(8,7),19:(8,8),20:(9,8),21:(9,9)}
if __name__=='__main__':
    p=int(sys.argv[1]); K,e=PLAN[p]; n1,nm,_,n2,I,u1,u2=nvar(K,e); n=n1+nm+2+n2+I
    rng=np.random.default_rng(int(sys.argv[3]))
    print("p",p,"stages",count(K,e),"K",K,"e",e,"unknowns",(n1,nm,2,n2,I),n,"dims",u1,u2)
    ok=0
    for t in range(int(sys.argv[2])):
        v=np.concatenate([rng.uniform(-.2,1.5,n1),np.sort(rng.uniform(0.1,2,nm)),[rng.uniform(.3,.8),rng.uniform(.3,.8)],rng.uniform(-.2,1.5,n2),rng.uniform(0,1.5,I)])
        try: s=least_squares(residual,v,args=(K,e),method='trf',x_scale=1.0,max_nfev=150,xtol=1e-15,ftol=1e-15,gtol=1e-15)
        except (np.linalg.LinAlgError,AssertionError,ValueError) as x: print("error",x); continue
        if t==0: print("equations",len(s.fun))
        J=np.linalg.svd(s.jac,compute_uv=False)
        if np.sqrt(2*s.cost)<1e-10:
            ok+=1; D=residual(s.x,K,e,True); print("start",t,"res %.1e"%np.sqrt(2*s.cost),"sv %.1e %.1e"%(J[0],J[min(len(J),len(s.fun))-1]),json.dumps({k:(np.round(x,4).tolist() if k not in('K','e','left') else x) for k,x in D.items()}))
            with open('tmp/sol_p%d.jsonl'%p,'a') as f: f.write(json.dumps(dict(p=p,v=s.x.tolist()))+'\n')
        elif t<8: print("start",t,"res %.1e"%np.sqrt(2*s.cost))
    print("solutions",ok)
