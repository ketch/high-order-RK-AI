# case (C), o>3: f=stage 3 uses only stage 2; S1={2,o} at node g, z_o=rho. LP given nodes,g,beta_s,phi,rho
import numpy as np, sys, time, itertools
from scipy.optimize import linprog, minimize
from cc import b3, AB
mb=np.array([1/((k+1)*(k+2)) for k in range(9)])
F,Rr,S,Pp,Q_,Ll,O=range(7)
def lpG(order,x,b,e,g,t,phi,rho,full=False):
    p,q,l=x; n=np.array([e[0],e[1],e[2],p,q,l]); bb=np.array([0,0,0,b[0],b[1],b[2]])
    if min(abs(n[i]-n[j]) for i in range(5) for j in range(i))<1e-7: return 9
    if min(e)>2/3*min(x): return 4+min(e)
    if e[0]>2*g: return 3+e[0]-2*g
    V=np.array([n[:5]**k for k in range(1,5)]); be4=np.linalg.solve(V[:,[0,1,3,4]],mb[1:5]-V[:,2]*t)
    beta=np.array([be4[0],be4[1],t,be4[2],be4[3]]); viol=max(-beta.min(),beta.sum()-.5)
    if viol>0: return 2+viol
    L3=np.array([1/np.prod([e[i]-e[k] for k in range(3) if k!=i]) for i in range(3)])
    uf=e[0]**2*g/2-e[0]**3/3; yf=-e[0]**2*g/4; th=uf/yf; y=yf*beta[0]/L3[0]*L3/beta[:3]; u=th*y; sf=e[0]**2/(2*g)
    seq=[F]+list(order)+[Ll]; pos={k:i for i,k in enumerate(seq)}
    # columns: -2 = stage 2, -1 = stage o
    U=[(a,k) for a in (Rr,S) for k in [-2]+([-1] if pos[O]<pos[a] else [])+[j for j in range(5) if pos[j]<pos[a]]]
    U+=[(a,k) for a in (Pp,Q_,Ll) for k in range(5) if pos[k]<pos[a]]+[(O,k) for k in [-2]+[j for j in range(5) if pos[j]<pos[O]]]
    nd=lambda k: g if k<0 else n[k]
    yy=lambda k: -g*g/2 if k==-2 else (rho if k==-1 else (y[k] if k<3 else 0))   # z on S1 columns => y contribution
    wt=lambda a: beta[a] if a in (Rr,S) else bb[a]
    ga=lambda a: 0. if a in(O,Ll) else (1. if a<3 else beta[a]/bb[a])
    Ae=[];bq=[];Au=[];bu=[]
    for i in (Rr,S,Pp,Q_,Ll):
        w=wt(i); ui=u[i] if i<3 else 0
        for d,rh in ((1,n[i]**2/2),(2,n[i]**3/3+ui)): Ae.append([nd(k)**d if a==i else 0 for a,k in U]); bq.append(w*rh)
        for q_ in (-1,-2): zz=w*n[i]**(3+q_+1); Ae[q_]=[c/zz for c in Ae[q_]]; bq[q_]/=zz
        Au.append([1./(w*n[i]) if a==i else 0 for a,k in U]); bu.append(1.)
        if i<3: Ae.append([yy(k) if (a==i and k<0) else 0 for a,k in U]); bq.append(y[i]/n[i]**3); Ae[-1]=[c/(w*n[i]**3) for c in Ae[-1]]
    for k in range(5): Ae.append([1. if (a in(3,4,5) and kk==k) else 0 for a,kk in U]); bq.append(beta[k])
    Ae.append([n[a]*n[k]**3 if a in(3,4,5) else 0 for a,k in U]); bq.append(1/24)
    A,B=AB(p,q,phi)
    for j in range(3): Ae.append([(n[a]-A-B*e[j]) if (a in(3,4,5) and k==j) else 0 for a,k in U]); bq.append(0)
    Ae.append([ga(a)*nd(k)**3 for a,k in U]); bq.append(sum(beta[i]*n[i]**4/4 for i in range(5))-beta[0]*sf*g**3)
    go=np.array([ga(a) if (a!=O and k==-1) else 0. for a,k in U]); g2=np.array([ga(a) if (a!=O and k==-2) else 0. for a,k in U]); g20=beta[0]*sf
    Ae.append(list(g2*g*g/2-go*rho)); bq.append(-g20*g*g/2)
    isO=lambda f:np.array([f(k) if a==O else 0. for a,k in U])     # unknown for row o = gamma_o a_ok
    Ae.append(list(isO(nd)-go*(rho+g*g/2))); bq.append(0)          # z_o=rho
    Au.append(list(isO(lambda k:1.)-go*g)); bu.append(0)
    Yo=isO(lambda k: -g*g/2 if k==-2 else 0.); Gy=np.array([ga(a)*(yy(k) if k>=0 else 0) if a!=O else 0. for a,k in U])
    Ae.append(list(Yo+Gy)); bq.append(0)                           # sum gamma y=0
    Uo=isO(lambda k:nd(k)**2)-go*g**3/3; Ae.append(list(Uo-g2*g**3/3+th*Gy)); bq.append(g20*g**3/3)
    G0=g20
    for k_,zz in ((-1,G0*g**3/4),(-2,G0*g**3/4),(-3,G0*g*g/2),(-4,G0*g*g/2),(-5,.01)): Ae[k_]=[c/zz for c in Ae[k_]]; bq[k_]/=zz
    Au[-1]=[c/(G0*g) for c in Au[-1]]
    Ae=np.array(Ae);bq=np.array(bq);Au=np.array(Au);bu=np.array(bu);m=len(bq)
    G=np.block([[Ae,-np.ones((m,1))],[-Ae,-np.ones((m,1))],[Au,-np.ones((len(bu),1))]])
    R=linprog(np.r_[np.zeros(len(U)),1],A_ub=G,b_ub=np.r_[bq,-bq,bu],method='highs')
    if R.fun is None: return 9
    return (R,beta,u,y,U) if full else R.fun
orders=[o for o in itertools.permutations((Rr,S,Pp,Q_,O)) if o.index(Rr)<o.index(S) and o.index(Pp)<o.index(Q_) and o.index(O)<o.index(S)]
