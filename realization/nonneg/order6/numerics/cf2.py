# case (C), o=3, full LP: rows of r,s,p,q,l given nodes,g,beta_s=t,phi
import numpy as np, sys, time, itertools
from scipy.optimize import linprog, minimize
from cc import b3, AB
mb=np.array([1/((k+1)*(k+2)) for k in range(9)])
F,Rr,S,Pp,Q_,Ll=range(6)
def lpF(order,x,b,e,g,t,phi,full=False,dropX=False):
    """order: permutation string of stages after f, e.g. (Rr,S,Pp,Q_); l last"""
    p,q,l=x; n=np.array([e[0],e[1],e[2],p,q,l]); bb=np.array([0,0,0,b[0],b[1],b[2]])
    if min(abs(n[i]-n[j]) for i in range(5) for j in range(i))<1e-7: return 9
    if min(e)>2/3*min(x): return 4+min(e)
    V=np.array([n[:5]**k for k in range(1,5)]); be4=np.linalg.solve(V[:,[0,1,3,4]],mb[1:5]-V[:,2]*t)
    beta=np.array([be4[0],be4[1],t,be4[2],be4[3]]); viol=max(-beta.min(),beta.sum()-.5)
    if viol>0: return 2+viol
    L3=np.array([1/np.prod([e[i]-e[k] for k in range(3) if k!=i]) for i in range(3)])
    uf=e[0]**2*g/2-e[0]**3/3; u=uf*beta[0]/L3[0]*L3/beta[:3]; y=-1.5*u; sf=e[0]**2/(2*g)
    viol=max(abs(y[0])-sf*g*g/2, sf-e[0])
    if viol>0: return 1+viol
    seq=[F]+list(order)+[Ll]; pos={k:i for i,k in enumerate(seq)}
    U=[(a,k) for a in (Rr,S) for k in [-1]+[j for j in range(5) if pos[j]<pos[a]]]+[(a,k) for a in (Pp,Q_,Ll) for k in range(5) if pos[k]<pos[a]]
    nd=lambda k: g if k==-1 else n[k]
    wt=lambda a: beta[a] if a in (Rr,S) else bb[a]   # unknown = wt*a_ik
    Ae=[];bq=[];Au=[];bu=[]
    for i in (Rr,S,Pp,Q_,Ll):
        w=wt(i); ui=u[i] if i<3 else 0
        for d,rh in ((1,n[i]**2/2),(2,n[i]**3/3+ui)): Ae.append([nd(k)**d if a==i else 0 for a,k in U]); bq.append(w*rh)
        for q_ in (-1,-2): z=w*n[i]**(3+q_+1) ; Ae[q_]=[c/z for c in Ae[q_]]; bq[q_]/=z
        Au.append([1./(w*n[i]) if a==i else 0 for a,k in U]); bu.append(1.)
        if i<3: z=w*n[i]**3; Au.append([-g*g/2/z if (a==i and k==-1) else 0 for a,k in U]); bu.append(-abs(y[i])*w/z)
    for k in range(5): Ae.append([1. if (a>2 and kk==k) else 0 for a,kk in U]); bq.append(beta[k])
    Ae.append([n[a]*n[k]**3 if a>2 else 0 for a,k in U]); bq.append(1/24)
    if not dropX:
        A,B=AB(p,q,phi)
        for j in range(3): Ae.append([(n[a]-A-B*e[j]) if (a>2 and k==j) else 0 for a,k in U]); bq.append(0)
    ga=lambda a: 1. if a<3 else (beta[a]/bb[a] if a<5 else 0)   # beta_a a_ak = ga*unknown
    Ae.append([ga(a)*nd(k)**3 for a,k in U]); bq.append(sum(beta[i]*n[i]**4/4 for i in range(5))-beta[0]*sf*g**3)
    Ae.append([ga(a)*(-g**3/4 if k==-1 else (y[k] if k<3 else 0)) for a,k in U]); bq.append(beta[0]*sf*g**3/4)
    z=beta[0]*sf*g**3/4; Ae[-1]=[c/z for c in Ae[-1]]; bq[-1]/=z; z=.01; Ae[-2]=[c/z for c in Ae[-2]]; bq[-2]/=z
    Ae=np.array(Ae);bq=np.array(bq);Au=np.array(Au);bu=np.array(bu);m=len(bq)
    G=np.block([[Ae,-np.ones((m,1))],[-Ae,-np.ones((m,1))],[Au,-np.ones((len(bu),1))]])
    R=linprog(np.r_[np.zeros(len(U)),1],A_ub=G,b_ub=np.r_[bq,-bq,bu],method='highs')
    if R.fun is None: return 9
    return (R,beta,u,y,U) if full else R.fun
orders=[o for o in itertools.permutations((Rr,S,Pp,Q_)) if o.index(Rr)<o.index(S) and o.index(Pp)<o.index(Q_)]
