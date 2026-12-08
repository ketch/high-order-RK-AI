"""Floating-point model: necessary linear conditions for the rows of W except f and the first stage p of U_0, for given nodes. Written for any number of stages in U_0.
Used to find dual vectors (own_search.py) and for controls; the verdict comes from tmverify.cpp, which evaluates the same conditions with its own code.
Unknowns >= 0:  X_ik = b_i a_ik c_k (i in U_0), Z_ik = beta_i a_ik c_k (i in R, not f); the stages 2 and o are merged (S, node g).
Rows: for i in U_0 (not p): moments 0,1,2 | sum B c^3 = 1/30 | moment 0 of the rows of R | beta u = 0 | beta (C-r) u = 0 | beta v = 0 | inequality from y_nu (written as <= 0)."""
import numpy as np
ORD={'a':'f p S mu x2 nu x3','b2':'f p S mu nu x2 x3','b3':'f p S mu nu x3 x2'}       # stages in order; S stands for o (2 comes first, used by f)
def build(order,U0,c,b,u,v,ref):
    """order: names; c, b, u, v: dicts of arrays (b,u,v on U_0).  p = first of U_0 uses only f.  Returns (columns, rhs, names); no solution if col.L >= 0, rhs.L < 0, L[-1] >= 0"""
    W=[s for s in order if s!='S']; e,mu,nu,g=c['f'],c['mu'],c['nu'],c['S']; one=np.ones_like(e); p=U0[0]
    rows=[(i,k) for i in order if i in U0[1:] for k in range(3)]+['kap','mu','nu','bu','bCu','bv','ineq']; ix={r:j for j,r in enumerate(rows)}; n=len(rows)
    def vec(d): 
        a=np.zeros(e.shape+(n,)); 
        for k,x in d.items(): a[...,ix[k]]=x
        return a
    def psi(k):           # contribution of B_k = beta_k c_k outside of its own row
        if k=='f': uf=e*g/2-e*e/3; return vec({'bu':uf,'bCu':(e-ref)*uf,'bv':e/2*(g*g-e*e/2),'ineq':(mu-e)*e/4})
        x=c[k]
        if k in('mu','nu'): return vec({k:-x/2,'bu':-x*x/3,'bCu':-(x-ref)*x*x/3,'bv':-x**3/4})
        return vec({'bu':u[k]/x,'bCu':(x-ref)*u[k]/x,'bv':v[k]/x})
    cols=[];names=[]
    for i in ('mu','nu'):
        for k in order[:order.index(i)]:
            x=c[k]; d={i:one,'bu':x,'bCu':(c[i]-ref)*x,'bv':x*x}
            if i=='nu' and k=='S': d['ineq']=-(nu-mu)/2
            cols.append(vec(d)); names.append((i,k))
    for i in order:
        if i in U0[1:]:
            for k in order[:order.index(i)]:
                if k!='S': x=c[k]; cols.append(vec({(i,0):one,(i,1):x,(i,2):x*x,'kap':x**3})+psi(k)); names.append((i,k))
    T=b[p]*c[p]**2/2; d={'kap':1/30-T*e**3}
    for i in U0[1:]: x=c[i]; d[i,0]=b[i]*x*x/2; d[i,1]=b[i]*(x**3/3+u[i]); d[i,2]=b[i]*(x**4/4+v[i])
    return np.stack(cols,-2),vec(d)-T[...,None]*psi('f'),names
J=lambda a,b:.25-(a+b)/3+a*b/2
def three(case,x1,x2,x3,mu,nu,g):
    b1=J(x2,x3)/(x1*(x2-x1)*(x3-x1)); b2=J(x1,x3)/(x2*(x2-x1)*(x2-x3)); b3=J(x1,x2)/(x3*(x3-x1)*(x3-x2)); v1=-x1**4/36; r=b1*v1*(x1-x2)*(x1-x3); z=0*x1
    v={'p':v1,'x2':r/((x2-x1)*(x2-x3))/b2,'x3':r/((x3-x1)*(x3-x2))/b3}
    A,h,nm=build(ORD[case].split(),['p','x2','x3'],dict(f=2*x1/3,p=x1,x2=x2,x3=x3,mu=mu,nu=nu,S=g),dict(p=b1,x2=b2,x3=b3),dict(p=z,x2=z,x3=z),v,x2)
    if case=='b3': P=[3,4,5,0,1,2]+list(range(6,13)); A=A[...,P]; h=h[...,P]                  # rows of x2 first, as in tmverify.cpp
    return A,h,nm
def nodes(q):
    w,m,n,t=np.moveaxis(np.asarray(q,float),-1,0); D=3*w*w-12*w+10; S=(4*w*w-15*w+12)/D; P=(6*w*w-20*w+15)/(5*D); d=np.sqrt(S*S-4*P); x1,x2=(S-d)/2,(S+d)/2
    return x1,x2,1/w,x2*(2+m)/3,x2*(1+n/2),2*x1/3*(1+5*t/4)
def matrix(case,q): return three(case,*nodes(q))[:2]
