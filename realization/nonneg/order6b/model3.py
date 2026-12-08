"""Patterns IIIa, IIIb: the linear program of Section 3 of NOTES.md, floating point (the certificates are verified by verify.cpp, not here).
Parameters p = (w, m, n, t):  x3 = 1/w, eps = 2x1/3, mu = x2(2+m)/3, nu = x2(1+n/2), g = eps(1+5t/4);  w in [0.52,1.1271], m, n, t in [0,1].
Dual multipliers L (14): a0 a1 a2 | d0 d1 d2 | kappa | mu0 mu1 | nu0 nu1 | eta | sigma | zeta (zeta >= 0)."""
import numpy as np
CASES={'a':(('f','x1','mu'),('f','x1','mu','x2','nu'),('S','f','x1','mu','x2')),
       'b2':(('f','x1','mu','nu'),('f','x1','mu','nu','x2'),('S','f','x1','mu')),
       'b3':(('f','x1','mu','nu','x3'),('f','x1','mu','nu'),('S','f','x1','mu'))}   # nodes used by the rows x2, x3, nu; the row mu uses S, f, x1
ND=14; POS=(13,); NM=('a0','a1','a2','d0','d1','d2','kap','m0','m1','n0','n1','eta','sig','zet'); WT=np.array([5,1,1,.5])
def matrix(case,p):
    """p: array (...,4). Returns (M, rhs): M (...,columns,14), rhs (...,14). Infeasible if M L >= 0, zeta >= 0, rhs.L < 0"""
    w,m,n,t=np.moveaxis(np.asarray(p),-1,0); D=3*w*w-12*w+10; S=(4*w*w-15*w+12)/D; P=(6*w*w-20*w+15)/(5*D); q=np.sqrt(S*S-4*P)
    x1,x2,x3=(S-q)/2,(S+q)/2,1/w; return from_nodes(case,x1,x2,x3,x2*(2+m)/3,x2*(1+n/2),2*x1/3*(1+5*t/4))
def from_nodes(case,x1,x2,x3,mu,nu,g):
    """the same for given nodes; also valid for methods with coefficients of both signs (controls.py)"""
    w=x1; e=2*x1/3; th=2-4*e/(3*g)
    J=lambda a,b:.25-(a+b)/3+a*b/2
    b1=J(x2,x3)/(x1*(x2-x1)*(x3-x1)); b2=-J(x1,x3)/(x2*(x2-x1)*(x3-x2)); b3=J(x1,x2)/(x3*(x3-x1)*(x3-x2))
    v1=-x1**4/36; v2=-b1*v1*(x3-x1)/(x3-x2)/b2; v3=b1*v1*(x2-x1)/(x3-x2)/b3
    C=dict(f=e,x1=x1,mu=mu,nu=nu,x2=x2,x3=x3,S=g); z=0*w; o=z+1
    def vec(**k): 
        nm=('a0','a1','a2','d0','d1','d2','kap','m0','m1','n0','n1','eta','sig','zet'); return np.stack([k.get(i,z)+z for i in nm],-1)
    psi=dict(mu=vec(m0=-mu/2,m1=-mu**2/3,sig=-mu**3/4),nu=vec(n0=-nu/2,n1=-nu**2/3,sig=-nu**3/4),f=vec(eta=-e*g/4,sig=e/2*(g*g-e*e/2)),x1=vec(sig=v1/x1),x2=vec(sig=v2/x2),x3=vec(sig=v3/x3))
    R2,R3,Rn=CASES[case]; M=[]
    for k in R2: M.append(vec(a0=o,a1=C[k],a2=C[k]**2,kap=C[k]**3)+psi[k])
    for k in R3: M.append(vec(d0=o,d1=C[k],d2=C[k]**2,kap=C[k]**3)+psi[k])
    for k in ('S','f','x1'): M.append(vec(m0=o,m1=C[k],sig=C[k]**2))
    for k in Rn: M.append(vec(n0=o,n1=C[k],sig=C[k]**2,zet=(-g/2 if k=='S' else z)))
    M.append(vec(m1=th*(nu-e),n1=-th*(mu-e),eta=nu-mu,zet=mu-e))
    T1=b1*x1**2/2
    rhs=vec(a0=b2*x2**2/2,a1=b2*x2**3/3,a2=b2*(v2+x2**4/4),d0=b3*x3**2/2,d1=b3*x3**3/3,d2=b3*(v3+x3**4/4),kap=1/30-T1*e**3)-psi['f']*T1[...,None]
    return np.stack(M,-2),rhs
LO=np.array([.52,0,0,0]); HI=np.array([1.1271,1,1,1])
def outside(case,lo,hi): return case!='a' and lo[2]>hi[1]      # IIIb: nu <= 3mu/2, that is n <= m
