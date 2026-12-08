"""The linear program of patterns III for any number of stages in U_0 (control). Order of stages: 2, f, p, o, mu, q, nu, ..., as in IIIa and in the known method with 10 stages.
On U_0, u = Ac^2-c^3/3 and v = Ac^3-c^4/4 are given numbers. For |U_0| = 3 (u = 0) this is the program of IIIa.
Module interface as model3.py, for a slice of 4 parameters (mu, nu, g, tau) through the method s10_p6_certified.txt; tau moves v on U_0 along the solutions of bv = bCv = 0, v_p fixed."""
import numpy as np, os
def general(e,mu,nu,g,x,b,u,v,avail,avnu):
    """x,b,u,v: lists for U_0 in the order of stages (p first); avail[i]: names used by x[i], i >= 1; avnu: names used by nu. Names: S f mu nu 0 1 2 ...  Arrays allowed."""
    z=0*(e+mu+nu+g+v[-1]); n=len(x)-1; names=[(i,k) for i in range(1,n+1) for k in range(3)]+['kap','m0','m1','n0','n1','eta','sig','zet']
    vec=lambda d: np.stack([d.get(k,0.)+z for k in names],-1); C={'S':g,'f':e,'mu':mu,'nu':nu,**{str(i):x[i] for i in range(n+1)}}
    # contributions of beta_k c_k = B_k
    uu={'f':e*e*g/2-e**3/3,**{str(i):u[i] for i in range(n+1)}}; vv={'f':e*e*g*g/2-e**4/4,**{str(i):v[i] for i in range(n+1)}}
    psi={'mu':vec(dict(m0=-mu/2,m1=-mu**2/3,sig=-mu**3/4)),'nu':vec(dict(n0=-nu/2,n1=-nu**2/3,sig=-nu**3/4))}
    for k in uu: # beta_mu u_mu = (s1 - nu s0)/(nu-mu), beta_nu u_nu = (mu s0 - s1)/(nu-mu), s_j = sum of beta u c^j over f and U_0
        d=dict(sig=vv[k]/C[k],m1=uu[k]/C[k]*(nu-C[k])/(nu-mu),n1=uu[k]/C[k]*(C[k]-mu)/(nu-mu))
        if k=='f': d['eta']=-e*g/4
        psi[k]=vec(d)
    M=[]; 
    for i in range(1,n+1):
        for k in avail[i]: M.append(vec({(i,0):1.,(i,1):C[k],(i,2):C[k]**2,'kap':C[k]**3})+psi[k])
    for k in ('S','f','0'): M.append(vec(dict(m0=1.,m1=C[k],sig=C[k]**2)))
    for k in avnu: M.append(vec(dict(n0=1.,n1=C[k],sig=C[k]**2,zet=-g/2 if k=='S' else 0.)))
    M.append(vec(dict(eta=nu-mu,zet=mu-e)))
    T1=b[0]*x[0]**2/2; r={'kap':1/30-T1*e**3}
    for i in range(1,n+1): r[i,0]=b[i]*x[i]**2/2; r[i,1]=b[i]*(x[i]**3/3+u[i]); r[i,2]=b[i]*(x[i]**4/4+v[i])
    return np.stack(M,-2),vec(r)-psi['f']*T1
A=np.zeros((10,10)); b_=np.zeros(10)
for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../construct/methods/s10_p6_certified.txt')):
    t=l.split()
    if t and t[0]=='a': A[int(t[1])-1,int(t[2])-1]=float(t[3])
    if t and t[0]=='b': b_[int(t[1])-1]=float(t[2])
c=A.sum(1); u_=A@c**2-c**3/3; v_=A@c**3-c**4/4; U0=[3,6,8,9]; F,MU,NU=2,5,7; x=c[U0]; b=b_[U0]
AV={1:('f','0','mu'),2:('f','0','mu','1','nu'),3:('f','0','mu','1','nu','2')}; AVN=('S','f','0','mu','1'); IX={'f':F,'mu':MU,'nu':NU,'0':3,'1':6,'2':8,'3':9}
dv=np.r_[0,np.linalg.svd(np.array([b[1:],b[1:]*x[1:]]))[2][-1]]; dv=dv/abs(dv).max()*abs(v_[U0]).max()      # b dv = b C dv = 0
be=b_@A; z_=A@c-c*c/2
def primal():
    v=[b_[U0[i]]*A[U0[i],IX[k]]*c[IX[k]] for i in (1,2,3) for k in AV[i]]
    for i,R in ((MU,('S','f','0')),(NU,AVN)): v+=[be[i]*((A[i,1]+A[i,4])*c[1] if k=='S' else A[i,IX[k]]*c[IX[k]]) for k in R]
    return np.array(v+[-be[F]*(A[F]@z_)/(c[NU]-c[MU])])
PT=np.array([c[MU],c[NU],c[1],0.])
def matrix(case,p): mu,nu,g,t=np.moveaxis(np.asarray(p,float),-1,0); return general(c[F],mu,nu,g,list(x),list(b),list(u_[U0]),[v_[U0][i]+t*dv[i] for i in range(4)],AV,AVN)
NM=tuple('%d%d'%(i,k) for i in (1,2,3) for k in range(3))+('kap','m0','m1','n0','n1','eta','sig','zet'); POS=(16,); WT=np.ones(4); LO=PT-np.array([.1,.07,.1,1]); HI=PT+np.array([.12,.2,.1,1.1])
def outside(case,lo,hi): return False
