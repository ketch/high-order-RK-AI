"""Patterns IIa, IIb, IIc: linear program for the rows of U_0 only, floating point (the certificates are verified by verify.cpp, not here).
Parameters p = (w, r, m, n):  x3 = 1/w, eps = r x1, mu = m eps, nu = x2(1+n/2);  w in [0.52,1.1271], r in [0,2/3], m in [2,2.676], n in [0,1].
Dual multipliers (9): for each row x_i two (total, mean), then bAc^3 = 1/20, bCAc^3 = 1/24, bAc^4 = 1/30."""
import numpy as np, itertools
NM=('p0','p1','q0','q1','l0','l1','s0','s1','kap'); ND=9; POS=()
ORDERS=[('f','mu')+o for o in itertools.permutations(('nu','x1','x2','x3')) if o.index('nu')<o.index('x3')]   # x3 uses nu (Lemma 6 (i))
CASES={'II%d'%i:o for i,o in enumerate(ORDERS)}
def nodes(p):
    w,r,m,n=np.moveaxis(np.asarray(p),-1,0); D=3*w*w-12*w+10; S=(4*w*w-15*w+12)/D; P=(6*w*w-20*w+15)/(5*D); q=np.sqrt(S*S-4*P)
    x1,x2,x3=(S-q)/2,(S+q)/2,1/w; return dict(f=r*x1,mu=m*r*x1,nu=x2*(1+n/2),x1=x1,x2=x2,x3=x3)
def matrix(case,p):
    C=nodes(p); x1,x2,x3=C['x1'],C['x2'],C['x3']; z=0*x1; o=z+1
    J=lambda a,b:.25-(a+b)/3+a*b/2
    b=[J(x2,x3)/(x1*(x2-x1)*(x3-x1)),-J(x1,x3)/(x2*(x2-x1)*(x3-x2)),J(x1,x2)/(x3*(x3-x1)*(x3-x2))]
    order=CASES[case]; M=[]
    for i in range(3):
        xi=C['x%d'%(i+1)]
        for k in order[:order.index('x%d'%(i+1))]:
            c=C[k]; v=[z]*9; v[2*i]=o; v[2*i+1]=c; v[6]=c*c; v[7]=xi*c*c; v[8]=c**3; M.append(np.stack(v,-1))
    r=[]
    for i in range(3): xi=C['x%d'%(i+1)]; r+=[b[i]*xi**2/2,b[i]*xi**3/3]
    return np.stack(M,-2),np.stack(r+[o/20,o/24,o/30],-1)
LO=np.array([.52,0,2,0]); HI=np.array([1.1271,float(np.nextafter(2/3,1)),2.676,1]); WT=np.array([1.5,1,1,1])
def outside(case,lo,hi):
    """nu <= (3/2) max(nodes of W before nu) and mu <= x2"""
    A,B=nodes(np.array([lo[0],hi[1],hi[2],hi[3]])),nodes(np.array([hi[0],lo[1],lo[2],lo[3]])); d=1e-9   # x1, x2 decrease with w
    if B['mu']>A['x2']*(1+d): return True
    o=CASES[case]; pre=o[:o.index('nu')]
    if 'x2' in pre: return False
    q=max(hi[1]*hi[2],1. if 'x1' in pre else 0)       # max/x1; x1/x2 decreases with w?  use the ratio at both ends with the interval hull
    return (1+lo[3]/2)*B['x2']>1.5*q*A['x1']*(1+d)
