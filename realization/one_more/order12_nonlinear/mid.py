"""Branch K-II x hat-A.  Left prefix (8 stages, all trees): nodes 0,c2,a/2,a,a,c7,c7,c8, defects of degree <=4 vanish at stages 5,7,8.
Right prefix (8 stages, reflected, caterpillar conditions only): type A, 8 parameters.
Middle block of 3 stages from the pairing (recursive cuts).  Double precision."""
import numpy as np, itertools
from numpy.polynomial import polynomial as Po
WORDS=[[()]]
def polyJ(p): return np.concatenate([[0],p/np.arange(1,len(p)+1)])
def polyT(p): return np.concatenate([[0],p])
def left(a,c7,c8,c2=None):
    """rows 1..8; returns A (8x8), c"""
    if c2 is None: c2=a/3
    A=np.zeros((8,8)); c=np.array([0,c2,a/2,a,a,c7,c7,c8],float)
    A[1,0]=c2; a32=c[2]**2/(2*c2); A[2,1]=a32
    A[3,1]=-4*a32; A[3,2]=2*a
    A[4,2]=4*a/6; A[4,3]=a/6
    for i in (2,3,4): A[i,0]=c[i]-A[i,1:i].sum()
    nu=lambda x:-8*x*x*(x-a)/a**3
    n=np.array([0,0,1,-4,0,nu(c7),0,0])
    q3=(A[:5,:5]@c[:5]**2-c[:5]**3/3)[2]
    # q4 in <e2,n,cn>: from stages 3,4
    q4=A[:5,:5]@c[:5]**3-c[:5]**4/4
    al,be=np.linalg.solve([[1,a/2],[-4,-4*a]],q4[2:4])
    # stage 6
    M=np.array([np.ones(5),c[:5],c[:5]**2,c[:5]**3,np.eye(5)[1],n[:5]])     # A n = -(c-a/2) n
    r=np.array([c7,c7**2/2,c7**3/3+q3*n[5],c7**4/4+(al+be*c7)*n[5],n[5]*a32,-(c7-a/2)*n[5]])
    A[5,:5]=np.linalg.lstsq(M,r,rcond=1e-12)[0]; left.res=np.abs(M@A[5,:5]-r).max()
    # stage 7: columns 1,3,4,5,6
    J=[0,2,3,4,5]; M=np.array([c[:6]**k for k in range(4)]+[n[:6]])[:,J]
    A[6,J]=np.linalg.solve(M,[c7,c7**2/2,c7**3/3,c7**4/4,0])
    # xi: (A cn) = xi (A c^4 - c^5/5) on stages of W
    g=lambda row,x: row@c[:len(row)]**4-x**5/5
    xi=(A[4]@(c*n))/g(A[4],a)
    J=[0,2,3,4,5,6]; M=np.array([c[:7]**k for k in range(4)]+[n[:7],(c*n)[:7]-xi*c[:7]**4])[:,J]
    A[7,J]=np.linalg.solve(M,[c8,c8**2/2,c8**3/3,c8**4/4,0,-xi*c8**5/5])
    return A,c,n
def words(A,c,K):
    """list (column, polynomial, length) of all words of length <= K"""
    n=len(c); lev=[(np.ones(n),np.array([1.]))]; out=[(lev[0][0],lev[0][1],0)]
    for k in range(1,K+1):
        new=[]
        for x,p in lev:
            new.append((A@x,polyJ(p)))
            if k>1 : new.append((c*x,polyT(p)))
        lev=new; out+=[(x,p,k) for x,p in lev]
    return out
def right(par):
    """linear prefix of type A: par = c2,c3,c,s,c6,c7,c8,w (w: coordinate in the one-parameter family of stage 8)"""
    c2,c3,cc,s,c6,c7,c8,w=par
    c=np.array([0,c2,c3,cc,cc,c6,c7,c8],float); A=np.zeros((8,8))
    u3=np.linalg.solve(np.array([[c2**k,c3**k,cc**k] for k in (1,2,3)]),[cc**(k+1)/(k+1) for k in (1,2,3)])
    u2=np.linalg.solve(np.array([[c2**k,c3**k] for k in (1,2)]),[cc**(k+2)/((k+1)*(k+2)) for k in (1,2)])
    m2=-c2**2/2; m3=-u2[0]*m2/u2[1]; A[2,1]=(m3+c3**2/2)/c2
    A[3,1]=(u2[0]-u3[1]*A[2,1])/u3[2]; A[3,2]=u2[1]/u3[2]
    A[4,1:4]=(u3-s*A[3,1:4])/(1-s)
    A[1,0]=c2
    for i in (2,3,4): A[i,0]=c[i]-A[i,1:i].sum()
    for i in (5,6,7):
        K,piv=(3,[1,2,3]) if i==5 else (4,[1,2,3,4,5])
        M=[];r=[]
        for x,p,k in words(A[:i,:i],c[:i],K):
            f=x-Po.polyval(c[:i],p); q=polyJ(p); Af=A[:i,:i]@x-Po.polyval(c[:i],q)
            M.append(np.concatenate([x,-Af[piv]])); r.append(Po.polyval(c[i],q))
            M.append(np.concatenate([0*x,(c[i]-c[piv])*f[piv]])); r.append(0.)
        M=np.array(M); r=np.array(r); sc=np.abs(M).max(1); ok=sc>1e-12; M=M[ok]/sc[ok,None]; r=r[ok]/sc[ok]
        U,S,V=np.linalg.svd(M,full_matrices=False); rk=i+len(piv)-(1 if i==7 else 0)
        z=V[:rk].T@((U[:,:rk].T@r)/S[:rk]); right.res=max(getattr(right,'res',0),np.abs(M@z-r).max()); right.sv=S
        if i==7:
            v=V[-1]; v=v/v[np.argmax(np.abs(v))]; # smooth coordinate: prescribe entry a_87
            z=z+v/v[6]*(w-z[6])
        A[i,:i]=z[:i]
        if i==7: right.lam=z[7:]        # values at stage 8 of the F_5 elements with unit values at stages 2..6
    return A,c
def Uspace(A,c):
    """polynomials (coefficients of t..t^5) of the elements of E_5 that vanish on the 8 stages"""
    F=[]
    for x,p,k in words(A,c,5):
        f=x-Po.polyval(c,p); F.append(f[1:]/max(1,np.abs(x).max()))
    F=np.array(F); U,S,V=np.linalg.svd(F,full_matrices=False); Uspace.S=S; B=V[:5]        # basis of F_5 on stages 2..8
    M=np.concatenate([np.array([c[1:]**k for k in range(1,6)]),B]).T
    U,S,V=np.linalg.svd(M); Uspace.S2=S
    return V[7:,:5]      # 3 x 5
def fact(): pass
# integrals over [0,1] of (1-t)^i t^j
from math import factorial as ff
BE=np.array([[ff(i)*ff(j)/ff(i+j+1) for j in range(8)] for i in range(8)])
I1=BE[1:6,1:6]; IC=BE[1:6,2:7]; IA=BE[1:6,2:7]/np.arange(2,7)
def pencil(UL,UR):
    H1=UR@I1@UL.T; HC=UR@IC@UL.T; HA=UR@IA@UL.T
    return H1,HC,HA
def mideq(UL,UR,order=None):
    """6 residuals: entries (i<=j) of A in the eigenbasis of C, scaled"""
    H1,HC,HA=pencil(UL,UR); Cs=np.linalg.solve(H1,HC); As=np.linalg.solve(H1,HA)
    ev,V=np.linalg.eig(Cs)
    return ev,V,As
