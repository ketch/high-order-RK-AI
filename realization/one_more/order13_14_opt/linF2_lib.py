"""Right end F2 over I alpha: curve of the linear part (NOTES.md, Section 3)"""
import numpy as np, math
def bofm(m): return (12*m**3-6*m*m-54*m+36)/(11*m*m-25*m+12)
def kpoly(a,b):
    """coefficients c^0..c^6 of the condition nu_11(K) = 0"""
    return [40*a**5-20*a**4*b**2-100*a**4*b+270*a**4+70*a**3*b**3-121*a**3*b**2-90*a**3*b-72*a**2*b**4+235*a**2*b**3-108*a**2*b**2+30*a*b**5-138*a*b**4+144*a*b**3,
            540*a**4*b+324*a**4-1890*a**3*b**2+2592*a**3*b+1944*a**2*b**3-3564*a**2*b**2-810*a*b**4+1944*a*b**3,
            -13500*a**4+33075*a**3*b-34425*a**2*b**2+12150*a*b**3,
            49500*a**3*b-801900*a**3+94050*a**2*b**2+356400*a**2*b+29700*a*b**3-356400*a*b**2,
            2673000*a**3-668250*a**2*b**2+267300*a**2*b-267300*a*b**3+1603800*a*b**2,
            -3706560*a**3+694980*a**2*b**2-694980*a**2*b+1042470*a*b**3-4169880*a*b**2,
            1801800*a**3-300300*a**2*b**2+450450*a**2*b-570570*a*b**3+2432430*a*b**2-180180*b**4+540540*b**3]
def v0(a,b): return [0*a,1+0*a,-b,2*a/3+b,-5*a/6-b/3,3*a/10]
def polJ(f): return [0*f[0]]+[x/(i+1) for i,x in enumerate(f)]
KP=[0,1,-27,225,-825,1485,-1287,429]
def rightnodes(a,b,c):
    """w, w' (unit c) from w^2 = p1 + w p2; nan if complex"""
    v=np.array(v0(a,b)+[0,0],float); om=np.zeros(8); om[1:7]=[v[i]/(i+1) for i in range(6)]; Jo=np.zeros(8); Jo[1:]=[om[i]/(i+1) for i in range(7)]; so=np.r_[0,om[:7]]; K=np.array(KP,float)*c**np.arange(8); sv=np.r_[0,v[:7]]; ssv=np.r_[0,sv[:7]]
    M=np.array([x/np.abs(x).max() for x in (om,Jo,so,K)]); A=np.vstack([M[:,1:],v[1:],sv[1:]]); r=np.linalg.lstsq(A,np.r_[np.zeros((4,2)),np.eye(2)],rcond=None)[0]; p1,p2=ssv[1:]@r; D=p2*p2+4*p1; null=np.linalg.svd(A)[2][-1]@ssv[1:]
    return ((p2+D**.5)/2,(p2-D**.5)/2,null) if D>0 else (np.nan,np.nan,null)
def dataF2(m):
    """list of (a,b,c,n,w,w')"""
    b=bofm(m); a=m*b; q=np.array(kpoly(a,b)); out=[]
    if not np.all(np.isfinite(q)): return out
    for r in np.roots(q[::-1]):
        if abs(r.imag)>1e-9*abs(r) or not -.3<r.real<1.4 or abs(r)<.01: continue
        c=r.real; w=rightnodes(a,b,c)
        if not np.isfinite(w[0]): continue
        om=[x/c**i for i,x in enumerate(polJ(v0(a,b)))]; n=np.array([sum(om[i]*math.factorial(i)*math.factorial(j)/math.factorial(i+j+1) for i in range(1,7)) for j in range(1,8)]); out.append((a,b,c,n/np.sqrt(n@n),w[0],w[1],w[2]))
    return sorted(out,key=lambda t:t[2])
