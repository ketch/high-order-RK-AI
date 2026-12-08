"""1. own_zero0.txt against the stored tableau: they differ only by the basis change within the eigenspace of the double node c11=c12
   (row 12 -> row 12 + multiple of row 11, rescaled), which is a 10th free parameter.
2. Rank of the derivative of (A,b) with respect to the 9 parameters of NOTES.md, Section 5, and this 10th one (numerical).
Run: python3 compare.py     (after certify_own.py)"""
from mpmath import mp,mpf,matrix
from fractions import Fraction as Q
import os
import certify_own as O
mp.dps=75; H=os.path.dirname(os.path.abspath(__file__))
def rd(f):
    A=matrix(19,19); b=matrix(1,19)
    for l in open(f):
        if l[0]=='#': continue
        w=l.split()
        if w[0]=='a': A[int(w[1])-1,int(w[2])-1]=mpf(w[3])
        else: b[int(w[1])-1]=mpf(w[2])
    return A,b
A,b=rd(os.path.join(H,"own_zero0.txt")); B,d=rd(os.path.join(H,"../../one_more/order12/methods/cat_s19_p12.txt"))
bad=sorted({(i+1,j+1) for i in range(19) for j in range(i) if abs(A[i,j]-B[i,j])>mpf(10)**-50}); bb=[i+1 for i in range(19) if abs(b[i]-d[i])>mpf(10)**-50]
print("rows of A that differ:",sorted({i for i,j in bad if j not in(11,12)}),"; columns that differ outside row 12:",sorted({j for i,j in bad if i!=12}),"; b:",bb)
def mix(A,b,ta):
    """new stage 12 = (1-ta) stage 12 + ta stage 11: A -> T A T^-1, b -> b T^-1, T 1 = 1, T commutes with C"""
    T=mp.eye(19); T[11,11]=1-ta; T[11,10]=ta; Ti=T**-1; return T*A*Ti,b*Ti
ta=-d[11]; ta=1-b[11]/d[11]; A2,b2=mix(A,b,ta)
print("after the change with sigma = %s: max difference of A %s, of b %s"%(mp.nstr(ta,8),mp.nstr(max(abs(A2[i,j]-B[i,j]) for i in range(19) for j in range(19)),3),mp.nstr(max(abs(b2[i]-d[i]) for i in range(19)),3)))
z=O.newton(O.START[0]); ok,K=O.krawczyk(z,Q(1,10**60),False); assert ok
p0=[Q(4,5),Q(1,4),Q(8,25),Q(1,3),Q(2,5),Q(1,15),Q(1,9),Q(2,5),Q(1,4)]; eps=Q(1,10**25)
def vec(p,ta=None):
    A,b,_=O.build(K,p[0],tuple(p[1:5]),tuple(p[5:]),False)
    f=lambda q:mpf(q.mid().numerator)/q.mid().denominator
    if ta is not None:
        M=matrix(19,19); r=matrix(1,19)
        for i in range(19):
            r[i]=f(b[i])
            for j in range(i): M[i,j]=f(A[i][j])
        M,r=mix(M,r,ta); return [M[i,j] for i in range(19) for j in range(i)]+[r[i] for i in range(19)]
    return [f(A[i][j]) for i in range(19) for j in range(i)]+[f(q) for q in b]
v0=vec(p0); V=[]
for k in range(9): q=list(p0); q[k]+=eps; V.append([(s-t)/mpf(10)**-25 for s,t in zip(vec(q),v0)])
V.append([(s-t)/mpf(10)**-25 for s,t in zip(vec(p0,mpf(10)**-25),v0)])
def gs(V):
    out=[]; nr=lambda v:mp.sqrt(mp.fsum(q*q for q in v)); V=[[q/nr(v) for q in v] for v in V]
    while V:
        k=max(range(len(V)),key=lambda k:nr(V[k])); m=nr(V[k]); out.append(m); u=[q/m for q in V.pop(k)]
        V=[[q-mp.fsum(a*b for a,b in zip(u,v))*p for p,q in zip(u,v)] for v in V]
    return out
print("Gram-Schmidt norms, 9 parameters:",[mp.nstr(q,2) for q in gs(V[:9])]); print("with the 10th:",[mp.nstr(q,2) for q in gs(V)],"(difference quotients, errors about 1e-20)")
